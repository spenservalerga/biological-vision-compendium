//! Multi-threaded (`rayon`) Tier 2 offline spectral + polarimetric Monte Carlo renderer.
//!
//! Deterministically traces stratified hero-wavelength Stokes rays from any `SpeciesEyeRig`
//! into any `bio_scene::Scene`, outputting strictly Stage 1 scientific biological tensors (`Stage1BioFrame`).

use crate::bioframe::{BioFrameMetadata, ChannelStats, Stage1BioFrame};
use crate::species_rig::SpeciesEyeRig;
use bio_optics::{apply_cie_glare_2d, CieGlareConfig};
use bio_retina::{
    mantis_shrimp_barcode_classify, naka_rushton, sample_noisy_isomerizations,
    vorobyev_osorio_rnl_jnd, RetinalMosaic, SplitMix64, ISOMERIZATION_QUANTUM_EFFICIENCY,
};
use bio_scene::{Ray, Scene, SpectralGrid, Vec3};
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use std::f64::consts::PI;

/// 3D eye camera pose in world meters.
#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub struct CameraPose {
    pub origin: Vec3,
    pub forward: Vec3,
    pub up: Vec3,
}

impl Default for CameraPose {
    fn default() -> Self {
        Self {
            origin: Vec3::ZERO,
            forward: Vec3::new(0.0, 0.0, -1.0),
            up: Vec3::Y,
        }
    }
}

impl CameraPose {
    /// Apply small yaw/pitch/roll ocular rotation `[deg]` (used for fixational drift, microsaccades, cyclovergence).
    pub fn with_angular_offset(self, yaw_deg: f64, pitch_deg: f64, roll_deg: f64) -> Self {
        let f = self.forward.normalized();
        let r = f.cross(self.up).normalized();
        let u = r.cross(f).normalized();

        let yr = yaw_deg.to_radians();
        let pr = pitch_deg.to_radians();
        let rr = roll_deg.to_radians();

        let f_new = (f + r * yr.tan() + u * pr.tan()).normalized();
        let u_rot = (u * rr.cos() + r * rr.sin()).normalized();
        Self {
            origin: self.origin,
            forward: f_new,
            up: u_rot,
        }
    }
}

/// Execution configuration for Tier 2 offline spectral/polarimetric rendering.
#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub struct RenderConfig {
    pub width: usize,
    pub height: usize,
    pub horizontal_fov_deg: f64,
    /// Stratified Monte Carlo samples per pixel (each sample evaluates 4 hero wavelengths across `[300, 750] nm`).
    pub samples_per_pixel: u32,
    pub seed: u64,
    pub enable_poisson_noise: bool,
    pub enable_cie_glare: bool,
    pub pose: CameraPose,
}

impl Default for RenderConfig {
    fn default() -> Self {
        Self {
            width: 32,
            height: 32,
            horizontal_fov_deg: 40.0,
            samples_per_pixel: 8,
            seed: 2026,
            enable_poisson_noise: true,
            enable_cie_glare: true,
            pose: CameraPose::default(),
        }
    }
}

/// Render a `bio_scene::Scene` through any `SpeciesEyeRig` using multi-threaded deterministic
/// hero-wavelength Stokes Monte Carlo integration, returning a strictly Stage 1 `Stage1BioFrame`.
pub fn render_stage1_frame(
    scene: &Scene,
    rig: &SpeciesEyeRig,
    cfg: RenderConfig,
) -> Result<Stage1BioFrame, String> {
    if cfg.width == 0 || cfg.height == 0 || cfg.samples_per_pixel == 0 {
        return Err("RenderConfig requires width, height, and samples_per_pixel > 0".into());
    }

    let n_ch = rig.channels.len();
    let n_px = cfg.width * cfg.height;
    let dt_s = rig.integration_time_ms * 1e-3;
    let omega_sr = rig.retinal_solid_angle_sr();
    let lam_min = rig.spectral_range_nm[0].min(300.0);
    let lam_max = rig.spectral_range_nm[1].max(750.0);
    let lam_span = lam_max - lam_min;

    // Camera basis (right-handed: right = forward x up)
    let fwd = cfg.pose.forward.normalized();
    let right = fwd.cross(cfg.pose.up).normalized();
    let up = right.cross(fwd).normalized();
    let aspect = (cfg.height as f64) / (cfg.width as f64);
    let half_w_deg = 0.5 * cfg.horizontal_fov_deg;
    let half_h_deg = half_w_deg * aspect;

    // Per-pixel parallel evaluation via rayon with deterministic per-pixel SplitMix64 seeding
    let pixel_results: Vec<(Vec<f64>, f64, f64)> = (0..n_px)
        .into_par_iter()
        .map(|px_idx| {
            let px = px_idx % cfg.width;
            let py = px_idx / cfg.width;
            // Visual-field coordinates: +x temporal/right, +y superior/up
            let u_norm = ((px as f64 + 0.5) / (cfg.width as f64)) * 2.0 - 1.0;
            let v_norm = 1.0 - ((py as f64 + 0.5) / (cfg.height as f64)) * 2.0;
            let x_deg = u_norm * half_w_deg;
            let y_deg = v_norm * half_h_deg;
            let ecc_deg = x_deg.hypot(y_deg);

            // Human physiological blind spot has zero photoreceptors
            if rig.is_human && rig.has_blind_spot && RetinalMosaic::in_human_blind_spot(x_deg, y_deg)
            {
                return (vec![0.0; n_ch], 0.0, 0.0);
            }

            let pixel_seed = cfg
                .seed
                .wrapping_mul(0x9E37_79B9_7F4A_7C15)
                ^ ((px_idx as u64).wrapping_add(1).wrapping_mul(0xBF58_476D_1CE4_E5B9));
            let mut rng = SplitMix64::new(pixel_seed);

            let (sig_x_deg, sig_y_deg) = rig.angular_blur_sigma_deg(x_deg, y_deg);
            let mut accum_r_star = vec![0.0_f64; n_ch];
            let mut accum_dolp = 0.0_f64;
            let mut accum_docp = 0.0_f64;
            let mut pol_weight = 0.0_f64;

            let spp = cfg.samples_per_pixel;
            for s in 0..spp {
                // Box-Muller Gaussian angular jitter over species optical PSF / acceptance cone
                let u1 = rng.next_f64().max(1e-15);
                let u2 = rng.next_f64();
                let rad = (-2.0 * u1.ln()).sqrt();
                let jx_deg = rad * (2.0 * PI * u2).cos() * sig_x_deg;
                let jy_deg = rad * (2.0 * PI * u2).sin() * sig_y_deg;

                let ax = (x_deg + jx_deg).to_radians();
                let ay = (y_deg + jy_deg).to_radians();
                let dir = (fwd + right * ax.tan() + up * ay.tan()).normalized();
                let ray = Ray::new(cfg.pose.origin, dir);

                // Stratified 4-hero-wavelength sampling across [lam_min, lam_max]
                let u_strat = ((s as f64) + rng.next_f64()) / (spp as f64);
                let hero_lams = SpectralGrid::hero_wavelengths_4(u_strat, lam_min, lam_max);
                let d_lam = lam_span / 4.0;

                for &lam in &hero_lams {
                    let sample = scene.evaluate_ray(&ray, lam);
                    // Rotate Stokes vector into eye horizontal reference frame (`right`)
                    let eye_sample = sample.in_reference_frame(ray.direction, right);
                    let intensity = eye_sample.stokes.s[0];
                    if intensity > 0.0 {
                        accum_dolp += eye_sample.stokes.dolp() * intensity;
                        accum_docp += eye_sample.stokes.docp() * intensity;
                        pol_weight += intensity;
                    }

                    // Integrate photon catch into every photoreceptor channel of this species
                    for (ci, ch) in rig.channels.iter().enumerate() {
                        let pol_flux = ch.polarization.analyze_photon_flux(eye_sample.stokes);
                        if pol_flux <= 0.0 {
                            continue;
                        }
                        let sens = ch.pre_receptor.effective_sensitivity(
                            lam,
                            ecc_deg,
                            ch.lambda_max_nm,
                            ch.axial_od,
                            ch.chromophore,
                        );
                        // Retinal photon irradiance E_q = L_q * omega_sr; R* = dt * A_m2 * gamma * E_q * sens * d_lam
                        let area_m2 = ch.collecting_area_um2 * 1e-12;
                        accum_r_star[ci] +=
                            dt_s * area_m2 * ISOMERIZATION_QUANTUM_EFFICIENCY * omega_sr * pol_flux * sens * d_lam;
                    }
                }
            }

            let inv_spp = 1.0 / (spp as f64);
            for v in &mut accum_r_star {
                *v *= inv_spp;
            }
            let mean_dolp = if pol_weight > 0.0 {
                accum_dolp / pol_weight
            } else {
                0.0
            };
            let mean_docp = if pol_weight > 0.0 {
                accum_docp / pol_weight
            } else {
                0.0
            };
            (accum_r_star, mean_dolp, mean_docp)
        })
        .collect();

    let mut expected_r_star = vec![0.0_f64; n_px * n_ch];
    let mut polarization_dolp = vec![0.0_f64; n_px];
    let mut polarization_docp = vec![0.0_f64; n_px];

    for (px_idx, (ch_vals, dolp, docp)) in pixel_results.into_iter().enumerate() {
        expected_r_star[px_idx * n_ch..(px_idx + 1) * n_ch].copy_from_slice(&ch_vals);
        polarization_dolp[px_idx] = dolp;
        polarization_docp[px_idx] = docp;
    }

    // Optional CIE 146:2002 wide-angle disability glare on linear photon catches for human eyes
    if cfg.enable_cie_glare
        && rig.is_human
        && cfg.width == cfg.height
        && cfg.width.is_power_of_two()
        && cfg.width >= 8
    {
        let glare_cfg = CieGlareConfig {
            age_years: rig.age_years,
            pigment_factor: 0.5,
            cataract_multiplier: rig.cataract_multiplier,
            pixel_deg: cfg.horizontal_fov_deg / (cfg.width as f64),
            ..CieGlareConfig::default()
        };
        for ci in 0..n_ch {
            let mut plane = vec![0.0_f64; n_px];
            for px_idx in 0..n_px {
                plane[px_idx] = expected_r_star[px_idx * n_ch + ci];
            }
            let glared = apply_cie_glare_2d(&plane, cfg.width, glare_cfg);
            for px_idx in 0..n_px {
                expected_r_star[px_idx * n_ch + ci] = glared[px_idx];
            }
        }
    }

    // Compute per-channel background semi-saturation (median/mean catch) for Naka-Rushton adaptation
    let mut channel_means = vec![0.0_f64; n_ch];
    for px_idx in 0..n_px {
        for ci in 0..n_ch {
            channel_means[ci] += expected_r_star[px_idx * n_ch + ci];
        }
    }
    for m in &mut channel_means {
        *m = (*m / (n_px as f64)).max(1.0);
    }

    // Inject Poisson + thermal dark noise and apply Naka-Rushton adaptation
    let mut noisy_r_star = vec![0.0_f64; n_px * n_ch];
    let mut adapted_response = vec![0.0_f64; n_px * n_ch];
    let mut noise_rng = SplitMix64::new(cfg.seed ^ 0xA5A5_5A5A_1234_5678);

    for px_idx in 0..n_px {
        for ci in 0..n_ch {
            let expected = expected_r_star[px_idx * n_ch + ci];
            let noisy = if cfg.enable_poisson_noise {
                sample_noisy_isomerizations(expected, rig.channels[ci].dark_rate_hz, dt_s, &mut noise_rng)
                    as f64
            } else {
                expected
            };
            noisy_r_star[px_idx * n_ch + ci] = noisy;
            adapted_response[px_idx * n_ch + ci] = naka_rushton(noisy, channel_means[ci], 0.85, 1.0);
        }
    }

    // Compute Stage 1 Vorobyev-Osorio RNL chromatic JND map relative to frame center across color channels
    let color_indices: Vec<usize> = rig
        .channels
        .iter()
        .enumerate()
        .filter(|(_, ch)| !ch.is_rod && !ch.is_polarization_channel)
        .map(|(i, _)| i)
        .collect();
    let center_idx = (cfg.height / 2) * cfg.width + (cfg.width / 2);
    let mut jnd_vs_center = vec![0.0_f64; n_px];

    if color_indices.len() >= 2 {
        let noise_e: Vec<f64> = color_indices
            .iter()
            .map(|&ci| rig.channels[ci].weber_noise_e)
            .collect();
        let q_ref: Vec<f64> = color_indices
            .iter()
            .map(|&ci| expected_r_star[center_idx * n_ch + ci].max(1e-6))
            .collect();
        for px_idx in 0..n_px {
            let q_px: Vec<f64> = color_indices
                .iter()
                .map(|&ci| expected_r_star[px_idx * n_ch + ci].max(1e-6))
                .collect();
            jnd_vs_center[px_idx] = vorobyev_osorio_rnl_jnd(&q_px, &q_ref, &noise_e).unwrap_or(0.0);
        }
    }

    // For peacock mantis shrimp, compute Thoen et al. (2014) binned spectral barcode winner per pixel
    let mantis_barcode_winner = if rig.is_mantis_shrimp && color_indices.len() >= 2 {
        let mut winners = Vec::with_capacity(n_px);
        for px_idx in 0..n_px {
            let catches: Vec<f64> = color_indices
                .iter()
                .map(|&ci| expected_r_star[px_idx * n_ch + ci])
                .collect();
            let w = mantis_shrimp_barcode_classify(&catches)
                .map(|b| b.winner_channel_idx as u8)
                .unwrap_or(0);
            winners.push(w);
        }
        Some(winners)
    } else {
        None
    };

    // Assemble channel summary statistics
    let mut channel_stats = Vec::with_capacity(n_ch);
    for (ci, ch) in rig.channels.iter().enumerate() {
        let mut sum = 0.0;
        let mut min_v = f64::INFINITY;
        let mut max_v = f64::NEG_INFINITY;
        let mut sum_ad = 0.0;
        for px_idx in 0..n_px {
            let v = expected_r_star[px_idx * n_ch + ci];
            sum += v;
            min_v = min_v.min(v);
            max_v = max_v.max(v);
            sum_ad += adapted_response[px_idx * n_ch + ci];
        }
        channel_stats.push(ChannelStats {
            name: ch.name.clone(),
            lambda_max_nm: ch.lambda_max_nm,
            mean_r_star: sum / (n_px as f64),
            min_r_star: min_v,
            max_r_star: max_v,
            mean_adapted: sum_ad / (n_px as f64),
        });
    }

    let mean_dolp = polarization_dolp.iter().sum::<f64>() / (n_px as f64);
    let mean_docp = polarization_docp.iter().sum::<f64>() / (n_px as f64);
    let mean_jnd = jnd_vs_center.iter().sum::<f64>() / (n_px as f64);

    let metadata = BioFrameMetadata {
        format_version: "1.0.0".into(),
        stage: "stage1_raw_biological_tensor".into(),
        units: "isomerizations_R_star_per_integration_window".into(),
        species_id: rig.species_id.clone(),
        common_name: rig.common_name.clone(),
        scene_name: scene.name.clone(),
        optical_family: rig.front_end.family_name().into(),
        width: cfg.width,
        height: cfg.height,
        num_channels: n_ch,
        fov_deg: cfg.horizontal_fov_deg,
        age_years: rig.age_years,
        seed: cfg.seed,
        samples_per_pixel: cfg.samples_per_pixel,
        integration_time_ms: rig.integration_time_ms,
        channel_stats,
        mean_dolp,
        mean_docp,
        mean_jnd_vs_center: mean_jnd,
    };

    Ok(Stage1BioFrame {
        metadata,
        expected_r_star,
        noisy_r_star,
        adapted_response,
        polarization_dolp,
        polarization_docp,
        jnd_vs_center,
        mantis_barcode_winner,
    })
}

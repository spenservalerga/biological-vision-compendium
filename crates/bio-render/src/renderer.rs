//! Multi-threaded (`rayon`) Tier 2 offline spectral + polarimetric Monte Carlo renderer.
//!
//! Deterministically traces stratified hero-wavelength Stokes rays from any `SpeciesEyeRig`
//! into any `bio_scene::Scene`, outputting strictly Stage 1 scientific biological tensors (`Stage1BioFrame`).

use crate::bioframe::{BioFrameMetadata, ChannelStats, Stage1BioFrame};
use crate::species_rig::SpeciesEyeRig;
use bio_optics::{
    apply_cie_glare_rect, hofstetter_accommodative_amplitude, stiles_crawford_efficiency,
    thibos_1992_lca_diopters, CieGlareConfig, OpticalFrontEnd,
};
use bio_retina::{
    mantis_shrimp_barcode_classify, mrgcf_nyquist_cpd, naka_rushton, sample_noisy_isomerizations,
    vorobyev_osorio_rnl_jnd, Meridian, RetinalMosaic, SplitMix64, ISOMERIZATION_QUANTUM_EFFICIENCY,
};
use bio_scene::{Ray, Scene, SpectralGrid, Vec3};
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use std::collections::HashMap;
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
    /// Optional accommodative focus distance `[m]`. When `Some(d)`, rays are sampled across the
    /// physical biological pupil (`ApertureMask`), clamped by Hofstetter (1950) presbyopia for
    /// human eyes, and weighted by Stiles-Crawford Effect I for cones.
    #[serde(default)]
    pub focus_distance_m: Option<f64>,
    /// Enable wavelength-dependent Thibos (1992) Longitudinal Chromatic Aberration (LCA) across the
    /// finite pupil (`400 nm` focuses ~`1.7 D` shorter than `555 nm`).
    #[serde(default)]
    pub enable_chromatic_lca: bool,
    /// Enable Watson (2014) eccentricity-dependent mRGCf peripheral spatial pooling on human eyes.
    #[serde(default)]
    pub enable_foveation: bool,
    /// Enable discrete hexagonal ommatidial facet lattice sampling for compound eyes (`Front-End C`).
    #[serde(default)]
    pub enable_compound_facets: bool,
    /// Gaze fixation center `(x_deg, y_deg)` in visual-field degrees for human foveation & MPOD.
    #[serde(default)]
    pub fixation_deg: [f64; 2],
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
            focus_distance_m: None,
            enable_chromatic_lca: false,
            enable_foveation: false,
            enable_compound_facets: false,
            fixation_deg: [0.0, 0.0],
        }
    }
}

impl RenderConfig {
    /// Enable the complete biological optical & retinal stack (finite pupil DoF + Hofstetter presbyopia,
    /// Stiles-Crawford I apodization, Thibos chromatic LCA, Watson foveation, and hexagonal ommatidia).
    pub fn with_biological_optics(mut self, focus_distance_m: f64) -> Self {
        self.focus_distance_m = Some(focus_distance_m.max(0.05));
        self.enable_chromatic_lca = true;
        self.enable_foveation = true;
        self.enable_compound_facets = true;
        self
    }
}

/// Exact axial hexagonal lattice quantization (pointy-top hexes spaced by `delta_phi_deg` center-to-center).
/// Returns integer axial coordinates `(q, r)` and the exact facet center `(cx_deg, cy_deg)`.
fn quantize_hex_ommatidium(x_deg: f64, y_deg: f64, delta_phi_deg: f64) -> ((i32, i32), (f64, f64)) {
    let sqrt3 = 3.0_f64.sqrt();
    let size = delta_phi_deg / sqrt3;
    let qf = ((sqrt3 / 3.0) * x_deg - (1.0 / 3.0) * y_deg) / size;
    let rf = ((2.0 / 3.0) * y_deg) / size;
    let sf = -qf - rf;

    let mut rq = qf.round();
    let mut rr = rf.round();
    let rs = sf.round();

    let dq = (rq - qf).abs();
    let dr = (rr - rf).abs();
    let ds = (rs - sf).abs();

    if dq > dr && dq > ds {
        rq = -rr - rs;
    } else if dr > ds {
        rr = -rq - rs;
    }

    let q = rq as i32;
    let r = rr as i32;
    let cx = size * sqrt3 * ((q as f64) + 0.5 * (r as f64));
    let cy = size * 1.5 * (r as f64);
    ((q, r), (cx, cy))
}

/// Map a visual-field offset `(dx_deg, dy_deg)` to the closest Watson (2014) meridian.
fn watson_meridian_for(dx_deg: f64, dy_deg: f64) -> Meridian {
    if dx_deg.abs() >= dy_deg.abs() {
        if dx_deg >= 0.0 {
            Meridian::Temporal
        } else {
            Meridian::Nasal
        }
    } else if dy_deg >= 0.0 {
        Meridian::Superior
    } else {
        Meridian::Inferior
    }
}

/// Apply eccentricity-dependent Watson (2014) mRGCf dendritic spatial pooling on linear Stage 1
/// photon catches (sharp central fovea, progressively coarser peripheral acuity + wider S-cone pooling).
#[allow(clippy::too_many_arguments)]
fn apply_watson_rgc_foveation(
    expected_r_star: &mut [f64],
    width: usize,
    height: usize,
    n_ch: usize,
    rig: &SpeciesEyeRig,
    half_w_deg: f64,
    half_h_deg: f64,
    fixation_deg: [f64; 2],
) {
    let px_deg = (2.0 * half_w_deg) / (width as f64);
    let src = expected_r_star.to_vec();

    // Channel-specific pooling scale: S-cones (Koniocellular) pool ~1.35x wider than L/M midget RGCs;
    // rods pool ~1.5x wider via AII amacrine/rod bipolar summation.
    let ch_scale: Vec<f64> = rig
        .channels
        .iter()
        .map(|ch| {
            if ch.is_rod {
                1.50
            } else if ch.lambda_max_nm < 460.0 {
                1.35
            } else {
                1.0
            }
        })
        .collect();

    let pooled: Vec<Vec<f64>> = (0..(width * height))
        .into_par_iter()
        .map(|px_idx| {
            let px = px_idx % width;
            let py = px_idx / width;
            let u_norm = ((px as f64 + 0.5) / (width as f64)) * 2.0 - 1.0;
            let v_norm = 1.0 - ((py as f64 + 0.5) / (height as f64)) * 2.0;
            let dx_deg = u_norm * half_w_deg - fixation_deg[0];
            let dy_deg = v_norm * half_h_deg - fixation_deg[1];
            let ecc_deg = dx_deg.hypot(dy_deg);

            // Central fovea (< 2.2 deg) resolves above pixel Nyquist -> keep exact photoreceptor values
            if ecc_deg < 2.2 {
                return src[px_idx * n_ch..(px_idx + 1) * n_ch].to_vec();
            }

            let meridian = watson_meridian_for(dx_deg, dy_deg);
            let nyq_cpd = mrgcf_nyquist_cpd(ecc_deg, meridian, true).max(0.5);
            // Smooth ramp from 0 at ecc=2.2 deg to full Watson RGC pooling (0.78 / nyq_cpd) in periphery
            let ramp = ((ecc_deg - 2.2) / 5.5).clamp(0.0, 1.0);
            let base_sigma_px = (0.78 / nyq_cpd / px_deg) * ramp;

            if base_sigma_px < 0.35 {
                return src[px_idx * n_ch..(px_idx + 1) * n_ch].to_vec();
            }

            let mut out = vec![0.0_f64; n_ch];
            for ci in 0..n_ch {
                let sig = (base_sigma_px * ch_scale[ci]).min(7.0);
                let rad = (sig * 2.4).ceil() as isize;
                let inv_2s2 = 0.5 / (sig * sig);
                let mut acc = 0.0_f64;
                let mut w_sum = 0.0_f64;
                for oy in -rad..=rad {
                    let sy = (py as isize + oy).clamp(0, (height - 1) as isize) as usize;
                    for ox in -rad..=rad {
                        let sx = (px as isize + ox).clamp(0, (width - 1) as isize) as usize;
                        let r2 = (ox * ox + oy * oy) as f64;
                        let w = (-r2 * inv_2s2).exp();
                        acc += src[(sy * width + sx) * n_ch + ci] * w;
                        w_sum += w;
                    }
                }
                out[ci] = if w_sum > 0.0 { acc / w_sum } else { 0.0 };
            }
            out
        })
        .collect();

    for (px_idx, row) in pooled.into_iter().enumerate() {
        expected_r_star[px_idx * n_ch..(px_idx + 1) * n_ch].copy_from_slice(&row);
    }
}

/// Trace a single biological optical channel sample bundle (either one pixel of a camera eye or one
/// hexagonal ommatidium of a compound eye) and return `(expected_r_star, mean_dolp, mean_docp)`.
#[allow(clippy::too_many_arguments)]
fn trace_eye_direction_bundle(
    scene: &Scene,
    rig: &SpeciesEyeRig,
    cfg: RenderConfig,
    x_deg: f64,
    y_deg: f64,
    ecc_deg: f64,
    sig_x_deg: f64,
    sig_y_deg: f64,
    spp: u32,
    rng_seed: u64,
    fwd: Vec3,
    right: Vec3,
    up: Vec3,
    dt_s: f64,
    omega_sr: f64,
    lam_min: f64,
    lam_max: f64,
    use_finite_pupil: bool,
    realized_acc_d: f64,
) -> (Vec<f64>, f64, f64) {
    let n_ch = rig.channels.len();
    let lam_span = lam_max - lam_min;
    let mut rng = SplitMix64::new(rng_seed);

    let mut accum_r_star = vec![0.0_f64; n_ch];
    let mut accum_dolp = 0.0_f64;
    let mut accum_docp = 0.0_f64;
    let mut pol_weight = 0.0_f64;

    let lca_ref_555 = thibos_1992_lca_diopters(555.0);
    // Multifocal vertebrate lenses (e.g., feline vertical slit) compensate chromatic aberration across concentric zones
    let apply_lca = use_finite_pupil
        && cfg.enable_chromatic_lca
        && !matches!(
            rig.aperture,
            bio_optics::ApertureMask::VerticalSlit { .. }
                | bio_optics::ApertureMask::FourPinholeStenopeic { .. }
        );

    for s in 0..spp {
        // Box-Muller Gaussian angular jitter over species optical PSF / acceptance cone
        let u1 = rng.next_f64().max(1e-15);
        let u2 = rng.next_f64();
        let rad = (-2.0 * u1.ln()).sqrt();
        let jx_deg = rad * (2.0 * PI * u2).cos() * sig_x_deg;
        let jy_deg = rad * (2.0 * PI * u2).sin() * sig_y_deg;

        let ax = (x_deg + jx_deg).to_radians();
        let ay = (y_deg + jy_deg).to_radians();
        let chief_dir = (fwd + right * ax.tan() + up * ay.tan()).normalized();

        // Sample finite biological pupil aperture [mm -> m] + Stiles-Crawford Effect I apodization
        let (p_world, sce_cone_eff) = if use_finite_pupil {
            let up1 = ((s as f64) + rng.next_f64()) / (spp as f64);
            let up2 = rng.next_f64();
            let (px_mm, py_mm) = rig.aperture.sample_point_mm(up1, up2);
            let r_mm = px_mm.hypot(py_mm);
            let sce = if rig.is_human {
                stiles_crawford_efficiency(r_mm, 0.05)
            } else {
                1.0
            };
            let p_m = right * (px_mm * 1e-3) + up * (py_mm * 1e-3);
            (p_m, sce)
        } else {
            (Vec3::ZERO, 1.0)
        };

        // Stratified 4-hero-wavelength sampling across [lam_min, lam_max]
        let u_strat = ((s as f64) + rng.next_f64()) / (spp as f64);
        let hero_lams = SpectralGrid::hero_wavelengths_4(u_strat, lam_min, lam_max);
        let d_lam = lam_span / 4.0;

        for &lam in &hero_lams {
            let ray = if use_finite_pupil {
                let d_lam_vergence = if apply_lca {
                    // Thibos (1992): 400 nm is ~-1.7 D relative to 555 nm -> focuses closer (higher vergence)
                    let lca_d = thibos_1992_lca_diopters(lam) - lca_ref_555;
                    realized_acc_d - lca_d
                } else {
                    realized_acc_d
                };
                let dir_l = (chief_dir - p_world * d_lam_vergence).normalized();
                Ray::new(cfg.pose.origin + p_world, dir_l)
            } else {
                Ray::new(cfg.pose.origin, chief_dir)
            };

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
                // Cones exhibit directional Stiles-Crawford I waveguide efficiency; rods remain isotropic (1.0)
                let dir_eff = if ch.is_rod { 1.0 } else { sce_cone_eff };
                // Retinal photon irradiance E_q = L_q * omega_sr; R* = dt * A_m2 * gamma * E_q * sens * dir_eff * d_lam
                let area_m2 = ch.collecting_area_um2 * 1e-12;
                accum_r_star[ci] += dt_s
                    * area_m2
                    * ISOMERIZATION_QUANTUM_EFFICIENCY
                    * omega_sr
                    * pol_flux
                    * sens
                    * dir_eff
                    * d_lam;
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

    // Camera basis (right-handed: right = forward x up)
    let fwd = cfg.pose.forward.normalized();
    let right = fwd.cross(cfg.pose.up).normalized();
    let up = right.cross(fwd).normalized();
    let aspect = (cfg.height as f64) / (cfg.width as f64);
    let half_w_deg = 0.5 * cfg.horizontal_fov_deg;
    let half_h_deg = half_w_deg * aspect;

    let is_compound = matches!(rig.front_end, OpticalFrontEnd::CompoundArray(_));
    let use_compound_facets = cfg.enable_compound_facets && is_compound;
    let use_finite_pupil = cfg.focus_distance_m.is_some() && !is_compound;
    let realized_acc_d = if let Some(d_req) = cfg.focus_distance_m {
        let req_d = 1.0 / d_req.max(0.05);
        if rig.is_human {
            // Hofstetter (1950) mean accommodative amplitude: Age 25 -> 11 D, Age 75 -> 0 D (presbyopia!)
            let (_, mean_amp_d, _) = hofstetter_accommodative_amplitude(rig.age_years);
            req_d.min(mean_amp_d)
        } else {
            req_d
        }
    } else {
        0.0
    };

    let mut expected_r_star = vec![0.0_f64; n_px * n_ch];
    let mut polarization_dolp = vec![0.0_f64; n_px];
    let mut polarization_docp = vec![0.0_f64; n_px];

    if use_compound_facets {
        // Front-End C: True discrete hexagonal ommatidial facet lattice!
        // Hexagonal Nyquist relation: f_nyq = 1 / (sqrt(3) * Delta_phi) => Delta_phi = 1 / (sqrt(3) * f_nyq).
        let delta_phi_deg = (1.0 / (3.0_f64.sqrt() * rig.peak_acuity_cpd.max(0.05))).clamp(0.45, 5.0);
        // Land & Nilsson optimal apposition acceptance cone FWHM Delta_rho ~ 1.15 * Delta_phi
        let sigma_rho_deg = (1.15 * delta_phi_deg) / 2.3548;

        let mut pixel_facets: Vec<(i32, i32)> = Vec::with_capacity(n_px);
        let mut unique_facets: Vec<((i32, i32), (f64, f64))> = Vec::new();
        let mut facet_map: HashMap<(i32, i32), usize> = HashMap::new();

        for py in 0..cfg.height {
            let v_norm = 1.0 - ((py as f64 + 0.5) / (cfg.height as f64)) * 2.0;
            let y_deg = v_norm * half_h_deg;
            for px in 0..cfg.width {
                let u_norm = ((px as f64 + 0.5) / (cfg.width as f64)) * 2.0 - 1.0;
                let x_deg = u_norm * half_w_deg;
                let (qr, center_deg) = quantize_hex_ommatidium(x_deg, y_deg, delta_phi_deg);
                pixel_facets.push(qr);
                if let std::collections::hash_map::Entry::Vacant(e) = facet_map.entry(qr) {
                    let idx = unique_facets.len();
                    e.insert(idx);
                    unique_facets.push((qr, center_deg));
                }
            }
        }

        // Integrate each unique ommatidium once with high stratified ray count across its acceptance cone
        let facet_spp = cfg.samples_per_pixel.max(24);
        let facet_results: Vec<(Vec<f64>, f64, f64)> = unique_facets
            .into_par_iter()
            .map(|((q, r), (cx_deg, cy_deg))| {
                let ecc_deg = cx_deg.hypot(cy_deg);
                let q_bits = (q as i64 as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15);
                let r_bits = (r as i64 as u64).wrapping_mul(0xBF58_476D_1CE4_E5B9);
                let facet_seed = cfg.seed.wrapping_mul(0x94D0_49BB_1331_11EB) ^ q_bits ^ r_bits;
                trace_eye_direction_bundle(
                    scene,
                    rig,
                    cfg,
                    cx_deg,
                    cy_deg,
                    ecc_deg,
                    sigma_rho_deg,
                    sigma_rho_deg,
                    facet_spp,
                    facet_seed,
                    fwd,
                    right,
                    up,
                    dt_s,
                    omega_sr,
                    lam_min,
                    lam_max,
                    false,
                    0.0,
                )
            })
            .collect();

        for (px_idx, qr) in pixel_facets.into_iter().enumerate() {
            let f_idx = facet_map[&qr];
            let (ref ch_vals, dolp, docp) = facet_results[f_idx];
            expected_r_star[px_idx * n_ch..(px_idx + 1) * n_ch].copy_from_slice(ch_vals);
            polarization_dolp[px_idx] = dolp;
            polarization_docp[px_idx] = docp;
        }
    } else {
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
                let dx_fix = x_deg - cfg.fixation_deg[0];
                let dy_fix = y_deg - cfg.fixation_deg[1];
                let ecc_deg = dx_fix.hypot(dy_fix);

                // Human physiological blind spot has zero photoreceptors
                if rig.is_human
                    && rig.has_blind_spot
                    && RetinalMosaic::in_human_blind_spot(dx_fix, dy_fix)
                {
                    return (vec![0.0; n_ch], 0.0, 0.0);
                }

                let pixel_seed = cfg
                    .seed
                    .wrapping_mul(0x9E37_79B9_7F4A_7C15)
                    ^ ((px_idx as u64)
                        .wrapping_add(1)
                        .wrapping_mul(0xBF58_476D_1CE4_E5B9));

                let (sig_x_deg, sig_y_deg) = rig.angular_blur_sigma_deg(dx_fix, dy_fix);
                trace_eye_direction_bundle(
                    scene,
                    rig,
                    cfg,
                    x_deg,
                    y_deg,
                    ecc_deg,
                    sig_x_deg,
                    sig_y_deg,
                    cfg.samples_per_pixel,
                    pixel_seed,
                    fwd,
                    right,
                    up,
                    dt_s,
                    omega_sr,
                    lam_min,
                    lam_max,
                    use_finite_pupil,
                    realized_acc_d,
                )
            })
            .collect();

        for (px_idx, (ch_vals, dolp, docp)) in pixel_results.into_iter().enumerate() {
            expected_r_star[px_idx * n_ch..(px_idx + 1) * n_ch].copy_from_slice(&ch_vals);
            polarization_dolp[px_idx] = dolp;
            polarization_docp[px_idx] = docp;
        }
    }

    // Optional CIE 146:2002 wide-angle intraocular disability glare on linear photon catches (any image size >= 8)
    if cfg.enable_cie_glare && rig.is_human && cfg.width >= 8 && cfg.height >= 8 {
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
            let glared = apply_cie_glare_rect(&plane, cfg.width, cfg.height, glare_cfg);
            for px_idx in 0..n_px {
                expected_r_star[px_idx * n_ch + ci] = glared[px_idx];
            }
        }
        // Preserve anatomical zero-photoreceptor blind spot even after optical scatter
        if rig.has_blind_spot {
            for px_idx in 0..n_px {
                let px = px_idx % cfg.width;
                let py = px_idx / cfg.width;
                let u_norm = ((px as f64 + 0.5) / (cfg.width as f64)) * 2.0 - 1.0;
                let v_norm = 1.0 - ((py as f64 + 0.5) / (cfg.height as f64)) * 2.0;
                let dx_fix = u_norm * half_w_deg - cfg.fixation_deg[0];
                let dy_fix = v_norm * half_h_deg - cfg.fixation_deg[1];
                if RetinalMosaic::in_human_blind_spot(dx_fix, dy_fix) {
                    for ci in 0..n_ch {
                        expected_r_star[px_idx * n_ch + ci] = 0.0;
                    }
                }
            }
        }
    }

    // Optional Watson (2014) eccentricity-dependent mRGCf dendritic pooling (human foveated retina)
    if cfg.enable_foveation && rig.is_human && cfg.width >= 8 && cfg.height >= 8 {
        apply_watson_rgc_foveation(
            &mut expected_r_star,
            cfg.width,
            cfg.height,
            n_ch,
            rig,
            half_w_deg,
            half_h_deg,
            cfg.fixation_deg,
        );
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

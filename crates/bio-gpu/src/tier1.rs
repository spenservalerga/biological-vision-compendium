//! Tier 1 real-time `f32` compute pipeline mirroring the 4 validated WGSL compute shaders:
//! Pass 1: 16-band Spectral + Stokes G-buffer -> linear `R*`
//! Pass 2: Eccentricity-dependent foveation + LCA + multi-scale CIE 146:2002 glare bloom
//! Pass 3: Per-pixel `f32` Clark (2013) adaptation ODE + PCG shot noise + Purkinje mesopic blending
//! Pass 4: Vorobyev-Osorio RNL JND + Stokes polarization telemetry
//!
//! Includes Tier 1 (`f32`) vs. Tier 2 (`f64` offline reference) parity auditing and
//! `1280x720` real-time dispatch timing benchmarks.

use bio_optics::{mueller_linear_polarizer, mueller_linear_retarder, StokesVec};
use bio_render::{
    render_stage1_frame, CameraPose, ChannelPolarization, RenderConfig, SpeciesEyeRig,
    Stage1BioFrame,
};
use bio_retina::{
    macular_pigment_normalized_spectrum, mesopic_adaptation_weight, RetinalMosaic,
    ISOMERIZATION_QUANTUM_EFFICIENCY,
};
use bio_scene::{Ray, Scene};
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use std::f64::consts::FRAC_PI_2;
use std::time::Instant;

/// Configuration for the Tier 1 real-time `f32` biological vision pipeline.
#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub struct Tier1Config {
    pub width: usize,
    pub height: usize,
    pub horizontal_fov_deg: f32,
    /// Number of compact spectral G-buffer bands across `[300, 750] nm` (default `16`).
    pub num_bands: usize,
    pub enable_foveation_and_glare: bool,
    pub enable_noise: bool,
    pub adapting_luminance_cd_m2: f32,
    pub dt_s: f32,
    pub pose: CameraPose,
}

impl Default for Tier1Config {
    fn default() -> Self {
        Self {
            width: 32,
            height: 32,
            horizontal_fov_deg: 40.0,
            num_bands: 24,
            enable_foveation_and_glare: true,
            enable_noise: false,
            adapting_luminance_cd_m2: 100.0,
            dt_s: 1.0 / 60.0,
            pose: CameraPose::default(),
        }
    }
}

/// Multi-band spectral + Stokes G-buffer populated by rasterization / primary-ray pass.
#[derive(Debug, Clone)]
pub struct SpectralStokesGBuffer {
    pub width: usize,
    pub height: usize,
    pub num_bands: usize,
    pub band_centers_nm: Vec<f32>,
    pub band_width_nm: f32,
    /// Packed `[H * W * num_bands]` linear photon radiance (`f32`).
    pub spectral_radiance: Vec<f32>,
    /// Packed `[H * W]` normalized Stokes `[q/i, u/i, v/i, 0.0]`.
    pub normalized_stokes: Vec<[f32; 4]>,
}

/// Precomputed GPU-ready species sensitivity & Stokes analyzer tables.
#[derive(Debug, Clone)]
pub struct Tier1SpeciesTables {
    pub num_channels: usize,
    pub num_bands: usize,
    /// `[num_channels * num_bands]` pre-integrated `T_media * T_oil * A(lambda) * d_lambda` (`f32`).
    pub receptor_weights: Vec<f32>,
    /// `[num_bands]` normalized macular pigment spectral profile.
    pub mpod_band_profile: Vec<f32>,
    /// First row of each channel's Mueller analyzer acting on `[1, q, u, v]`.
    pub stokes_rows: Vec<[f32; 4]>,
    pub collecting_area_m2: Vec<f32>,
    pub is_mpod_sensitive: Vec<bool>,
    pub color_channel_indices: Vec<usize>,
    pub color_noise_e: Vec<f32>,
    pub rod_channel_index: Option<usize>,
    pub s_cone_channel_index: Option<usize>,
    pub dark_rates_hz: Vec<f32>,
    pub tau_y_s: Vec<f32>,
    pub tau_z_s: Vec<f32>,
}

/// Output frame produced by the 4-pass Tier 1 `f32` GPU/compute pipeline.
#[derive(Debug, Clone)]
pub struct Tier1FrameOutput {
    pub width: usize,
    pub height: usize,
    pub num_channels: usize,
    /// Workgroup dispatch counts `[ceil(W/16), ceil(H/16), 1]` matching `@workgroup_size(16,16,1)`.
    pub dispatch_workgroups: [u32; 3],
    /// Pass 1 + Pass 2 linear `R*` (`[H * W * C]`, `f32`).
    pub r_star: Vec<f32>,
    /// Pass 3 Clark-adapted responses (`[H * W * C]`, `f32`).
    pub adapted: Vec<f32>,
    /// Pass 4 packed telemetry per pixel: `[rnl_jnd, dolp, aop_rad, docp]`.
    pub telemetry: Vec<[f32; 4]>,
}

/// Persistent ping-pong Clark adaptation buffer for real-time 60+ FPS streaming.
#[derive(Debug, Clone)]
pub struct Tier1TemporalState {
    pub clark_yz: Vec<[f32; 2]>,
    pub frame_index: u32,
}

impl Tier1TemporalState {
    pub fn new(width: usize, height: usize, num_channels: usize) -> Self {
        Self {
            clark_yz: vec![[0.0, 0.0]; width * height * num_channels],
            frame_index: 0,
        }
    }
}

/// Quantitative comparison between Tier 1 (`f32` real-time) and Tier 2 (`f64` offline reference).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Tier1VsTier2ParityReport {
    pub species_id: String,
    pub scene_name: String,
    pub width: usize,
    pub height: usize,
    pub num_bands: usize,
    pub mean_rel_r_star_error_pct: f64,
    pub mean_abs_jnd_error: f64,
    pub max_abs_jnd_error: f64,
    pub passes_2pct_and_05jnd_gate: bool,
}

/// Build GPU-ready precomputed `f32` species tables from any `SpeciesEyeRig`.
pub fn build_tier1_tables(
    rig: &SpeciesEyeRig,
    band_centers_nm: &[f32],
    band_width_nm: f32,
) -> Tier1SpeciesTables {
    let n_ch = rig.channels.len();
    let n_b = band_centers_nm.len();
    let mut receptor_weights = vec![0.0_f32; n_ch * n_b];
    let mut stokes_rows = Vec::with_capacity(n_ch);
    let mut collecting_area_m2 = Vec::with_capacity(n_ch);
    let mut is_mpod_sensitive = Vec::with_capacity(n_ch);
    let mut color_channel_indices = Vec::new();
    let mut color_noise_e = Vec::new();
    let mut rod_channel_index = None;
    let mut s_cone_channel_index = None;
    let mut dark_rates_hz = Vec::with_capacity(n_ch);
    let mut tau_y_s = Vec::with_capacity(n_ch);
    let mut tau_z_s = Vec::with_capacity(n_ch);

    let mpod_band_profile: Vec<f32> = band_centers_nm
        .iter()
        .map(|&lam| macular_pigment_normalized_spectrum(lam as f64) as f32)
        .collect();

    for (ci, ch) in rig.channels.iter().enumerate() {
        // Compute pre-receptor (excluding radial MPOD, which is evaluated per-pixel in Pass 1) * absorptance
        let mut stack_no_mpod = ch.pre_receptor;
        stack_no_mpod.mpod_peak_460 = 0.0;

        for (bi, &lam_f32) in band_centers_nm.iter().enumerate() {
            let s_mid = stack_no_mpod.effective_sensitivity(
                lam_f32 as f64,
                0.0,
                ch.lambda_max_nm,
                ch.axial_od,
                ch.chromophore,
            );
            receptor_weights[ci * n_b + bi] = (s_mid * (band_width_nm as f64)) as f32;
        }

        // Exact first row of the channel's Mueller analyzer
        let row = match ch.polarization {
            ChannelPolarization::None => [1.0_f32, 0.0, 0.0, 0.0],
            ChannelPolarization::Linear {
                phi_rad,
                dichroic_ratio,
            } => {
                let t_min = if dichroic_ratio.is_infinite() {
                    0.0
                } else {
                    1.0 / dichroic_ratio
                };
                let m = mueller_linear_polarizer(phi_rad, 1.0, t_min);
                [
                    m.m[0][0] as f32,
                    m.m[0][1] as f32,
                    m.m[0][2] as f32,
                    m.m[0][3] as f32,
                ]
            }
            ChannelPolarization::Circular {
                r8_fast_axis_rad,
                r17_axis_rad,
                dichroic_ratio,
            } => {
                let t_min = if dichroic_ratio.is_infinite() {
                    0.0
                } else {
                    1.0 / dichroic_ratio
                };
                let m_ret = mueller_linear_retarder(r8_fast_axis_rad, FRAC_PI_2);
                let m_pol = mueller_linear_polarizer(r17_axis_rad, 1.0, t_min);
                let m = m_pol.mul_mat(&m_ret);
                [
                    m.m[0][0] as f32,
                    m.m[0][1] as f32,
                    m.m[0][2] as f32,
                    m.m[0][3] as f32,
                ]
            }
        };
        stokes_rows.push(row);
        collecting_area_m2.push((ch.collecting_area_um2 * 1e-12) as f32);
        is_mpod_sensitive.push(ch.pre_receptor.mpod_peak_460 > 0.0);
        dark_rates_hz.push(ch.dark_rate_hz as f32);
        if ch.is_rod {
            rod_channel_index = Some(ci);
            tau_y_s.push(0.060);
            tau_z_s.push(0.300);
        } else {
            tau_y_s.push(0.010);
            tau_z_s.push(0.060);
            if !ch.is_polarization_channel {
                color_channel_indices.push(ci);
                color_noise_e.push(ch.weber_noise_e as f32);
                if ch.name == "S" {
                    s_cone_channel_index = Some(ci);
                }
            }
        }
    }

    Tier1SpeciesTables {
        num_channels: n_ch,
        num_bands: n_b,
        receptor_weights,
        mpod_band_profile,
        stokes_rows,
        collecting_area_m2,
        is_mpod_sensitive,
        color_channel_indices,
        color_noise_e,
        rod_channel_index,
        s_cone_channel_index,
        dark_rates_hz,
        tau_y_s,
        tau_z_s,
    }
}

/// Populate the multi-band spectral + Stokes G-buffer for a `bio_scene::Scene` (one primary ray per pixel).
pub fn rasterize_spectral_stokes_gbuffer(
    scene: &Scene,
    cfg: Tier1Config,
) -> SpectralStokesGBuffer {
    let lam_min = 300.0_f64;
    let lam_max = 750.0_f64;
    let band_width = (lam_max - lam_min) / (cfg.num_bands as f64);
    let band_centers_nm: Vec<f32> = (0..cfg.num_bands)
        .map(|b| (lam_min + (b as f64 + 0.5) * band_width) as f32)
        .collect();

    let fwd = cfg.pose.forward.normalized();
    let right = fwd.cross(cfg.pose.up).normalized();
    let up = right.cross(fwd).normalized();
    let aspect = (cfg.height as f64) / (cfg.width as f64);
    let half_w = 0.5 * (cfg.horizontal_fov_deg as f64);
    let half_h = half_w * aspect;
    let n_px = cfg.width * cfg.height;

    let rows: Vec<(Vec<f32>, [f32; 4])> = (0..n_px)
        .into_par_iter()
        .map(|px| {
            let x = px % cfg.width;
            let y = px / cfg.width;
            let u = ((x as f64 + 0.5) / (cfg.width as f64)) * 2.0 - 1.0;
            let v = 1.0 - ((y as f64 + 0.5) / (cfg.height as f64)) * 2.0;
            let ax = (u * half_w).to_radians();
            let ay = (v * half_h).to_radians();
            let dir = (fwd + right * ax.tan() + up * ay.tan()).normalized();
            let ray = Ray::new(cfg.pose.origin, dir);

            let mut bands = vec![0.0_f32; cfg.num_bands];
            let (mut s0_sum, mut s1_sum, mut s2_sum, mut s3_sum) = (0.0, 0.0, 0.0, 0.0);
            for (bi, &lam_c) in band_centers_nm.iter().enumerate() {
                let sample = scene.evaluate_ray(&ray, lam_c as f64);
                let eye_s = sample.in_reference_frame(ray.direction, right);
                let st: StokesVec = eye_s.stokes;
                bands[bi] = st.s[0].max(0.0) as f32;
                s0_sum += st.s[0].max(0.0);
                s1_sum += st.s[1];
                s2_sum += st.s[2];
                s3_sum += st.s[3];
            }
            let norm_pol = if s0_sum > 1e-12 {
                [
                    (s1_sum / s0_sum) as f32,
                    (s2_sum / s0_sum) as f32,
                    (s3_sum / s0_sum) as f32,
                    0.0,
                ]
            } else {
                [0.0; 4]
            };
            (bands, norm_pol)
        })
        .collect();

    let mut spectral_radiance = vec![0.0_f32; n_px * cfg.num_bands];
    let mut normalized_stokes = vec![[0.0_f32; 4]; n_px];
    for (px, (b, st)) in rows.into_iter().enumerate() {
        spectral_radiance[px * cfg.num_bands..(px + 1) * cfg.num_bands].copy_from_slice(&b);
        normalized_stokes[px] = st;
    }

    SpectralStokesGBuffer {
        width: cfg.width,
        height: cfg.height,
        num_bands: cfg.num_bands,
        band_centers_nm,
        band_width_nm: band_width as f32,
        spectral_radiance,
        normalized_stokes,
    }
}

/// Fast separable box blur in `f32` mimicking GPU mipmap downsample/upsample for foveation & glare.
fn separable_box_blur_f32(
    src: &[f32],
    width: usize,
    height: usize,
    num_channels: usize,
    radius: usize,
) -> Vec<f32> {
    if radius == 0 || width == 0 || height == 0 {
        return src.to_vec();
    }
    let r = radius as isize;
    let inv_k = 1.0_f32 / ((2 * radius + 1) as f32);
    let mut tmp = vec![0.0_f32; src.len()];

    tmp.par_chunks_mut(width * num_channels)
        .enumerate()
        .for_each(|(y, row_out)| {
            let row_in = &src[y * width * num_channels..(y + 1) * width * num_channels];
            for x in 0..width {
                for ch in 0..num_channels {
                    let mut sum = 0.0_f32;
                    for d in -r..=r {
                        let xx = (x as isize + d).clamp(0, (width - 1) as isize) as usize;
                        sum += row_in[xx * num_channels + ch];
                    }
                    row_out[x * num_channels + ch] = sum * inv_k;
                }
            }
        });

    let mut out = vec![0.0_f32; src.len()];
    out.par_chunks_mut(width * num_channels)
        .enumerate()
        .for_each(|(y, row_out)| {
            for x in 0..width {
                for ch in 0..num_channels {
                    let mut sum = 0.0_f32;
                    for d in -r..=r {
                        let yy = (y as isize + d).clamp(0, (height - 1) as isize) as usize;
                        sum += tmp[(yy * width + x) * num_channels + ch];
                    }
                    row_out[x * num_channels + ch] = sum * inv_k;
                }
            }
        });
    out
}

fn pcg_hash_u32(v: u32) -> u32 {
    let state = v.wrapping_mul(747_796_405).wrapping_add(2_891_336_453);
    let word = ((state >> ((state >> 28).wrapping_add(4))) ^ state).wrapping_mul(277_803_737);
    (word >> 22) ^ word
}

/// Execute all 4 Tier 1 `f32` GPU compute passes on a `SpectralStokesGBuffer`.
pub fn execute_tier1_passes(
    gbuffer: &SpectralStokesGBuffer,
    rig: &SpeciesEyeRig,
    tables: &Tier1SpeciesTables,
    cfg: Tier1Config,
    temporal: &mut Tier1TemporalState,
) -> Tier1FrameOutput {
    let w = gbuffer.width;
    let h = gbuffer.height;
    let n_px = w * h;
    let n_ch = tables.num_channels;
    let n_b = tables.num_bands;

    let fov_x = cfg.horizontal_fov_deg;
    let fov_y = fov_x * (h as f32) / (w as f32);
    let omega_dt_gamma = (rig.retinal_solid_angle_sr()
        * (rig.integration_time_ms * 1e-3)
        * ISOMERIZATION_QUANTUM_EFFICIENCY) as f32;
    let mpod_peak = rig
        .channels
        .first()
        .map_or(0.0, |c| c.pre_receptor.mpod_peak_460 as f32);
    let mpod_e0 = 1.7_f32;

    // --- Pass 1: spectral_gbuffer.wgsl ---
    let mut r_star_p1 = vec![0.0_f32; n_px * n_ch];
    r_star_p1
        .par_chunks_mut(n_ch)
        .enumerate()
        .for_each(|(px, out_px)| {
            let x = px % w;
            let y = px / w;
            let u_norm = ((x as f32 + 0.5) / (w as f32)) * 2.0 - 1.0;
            let v_norm = 1.0 - ((y as f32 + 0.5) / (h as f32)) * 2.0;
            let x_deg = u_norm * 0.5 * fov_x;
            let y_deg = v_norm * 0.5 * fov_y;
            let ecc_deg = x_deg.hypot(y_deg);

            if rig.is_human
                && rig.has_blind_spot
                && RetinalMosaic::in_human_blind_spot(x_deg as f64, y_deg as f64)
            {
                return;
            }

            let pol = gbuffer.normalized_stokes[px];
            let s_norm = [1.0_f32, pol[0], pol[1], pol[2]];
            let mpod_ecc = mpod_peak * (-ecc_deg / mpod_e0).exp();
            let gb_row = &gbuffer.spectral_radiance[px * n_b..(px + 1) * n_b];

            for ch in 0..n_ch {
                let row = tables.stokes_rows[ch];
                let pol_f = (row[0] * s_norm[0]
                    + row[1] * s_norm[1]
                    + row[2] * s_norm[2]
                    + row[3] * s_norm[3])
                    .max(0.0);
                let mut catch_sum = 0.0_f32;
                let w_row = &tables.receptor_weights[ch * n_b..(ch + 1) * n_b];
                let use_mpod = tables.is_mpod_sensitive[ch] && mpod_ecc > 1e-5;
                for b in 0..n_b {
                    let t_mpod = if use_mpod {
                        10.0_f32.powf(-(mpod_ecc * tables.mpod_band_profile[b]))
                    } else {
                        1.0
                    };
                    catch_sum += gb_row[b] * w_row[b] * t_mpod;
                }
                out_px[ch] =
                    (catch_sum * pol_f * omega_dt_gamma * tables.collecting_area_m2[ch]).max(0.0);
            }
        });

    // --- Pass 2: foveation_glare.wgsl ---
    let r_star_p2 = if cfg.enable_foveation_and_glare {
        let mid_blur = separable_box_blur_f32(&r_star_p1, w, h, n_ch, 1);
        let wide_blur = separable_box_blur_f32(&mid_blur, w, h, n_ch, 3);
        let age_ratio_25 = 1.0_f32 + (25.0_f32 / 62.5).powi(4);
        let age_ratio_cur = 1.0_f32 + ((rig.age_years as f32) / 62.5).powi(4);
        let glare_frac = if rig.is_human {
            (0.04_f32 * (age_ratio_cur / age_ratio_25) * (rig.cataract_multiplier as f32))
                .clamp(0.0, 0.75)
        } else {
            0.0
        };

        let mut out = vec![0.0_f32; n_px * n_ch];
        out.par_chunks_mut(n_ch)
            .enumerate()
            .for_each(|(px, out_px)| {
                let x = px % w;
                let y = px / w;
                let u_norm = ((x as f32 + 0.5) / (w as f32)) * 2.0 - 1.0;
                let v_norm = 1.0 - ((y as f32 + 0.5) / (h as f32)) * 2.0;
                let ecc_deg = (u_norm * 0.5 * fov_x).hypot(v_norm * 0.5 * fov_y);
                let fov_t = if rig.is_human {
                    (ecc_deg / 18.0).clamp(0.0, 1.0)
                } else {
                    (ecc_deg / 45.0).clamp(0.0, 0.5)
                };
                for (ch, out_slot) in out_px.iter_mut().enumerate() {
                    let idx = px * n_ch + ch;
                    let mut local_t = fov_t;
                    if tables.s_cone_channel_index == Some(ch) {
                        local_t = (local_t + 0.35).clamp(0.0, 1.0);
                    }
                    let fov_v = r_star_p1[idx] * (1.0 - local_t) + mid_blur[idx] * local_t;
                    *out_slot =
                        ((1.0 - glare_frac) * fov_v + glare_frac * wide_blur[idx]).max(0.0);
                }
            });
        out
    } else {
        r_star_p1
    };

    // --- Pass 3: clark_adaptation.wgsl ---
    let mut channel_means = vec![0.0_f32; n_ch];
    for px in 0..n_px {
        for ch in 0..n_ch {
            channel_means[ch] += r_star_p2[px * n_ch + ch];
        }
    }
    for m in &mut channel_means {
        *m = (*m / (n_px.max(1) as f32)).max(1.0);
    }

    let mesopic_m = mesopic_adaptation_weight(cfg.adapting_luminance_cd_m2 as f64) as f32;
    let frame_idx = temporal.frame_index;
    temporal.frame_index = temporal.frame_index.wrapping_add(1);
    let mut adapted = vec![0.0_f32; n_px * n_ch];

    adapted
        .par_chunks_mut(n_ch)
        .zip(temporal.clark_yz.par_chunks_mut(n_ch))
        .enumerate()
        .for_each(|(px, (ad_px, st_px))| {
            for ch in 0..n_ch {
                let idx = px * n_ch + ch;
                let r_exp = r_star_p2[idx].max(0.0);
                let mean_tot = r_exp + tables.dark_rates_hz[ch] * cfg.dt_s;
                let noisy = if cfg.enable_noise {
                    let s0 = (idx as u32)
                        .wrapping_mul(1_664_525)
                        .wrapping_add(frame_idx.wrapping_mul(1_013_904_223))
                        .wrapping_add(17);
                    let u1 = (pcg_hash_u32(s0) as f32 / 4_294_967_296.0).max(1e-6);
                    let u2 = pcg_hash_u32(s0 ^ 0x9E37_79B9) as f32 / 4_294_967_296.0;
                    let z = (-2.0 * u1.ln()).sqrt() * (std::f32::consts::TAU * u2).cos();
                    (mean_tot + z * mean_tot.max(0.0).sqrt()).max(0.0)
                } else {
                    r_exp
                };
                let ey = (-cfg.dt_s / tables.tau_y_s[ch].max(1e-4)).exp();
                let ez = (-cfg.dt_s / tables.tau_z_s[ch].max(1e-4)).exp();
                let stim_norm = noisy / channel_means[ch].max(1e-3);
                let y_new = st_px[ch][0] * ey + stim_norm * (1.0 - ey);
                let z_new = st_px[ch][1] * ez + stim_norm * (1.0 - ez);
                st_px[ch] = [y_new, z_new];
                let mut resp = y_new / (1.0 + z_new);
                if tables.rod_channel_index == Some(ch) {
                    resp *= 1.0 - mesopic_m;
                }
                ad_px[ch] = resp;
            }
        });

    // --- Pass 4: rnl_jnd_pol.wgsl ---
    let center_px = (h / 2) * w + (w / 2);
    let n_col = tables.color_channel_indices.len();
    let q_ref: Vec<f32> = tables
        .color_channel_indices
        .iter()
        .map(|&ci| r_star_p2[center_px * n_ch + ci].max(1e-6))
        .collect();

    let telemetry: Vec<[f32; 4]> = (0..n_px)
        .into_par_iter()
        .map(|px| {
            let mut jnd = 0.0_f32;
            if n_col >= 2 {
                let mut proj_num = 0.0_f32;
                let mut proj_den = 0.0_f32;
                for k in 0..n_col {
                    let ci = tables.color_channel_indices[k];
                    let q = r_star_p2[px * n_ch + ci].max(1e-6);
                    let df = (q / q_ref[k]).ln();
                    let e = tables.color_noise_e[k].max(1e-5);
                    let weight = 1.0 / (e * e);
                    proj_num += weight * df;
                    proj_den += weight;
                }
                let mean_df = proj_num / proj_den.max(1e-12);
                let mut ds2 = 0.0_f32;
                for k in 0..n_col {
                    let ci = tables.color_channel_indices[k];
                    let q = r_star_p2[px * n_ch + ci].max(1e-6);
                    let centered = (q / q_ref[k]).ln() - mean_df;
                    let e = tables.color_noise_e[k].max(1e-5);
                    let weight = 1.0 / (e * e);
                    ds2 += weight * centered * centered;
                }
                jnd = ds2.max(0.0).sqrt();
            }
            let pol = gbuffer.normalized_stokes[px];
            let dolp = pol[0].hypot(pol[1]);
            let aop_rad = 0.5 * pol[1].atan2(pol[0]);
            let docp = pol[2];
            [jnd, dolp, aop_rad, docp]
        })
        .collect();

    Tier1FrameOutput {
        width: w,
        height: h,
        num_channels: n_ch,
        dispatch_workgroups: [(w as u32).div_ceil(16), (h as u32).div_ceil(16), 1],
        r_star: r_star_p2,
        adapted,
        telemetry,
    }
}

/// Compare Tier 1 (`f32` multi-band fast pipeline) against Tier 2 (`f64` offline reference)
/// on the same scene and species rig, checking the `< 2%` mean quantal catch and `< 0.5 JND` gates.
pub fn benchmark_tier1_vs_tier2_parity(
    scene: &Scene,
    rig: &SpeciesEyeRig,
    width: usize,
    height: usize,
    horizontal_fov_deg: f64,
    num_bands: usize,
) -> Result<Tier1VsTier2ParityReport, String> {
    // Tier 2 reference (smooth baseline without stochastic noise or extra blur)
    let t2: Stage1BioFrame = render_stage1_frame(
        scene,
        rig,
        RenderConfig {
            width,
            height,
            horizontal_fov_deg,
            samples_per_pixel: 96,
            seed: 2026,
            enable_poisson_noise: false,
            enable_cie_glare: false,
            ..RenderConfig::default()
        },
    )?;

    let t1_cfg = Tier1Config {
        width,
        height,
        horizontal_fov_deg: horizontal_fov_deg as f32,
        num_bands,
        enable_foveation_and_glare: false,
        enable_noise: false,
        ..Tier1Config::default()
    };
    let gbuf = rasterize_spectral_stokes_gbuffer(scene, t1_cfg);
    let tables = build_tier1_tables(rig, &gbuf.band_centers_nm, gbuf.band_width_nm);
    let mut temp = Tier1TemporalState::new(width, height, rig.channels.len());
    let t1 = execute_tier1_passes(&gbuf, rig, &tables, t1_cfg, &mut temp);

    // Compare mean quantal catch per channel (smooth regional metric) and per-pixel JND
    let n_ch = rig.channels.len();
    let n_px = width * height;
    let mut rel_err_sum = 0.0_f64;
    let mut valid_ch = 0usize;
    for ch in 0..n_ch {
        let mean_t2: f64 = (0..n_px)
            .map(|p| t2.expected_r_star[p * n_ch + ch])
            .sum::<f64>()
            / (n_px as f64);
        let mean_t1: f64 = (0..n_px)
            .map(|p| t1.r_star[p * n_ch + ch] as f64)
            .sum::<f64>()
            / (n_px as f64);
        if mean_t2 > 1e-6 {
            rel_err_sum += ((mean_t1 - mean_t2).abs() / mean_t2) * 100.0;
            valid_ch += 1;
        }
    }
    let mean_rel_r_star_error_pct = rel_err_sum / (valid_ch.max(1) as f64);

    let mut jnd_err_sum = 0.0_f64;
    let mut max_jnd_err = 0.0_f64;
    for p in 0..n_px {
        let e = ((t1.telemetry[p][0] as f64) - t2.jnd_vs_center[p]).abs();
        jnd_err_sum += e;
        max_jnd_err = max_jnd_err.max(e);
    }
    let mean_abs_jnd_error = jnd_err_sum / (n_px as f64);
    let passes = mean_rel_r_star_error_pct < 2.0 && mean_abs_jnd_error < 0.5;

    Ok(Tier1VsTier2ParityReport {
        species_id: rig.species_id.clone(),
        scene_name: scene.name.clone(),
        width,
        height,
        num_bands,
        mean_rel_r_star_error_pct,
        mean_abs_jnd_error,
        max_abs_jnd_error: max_jnd_err,
        passes_2pct_and_05jnd_gate: passes,
    })
}

/// Throughput benchmark of the 4-pass Tier 1 retinal pipeline on a `1280x720` (`720p`) G-buffer.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Tier1ThroughputReport {
    pub width: usize,
    pub height: usize,
    pub num_bands: usize,
    pub num_channels: usize,
    pub dispatch_workgroups: [u32; 3],
    pub cpu_f32_frame_ms: f64,
    pub estimated_fps_cpu_f32: f64,
}

pub fn benchmark_tier1_720p_throughput(rig: &SpeciesEyeRig) -> Tier1ThroughputReport {
    let (w, h, num_bands) = (1280usize, 720usize, 16usize);
    let n_px = w * h;
    let band_width = 450.0_f32 / (num_bands as f32);
    let band_centers_nm: Vec<f32> = (0..num_bands)
        .map(|b| 300.0 + (b as f32 + 0.5) * band_width)
        .collect();
    let gbuf = SpectralStokesGBuffer {
        width: w,
        height: h,
        num_bands,
        band_centers_nm: band_centers_nm.clone(),
        band_width_nm: band_width,
        spectral_radiance: vec![1.0e18_f32; n_px * num_bands],
        normalized_stokes: vec![[0.2, 0.0, 0.0, 0.0]; n_px],
    };
    let tables = build_tier1_tables(rig, &band_centers_nm, band_width);
    let mut temp = Tier1TemporalState::new(w, h, rig.channels.len());
    let cfg = Tier1Config {
        width: w,
        height: h,
        num_bands,
        enable_foveation_and_glare: true,
        enable_noise: true,
        ..Tier1Config::default()
    };

    let t0 = Instant::now();
    let out = execute_tier1_passes(&gbuf, rig, &tables, cfg, &mut temp);
    let elapsed_ms = t0.elapsed().as_secs_f64() * 1000.0;

    Tier1ThroughputReport {
        width: w,
        height: h,
        num_bands,
        num_channels: out.num_channels,
        dispatch_workgroups: out.dispatch_workgroups,
        cpu_f32_frame_ms: elapsed_ms,
        estimated_fps_cpu_f32: 1000.0 / elapsed_ms.max(0.01),
    }
}

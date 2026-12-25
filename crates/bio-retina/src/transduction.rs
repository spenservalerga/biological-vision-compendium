//! Phototransduction physics: Poisson shot noise + thermal dark noise, Pugh & Lamb (1993/2000)
//! biochemical cascade, photopigment bleaching/regeneration ODE, Naka-Rushton nonlinearity,
//! CIE 191:2010 mesopic Purkinje shift, and Warrant (1999) nocturnal summation.

use crate::mosaic::SplitMix64;
use crate::{govardovskii_a1};
use serde::{Deserialize, Serialize};
use std::f64::consts::PI;

/// Thermal dark isomerization rates `[R* / receptor / s]` (Baylor et al. 1980).
pub const HUMAN_ROD_DARK_RATE_HZ: f64 = 0.006;
pub const HUMAN_CONE_DARK_RATE_HZ: f64 = 200.0;

// ---------------------------------------------------------------------------
// 1. Poisson Shot Noise + Thermal Dark Noise
// ---------------------------------------------------------------------------

/// Sample a Poisson-distributed integer count with mean `lambda` using Knuth's exact algorithm
/// for `lambda < 30` and Box-Muller Gaussian approximation for `lambda >= 30`.
pub fn sample_poisson(lambda: f64, rng: &mut SplitMix64) -> u64 {
    if lambda <= 0.0 {
        return 0;
    }
    if lambda < 30.0 {
        let limit = (-lambda).exp();
        let mut k = 0u64;
        let mut p = 1.0;
        loop {
            k += 1;
            p *= rng.next_f64().max(1e-16);
            if p <= limit {
                return k - 1;
            }
        }
    } else {
        // Normal approximation with continuity correction (accurate to <0.1% for lambda >= 30)
        let u1 = rng.next_f64().max(1e-15);
        let u2 = rng.next_f64();
        let z = (-2.0 * u1.ln()).sqrt() * (2.0 * PI * u2).cos();
        (lambda + z * lambda.sqrt()).round().max(0.0) as u64
    }
}

/// Sample noisy photoreceptor isomerizations combining expected photon catch `expected_r_star`
/// and species thermal dark isomerizations `dark_rate_hz * dt_s`.
pub fn sample_noisy_isomerizations(
    expected_r_star: f64,
    dark_rate_hz: f64,
    dt_s: f64,
    rng: &mut SplitMix64,
) -> u64 {
    let mean_total = (expected_r_star + dark_rate_hz * dt_s).max(0.0);
    sample_poisson(mean_total, rng)
}

// ---------------------------------------------------------------------------
// 2. Pugh & Lamb (1993, 2000) 3-Stage Phototransduction Cascade
// ---------------------------------------------------------------------------

/// State of a vertebrate photoreceptor outer-segment biochemical cascade (Pugh & Lamb, 1993/2000).
#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub struct PughLambState {
    /// Active rhodopsin concentration `R*`.
    pub r_star: f64,
    /// Active phosphodiesterase `PDE*` (normalized above dark activity).
    pub pde_star: f64,
    /// Normalized `[cGMP] / [cGMP]_dark` in `(0, 1.5]`.
    pub cgmp_norm: f64,
    /// Normalized intracellular `[Ca2+] / [Ca2+]_dark` driving GCAP negative feedback.
    pub ca_norm: f64,
    /// Normalized CNG photocurrent `I(t) / I_dark = cgmp_norm^3` (`1.0` in darkness, `-> 0` in bright light).
    pub current_norm: f64,
}

impl Default for PughLambState {
    fn default() -> Self {
        Self {
            r_star: 0.0,
            pde_star: 0.0,
            cgmp_norm: 1.0,
            ca_norm: 1.0,
            current_norm: 1.0,
        }
    }
}

/// Advance the Pugh & Lamb biochemical cascade by `dt_s` given instantaneous isomerization rate `r_star_rate_hz`.
///
/// Captures `R* -> PDE* -> cGMP` hydrolysis, Hill `n_c = 3` CNG channel closure (`I = I_dark * cGMP^3`),
/// and `Ca2+`-mediated guanylate cyclase negative feedback (`GCAP`).
pub fn pugh_lamb_step(
    state: PughLambState,
    r_star_rate_hz: f64,
    dt_s: f64,
    is_cone: bool,
) -> PughLambState {
    // Cones have ~5-10x faster shutoff & ~50x lower amplification gain than rods
    let (tau_r, tau_e, tau_ca, beta_dark, gain_nu, gcap_max) = if is_cone {
        (0.015, 0.025, 0.040, 8.0, 0.08, 6.0)
    } else {
        (0.080, 0.200, 0.150, 1.2, 4.0, 8.0)
    };

    // Sub-step for unconditional numerical stability
    let substeps = ((dt_s / 0.001).ceil() as usize).max(1);
    let h = dt_s / (substeps as f64);
    let mut s = state;

    for _ in 0..substeps {
        let dr = r_star_rate_hz - s.r_star / tau_r;
        let dpde = gain_nu * s.r_star - s.pde_star / tau_e;

        // Guanylate cyclase synthesis rate boosted by falling Ca2+ (Hill cooperative GCAP feedback)
        let alpha_gc = beta_dark * (1.0 + (gcap_max - 1.0) / (1.0 + (s.ca_norm / 0.5).powi(2)));
        let alpha_norm_dark = beta_dark * (1.0 + (gcap_max - 1.0) / (1.0 + (1.0 / 0.5_f64).powi(2)));
        let synth = beta_dark * (alpha_gc / alpha_norm_dark);

        let dcgmp = synth - (beta_dark + s.pde_star) * s.cgmp_norm;
        let current = s.cgmp_norm.max(0.0).powi(3);
        let dca = (current - s.ca_norm) / tau_ca;

        s.r_star = (s.r_star + h * dr).max(0.0);
        s.pde_star = (s.pde_star + h * dpde).max(0.0);
        s.cgmp_norm = (s.cgmp_norm + h * dcgmp).clamp(0.0, 2.0);
        s.ca_norm = (s.ca_norm + h * dca).clamp(0.01, 2.0);
        s.current_norm = s.cgmp_norm.powi(3);
    }
    s
}

// ---------------------------------------------------------------------------
// 3. Photopigment Bleaching Kinetics & Naka-Rushton Nonlinearity
// ---------------------------------------------------------------------------

/// Advance unbleached photopigment fraction `p in [0, 1]` via exact exponential integration of:
/// `dp/dt = (1 - p) / tau_regen - (illuminance_td / q_e) * p`.
///
/// Representative constants:
/// - Cones: `tau_regen_s ~ 120 s`, `q_e_td_s ~ 1.8e6 Td*s`
/// - Rods: `tau_regen_s ~ 480 s`, `q_e_td_s ~ 3.0e6 Td*s`
pub fn bleaching_step(
    unbleached_p: f64,
    illuminance_td: f64,
    dt_s: f64,
    tau_regen_s: f64,
    q_e_td_s: f64,
) -> f64 {
    let k_regen = 1.0 / tau_regen_s.max(1e-6);
    let k_bleach = illuminance_td.max(0.0) / q_e_td_s.max(1.0);
    let k_tot = k_regen + k_bleach;
    let p_inf = k_regen / k_tot;
    let e = (-k_tot * dt_s.max(0.0)).exp();
    (p_inf + (unbleached_p - p_inf) * e).clamp(0.0, 1.0)
}

/// Static Naka-Rushton saturation nonlinearity: `R_max * I^n / (I^n + sigma^n)`.
pub fn naka_rushton(intensity: f64, semi_saturation_sigma: f64, exponent_n: f64, r_max: f64) -> f64 {
    let i_n = intensity.max(0.0).powf(exponent_n);
    let s_n = semi_saturation_sigma.max(1e-15).powf(exponent_n);
    r_max * i_n / (i_n + s_n)
}

// ---------------------------------------------------------------------------
// 4. CIE 191:2010 Mesopic Weighting & Purkinje Luminous Shift
// ---------------------------------------------------------------------------

/// CIE 191:2010 mesopic adaptation coefficient `m in [0, 1]`:
/// - `m = 0.0` for scotopic (`L <= 0.005 cd/m^2`)
/// - `m = 1.0` for photopic (`L >= 5.0 cd/m^2`)
/// - Smooth log-luminance interpolation in `[0.005, 5.0] cd/m^2`.
pub fn mesopic_adaptation_weight(luminance_cd_m2: f64) -> f64 {
    let l_lo = 0.005_f64;
    let l_hi = 5.0_f64;
    if luminance_cd_m2 <= l_lo {
        return 0.0;
    }
    if luminance_cd_m2 >= l_hi {
        return 1.0;
    }
    (luminance_cd_m2.log10() - l_lo.log10()) / (l_hi.log10() - l_lo.log10())
}

/// Mesopic normalized luminous efficiency `V_mes(lambda; L)` transitioning smoothly between
/// scotopic rod `V'(lambda)` (peak ~507 nm) and photopic cone `V(lambda)` (peak ~555 nm),
/// demonstrating the Purkinje shift at twilight.
pub fn mesopic_luminous_efficiency(wavelength_nm: f64, luminance_cd_m2: f64) -> f64 {
    let m = mesopic_adaptation_weight(luminance_cd_m2);
    // Corneal-shifted rod (~507 nm) vs L+M cone (~555 nm) luminous efficiency
    let v_scotopic = govardovskii_a1(wavelength_nm, 507.0, false);
    let v_photopic =
        0.65 * govardovskii_a1(wavelength_nm, 565.0, false) + 0.35 * govardovskii_a1(wavelength_nm, 538.0, false);
    let v_photopic_peak =
        0.65 * govardovskii_a1(555.0, 565.0, false) + 0.35 * govardovskii_a1(555.0, 538.0, false);
    let vp_norm = v_photopic / v_photopic_peak.max(1e-9);
    m * vp_norm + (1.0 - m) * v_scotopic
}

// ---------------------------------------------------------------------------
// 5. Warrant (1999) Nocturnal Spatial & Temporal Summation
// ---------------------------------------------------------------------------

/// Pool a 2D receptor catch grid spatially (`radius_px` box/Gaussian pooling) and scale by
/// temporal summation factor `temporal_gain` (`>= 1.0`) to beat Poisson shot noise in dim light.
pub fn apply_nocturnal_summation_2d(
    grid: &[f64],
    width: usize,
    height: usize,
    spatial_sigma_px: f64,
    temporal_gain: f64,
) -> Vec<f64> {
    assert_eq!(grid.len(), width * height);
    let gain = temporal_gain.max(1.0);
    if spatial_sigma_px <= 0.05 {
        return grid.iter().map(|&v| v * gain).collect();
    }
    let rad = (spatial_sigma_px * 3.0).ceil() as isize;
    let inv_2s2 = 1.0 / (2.0 * spatial_sigma_px * spatial_sigma_px);
    let mut out = vec![0.0_f64; width * height];

    for y in 0..height {
        for x in 0..width {
            let mut sum = 0.0;
            for dy in -rad..=rad {
                let yy = (y as isize + dy).clamp(0, (height - 1) as isize) as usize;
                for dx in -rad..=rad {
                    let xx = (x as isize + dx).clamp(0, (width - 1) as isize) as usize;
                    let r2 = (dx * dx + dy * dy) as f64;
                    let w = (-r2 * inv_2s2).exp();
                    sum += grid[yy * width + xx] * w;
                }
            }
            // Note: summation POOLS (adds) neighboring photon catches rather than averaging, boosting SNR!
            out[y * width + x] = sum * gain;
        }
    }
    out
}

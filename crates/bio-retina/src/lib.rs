//! Photoreceptor, retinal topography, color discrimination, and adaptation kernels.
//!
//! Units & conventions:
//! - Wavelengths in nm.
//! - Watson (2014) meridian names are in visual-field coordinates (`Temporal`, `Superior`, `Nasal`, `Inferior`).

use serde::{Deserialize, Serialize};

// Watson (2014) J. Vis. 14(7):15 constants
pub const WATSON_DGF0_DEG2: f64 = 33_163.2;
pub const WATSON_F0: f64 = 1.0 / 1.12;
pub const WATSON_RM_DEG: f64 = 41.03;

// ---------------------------------------------------------------------------
// 1. Photopigment Templates & Pre-Receptor Oil Droplets
// ---------------------------------------------------------------------------

/// Govardovskii et al. (2000) normalized absorbance template for A1 (rhodopsin) pigments.
pub fn govardovskii_a1(wavelength_nm: f64, lambda_max_nm: f64, include_beta: bool) -> f64 {
    let x = lambda_max_nm / wavelength_nm;
    let a = 0.8795 + 0.0459 * (-((lambda_max_nm - 300.0).powi(2)) / 11_940.0).exp();
    let (cap_a, cap_b, b, cap_c, c, cap_d) = (69.7, 28.0, 0.922, -14.9, 1.104, 0.674);
    let denom = (cap_a * (a - x)).min(700.0).exp()
        + (cap_b * (b - x)).min(700.0).exp()
        + (cap_c * (c - x)).clamp(-700.0, 700.0).exp()
        + cap_d;
    let s_alpha = 1.0 / denom;
    if !include_beta {
        return s_alpha;
    }
    let a_beta = 0.26;
    let lambda_beta = 189.0 + 0.315 * lambda_max_nm;
    let d_beta = -40.5 + 0.195 * lambda_max_nm;
    let s_beta = a_beta * (-((wavelength_nm - lambda_beta) / d_beta).powi(2)).exp();
    s_alpha + s_beta
}

/// Govardovskii et al. (2000) normalized absorbance template for A2 (porphyropsin) pigments.
pub fn govardovskii_a2(wavelength_nm: f64, lambda_max_nm: f64, include_beta: bool) -> f64 {
    let x = lambda_max_nm / wavelength_nm;
    let cap_a = 62.7 + 1.834 * ((lambda_max_nm - 625.0) / 54.2).exp();
    let a = 0.875 + 0.0268 * ((lambda_max_nm - 665.0) / 40.7).exp();
    let (cap_b, b, cap_c, c, cap_d) = (20.85, 0.9101, -10.37, 1.1123, 0.5343);
    let denom = (cap_a * (a - x)).min(700.0).exp()
        + (cap_b * (b - x)).min(700.0).exp()
        + (cap_c * (c - x)).clamp(-700.0, 700.0).exp()
        + cap_d;
    let s_alpha = 1.0 / denom;
    if !include_beta {
        return s_alpha;
    }
    let a_beta = 0.37;
    let lambda_beta = 216.7 + 0.287 * lambda_max_nm;
    let d_beta = 317.0 - 1.149 * lambda_max_nm + 0.00124 * lambda_max_nm * lambda_max_nm;
    let s_beta = a_beta * (-((wavelength_nm - lambda_beta) / d_beta).powi(2)).exp();
    s_alpha + s_beta
}

/// Convert normalized opsin absorbance `S(lambda)` to Beer-Lambert absorptance `A(lambda)`.
pub fn absorptance_beer_lambert(
    relative_absorbance: f64,
    axial_od: f64,
    double_pass: bool,
) -> f64 {
    let passes = if double_pass { 2.0 } else { 1.0 };
    1.0 - 10.0_f64.powf(-passes * axial_od * relative_absorbance)
}

/// Hart & Vorobyev (2005) avian carotenoid oil-droplet long-pass transmittance.
pub fn oil_droplet_transmittance(wavelength_nm: f64, lambda_0: f64, b_mid: f64) -> f64 {
    let inner = (-b_mid * (wavelength_nm - lambda_0)).clamp(-700.0, 700.0);
    (-inner.exp()).exp()
}

// ---------------------------------------------------------------------------
// 2. Watson (2014) Retinal Ganglion Cell Topography & Nyquist Resolution
// ---------------------------------------------------------------------------

/// Visual-field meridians for Watson (2014).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Meridian {
    /// Nasal retina
    Temporal,
    /// Inferior retina
    Superior,
    /// Temporal retina
    Nasal,
    /// Superior retina
    Inferior,
}

impl Meridian {
    pub const fn watson_params(self) -> (f64, f64, f64) {
        match self {
            Meridian::Temporal => (0.9851, 1.058, 22.14),
            Meridian::Superior => (0.9935, 1.035, 16.35),
            Meridian::Nasal => (0.9729, 1.084, 7.633),
            Meridian::Inferior => (0.9960, 0.9932, 12.13),
        }
    }
}

/// Total RGC receptive-field density [deg^-2] per Watson (2014) in visual-field coordinates.
pub fn watson_2014_rgcf_density(eccentricity_deg: f64, meridian: Meridian) -> f64 {
    let (a_k, r2_k, re_k) = meridian.watson_params();
    let r = eccentricity_deg.abs();
    WATSON_DGF0_DEG2 * (a_k * (1.0 + r / r2_k).powi(-2) + (1.0 - a_k) * (-r / re_k).exp())
}

/// Combined ON+OFF midget RGC receptive-field density [deg^-2] per Watson (2014).
pub fn watson_2014_mrgcf_density(eccentricity_deg: f64, meridian: Meridian) -> f64 {
    let r = eccentricity_deg.abs();
    let f_midget = WATSON_F0 / (1.0 + r / WATSON_RM_DEG);
    f_midget * watson_2014_rgcf_density(r, meridian)
}

/// Single-polarity (ON or OFF) mRGCf Nyquist spatial resolution limit [cpd].
pub fn mrgcf_nyquist_cpd(eccentricity_deg: f64, meridian: Meridian, hexagonal: bool) -> f64 {
    let d_single = 0.5 * watson_2014_mrgcf_density(eccentricity_deg, meridian);
    if hexagonal {
        (d_single / (2.0 * 3.0_f64.sqrt())).sqrt()
    } else {
        0.5 * d_single.sqrt()
    }
}

// ---------------------------------------------------------------------------
// 3. Vorobyev-Osorio (1998) Receptor-Noise-Limited (RNL) Color Discrimination
// ---------------------------------------------------------------------------

/// Generalized n-receptor Vorobyev & Osorio (1998) chromatic contrast `Delta S` [JNDs].
pub fn vorobyev_osorio_rnl_jnd(q1: &[f64], q2: &[f64], noise_e: &[f64]) -> Result<f64, String> {
    let n = q1.len();
    if n < 2 || q2.len() != n || noise_e.len() != n {
        return Err("q1, q2, noise_e must have identical length >= 2".into());
    }
    let mut df = Vec::with_capacity(n);
    let mut weights = Vec::with_capacity(n);
    let mut proj_num = 0.0;
    let mut proj_den = 0.0;
    for i in 0..n {
        let d = (q1[i] / q2[i]).ln();
        let w = 1.0 / (noise_e[i] * noise_e[i]);
        df.push(d);
        weights.push(w);
        proj_num += w * d;
        proj_den += w;
    }
    let mean = proj_num / proj_den;
    let mut ds2 = 0.0;
    for i in 0..n {
        let centered = df[i] - mean;
        ds2 += weights[i] * centered * centered;
    }
    Ok(ds2.max(0.0).sqrt())
}

// ---------------------------------------------------------------------------
// 4. Dynamical Photoreceptor Adaptation (Clark et al. 2013 ODE)
// ---------------------------------------------------------------------------

/// State variables for the Clark et al. (2013) dynamical photoreceptor adaptation model.
#[derive(Debug, Clone, Copy, Default, PartialEq, Serialize, Deserialize)]
pub struct ClarkPhotoreceptorState {
    pub y: f64,
    pub z: f64,
    pub response: f64,
}

/// Advance the Clark et al. (2013) adaptation ODE by `dt_s` using exact exponential integration.
pub fn clark_photoreceptor_step(
    state: ClarkPhotoreceptorState,
    stimulus_rate: f64,
    dt_s: f64,
    tau_y_s: f64,
    tau_z_s: f64,
    alpha: f64,
    beta: f64,
) -> ClarkPhotoreceptorState {
    let ey = (-dt_s / tau_y_s).exp();
    let ez = (-dt_s / tau_z_s).exp();
    let y_new = state.y * ey + stimulus_rate * (1.0 - ey);
    let z_new = state.z * ez + stimulus_rate * (1.0 - ez);
    let r_new = (alpha * y_new) / (1.0 + beta * z_new);
    ClarkPhotoreceptorState {
        y: y_new,
        z: z_new,
        response: r_new,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn govardovskii_peaks_near_lambda_max() {
        let s_a1 = govardovskii_a1(558.9, 558.9, true);
        let s_a2 = govardovskii_a2(620.0, 620.0, true);
        assert!((s_a1 - 1.0).abs() < 0.02);
        assert!((s_a2 - 1.0).abs() < 0.02);
    }

    #[test]
    fn watson_2014_nyquist_benchmarks() {
        let nyq_fov_sq = mrgcf_nyquist_cpd(0.0, Meridian::Temporal, false);
        let nyq_fov_hex = mrgcf_nyquist_cpd(0.0, Meridian::Temporal, true);
        let nyq_30_nasal = mrgcf_nyquist_cpd(30.0, Meridian::Nasal, true);
        assert!((nyq_fov_sq - 60.838).abs() < 0.01);
        assert!((nyq_fov_hex - 65.375).abs() < 0.01);
        assert!((nyq_30_nasal - 2.06).abs() < 0.02);
    }

    #[test]
    fn rnl_jnd_is_achromatic_scale_invariant() {
        let ds_same = vorobyev_osorio_rnl_jnd(&[1.0, 2.0, 3.0], &[5.0, 10.0, 15.0], &[0.1, 0.05, 0.05])
            .unwrap();
        assert!(ds_same < 1e-12);
    }

    #[test]
    fn clark_ode_adapts_transiently() {
        let mut st = ClarkPhotoreceptorState::default();
        let mut peak = 0.0_f64;
        for _ in 0..400 {
            st = clark_photoreceptor_step(st, 100.0, 0.001, 0.010, 0.060, 1.0, 1.0);
            peak = peak.max(st.response);
        }
        assert!(peak > st.response * 1.5);
        assert!((st.response - (100.0 / 101.0)).abs() < 1e-2);
    }
}

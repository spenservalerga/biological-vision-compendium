//! Photoreceptor, retinal topography, color discrimination, and adaptation kernels.
//!
//! Units & conventions:
//! - Wavelengths in nm.
//! - Watson (2014) meridian names are in visual-field coordinates (`Temporal`, `Superior`, `Nasal`, `Inferior`).

use serde::{Deserialize, Serialize};

pub mod filters;
pub mod mosaic;
pub mod pathways;
pub mod transduction;

pub use filters::{
    bistable_metarhodopsin_fraction, coexpressed_absorptances, expected_isomerizations,
    macular_pigment_normalized_spectrum, Chromophore, OcularMediaFilter, OilDropletType,
    PhotoreceptorOptics, PreReceptorStack, ISOMERIZATION_QUANTUM_EFFICIENCY,
};
pub use mosaic::{MosaicKind, ReceptorSite, RetinalMosaic, SplitMix64};
pub use pathways::{
    compute_rnl_jnd_map, encode_primate_rgc_pathways, mantis_shrimp_barcode_classify,
    rnl_receptor_noise_dim_bright, DogReceptiveField, LnpGlmNeuron, MantisBarcodeOutput,
    PrimateRgcChannels,
};
pub use transduction::{
    apply_nocturnal_summation_2d, bleaching_step, mesopic_adaptation_weight,
    mesopic_luminous_efficiency, naka_rushton, pugh_lamb_step, sample_noisy_isomerizations,
    sample_poisson, PughLambState, HUMAN_CONE_DARK_RATE_HZ, HUMAN_ROD_DARK_RATE_HZ,
};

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

/// Single-polarity (ON or OFF) mRGCf Nyquist spatial resolution limit `[cpd]`.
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

/// Generalized n-receptor Vorobyev & Osorio (1998) chromatic contrast `Delta S` `[JNDs]`.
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

    #[test]
    fn pre_receptor_filters_self_screening_and_bistable_equilibrium() {
        // 1. Aged human media attenuates 420 nm blue much more at age 75 than age 25
        let t25 = PreReceptorStack::human(25.0).transmittance(420.0, 0.0);
        let t75 = PreReceptorStack::human(75.0).transmittance(420.0, 0.0);
        assert!(t25 > t75 * 2.0);

        // 2. Avian red oil droplet blocks 480 nm and transmits 620 nm cleanly
        let r_drop = PreReceptorStack::avian_uvs(OilDropletType::standard_r());
        assert!(r_drop.transmittance(480.0, 0.0) < 0.01);
        assert!(r_drop.transmittance(620.0, 0.0) > 0.90);

        // 3. Tapetum double-pass boosts peak absorption ~+35-45%
        let s1 = PreReceptorStack::human(25.0).effective_sensitivity(500.0, 10.0, 500.0, 0.38, Chromophore::A1);
        let mut s2_stack = PreReceptorStack::human(25.0);
        s2_stack.has_tapetum_double_pass = true;
        let s2 = s2_stack.effective_sensitivity(500.0, 10.0, 500.0, 0.38, Chromophore::A1);
        assert!(s2 / s1 > 1.30 && s2 / s1 < 1.55);

        // 4. Co-expressed opsins sum to exact total Beer-Lambert absorptance
        let f = coexpressed_absorptances(&[0.9, 0.6], &[0.3, 0.2]);
        let expected_tot = 1.0 - 10.0_f64.powf(-(0.9 * 0.3 + 0.6 * 0.2));
        assert!(((f[0] + f[1]) - expected_tot).abs() < 1e-12);

        // 5. Drosophila R486 / M575 bistable equilibrium shifts high under 480 nm blue, low under 580 nm orange
        let fm_blue = bistable_metarhodopsin_fraction(480.0, 486.0, 575.0, 1.0);
        let fm_orange = bistable_metarhodopsin_fraction(580.0, 486.0, 575.0, 1.0);
        assert!(fm_blue > 0.70 && fm_orange < 0.10);
    }

    #[test]
    fn non_uniform_retinal_mosaics_obey_anatomy() {
        let human = RetinalMosaic::human_foveated(30.0, 2500, 123);
        assert!(human.sites.len() > 2000);
        // Zero sites in blind spot, zero S-cones in central 20 arcmin, zero rods in central 1.25 deg
        assert!(!human
            .sites
            .iter()
            .any(|s| RetinalMosaic::in_human_blind_spot(s.x_deg, s.y_deg)));
        assert!(!human
            .sites
            .iter()
            .any(|s| s.x_deg.hypot(s.y_deg) < 0.165 && s.class_label == "S"));
        assert!(!human
            .sites
            .iter()
            .any(|s| s.x_deg.hypot(s.y_deg) < 0.625 && s.class_label == "Rod"));
        // Rods must exist outside foveola
        assert!(human.sites.iter().any(|s| s.class_label == "Rod"));

        // Comparative mosaics
        let avian = RetinalMosaic::avian_bifoveate(35.0, 800, true, 7);
        assert!(avian.sites.iter().any(|s| s.class_label == "UVS"));
        assert!(avian.sites.iter().any(|s| s.class_label == "Double"));

        let streak = RetinalMosaic::visual_streak(40.0, 600, 9);
        let near_horizon = streak.sites.iter().filter(|s| s.y_deg.abs() < 5.0).count();
        assert!(near_horizon > streak.sites.len() / 2);

        let mantis = RetinalMosaic::mantis_shrimp_midband(20.0, 20);
        assert!(mantis.sites.iter().any(|s| s.circular_handedness == Some(1.0)));
        assert!(mantis.sites.iter().any(|s| s.circular_handedness == Some(-1.0)));

        let spider = RetinalMosaic::jumping_spider_tiered(25);
        assert_eq!(spider.sites.len(), 100);
    }

    #[test]
    fn phototransduction_noise_cascade_bleaching_and_purkinje_shift() {
        let mut rng = SplitMix64::new(99);
        // Poisson mean accuracy over 2000 trials
        let mean_small: f64 = (0..2000).map(|_| sample_poisson(4.5, &mut rng) as f64).sum::<f64>() / 2000.0;
        assert!((mean_small - 4.5).abs() < 0.25);

        // Pugh-Lamb cascade hyperpolarizes (current drops below 1.0) under light stimulation
        let mut st = PughLambState::default();
        for _ in 0..100 {
            st = pugh_lamb_step(st, 300.0, 0.002, false);
        }
        assert!(st.current_norm < 0.50);

        // Bleaching reduces unbleached fraction at bright Trolands and regenerates in darkness
        let p_bleached = bleaching_step(1.0, 1.0e5, 60.0, 120.0, 1.8e6);
        assert!(p_bleached < 0.40);
        let p_recovered = bleaching_step(p_bleached, 0.0, 360.0, 120.0, 1.8e6);
        assert!(p_recovered > 0.90);

        // Purkinje shift: photopic peak ~555 nm -> scotopic peak ~507 nm; 650 nm drops dramatically
        let mut best_p = (400.0, 0.0_f64);
        let mut best_s = (400.0, 0.0_f64);
        for l in 400..=700 {
            let lf = l as f64;
            let vp = mesopic_luminous_efficiency(lf, 100.0);
            let vs = mesopic_luminous_efficiency(lf, 0.001);
            if vp > best_p.1 {
                best_p = (lf, vp);
            }
            if vs > best_s.1 {
                best_s = (lf, vs);
            }
        }
        assert!((best_p.0 - 555.0).abs() <= 4.0);
        assert!((best_s.0 - 507.0).abs() <= 2.0);
        let r650 = mesopic_luminous_efficiency(650.0, 0.001) / mesopic_luminous_efficiency(650.0, 100.0);
        assert!(r650 < 0.15);
    }

    #[test]
    fn rgc_dog_pathways_glm_spiking_and_jnd_map() {
        // DoG strongly attenuates uniform DC and highlights step edges
        let w = 16usize;
        let flat = vec![10.0; w * w];
        let dog = DogReceptiveField::midget_p();
        let flat_out = dog.convolve_2d(&flat, w, w);
        assert!(flat_out[w * 8 + 8].abs() < 2.0);

        // Primate M/P/K/ipRGC encoding
        let rgc = encode_primate_rgc_pathways(0.9, 0.3, 0.2, 0.5, 0.8, 1.0);
        assert!(rgc.parvo_p_rg > 0.5);
        assert!(rgc.konio_k_by < -0.3);
        assert!(rgc.iprgc_drive > 0.6);

        // LNP/GLM firing increases sharply with positive synaptic drive
        let mut rng = SplitMix64::new(11);
        let mut n0 = LnpGlmNeuron::default();
        let mut n1 = LnpGlmNeuron::default();
        let (mut s0, mut s1) = (0u64, 0u64);
        for _ in 0..1000 {
            s0 += n0.step(0.0, 0.001, &mut rng).1;
            s1 += n1.step(1.0, 0.001, &mut rng).1;
        }
        assert!(s1 > s0 * 4);

        // Mantis shrimp binned barcode picks dominant channel
        let bc = mantis_shrimp_barcode_classify(&[0.1, 0.2, 0.9, 0.15]).unwrap();
        assert_eq!(bc.winner_channel_idx, 2);

        // RNL JND map
        let map = compute_rnl_jnd_map(
            &[vec![0.5, 0.5, 0.5], vec![0.9, 0.4, 0.2]],
            &[0.5, 0.5, 0.5],
            &[0.05, 0.05, 0.10],
        )
        .unwrap();
        assert!(map[0] < 1e-12 && map[1] > 5.0);
    }
}

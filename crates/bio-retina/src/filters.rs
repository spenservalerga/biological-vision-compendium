//! Pre-receptor optical filtering stack, Beer-Lambert mutual self-screening,
//! invertebrate bistable photoequilibrium, and spectral photon quantum catch.

use crate::{absorptance_beer_lambert, govardovskii_a1, govardovskii_a2, oil_droplet_transmittance};
use bio_optics::{macular_pigment_od, van_de_kraats_media_od};
use serde::{Deserialize, Serialize};

/// Typical quantum efficiency of cis-trans visual pigment isomerization (Dartnall / Rodieck).
pub const ISOMERIZATION_QUANTUM_EFFICIENCY: f64 = 0.67;

/// Visual chromophore template selection.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum Chromophore {
    /// Vitamin A1 rhodopsin (most vertebrates, marine fish, insects).
    A1,
    /// Vitamin A2 porphyropsin (many freshwater fish & amphibians; broader red-shifted alpha band).
    A2,
}

/// Avian / reptilian carotenoid oil-droplet classes (Hart & Vorobyev, 2005).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub enum OilDropletType {
    /// No oil droplet (mammals, fish, invertebrates).
    None,
    /// T-type transparent (UVS / VS cones): transmits cleanly down to <350 nm.
    TransparentT,
    /// C-type colorless/pale (SWS2 cones): cutoff ~425 nm.
    ColorlessC { lambda_0: f64, b_mid: f64 },
    /// Y-type yellow (MWS cones): cutoff ~510 nm.
    YellowY { lambda_0: f64, b_mid: f64 },
    /// R-type red (LWS cones): cutoff ~575 nm.
    RedR { lambda_0: f64, b_mid: f64 },
    /// P-type principal double cone: pale yellow cutoff ~465 nm.
    PrincipalP { lambda_0: f64, b_mid: f64 },
}

impl OilDropletType {
    pub const fn standard_c() -> Self {
        Self::ColorlessC {
            lambda_0: 438.0,
            b_mid: 0.08,
        }
    }

    pub const fn standard_y() -> Self {
        Self::YellowY {
            lambda_0: 522.0,
            b_mid: 0.08,
        }
    }

    pub const fn standard_r() -> Self {
        Self::RedR {
            lambda_0: 586.0,
            b_mid: 0.08,
        }
    }

    pub const fn standard_p() -> Self {
        Self::PrincipalP {
            lambda_0: 478.0,
            b_mid: 0.07,
        }
    }

    pub fn transmittance(&self, wavelength_nm: f64) -> f64 {
        match *self {
            OilDropletType::None | OilDropletType::TransparentT => 1.0,
            OilDropletType::ColorlessC { lambda_0, b_mid }
            | OilDropletType::YellowY { lambda_0, b_mid }
            | OilDropletType::RedR { lambda_0, b_mid }
            | OilDropletType::PrincipalP { lambda_0, b_mid } => {
                oil_droplet_transmittance(wavelength_nm, lambda_0, b_mid)
            }
        }
    }
}

/// Pre-retinal ocular media filter model.
#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub enum OcularMediaFilter {
    /// Aged human ocular media using van de Kraats & van Norren (2007) templates.
    HumanAged { age_years: f64 },
    /// Smooth sigmoidal UV cutoff media for comparative species (`T = 0.5` at `cutoff_50_nm`).
    SpeciesCutoff { cutoff_50_nm: f64, slope_nm: f64 },
    /// Fully transparent (e.g., thin insect cornea down to 300 nm).
    Transparent,
}

impl OcularMediaFilter {
    pub fn transmittance(&self, wavelength_nm: f64) -> f64 {
        match *self {
            OcularMediaFilter::HumanAged { age_years } => {
                let od = van_de_kraats_media_od(wavelength_nm, age_years);
                10.0_f64.powf(-od)
            }
            OcularMediaFilter::SpeciesCutoff {
                cutoff_50_nm,
                slope_nm,
            } => 1.0 / (1.0 + (-(wavelength_nm - cutoff_50_nm) / slope_nm.max(1.0)).exp()),
            OcularMediaFilter::Transparent => 1.0,
        }
    }
}

/// Normalized macular pigment absorption spectrum (peaking at `460 nm` with secondary `490 nm` shoulder,
/// dropping below `0.01` above `530 nm`).
pub fn macular_pigment_normalized_spectrum(wavelength_nm: f64) -> f64 {
    if !(380.0..=560.0).contains(&wavelength_nm) {
        return 0.0;
    }
    let g1 = (-0.5 * ((wavelength_nm - 458.0) / 22.0).powi(2)).exp();
    let g2 = 0.55 * (-0.5 * ((wavelength_nm - 488.0) / 14.0).powi(2)).exp();
    let g3 = 0.30 * (-0.5 * ((wavelength_nm - 432.0) / 16.0).powi(2)).exp();
    (g1 + g2 + g3) / 1.15
}

/// Complete pre-receptor optical filtering stack for a single photoreceptor at eccentricity `ecc_deg`.
#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub struct PreReceptorStack {
    pub media: OcularMediaFilter,
    /// Foveal peak macular pigment optical density at `460 nm` (`0.0` if species lacks macular pigment).
    pub mpod_peak_460: f64,
    pub mpod_e0_deg: f64,
    pub oil_droplet: OilDropletType,
    /// Optional narrowband intrarhabdomal carotenoid filter `(center_nm, fwhm_nm)` (mantis shrimp).
    pub intrarhabdomal_bandpass: Option<(f64, f64)>,
    /// Tapetum lucidum double-pass backscatter flag (cats, dogs, sharks, crocodiles).
    pub has_tapetum_double_pass: bool,
}

impl PreReceptorStack {
    pub fn human(age_years: f64) -> Self {
        Self {
            media: OcularMediaFilter::HumanAged { age_years },
            mpod_peak_460: 0.35,
            mpod_e0_deg: 1.7,
            oil_droplet: OilDropletType::None,
            intrarhabdomal_bandpass: None,
            has_tapetum_double_pass: false,
        }
    }

    pub fn feline_nocturnal() -> Self {
        Self {
            media: OcularMediaFilter::SpeciesCutoff {
                cutoff_50_nm: 410.0,
                slope_nm: 10.0,
            },
            mpod_peak_460: 0.0,
            mpod_e0_deg: 1.7,
            oil_droplet: OilDropletType::None,
            intrarhabdomal_bandpass: None,
            has_tapetum_double_pass: true,
        }
    }

    pub fn avian_uvs(droplet: OilDropletType) -> Self {
        Self {
            media: OcularMediaFilter::SpeciesCutoff {
                cutoff_50_nm: 325.0,
                slope_nm: 8.0,
            },
            mpod_peak_460: 0.0,
            mpod_e0_deg: 1.7,
            oil_droplet: droplet,
            intrarhabdomal_bandpass: None,
            has_tapetum_double_pass: false,
        }
    }

    /// Total pre-receptor spectral transmittance `T_pre(lambda)` at eccentricity `eccentricity_deg`.
    pub fn transmittance(&self, wavelength_nm: f64, eccentricity_deg: f64) -> f64 {
        let t_media = self.media.transmittance(wavelength_nm);
        let t_mpod = if self.mpod_peak_460 > 0.0 {
            let peak_e = macular_pigment_od(eccentricity_deg, self.mpod_peak_460, self.mpod_e0_deg);
            let od = peak_e * macular_pigment_normalized_spectrum(wavelength_nm);
            10.0_f64.powf(-od)
        } else {
            1.0
        };
        let t_drop = self.oil_droplet.transmittance(wavelength_nm);
        let t_intra = if let Some((center_nm, fwhm_nm)) = self.intrarhabdomal_bandpass {
            let sigma = (fwhm_nm / (2.0 * (2.0 * 2.0_f64.ln()).sqrt())).max(1.0);
            let d = (wavelength_nm - center_nm) / sigma;
            (-0.5 * d * d).exp()
        } else {
            1.0
        };
        (t_media * t_mpod * t_drop * t_intra).clamp(0.0, 1.0)
    }

    /// Effective corneal-to-absorption spectral sensitivity `T_pre(lambda) * A(lambda)` for a pigment.
    pub fn effective_sensitivity(
        &self,
        wavelength_nm: f64,
        eccentricity_deg: f64,
        lambda_max_nm: f64,
        axial_od: f64,
        chromophore: Chromophore,
    ) -> f64 {
        let s = match chromophore {
            Chromophore::A1 => govardovskii_a1(wavelength_nm, lambda_max_nm, true),
            Chromophore::A2 => govardovskii_a2(wavelength_nm, lambda_max_nm, true),
        };
        let a = absorptance_beer_lambert(s, axial_od, self.has_tapetum_double_pass);
        self.transmittance(wavelength_nm, eccentricity_deg) * a
    }
}

/// Mutual Beer-Lambert self-screening for a photoreceptor co-expressing multiple opsins
/// (e.g., mouse M/S cone gradient): `F_i = (D_i S_i / sum D_j S_j) * (1 - 10^(-sum D_j S_j))`.
pub fn coexpressed_absorptances(relative_absorbances: &[f64], axial_ods: &[f64]) -> Vec<f64> {
    assert_eq!(relative_absorbances.len(), axial_ods.len());
    let total_od: f64 = relative_absorbances
        .iter()
        .zip(axial_ods.iter())
        .map(|(&s, &d)| (s * d).max(0.0))
        .sum();
    if total_od <= 1e-15 {
        return vec![0.0; relative_absorbances.len()];
    }
    let total_abs = 1.0 - 10.0_f64.powf(-total_od);
    relative_absorbances
        .iter()
        .zip(axial_ods.iter())
        .map(|(&s, &d)| ((s * d).max(0.0) / total_od) * total_abs)
        .collect()
}

/// Invertebrate bistable visual pigment photoequilibrium (Stavenga, 2010):
/// steady-state metarhodopsin fraction `f_{M,e}(lambda) = 1 / (1 + phi * alpha_M(lambda) / alpha_R(lambda))`.
///
/// Example: *Drosophila* / blowfly R1-6 pair `lambda_r = 486 nm`, `lambda_m = 575 nm`, `phi = 1.0`.
pub fn bistable_metarhodopsin_fraction(
    wavelength_nm: f64,
    lambda_r_nm: f64,
    lambda_m_nm: f64,
    relative_quantum_eff_phi: f64,
) -> f64 {
    let alpha_r = govardovskii_a1(wavelength_nm, lambda_r_nm, true).max(1e-12);
    let alpha_m = govardovskii_a1(wavelength_nm, lambda_m_nm, true).max(1e-12);
    1.0 / (1.0 + relative_quantum_eff_phi * (alpha_m / alpha_r))
}

/// Optical & pigment parameters of a single photoreceptor outer segment / rhabdom.
#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub struct PhotoreceptorOptics {
    pub eccentricity_deg: f64,
    pub lambda_max_nm: f64,
    pub axial_od: f64,
    pub chromophore: Chromophore,
    pub collecting_area_um2: f64,
}

/// Integrate expected photoreceptor isomerizations `R*` over a tabulated retinal photon irradiance
/// spectrum `E_q_ret(lambda)` `[photons / (s * m^2 * nm)]` using trapezoidal integration:
/// `R* = dt_s * (collecting_area_um2 * 1e-12) * gamma * integral(E_q * T_pre * A dlambda)`.
pub fn expected_isomerizations(
    wavelengths_nm: &[f64],
    retinal_photon_irradiance: &[f64],
    stack: &PreReceptorStack,
    receptor: PhotoreceptorOptics,
    dt_s: f64,
) -> f64 {
    assert_eq!(wavelengths_nm.len(), retinal_photon_irradiance.len());
    if wavelengths_nm.len() < 2 {
        return 0.0;
    }
    let mut integral = 0.0;
    let mut prev_y = retinal_photon_irradiance[0]
        * stack.effective_sensitivity(
            wavelengths_nm[0],
            receptor.eccentricity_deg,
            receptor.lambda_max_nm,
            receptor.axial_od,
            receptor.chromophore,
        );
    for i in 1..wavelengths_nm.len() {
        let y = retinal_photon_irradiance[i]
            * stack.effective_sensitivity(
                wavelengths_nm[i],
                receptor.eccentricity_deg,
                receptor.lambda_max_nm,
                receptor.axial_od,
                receptor.chromophore,
            );
        integral += 0.5 * (prev_y + y) * (wavelengths_nm[i] - wavelengths_nm[i - 1]);
        prev_y = y;
    }
    let area_m2 = receptor.collecting_area_um2 * 1e-12;
    (dt_s * area_m2 * ISOMERIZATION_QUANTUM_EFFICIENCY * integral).max(0.0)
}

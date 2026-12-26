//! Spectral photon-flux radiometry (`300-750 nm`), hero-wavelength sampling,
//! reference-frame Stokes transport, natural illuminants, and human-only photometric readouts.

use crate::math::Vec3;
use bio_optics::{
    energy_to_photon_flux, mueller_rotation, StokesVec, HC_J_NM, PLANCK_H_J_S, SPEED_OF_LIGHT_M_S,
};
use serde::{Deserialize, Serialize};

/// Boltzmann constant (SI 2019 exact) [J / K].
pub const BOLTZMANN_K_J_K: f64 = 1.380_649e-23;
/// Human photopic luminous efficacy maximum K_m [lm / W] at 555 nm.
pub const CIE_KM_PHOTOPIC_LM_W: f64 = 683.0;
/// Human scotopic luminous efficacy maximum K'_m [lm / W] at 507 nm.
pub const CIE_KM_SCOTOPIC_LM_W: f64 = 1700.0;

/// Uniform or arbitrary monotonically increasing wavelength grid `[nm]`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SpectralGrid {
    pub wavelengths_nm: Vec<f64>,
}

impl SpectralGrid {
    /// Minimum viable universal biological grid: `300-750 nm` at `5 nm` (91 bins).
    pub fn default_bio_5nm() -> Self {
        Self::uniform(300.0, 750.0, 5.0)
    }

    /// Fine biological grid: `300-750 nm` at `1 nm` (451 bins) for sharp oil droplets & filters.
    pub fn fine_bio_1nm() -> Self {
        Self::uniform(300.0, 750.0, 1.0)
    }

    /// Coarse fast preview grid: `300-750 nm` at `10 nm` (46 bins).
    pub fn coarse_bio_10nm() -> Self {
        Self::uniform(300.0, 750.0, 10.0)
    }

    pub fn uniform(start_nm: f64, end_nm: f64, step_nm: f64) -> Self {
        assert!(start_nm > 0.0 && end_nm > start_nm && step_nm > 0.0);
        let n = ((end_nm - start_nm) / step_nm).round() as usize;
        let wavelengths_nm = (0..=n)
            .map(|i| start_nm + (i as f64) * step_nm)
            .collect();
        Self { wavelengths_nm }
    }

    pub fn len(&self) -> usize {
        self.wavelengths_nm.len()
    }

    pub fn is_empty(&self) -> bool {
        self.wavelengths_nm.is_empty()
    }

    /// Generate 4 stratified hero wavelengths across `[300, 750] nm` from uniform sample `u in [0, 1)`.
    pub fn hero_wavelengths_4(u: f64, min_nm: f64, max_nm: f64) -> [f64; 4] {
        let span = max_nm - min_nm;
        let u0 = u.rem_euclid(1.0);
        [
            min_nm + span * u0,
            min_nm + span * ((u0 + 0.25).rem_euclid(1.0)),
            min_nm + span * ((u0 + 0.50).rem_euclid(1.0)),
            min_nm + span * ((u0 + 0.75).rem_euclid(1.0)),
        ]
    }
}

/// Spectral radiance/irradiance explicitly typed in **energy** units `[W / (m^2 * sr * nm)]`.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct EnergySpectrum {
    pub grid: SpectralGrid,
    pub values: Vec<f64>,
}

impl EnergySpectrum {
    pub fn new(grid: SpectralGrid, values: Vec<f64>) -> Self {
        assert_eq!(grid.len(), values.len());
        Self { grid, values }
    }

    /// Convert to biological **photon (quantal) flux** `[photons / (s * m^2 * sr * nm)]`.
    pub fn to_photon_spectrum(&self) -> PhotonSpectrum {
        let values = self
            .grid
            .wavelengths_nm
            .iter()
            .zip(self.values.iter())
            .map(|(&lam, &val)| energy_to_photon_flux(val, lam))
            .collect();
        PhotonSpectrum {
            grid: self.grid.clone(),
            values,
        }
    }

    /// Trapezoidal integral across the wavelength grid.
    pub fn integrate(&self) -> f64 {
        trapezoid(&self.grid.wavelengths_nm, &self.values)
    }

    /// Evaluate by linear interpolation (clamped to 0 outside grid range).
    pub fn eval(&self, wavelength_nm: f64) -> f64 {
        interp_clamped(&self.grid.wavelengths_nm, &self.values, wavelength_nm)
    }
}

/// Spectral radiance/irradiance explicitly typed in **photon (quantal)** units
/// `[photons / (s * m^2 * sr * nm)]`. This is the mandatory transport currency of the engine.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PhotonSpectrum {
    pub grid: SpectralGrid,
    pub values: Vec<f64>,
}

impl PhotonSpectrum {
    pub fn new(grid: SpectralGrid, values: Vec<f64>) -> Self {
        assert_eq!(grid.len(), values.len());
        Self { grid, values }
    }

    pub fn zeros(grid: SpectralGrid) -> Self {
        let n = grid.len();
        Self {
            grid,
            values: vec![0.0; n],
        }
    }

    /// Convert back to energy units `[W / (m^2 * sr * nm)]` (used only at human-photometric interfaces).
    pub fn to_energy_spectrum(&self) -> EnergySpectrum {
        let values = self
            .grid
            .wavelengths_nm
            .iter()
            .zip(self.values.iter())
            .map(|(&lam, &q)| q * (HC_J_NM / lam))
            .collect();
        EnergySpectrum {
            grid: self.grid.clone(),
            values,
        }
    }

    pub fn eval(&self, wavelength_nm: f64) -> f64 {
        interp_clamped(&self.grid.wavelengths_nm, &self.values, wavelength_nm)
    }

    /// Total integrated photon radiance `[photons / (s * m^2 * sr)]`.
    pub fn total_photon_flux(&self) -> f64 {
        trapezoid(&self.grid.wavelengths_nm, &self.values)
    }

    /// Scale all bins by a constant factor.
    pub fn scaled(&self, factor: f64) -> Self {
        Self {
            grid: self.grid.clone(),
            values: self.values.iter().map(|&v| v * factor).collect(),
        }
    }
}

/// Dimensionless spectral reflectance or transmittance curve in `[0, 1]`.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SpectralCurve {
    pub wavelengths_nm: Vec<f64>,
    pub values: Vec<f64>,
}

impl SpectralCurve {
    pub fn constant(value: f64) -> Self {
        Self {
            wavelengths_nm: vec![300.0, 750.0],
            values: vec![value.clamp(0.0, 1.0); 2],
        }
    }

    pub fn from_samples(wavelengths_nm: Vec<f64>, values: Vec<f64>) -> Self {
        assert_eq!(wavelengths_nm.len(), values.len());
        assert!(wavelengths_nm.len() >= 2);
        Self {
            wavelengths_nm,
            values: values.into_iter().map(|v| v.clamp(0.0, 1.0)).collect(),
        }
    }

    pub fn eval(&self, wavelength_nm: f64) -> f64 {
        interp_edge_clamped(&self.wavelengths_nm, &self.values, wavelength_nm)
    }
}

/// Full 4-component Stokes vector in photon-flux units at a single wavelength,
/// paired with its transverse reference axis `ref_axis` (orthogonal to propagation direction `k`).
#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub struct PolarizedPhotonSample {
    pub wavelength_nm: f64,
    pub stokes: StokesVec,
    /// Unit reference axis defining the `Q = +1` (0 deg) linear polarization direction.
    pub ref_axis: Vec3,
}

impl PolarizedPhotonSample {
    pub fn unpolarized(wavelength_nm: f64, photon_radiance: f64, ref_axis: Vec3) -> Self {
        Self {
            wavelength_nm,
            stokes: StokesVec::unpolarized(photon_radiance.max(0.0)),
            ref_axis: ref_axis.normalized(),
        }
    }

    /// Verify Stokes physical realizability: `S0 >= 0` and `S0 >= sqrt(S1^2 + S2^2 + S3^2) - eps`.
    pub fn is_physically_realizable(&self) -> bool {
        let [s0, s1, s2, s3] = self.stokes.s;
        if s0 < -1e-12 {
            return false;
        }
        let pol_mag = (s1 * s1 + s2 * s2 + s3 * s3).sqrt();
        pol_mag <= s0 * (1.0 + 1e-9) + 1e-12
    }

    /// Rotate this Stokes vector from `self.ref_axis` into `target_ref_axis` (both perpendicular to `k_dir`).
    pub fn in_reference_frame(&self, k_dir: Vec3, target_ref_axis: Vec3) -> Self {
        let stokes = rotate_stokes_basis(self.stokes, k_dir, self.ref_axis, target_ref_axis);
        Self {
            wavelength_nm: self.wavelength_nm,
            stokes,
            ref_axis: target_ref_axis.normalized(),
        }
    }
}

/// Multi-wavelength polarized photon radiance spectrum sharing a single propagation reference frame.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PolarizedPhotonSpectrum {
    pub grid: SpectralGrid,
    pub stokes: Vec<StokesVec>,
    pub ref_axis: Vec3,
}

impl PolarizedPhotonSpectrum {
    pub fn new(grid: SpectralGrid, stokes: Vec<StokesVec>, ref_axis: Vec3) -> Self {
        assert_eq!(grid.len(), stokes.len());
        Self {
            grid,
            stokes,
            ref_axis: ref_axis.normalized(),
        }
    }

    pub fn unpolarized(spectrum: &PhotonSpectrum, ref_axis: Vec3) -> Self {
        let stokes = spectrum
            .values
            .iter()
            .map(|&q| StokesVec::unpolarized(q.max(0.0)))
            .collect();
        Self {
            grid: spectrum.grid.clone(),
            stokes,
            ref_axis: ref_axis.normalized(),
        }
    }

    /// Extract the total intensity (`S0`) photon spectrum.
    pub fn intensity_spectrum(&self) -> PhotonSpectrum {
        PhotonSpectrum {
            grid: self.grid.clone(),
            values: self.stokes.iter().map(|s| s.s[0]).collect(),
        }
    }

    /// Check physical realizability on every spectral bin.
    pub fn all_realizable(&self) -> bool {
        self.stokes.iter().all(|s| {
            let [s0, s1, s2, s3] = s.s;
            s0 >= -1e-12 && (s1 * s1 + s2 * s2 + s3 * s3).sqrt() <= s0 * (1.0 + 1e-9) + 1e-12
        })
    }
}

/// Rotate a Stokes vector between two transverse reference axes `old_ref` and `new_ref`
/// orthogonal to unit propagation direction `k_dir`.
pub fn rotate_stokes_basis(
    stokes: StokesVec,
    k_dir: Vec3,
    old_ref: Vec3,
    new_ref: Vec3,
) -> StokesVec {
    let k = k_dir.normalized();
    let e1 = (old_ref - k * old_ref.dot(k)).normalized();
    let e2 = (new_ref - k * new_ref.dot(k)).normalized();
    if e1.length_sq() < 1e-12 || e2.length_sq() < 1e-12 {
        return stokes;
    }
    let cos_t = e1.dot(e2).clamp(-1.0, 1.0);
    let sin_t = k.dot(e1.cross(e2));
    let theta = sin_t.atan2(cos_t);
    mueller_rotation(theta).mul_vec(stokes)
}

// ---------------------------------------------------------------------------
// Reference Natural Illuminants
// ---------------------------------------------------------------------------

/// Planck blackbody spectral radiance `[W / (m^2 * sr * nm)]` at wavelength `lambda_nm` and temperature `temp_k`.
pub fn planck_spectral_radiance_energy(wavelength_nm: f64, temp_k: f64) -> f64 {
    assert!(wavelength_nm > 0.0 && temp_k > 0.0);
    let lam_m = wavelength_nm * 1e-9;
    let c1 = 2.0 * PLANCK_H_J_S * SPEED_OF_LIGHT_M_S * SPEED_OF_LIGHT_M_S;
    let c2 = (PLANCK_H_J_S * SPEED_OF_LIGHT_M_S) / (BOLTZMANN_K_J_K * temp_k);
    let expo = (c2 / lam_m).min(700.0);
    // Per meter -> multiply by 1e-9 for per-nm
    (c1 / lam_m.powi(5)) / (expo.exp() - 1.0) * 1e-9
}

/// Smooth terrestrial daylight (D65-like, 6500 K blackbody with atmospheric ozone UV-B cutoff < 295 nm)
/// scaled to a target human photopic luminance `target_luminance_cd_m2`.
pub fn daylight_d65_photon_spectrum(grid: &SpectralGrid, target_luminance_cd_m2: f64) -> PhotonSpectrum {
    let raw_energy: Vec<f64> = grid
        .wavelengths_nm
        .iter()
        .map(|&lam| {
            let bb = planck_spectral_radiance_energy(lam, 6500.0);
            // Atmospheric ozone Hartley cutoff below ~305 nm + slight solar UV absorption
            let ozone_t = 1.0 / (1.0 + (-(lam - 305.0) / 6.0).exp());
            bb * ozone_t
        })
        .collect();
    let e_spec = EnergySpectrum::new(grid.clone(), raw_energy);
    let raw_lum = human_photopic_luminance_cd_m2(&e_spec);
    let scale = if raw_lum > 0.0 {
        target_luminance_cd_m2 / raw_lum
    } else {
        1.0
    };
    let scaled_e = EnergySpectrum::new(
        grid.clone(),
        e_spec.values.iter().map(|&v| v * scale).collect(),
    );
    scaled_e.to_photon_spectrum()
}

/// Narrowband biological bioluminescence photon spectrum (Gaussian peak, e.g., 475 nm deep-sea or 705 nm dragonfish).
pub fn bioluminescence_photon_spectrum(
    grid: &SpectralGrid,
    peak_nm: f64,
    fwhm_nm: f64,
    peak_photon_radiance: f64,
) -> PhotonSpectrum {
    let sigma = fwhm_nm / (2.0 * (2.0 * 2.0_f64.ln()).sqrt());
    let values = grid
        .wavelengths_nm
        .iter()
        .map(|&lam| {
            let d = (lam - peak_nm) / sigma;
            peak_photon_radiance * (-0.5 * d * d).exp()
        })
        .collect();
    PhotonSpectrum::new(grid.clone(), values)
}

// ---------------------------------------------------------------------------
// Human-Only Photometric Readouts (NEVER used for non-human light transport)
// ---------------------------------------------------------------------------

/// Analytic approximation to CIE 1924/1931 photopic luminous efficiency `V(lambda)` (peak 1.0 at 555 nm).
/// Valid strictly for human photometric reporting and human pupil/glare interfaces.
pub fn human_cie_v_lambda(wavelength_nm: f64) -> f64 {
    if !(360.0..=830.0).contains(&wavelength_nm) {
        return 0.0;
    }
    // Wyman et al. (2013) multi-lobe analytic fit to CIE 1931 y_bar (V(lambda))
    let t1 = (wavelength_nm - 568.8) * if wavelength_nm < 568.8 { 0.0213 } else { 0.0247 };
    let t2 = (wavelength_nm - 530.9) * if wavelength_nm < 530.9 { 0.0613 } else { 0.0322 };
    let v = 0.821 * (-0.5 * t1 * t1).exp() + 0.286 * (-0.5 * t2 * t2).exp();
    // Normalize exact peak at 555 nm to 1.0
    const V555: f64 = 0.999935;
    (v / V555).min(1.0)
}

/// Exact CIE 1951 scotopic luminous efficiency `V'(lambda)` (peak `1.0` at `507 nm`),
/// log-linearly interpolated from the official CIE 1951 10 nm standard table (`380-780 nm`).
pub fn human_cie_v_prime_lambda(wavelength_nm: f64) -> f64 {
    if !(380.0..=780.0).contains(&wavelength_nm) {
        return 0.0;
    }
    // Official CIE 1951 scotopic V'(lambda) table (10 nm intervals, 380..=780 nm)
    const CIE_1951_V_PRIME: [f64; 41] = [
        5.890e-4, 2.209e-3, 9.290e-3, 3.484e-2, 9.660e-2, 1.998e-1, 3.281e-1, 4.550e-1, 5.670e-1,
        6.760e-1, 7.930e-1, 9.040e-1, 9.820e-1, 9.970e-1, 9.350e-1, 8.110e-1, 6.500e-1, 4.810e-1,
        3.288e-1, 2.076e-1, 1.212e-1, 6.550e-2, 3.315e-2, 1.593e-2, 7.370e-3, 3.335e-3, 1.497e-3,
        6.770e-4, 3.129e-4, 1.480e-4, 7.150e-5, 3.533e-5, 1.780e-5, 9.140e-6, 4.780e-6, 2.546e-6,
        1.379e-6, 7.600e-7, 4.250e-7, 2.413e-7, 1.390e-7,
    ];
    // Include exact 507 nm peak (1.000) when within [500, 510] nm
    if (500.0..=510.0).contains(&wavelength_nm) {
        if wavelength_nm <= 507.0 {
            let t = (wavelength_nm - 500.0) / 7.0;
            return (0.982_f64.ln() * (1.0 - t)).exp();
        } else {
            let t = (wavelength_nm - 507.0) / 3.0;
            return (0.997_f64.ln() * t).exp();
        }
    }
    let pos = (wavelength_nm - 380.0) / 10.0;
    let idx = (pos.floor() as usize).min(CIE_1951_V_PRIME.len() - 2);
    let frac = pos - (idx as f64);
    let y0 = CIE_1951_V_PRIME[idx];
    let y1 = CIE_1951_V_PRIME[idx + 1];
    (y0.ln() * (1.0 - frac) + y1.ln() * frac).exp()
}

/// Compute human photopic luminance `[cd / m^2]` from an energy radiance spectrum.
pub fn human_photopic_luminance_cd_m2(energy_radiance: &EnergySpectrum) -> f64 {
    let weighted: Vec<f64> = energy_radiance
        .grid
        .wavelengths_nm
        .iter()
        .zip(energy_radiance.values.iter())
        .map(|(&lam, &le)| le * human_cie_v_lambda(lam))
        .collect();
    CIE_KM_PHOTOPIC_LM_W * trapezoid(&energy_radiance.grid.wavelengths_nm, &weighted)
}

/// Compute human photopic luminance `[cd / m^2]` from a photon radiance spectrum.
pub fn human_photopic_luminance_from_photons(photon_radiance: &PhotonSpectrum) -> f64 {
    human_photopic_luminance_cd_m2(&photon_radiance.to_energy_spectrum())
}

/// Compute human scotopic luminance `[cd / m^2]` from an energy radiance spectrum.
pub fn human_scotopic_luminance_cd_m2(energy_radiance: &EnergySpectrum) -> f64 {
    let weighted: Vec<f64> = energy_radiance
        .grid
        .wavelengths_nm
        .iter()
        .zip(energy_radiance.values.iter())
        .map(|(&lam, &le)| le * human_cie_v_prime_lambda(lam))
        .collect();
    CIE_KM_SCOTOPIC_LM_W * trapezoid(&energy_radiance.grid.wavelengths_nm, &weighted)
}

// ---------------------------------------------------------------------------
// Internal helpers
// ---------------------------------------------------------------------------

pub(crate) fn trapezoid(xs: &[f64], ys: &[f64]) -> f64 {
    let mut sum = 0.0;
    for i in 1..xs.len() {
        sum += 0.5 * (ys[i - 1] + ys[i]) * (xs[i] - xs[i - 1]);
    }
    sum
}

pub(crate) fn interp_clamped(xs: &[f64], ys: &[f64], x: f64) -> f64 {
    if x < xs[0] || x > xs[xs.len() - 1] {
        return 0.0;
    }
    interp_edge_clamped(xs, ys, x)
}

pub(crate) fn interp_edge_clamped(xs: &[f64], ys: &[f64], x: f64) -> f64 {
    if x <= xs[0] {
        return ys[0];
    }
    let last = xs.len() - 1;
    if x >= xs[last] {
        return ys[last];
    }
    let idx = xs.partition_point(|&v| v < x);
    let x0 = xs[idx - 1];
    let x1 = xs[idx];
    let t = (x - x0) / (x1 - x0);
    ys[idx - 1] * (1.0 - t) + ys[idx] * t
}

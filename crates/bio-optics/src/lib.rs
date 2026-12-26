//! Core optical physics kernels for biological vision rendering.
//!
//! Units & conventions:
//! - Wavelengths in nm (converted to um internally for dispersion formulas).
//! - Human schematic eye geometry in mm; +z runs from anterior corneal vertex toward retina.
//! - Spectral transport uses photon (quantal) flux rather than RGB or V(lambda) photometry.

use serde::{Deserialize, Serialize};

pub mod aperture;
pub mod aquatic_eye;
pub mod camera_eye;
pub mod catadioptric_eye;
pub mod compound_eye;
pub mod frontend;
pub mod glare;
pub mod wavefront;

pub use aperture::ApertureMask;
pub use aquatic_eye::{
    AnablepsDualZoneEye, AnablepsZone, AquaticRayResult, Matthiessen3DEye, MultifocalLensModel,
    MultifocalZone,
};
pub use camera_eye::{
    hofstetter_accommodative_amplitude, thibos_1992_index, thibos_1992_lca_diopters,
    Atchison2006Eye, CameraEyeTraceResult, DispersionModel, GullstrandExactEye, LiouBrennan3DEye,
    NavarroAccommodatingEye, OpticalRay3,
};
pub use catadioptric_eye::{
    JumpingSpiderTelephotoEye, ScallopBraggMirrorEye, ScallopTraceResult, SpiderDefocusMeasurement,
    SpookfishHybridEye, SpookfishLobe,
};
pub use compound_eye::{CompoundArchitecture, CompoundEyeModel, Ommatidium, OmmatidiumZone};
pub use frontend::OpticalFrontEnd;
pub use glare::{
    apply_cie_glare_2d, apply_cie_glare_rect, build_cie_glare_kernel_fft_layout, CieGlareConfig,
};
pub use wavefront::{
    compute_wavefront_psf, incoherent_diffraction_cutoff_cpd, zernike_osa, Complex64, WavefrontPsf,
    ZernikeWavefront,
};

/// Exact SI (2019) Planck constant [J * s].
pub const PLANCK_H_J_S: f64 = 6.626_070_15e-34;
/// Exact SI (2019) speed of light in vacuum [m / s].
pub const SPEED_OF_LIGHT_M_S: f64 = 2.997_924_58e8;
/// Product h * c in [J * nm] (~1.98644586e-16 J*nm).
pub const HC_J_NM: f64 = PLANCK_H_J_S * SPEED_OF_LIGHT_M_S * 1e9;

// ---------------------------------------------------------------------------
// 1. Spectral Photon-Flux Radiometry
// ---------------------------------------------------------------------------

/// Convert spectral energy irradiance/radiance [W / (m^2 * nm)] to photon flux [photons / (s * m^2 * nm)].
pub fn energy_to_photon_flux(irradiance_w_m2_nm: f64, wavelength_nm: f64) -> f64 {
    assert!(wavelength_nm > 0.0, "wavelength_nm must be positive");
    irradiance_w_m2_nm * (wavelength_nm / HC_J_NM)
}

/// Tabulated spectral distribution sampled at monotonically increasing wavelengths `[nm]`.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Spectrum {
    pub wavelengths_nm: Vec<f64>,
    pub values: Vec<f64>,
}

impl Spectrum {
    pub fn new(wavelengths_nm: Vec<f64>, values: Vec<f64>) -> Result<Self, String> {
        if wavelengths_nm.len() != values.len() || wavelengths_nm.len() < 2 {
            return Err("Spectrum requires matching wavelength and value vectors of length >= 2".into());
        }
        for w in wavelengths_nm.windows(2) {
            if !(w[0] > 0.0 && w[1] > w[0]) {
                return Err("Spectrum wavelengths must be positive and strictly increasing".into());
            }
        }
        Ok(Self {
            wavelengths_nm,
            values,
        })
    }

    /// Convert an energy-unit spectrum to photon-flux units.
    pub fn to_photon_flux(&self) -> Self {
        let values = self
            .wavelengths_nm
            .iter()
            .zip(self.values.iter())
            .map(|(&lam, &val)| energy_to_photon_flux(val, lam))
            .collect();
        Self {
            wavelengths_nm: self.wavelengths_nm.clone(),
            values,
        }
    }

    /// Trapezoidal integral of `self(lambda) * weight(lambda)` over the wavelength grid.
    pub fn integrate_product<F>(&self, mut weight: F) -> f64
    where
        F: FnMut(f64) -> f64,
    {
        let mut total = 0.0;
        let mut prev_lam = self.wavelengths_nm[0];
        let mut prev_y = self.values[0] * weight(prev_lam);
        for (&lam, &val) in self.wavelengths_nm.iter().zip(self.values.iter()).skip(1) {
            let y = val * weight(lam);
            total += 0.5 * (prev_y + y) * (lam - prev_lam);
            prev_lam = lam;
            prev_y = y;
        }
        total
    }
}

// ---------------------------------------------------------------------------
// 2. Stokes-Mueller Polarization Calculus
// ---------------------------------------------------------------------------

/// 4-element Stokes vector `[S0, S1, S2, S3]`.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct StokesVec {
    pub s: [f64; 4],
}

impl StokesVec {
    pub const fn new(s0: f64, s1: f64, s2: f64, s3: f64) -> Self {
        Self { s: [s0, s1, s2, s3] }
    }

    pub const fn unpolarized(intensity: f64) -> Self {
        Self {
            s: [intensity, 0.0, 0.0, 0.0],
        }
    }

    /// Degree of linear polarization: `sqrt(S1^2 + S2^2) / S0`.
    pub fn dolp(&self) -> f64 {
        if self.s[0] <= 0.0 {
            0.0
        } else {
            self.s[1].hypot(self.s[2]) / self.s[0]
        }
    }

    /// Angle of linear polarization `[rad]`: `0.5 * atan2(S2, S1)`.
    pub fn aop_rad(&self) -> f64 {
        0.5 * self.s[2].atan2(self.s[1])
    }

    /// Degree of circular polarization: `S3 / S0` (signed; positive = right-handed).
    pub fn docp(&self) -> f64 {
        if self.s[0] <= 0.0 {
            0.0
        } else {
            self.s[3] / self.s[0]
        }
    }
}

/// 4x4 Mueller matrix acting on Stokes vectors.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct MuellerMatrix {
    pub m: [[f64; 4]; 4],
}

impl MuellerMatrix {
    pub fn mul_vec(&self, v: StokesVec) -> StokesVec {
        let mut out = [0.0; 4];
        for (i, row) in self.m.iter().enumerate() {
            out[i] = row[0] * v.s[0] + row[1] * v.s[1] + row[2] * v.s[2] + row[3] * v.s[3];
        }
        StokesVec { s: out }
    }

    pub fn mul_mat(&self, other: &Self) -> Self {
        let mut out = [[0.0; 4]; 4];
        for i in 0..4 {
            for j in 0..4 {
                let mut sum = 0.0;
                for k in 0..4 {
                    sum += self.m[i][k] * other.m[k][j];
                }
                out[i][j] = sum;
            }
        }
        Self { m: out }
    }
}

/// Mueller rotation matrix for rotating coordinate frame by `theta_rad`.
pub fn mueller_rotation(theta_rad: f64) -> MuellerMatrix {
    let c2 = (2.0 * theta_rad).cos();
    let s2 = (2.0 * theta_rad).sin();
    MuellerMatrix {
        m: [
            [1.0, 0.0, 0.0, 0.0],
            [0.0, c2, s2, 0.0],
            [0.0, -s2, c2, 0.0],
            [0.0, 0.0, 0.0, 1.0],
        ],
    }
}

/// Mueller matrix for a linear polarizer / diattenuator with transmission axis `phi_rad`.
pub fn mueller_linear_polarizer(phi_rad: f64, t_max: f64, t_min: f64) -> MuellerMatrix {
    let a = 0.5 * (t_max + t_min);
    let b = 0.5 * (t_max - t_min);
    let c = (t_max * t_min).max(0.0).sqrt();
    let base = MuellerMatrix {
        m: [
            [a, b, 0.0, 0.0],
            [b, a, 0.0, 0.0],
            [0.0, 0.0, c, 0.0],
            [0.0, 0.0, 0.0, c],
        ],
    };
    mueller_rotation(-phi_rad).mul_mat(&base.mul_mat(&mueller_rotation(phi_rad)))
}

/// Mueller matrix for a linear waveplate/retarder with fast axis `fast_axis_rad` and phase `retardance_rad`.
pub fn mueller_linear_retarder(fast_axis_rad: f64, retardance_rad: f64) -> MuellerMatrix {
    let cd = retardance_rad.cos();
    let sd = retardance_rad.sin();
    let base = MuellerMatrix {
        m: [
            [1.0, 0.0, 0.0, 0.0],
            [0.0, 1.0, 0.0, 0.0],
            [0.0, 0.0, cd, sd],
            [0.0, 0.0, -sd, cd],
        ],
    };
    mueller_rotation(-fast_axis_rad).mul_mat(&base.mul_mat(&mueller_rotation(fast_axis_rad)))
}

/// Relative photon catch for a microvillar linear polarization analyzer with dichroic ratio `D`.
pub fn stokes_mueller_linear_analyzer(
    stokes: StokesVec,
    phi_rad: f64,
    dichroic_ratio: f64,
) -> f64 {
    let t_max = 1.0;
    let t_min = if dichroic_ratio.is_infinite() {
        0.0
    } else {
        1.0 / dichroic_ratio
    };
    let m = mueller_linear_polarizer(phi_rad, t_max, t_min);
    m.mul_vec(stokes).s[0]
}

/// Mantis shrimp midband rows 5/6 circular polarization analyzer:
/// R8 quarter-wave retarder stacked above R1-7 linear microvillar analyzer.
pub fn mantis_shrimp_circular_analyzer(
    stokes: StokesVec,
    r8_fast_axis_rad: f64,
    r17_axis_rad: f64,
    retardance_rad: f64,
    dichroic_ratio: f64,
) -> f64 {
    let s_after_r8 = mueller_linear_retarder(r8_fast_axis_rad, retardance_rad).mul_vec(stokes);
    stokes_mueller_linear_analyzer(s_after_r8, r17_axis_rad, dichroic_ratio)
}

// ---------------------------------------------------------------------------
// 3. Pre-Retinal Media, Pupil, Waveguide, Glare & Universal Sensitivity
// ---------------------------------------------------------------------------

/// Human ocular media optical density using van de Kraats & van Norren (2007) templates (300-700 nm).
pub fn van_de_kraats_media_od(wavelength_nm: f64, age_years: f64) -> f64 {
    let m_rl = (400.0 / wavelength_nm).powi(4);
    let m_tp = 10.68 * (-((0.057 * (wavelength_nm - 273.0)).powi(2))).exp();
    let m_ly = 2.13 * (-((0.029 * (wavelength_nm - 370.0)).powi(2))).exp();
    let m_louv = 11.95 * (-((0.021 * (wavelength_nm - 325.0)).powi(2))).exp();
    let m_lo = 1.43 * (-((0.008 * (wavelength_nm - 325.0)).powi(2))).exp();

    let age2 = age_years * age_years;
    let d_rl = 0.08 + 5.5e-5 * age2;
    let d_tp = 0.25 + 1.0e-5 * age2;
    let d_ly = (0.90 - 1.2e-4 * age2).max(0.15);
    let d_louv = 0.10 + 1.8e-4 * age2;
    let d_lo = 0.04 + 1.5e-4 * age2;
    d_rl * m_rl + d_tp * m_tp + d_ly * m_ly + d_louv * m_louv + d_lo * m_lo
}

/// Macular pigment peak optical density (~460 nm) as a function of eccentricity `[deg]`.
pub fn macular_pigment_od(eccentricity_deg: f64, peak_od: f64, e0_deg: f64) -> f64 {
    peak_od * (-eccentricity_deg.abs() / e0_deg).exp()
}

/// CIE 146:2002 / Vos & van den Berg (1999) general disability glare PSF `[cd/m^2 per lx]`.
pub fn cie_disability_glare_psf(theta_deg: f64, age_years: f64, pigment_factor: f64) -> f64 {
    let th = theta_deg.max(0.1);
    let age_term = 1.0 + (age_years / 62.5).powi(4);
    10.0 / th.powi(3)
        + (5.0 / th.powi(2) + 0.1 * pigment_factor / th) * age_term
        + 0.0025 * pigment_factor
}

/// Watson & Yellott (2012) unified formula for steady-state light-adapted human pupil diameter `[mm]`.
pub fn watson_yellott_2012_pupil_diameter(
    luminance_cd_m2: f64,
    field_area_deg2: f64,
    age_years: f64,
    binocular: bool,
) -> f64 {
    let y0 = 28.58;
    let m_e = if binocular { 1.0 } else { 0.1 };
    let f_flux = (luminance_cd_m2 * field_area_deg2 * m_e).max(1e-12);
    let term = (f_flux / 846.0).powf(0.41);
    let d_sd = 7.75 - 5.75 * term / (term + 2.0);
    let age_shift = (age_years - y0) * (0.02132 - 0.009562 * d_sd);
    (d_sd + age_shift).clamp(1.5, 9.0)
}

/// Stiles-Crawford Effect I relative luminous efficiency for a ray at radial pupil offset `r` `[mm]`.
pub fn stiles_crawford_efficiency(pupil_radius_mm: f64, rho: f64) -> f64 {
    10.0_f64.powf(-rho * pupil_radius_mm * pupil_radius_mm)
}

/// Land (1981) / Land & Nilsson (2012) universal optical sensitivity `S` [um^2 * sr].
pub fn land_nilsson_sensitivity(
    aperture_um: f64,
    focal_length_um: f64,
    receptor_diam_um: f64,
    k_per_um: f64,
    length_um: f64,
    broadband: bool,
) -> f64 {
    let kl = k_per_um * length_um;
    let pi_over_4_sq = (std::f64::consts::FRAC_PI_4).powi(2);
    if broadband {
        let delta_rho = receptor_diam_um / focal_length_um;
        pi_over_4_sq * aperture_um * aperture_um * delta_rho * delta_rho * (kl / (2.3 + kl))
    } else {
        pi_over_4_sq
            * (aperture_um / focal_length_um).powi(2)
            * receptor_diam_um
            * receptor_diam_um
            * (1.0 - (-kl).exp())
    }
}

// ---------------------------------------------------------------------------
// 4. Exact Meridional Conicoid + Sharma RK4 GRIN Raytracers
// ---------------------------------------------------------------------------

fn conic_sag_and_slope(y: f64, radius: f64, conic_q: f64) -> Result<(f64, f64), String> {
    let c = 1.0 / radius;
    let cy = c * y;
    let rad = 1.0 - (1.0 + conic_q) * cy * cy;
    if rad <= 0.0 {
        return Err(format!(
            "Ray height y={y} exceeds conicoid real domain (R={radius}, Q={conic_q})"
        ));
    }
    let s = rad.sqrt();
    let z = (c * y * y) / (1.0 + s);
    let dz_dy = cy / s;
    Ok((z, dz_dy))
}

fn snell_2d(dy: f64, dz: f64, nx: f64, nz: f64, n1: f64, n2: f64) -> (f64, f64) {
    let mag_d = dy.hypot(dz);
    let (dy, dz) = (dy / mag_d, dz / mag_d);
    let mag_n = nx.hypot(nz);
    let (mut nx, mut nz) = (nx / mag_n, nz / mag_n);
    let mut cos_i = -(dy * nx + dz * nz);
    if cos_i < 0.0 {
        nx = -nx;
        nz = -nz;
        cos_i = -cos_i;
    }
    let eta = n1 / n2;
    let k = 1.0 - eta * eta * (1.0 - cos_i * cos_i);
    if k < 0.0 {
        // Total internal reflection
        let ry = dy + 2.0 * cos_i * nx;
        let rz = dz + 2.0 * cos_i * nz;
        return (ry, rz);
    }
    let c2 = k.sqrt();
    let ty = eta * dy + (eta * cos_i - c2) * nx;
    let tz = eta * dz + (eta * cos_i - c2) * nz;
    let mag_t = ty.hypot(tz);
    (ty / mag_t, tz / mag_t)
}

fn intersect_conic_2d(
    y0: f64,
    z0: f64,
    dy: f64,
    dz: f64,
    z_vertex: f64,
    radius: f64,
    conic_q: f64,
) -> Result<(f64, f64, f64), String> {
    let mut s = (z_vertex - z0) / dz;
    for _ in 0..12 {
        let y = y0 + s * dy;
        let z = z0 + s * dz;
        let (sag, dz_dy) = conic_sag_and_slope(y, radius, conic_q)?;
        let f = (z - z_vertex) - sag;
        let df_ds = dz - dz_dy * dy;
        let step = f / df_ds;
        s -= step;
        if step.abs() < 1e-12 {
            break;
        }
    }
    let y = y0 + s * dy;
    let z = z0 + s * dz;
    let (_, dz_dy) = conic_sag_and_slope(y, radius, conic_q)?;
    Ok((y, z, dz_dy))
}

fn rk4_grin_step<F>(
    y: f64,
    z: f64,
    ty: f64,
    tz: f64,
    dt: f64,
    grad_fn: &F,
) -> (f64, f64, f64, f64)
where
    F: Fn(f64, f64) -> (f64, f64, f64),
{
    let deriv = |yy: f64, zz: f64, tyy: f64, tzz: f64| {
        let (n, dny, dnz) = grad_fn(yy, zz);
        (tyy, tzz, n * dny, n * dnz)
    };
    let k1 = deriv(y, z, ty, tz);
    let k2 = deriv(
        y + 0.5 * dt * k1.0,
        z + 0.5 * dt * k1.1,
        ty + 0.5 * dt * k1.2,
        tz + 0.5 * dt * k1.3,
    );
    let k3 = deriv(
        y + 0.5 * dt * k2.0,
        z + 0.5 * dt * k2.1,
        ty + 0.5 * dt * k2.2,
        tz + 0.5 * dt * k2.3,
    );
    let k4 = deriv(
        y + dt * k3.0,
        z + dt * k3.1,
        ty + dt * k3.2,
        tz + dt * k3.3,
    );
    let y_n = y + (dt / 6.0) * (k1.0 + 2.0 * k2.0 + 2.0 * k3.0 + k4.0);
    let z_n = z + (dt / 6.0) * (k1.1 + 2.0 * k2.1 + 2.0 * k3.1 + k4.1);
    let ty_n = ty + (dt / 6.0) * (k1.2 + 2.0 * k2.2 + 2.0 * k3.2 + k4.2);
    let tz_n = tz + (dt / 6.0) * (k1.3 + 2.0 * k2.3 + 2.0 * k3.3 + k4.3);
    (y_n, z_n, ty_n, tz_n)
}

/// Liou & Brennan (1997) chromatic refractive index offset relative to 555 nm (valid 400-700 nm).
pub fn liou_brennan_dispersion_shift(wavelength_nm: f64) -> f64 {
    let lam = wavelength_nm * 1e-3;
    0.0512 - 0.1455 * lam + 0.0961 * lam * lam
}

/// Output state of a meridional ray traced through the Liou & Brennan (1997) GRIN eye.
#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub struct LiouBrennanRayResult {
    pub y_exit_mm: f64,
    pub z_exit_mm: f64,
    pub dy_exit: f64,
    pub dz_exit: f64,
    pub z_focus_mm: f64,
}

/// Trace an exact 2D meridional ray through the Liou & Brennan (1997) GRIN schematic eye.
pub fn trace_liou_brennan_ray(
    y0_mm: f64,
    slope0: f64,
    wavelength_nm: f64,
    z_start_mm: f64,
) -> Result<LiouBrennanRayResult, String> {
    let dn = liou_brennan_dispersion_shift(wavelength_nm);
    let n_air = 1.0;
    let n_cornea = 1.376 + dn;
    let n_aqueous = 1.336 + dn;
    let n_vitreous = 1.336 + dn;

    // Surface vertices (mm)
    let z_c1 = 0.0;
    let z_c2 = 0.50;
    let z_l1 = 0.50 + 3.16; // 3.66 mm
    let z_eq = z_l1 + 1.59; // 5.25 mm
    let z_l2 = z_eq + 2.43; // 7.68 mm

    let norm0 = 1.0_f64.hypot(slope0);
    let mut dy = slope0 / norm0;
    let mut dz = 1.0 / norm0;
    let (mut y, mut z) = (y0_mm, z_start_mm);

    // 1. Anterior cornea
    let (y1, z1, dz_dy1) = intersect_conic_2d(y, z, dy, dz, z_c1, 7.77, -0.18)?;
    (y, z) = (y1, z1);
    (dy, dz) = snell_2d(dy, dz, -dz_dy1, 1.0, n_air, n_cornea);

    // 2. Posterior cornea
    let (y2, z2, dz_dy2) = intersect_conic_2d(y, z, dy, dz, z_c2, 6.40, -0.60)?;
    (y, z) = (y2, z2);
    (dy, dz) = snell_2d(dy, dz, -dz_dy2, 1.0, n_cornea, n_aqueous);

    // 3. Anterior lens entry
    let (y3, z3, dz_dy3) = intersect_conic_2d(y, z, dy, dz, z_l1, 12.40, -0.94)?;
    (y, z) = (y3, z3);

    let grad_a = |yy: f64, zz: f64| {
        let za = zz - z_l1;
        let n = (1.368 + dn) + 0.049057 * za - 0.015427 * za * za - 0.001978 * yy * yy;
        (n, -2.0 * 0.001978 * yy, 0.049057 - 2.0 * 0.015427 * za)
    };
    let grad_p = |yy: f64, zz: f64| {
        let zp = zz - z_eq;
        let n = (1.407 + dn) - 0.006605 * zp * zp - 0.001978 * yy * yy;
        (n, -2.0 * 0.001978 * yy, -2.0 * 0.006605 * zp)
    };

    let (n_entry, _, _) = grad_a(y, z);
    (dy, dz) = snell_2d(dy, dz, -dz_dy3, 1.0, n_aqueous, n_entry);
    let (mut ty, mut tz) = (n_entry * dy, n_entry * dz);

    // 4. Integrate through Grad A and Grad P via Sharma RK4
    let dt = 0.04;
    for _ in 0..400 {
        let use_a = z < z_eq;
        let (yn, zn, tyn, tzn) = if use_a {
            rk4_grin_step(y, z, ty, tz, dt, &grad_a)
        } else {
            rk4_grin_step(y, z, ty, tz, dt, &grad_p)
        };
        let (sag_l2, _) = conic_sag_and_slope(yn, -8.10, 0.96)?;
        if zn >= z_l2 + sag_l2 {
            let (mut lo, mut hi) = (0.0, dt);
            for _ in 0..28 {
                let mid = 0.5 * (lo + hi);
                let (ym, zm, _, _) = if use_a {
                    rk4_grin_step(y, z, ty, tz, mid, &grad_a)
                } else {
                    rk4_grin_step(y, z, ty, tz, mid, &grad_p)
                };
                if zm >= z_l2 + conic_sag_and_slope(ym, -8.10, 0.96)?.0 {
                    hi = mid;
                } else {
                    lo = mid;
                }
            }
            let mid = 0.5 * (lo + hi);
            (y, z, ty, tz) = if use_a {
                rk4_grin_step(y, z, ty, tz, mid, &grad_a)
            } else {
                rk4_grin_step(y, z, ty, tz, mid, &grad_p)
            };
            break;
        }
        (y, z, ty, tz) = (yn, zn, tyn, tzn);
    }

    // 5. Posterior lens exit into vitreous
    let (n_exit, _, _) = grad_p(y, z);
    let (_, dz_dy_exit) = conic_sag_and_slope(y, -8.10, 0.96)?;
    let (dy_exit, dz_exit) = snell_2d(ty, tz, -dz_dy_exit, 1.0, n_exit, n_vitreous);
    let z_focus_mm = if dy_exit.abs() > 1e-12 {
        z - y * (dz_exit / dy_exit)
    } else {
        f64::INFINITY
    };

    Ok(LiouBrennanRayResult {
        y_exit_mm: y,
        z_exit_mm: z,
        dy_exit,
        dz_exit,
        z_focus_mm,
    })
}

/// Output of a collimated meridional ray traced through a Matthiessen spherical aquatic GRIN lens.
#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub struct MatthiessenRayResult {
    pub z_focus_from_center_mm: f64,
    pub matthiessen_ratio: f64,
    pub y_exit_mm: f64,
}

/// Trace a collimated meridional ray through a spherical aquatic GRIN lens centered at `z = 0`.
pub fn trace_matthiessen_fish_lens(
    y0_mm: f64,
    radius_mm: f64,
    n_center: f64,
    n_edge: f64,
    n_water: f64,
    c2: f64,
    c4: f64,
) -> Result<MatthiessenRayResult, String> {
    if y0_mm.abs() >= radius_mm {
        return Err("Ray misses spherical lens".into());
    }
    let r2_lens = radius_mm * radius_mm;
    let z_entry = -(r2_lens - y0_mm * y0_mm).sqrt();
    let (mut y, mut z) = (y0_mm, z_entry);

    let grad_sphere = |yy: f64, zz: f64| {
        let r2 = yy * yy + zz * zz;
        let rho2 = r2 / r2_lens;
        let n = n_center + c2 * rho2 + c4 * rho2 * rho2;
        let dn_dr2 = (c2 + 2.0 * c4 * rho2) / r2_lens;
        (n.max(n_edge), 2.0 * yy * dn_dr2, 2.0 * zz * dn_dr2)
    };

    let (n0, _, _) = grad_sphere(y, z);
    let (dy, dz) = snell_2d(0.0, 1.0, y, z, n_water, n0);
    let (mut ty, mut tz) = (n0 * dy, n0 * dz);

    let dt = 0.02 * radius_mm;
    for _ in 0..500 {
        let (yn, zn, tyn, tzn) = rk4_grin_step(y, z, ty, tz, dt, &grad_sphere);
        if yn * yn + zn * zn >= r2_lens && zn > 0.0 {
            let (mut lo, mut hi) = (0.0, dt);
            for _ in 0..28 {
                let mid = 0.5 * (lo + hi);
                let (ym, zm, _, _) = rk4_grin_step(y, z, ty, tz, mid, &grad_sphere);
                if ym * ym + zm * zm >= r2_lens {
                    hi = mid;
                } else {
                    lo = mid;
                }
            }
            (y, z, ty, tz) = rk4_grin_step(y, z, ty, tz, 0.5 * (lo + hi), &grad_sphere);
            break;
        }
        (y, z, ty, tz) = (yn, zn, tyn, tzn);
    }

    let (n_exit, _, _) = grad_sphere(y, z);
    let (dy_exit, dz_exit) = snell_2d(ty, tz, y, z, n_exit, n_water);
    let z_focus = if dy_exit.abs() > 1e-12 {
        z - y * (dz_exit / dy_exit)
    } else {
        f64::INFINITY
    };

    Ok(MatthiessenRayResult {
        z_focus_from_center_mm: z_focus,
        matthiessen_ratio: z_focus / radius_mm,
        y_exit_mm: y,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::FRAC_PI_2;
    use std::f64::consts::FRAC_PI_4;

    #[test]
    fn liou_brennan_focus_and_lca_match_benchmarks() {
        let r555 = trace_liou_brennan_ray(0.1, 0.0, 555.0, -5.0).unwrap();
        let r450 = trace_liou_brennan_ray(0.1, 0.0, 450.0, -5.0).unwrap();
        let r650 = trace_liou_brennan_ray(0.1, 0.0, 650.0, -5.0).unwrap();
        assert!((r555.z_focus_mm - 23.948).abs() < 0.01);
        assert!(r450.z_focus_mm < r555.z_focus_mm && r555.z_focus_mm < r650.z_focus_mm);
    }

    #[test]
    fn matthiessen_fish_lens_ratio_matches_2_55() {
        let paraxial =
            trace_matthiessen_fish_lens(0.05, 1.0, 1.51, 1.38, 1.333, -0.13, 0.0).unwrap();
        let marginal =
            trace_matthiessen_fish_lens(0.70, 1.0, 1.51, 1.38, 1.333, -0.13, 0.0).unwrap();
        assert!((paraxial.matthiessen_ratio - 2.558).abs() < 0.01);
        assert!((marginal.matthiessen_ratio - 2.774).abs() < 0.01);
    }

    #[test]
    fn watson_yellott_pupil_and_cie_glare_benchmarks() {
        let area = std::f64::consts::PI * 30.0 * 30.0;
        let d_dim = watson_yellott_2012_pupil_diameter(0.001, area, 25.0, true);
        let d_mid = watson_yellott_2012_pupil_diameter(10.0, area, 25.0, true);
        let d_bright = watson_yellott_2012_pupil_diameter(10000.0, area, 25.0, true);
        assert!((d_dim - 7.67).abs() < 0.05);
        assert!((d_mid - 3.91).abs() < 0.05);
        assert!((d_bright - 2.15).abs() < 0.05);

        let g25 = cie_disability_glare_psf(10.0, 25.0, 0.5);
        let g75 = cie_disability_glare_psf(10.0, 75.0, 0.5);
        assert!(g75 / g25 > 2.5);
    }

    #[test]
    fn mantis_shrimp_circular_analyzer_discriminates_handedness() {
        let rcp = StokesVec::new(1.0, 0.0, 0.0, 1.0);
        let lcp = StokesVec::new(1.0, 0.0, 0.0, -1.0);
        let c_rcp = mantis_shrimp_circular_analyzer(rcp, 0.0, FRAC_PI_4, FRAC_PI_2, f64::INFINITY);
        let c_lcp = mantis_shrimp_circular_analyzer(lcp, 0.0, FRAC_PI_4, FRAC_PI_2, f64::INFINITY);
        assert!((c_rcp - 1.0).abs() < 1e-12);
        assert!(c_lcp.abs() < 1e-12);
    }

    #[test]
    fn frontend_a_3d_eyes_match_benchmarks_and_accommodation() {
        // 1. Liou-Brennan 3D matches 2D reference kernel to machine precision
        let lb3 = LiouBrennan3DEye::default();
        let r3 = lb3
            .trace_ray(OpticalRay3::new([0.0, 0.1, -5.0], [0.0, 0.0, 1.0]), 555.0)
            .unwrap();
        let r2 = trace_liou_brennan_ray(0.1, 0.0, 555.0, -5.0).unwrap();
        assert!((r3.z_focus_mm - r2.z_focus_mm).abs() < 1e-9);

        // 2. Thibos 1992 total LCA across 400-700 nm is ~2.10 D
        let lca = thibos_1992_lca_diopters(700.0) - thibos_1992_lca_diopters(400.0);
        assert!((lca - 2.10).abs() < 0.05);

        // 3. Navarro accommodation shortens focus in youth (age 25), clamped by Hofstetter presbyopia at age 65
        let pupil = ApertureMask::Circular {
            radius_mm: 2.0,
            nasal_decentration_mm: 0.0,
        };
        let nav_relaxed = NavarroAccommodatingEye::new(0.0, 25.0, pupil);
        let nav_near_young = NavarroAccommodatingEye::new(8.0, 25.0, pupil);
        let nav_near_old = NavarroAccommodatingEye::new(8.0, 65.0, pupil);
        assert!((nav_near_young.realized_accommodation_d - 8.0).abs() < 1e-9);
        assert!(nav_near_old.realized_accommodation_d < 0.1);
        let f_rel = nav_relaxed
            .trace_ray(OpticalRay3::new([0.0, 0.1, -5.0], [0.0, 0.0, 1.0]), 589.3)
            .unwrap();
        let f_near = nav_near_young
            .trace_ray(OpticalRay3::new([0.0, 0.1, -5.0], [0.0, 0.0, 1.0]), 589.3)
            .unwrap();
        assert!(f_near.z_focus_mm < f_rel.z_focus_mm - 1.5);

        // 4. Atchison 2006 toric GRIN & Gullstrand Exact focus cleanly near axial length
        let atch = Atchison2006Eye::default()
            .trace_ray(OpticalRay3::new([0.1, 0.1, -5.0], [0.0, 0.0, 1.0]), 555.0)
            .unwrap();
        assert!((atch.z_focus_mm - 23.58).abs() < 0.6);
        let gull = GullstrandExactEye::default()
            .trace_ray(OpticalRay3::new([0.0, 0.1, -5.0], [0.0, 0.0, 1.0]))
            .unwrap();
        assert!((gull.z_focus_mm - 24.38).abs() < 0.6);
    }

    #[test]
    fn frontend_b_aquatic_multifocal_and_anableps() {
        // 3D Matthiessen matches 2D reference kernel
        let m3 = Matthiessen3DEye::default()
            .trace_ray(OpticalRay3::new([0.0, 0.05, -2.0], [0.0, 0.0, 1.0]))
            .unwrap();
        assert!((m3.matthiessen_ratio - 2.558).abs() < 0.01);

        // Vertical slit preserves all 3 concentric multifocal zones; small circular stop masks outer zones!
        let mf = MultifocalLensModel::feline_three_zone();
        let slit = ApertureMask::VerticalSlit {
            half_width_mm: 0.4,
            half_height_mm: 5.8,
        };
        let small_circ = ApertureMask::Circular {
            radius_mm: 2.0,
            nasal_decentration_mm: 0.0,
        };
        assert_eq!(mf.active_zones_through_aperture(slit), 3);
        assert_eq!(mf.active_zones_through_aperture(small_circ), 1);

        // Anableps dual-zone air & water focal lengths both land cleanly near ~3 mm retinas
        let anab = AnablepsDualZoneEye::default();
        let f_air = anab.zone_focal_length_mm(AnablepsZone::AerialToVentralRetina);
        let f_wat = anab.zone_focal_length_mm(AnablepsZone::AquaticToDorsalRetina);
        assert!((f_air - f_wat).abs() < 0.5);
        assert!(f_air > 2.0 && f_air < 5.0);
    }

    #[test]
    fn frontend_c_compound_eyes_and_superposition_gain() {
        let bee = CompoundEyeModel::honeybee();
        let fly = CompoundEyeModel::fruit_fly();
        let moth = CompoundEyeModel::hawkmoth();
        let lobster = CompoundEyeModel::lobster();

        assert!(bee.nyquist_cpd(true) > 0.3 && bee.nyquist_cpd(true) < 0.5);
        assert!(fly.effective_sensitivity_um2_sr() > bee.effective_sensitivity_um2_sr());
        assert!(moth.effective_sensitivity_um2_sr() > 50.0 * bee.effective_sensitivity_um2_sr());
        assert!(lobster.effective_sensitivity_um2_sr() > 20.0 * bee.effective_sensitivity_um2_sr());

        let lattice = bee.build_hemisphere_lattice(200, 500.0, true);
        assert_eq!(lattice.len(), 200);
        assert!(lattice
            .iter()
            .any(|o| matches!(o.zone, OmmatidiumZone::MidbandSpectralRow(_))));
        assert!(lattice
            .iter()
            .any(|o| matches!(o.zone, OmmatidiumZone::MidbandPolarizationRow(_))));
    }

    #[test]
    fn frontend_d_scallop_bragg_spookfish_and_spider_defocus() {
        // Scallop Bragg stack peaks near 500 nm (>0.99) and drops off-band (700 nm)
        let scallop = ScallopBraggMirrorEye::default();
        let r500 = scallop.bragg_reflectance(500.0);
        let r700 = scallop.bragg_reflectance(700.0);
        assert!(r500 > 0.99);
        assert!(r700 < 0.50);
        let tr = scallop
            .trace_ray(OpticalRay3::new([0.0, 0.05, 0.0], [0.0, 0.0, 1.0]), 500.0)
            .unwrap();
        assert!((tr.z_focus_mm - 0.50).abs() < 0.02);

        // Spookfish routes upward rays to dorsal refractive tube, downward to ventral mirror
        let spook = SpookfishHybridEye::default();
        assert_eq!(
            spook.classify_world_direction([0.0, 0.8, -0.6]),
            SpookfishLobe::DorsalTubularRefractive
        );
        assert_eq!(
            spook.classify_world_direction([0.0, -0.8, -0.6]),
            SpookfishLobe::VentralDiverticularMirror
        );

        // Jumping spider depth-from-defocus cue shifts monotonically with object distance
        let spider = JumpingSpiderTelephotoEye::default();
        let far = spider.evaluate_tiered_defocus(f64::INFINITY, 0.05, 532.0).unwrap();
        let near = spider.evaluate_tiered_defocus(15.0, 0.05, 532.0).unwrap();
        assert!(near.z_focus_mm > far.z_focus_mm);
    }

    #[test]
    fn wavefront_fft_psf_strehl_cutoff_and_cie_glare_2d() {
        // Diffraction cutoff at D = 3 mm, 555 nm -> 94.34 cpd
        let fc = incoherent_diffraction_cutoff_cpd(3.0, 555.0);
        assert!((fc - 94.34).abs() < 0.2);

        let pupil = ApertureMask::Circular {
            radius_mm: 1.5,
            nasal_decentration_mm: 0.0,
        };
        let psf_ideal = compute_wavefront_psf(
            pupil,
            ZernikeWavefront::diffraction_limited(),
            555.0,
            0.05,
            64,
            12.0,
        );
        let psf_aber = compute_wavefront_psf(
            pupil,
            ZernikeWavefront::human_population_mean(1.5, 1.0),
            555.0,
            0.05,
            64,
            12.0,
        );
        assert!((psf_ideal.strehl_ratio - 1.0).abs() < 1e-6);
        assert!(psf_aber.strehl_ratio < 0.85);
        let sum_p: f64 = psf_aber.psf.iter().sum();
        assert!((sum_p - 1.0).abs() < 1e-9);

        // CIE 146:2002 2D FFT glare conserves total image energy & rises sharply with age 25 -> 75
        let n = 32usize;
        let mut img = vec![0.0_f64; n * n];
        img[(n / 2) * n + (n / 2)] = 1000.0; // HDR point source
        let out25 = apply_cie_glare_2d(
            &img,
            n,
            CieGlareConfig {
                age_years: 25.0,
                ..CieGlareConfig::default()
            },
        );
        let out75 = apply_cie_glare_2d(
            &img,
            n,
            CieGlareConfig {
                age_years: 75.0,
                ..CieGlareConfig::default()
            },
        );
        let sum25: f64 = out25.iter().sum();
        let sum75: f64 = out75.iter().sum();
        assert!((sum25 - 1000.0).abs() < 1e-6);
        assert!((sum75 - 1000.0).abs() < 1e-6);
        // Far off-axis pixel (10 deg away) receives >2.4x higher veiling glare at age 75 vs 25
        let far_idx = (n / 2) * n + (n / 2 + 8);
        assert!(out75[far_idx] / out25[far_idx] > 2.4);
    }
}

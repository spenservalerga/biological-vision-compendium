//! Atmospheric Rayleigh sky polarization and Jerlov underwater radiative transfer
//! (downwelling attenuation, Snell's window, TIR polarization, Duntley contrast, Petzold scattering).

use crate::material::{fresnel_reflection_mueller, fresnel_transmission_mueller, snells_window_critical_angle_rad};
use crate::math::Vec3;
use crate::spectral::{
    daylight_d65_photon_spectrum, interp_edge_clamped, PolarizedPhotonSample, SpectralGrid,
};
use bio_optics::StokesVec;
use serde::{Deserialize, Serialize};

// ---------------------------------------------------------------------------
// 1. Atmospheric Rayleigh Sky & Celestial Polarization Compass
// ---------------------------------------------------------------------------

/// Single-scattering Rayleigh sky model with celestial polarization pattern (`300-750 nm`).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct RayleighSky {
    /// Unit vector pointing toward the sun (`+y` is zenith).
    pub sun_dir: Vec3,
    /// Maximum sky degree of linear polarization at 90 deg from the sun (clear air: 0.60-0.85).
    pub max_dolp: f64,
    /// Zenith photon radiance scale relative to a reference daylight luminance [cd/m^2].
    pub zenith_luminance_cd_m2: f64,
    /// Reference daylight photon spectrum at zenith.
    pub base_daylight: crate::spectral::PhotonSpectrum,
}

impl RayleighSky {
    pub fn clear_day(sun_elevation_deg: f64, sun_azimuth_deg: f64, max_dolp: f64) -> Self {
        let el = sun_elevation_deg.to_radians();
        let az = sun_azimuth_deg.to_radians();
        let sun_dir = Vec3::new(el.cos() * az.sin(), el.sin(), el.cos() * az.cos()).normalized();
        let grid = SpectralGrid::default_bio_5nm();
        let base_daylight = daylight_d65_photon_spectrum(&grid, 5000.0);
        Self {
            sun_dir,
            max_dolp: max_dolp.clamp(0.0, 1.0),
            zenith_luminance_cd_m2: 5000.0,
            base_daylight,
        }
    }

    /// Rayleigh degree of linear polarization at scattering angle `gamma_rad` between view & sun.
    pub fn dolp_at_scattering_angle(&self, gamma_rad: f64) -> f64 {
        let s = gamma_rad.sin();
        let c = gamma_rad.cos();
        self.max_dolp * (s * s) / (1.0 + c * c)
    }

    /// Evaluate polarized sky photon radiance along unit look direction `view_dir` (`view_dir.y >= 0`).
    ///
    /// The returned `PolarizedPhotonSample` uses `ref_axis` perpendicular to the sun-view scattering
    /// plane, so `Q = +I * DoLP` (purely perpendicular e-vector as in natural Rayleigh skylight).
    pub fn evaluate(&self, view_dir: Vec3, wavelength_nm: f64) -> PolarizedPhotonSample {
        let k = view_dir.normalized();
        let cos_gamma = k.dot(self.sun_dir).clamp(-1.0, 1.0);
        let gamma = cos_gamma.acos();

        // Rayleigh phase function (3/4)*(1 + cos^2 gamma) and lambda^-4 sky bluing normalized at 550 nm
        let phase = 0.75 * (1.0 + cos_gamma * cos_gamma);
        let rayleigh_spectral = (550.0 / wavelength_nm.max(300.0)).powi(4).min(12.0);
        // Horizon brightening via airmass factor (clamped near horizon)
        let airmass_boost = 1.0 + 0.6 * (1.0 - k.y.clamp(0.0, 1.0));
        let base_q = self.base_daylight.eval(wavelength_nm);
        // Normalize so sky intensity stays physically plausible in daylight
        let intensity = (base_q * 0.25 * phase * rayleigh_spectral.powf(0.45) * airmass_boost).max(0.0);

        let dolp = self.dolp_at_scattering_angle(gamma);
        // E-vector perpendicular to the sun-view scattering plane
        let perp = k.cross(self.sun_dir);
        let ref_axis = if perp.length_sq() > 1e-12 {
            perp.normalized()
        } else {
            k.orthonormal_basis().0
        };

        PolarizedPhotonSample {
            wavelength_nm,
            stokes: StokesVec::new(intensity, intensity * dolp, 0.0, 0.0),
            ref_axis,
        }
    }
}

// ---------------------------------------------------------------------------
// 2. Jerlov Water Types & Underwater Radiative Transfer
// ---------------------------------------------------------------------------

/// Standard Jerlov (1976) optical water classifications (5 oceanic + 5 coastal types).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum JerlovWaterType {
    OceanicI,
    OceanicIA,
    OceanicIB,
    OceanicII,
    OceanicIII,
    Coastal1C,
    Coastal3C,
    Coastal5C,
    Coastal7C,
    Coastal9C,
}

const JERLOV_WAVELENGTHS_NM: [f64; 10] = [
    310.0, 350.0, 375.0, 400.0, 450.0, 475.0, 500.0, 550.0, 650.0, 700.0,
];

impl JerlovWaterType {
    /// Tabulated diffuse downwelling attenuation coefficient `K_d(lambda)` `[m^-1]`
    /// grounded in Jerlov (1976) / Mobley (1994) across `310-700 nm`.
    pub fn kd_per_m(self, wavelength_nm: f64) -> f64 {
        let table: [f64; 10] = match self {
            // Clear pelagic ocean: peak transmission near 475 nm (~0.018 m^-1), strong red absorption (~0.35 m^-1)
            JerlovWaterType::OceanicI => [0.15, 0.062, 0.038, 0.028, 0.019, 0.018, 0.027, 0.063, 0.350, 0.650],
            JerlovWaterType::OceanicIA => [0.18, 0.078, 0.052, 0.038, 0.026, 0.025, 0.032, 0.067, 0.355, 0.655],
            JerlovWaterType::OceanicIB => [0.22, 0.100, 0.066, 0.051, 0.036, 0.033, 0.042, 0.072, 0.360, 0.660],
            JerlovWaterType::OceanicII => [0.37, 0.175, 0.122, 0.096, 0.068, 0.062, 0.070, 0.089, 0.375, 0.675],
            JerlovWaterType::OceanicIII => [0.65, 0.320, 0.220, 0.185, 0.135, 0.116, 0.115, 0.120, 0.400, 0.700],
            // Coastal CDOM/chlorophyll waters: transmission peak shifts toward green-yellow (525-575 nm)
            JerlovWaterType::Coastal1C => [1.20, 0.70, 0.47, 0.36, 0.25, 0.21, 0.18, 0.14, 0.42, 0.72],
            JerlovWaterType::Coastal3C => [1.80, 1.10, 0.78, 0.58, 0.39, 0.33, 0.27, 0.19, 0.46, 0.76],
            JerlovWaterType::Coastal5C => [2.60, 1.60, 1.15, 0.88, 0.56, 0.47, 0.36, 0.25, 0.52, 0.82],
            JerlovWaterType::Coastal7C => [3.60, 2.30, 1.70, 1.30, 0.89, 0.72, 0.55, 0.38, 0.63, 0.92],
            JerlovWaterType::Coastal9C => [5.00, 3.30, 2.50, 1.95, 1.35, 1.10, 0.84, 0.56, 0.78, 1.08],
        };
        interp_edge_clamped(&JERLOV_WAVELENGTHS_NM, &table, wavelength_nm)
    }

    /// Approximate total beam attenuation `c(lambda) = a(lambda) + b(lambda)` `[m^-1]`.
    pub fn beam_attenuation_c_per_m(self, wavelength_nm: f64) -> f64 {
        let scatter_ratio = match self {
            JerlovWaterType::OceanicI => 1.35,
            JerlovWaterType::OceanicIA => 1.50,
            JerlovWaterType::OceanicIB => 1.70,
            JerlovWaterType::OceanicII => 2.00,
            JerlovWaterType::OceanicIII => 2.30,
            JerlovWaterType::Coastal1C => 2.60,
            JerlovWaterType::Coastal3C => 3.00,
            JerlovWaterType::Coastal5C => 3.40,
            JerlovWaterType::Coastal7C => 3.80,
            JerlovWaterType::Coastal9C => 4.20,
        };
        self.kd_per_m(wavelength_nm) * scatter_ratio
    }

    /// Typical horizontal underwater background polarization DoLP (clear pelagic ~0.35-0.45, turbid coastal lower).
    pub fn background_horizontal_dolp(self) -> f64 {
        match self {
            JerlovWaterType::OceanicI => 0.45,
            JerlovWaterType::OceanicIA => 0.40,
            JerlovWaterType::OceanicIB => 0.35,
            JerlovWaterType::OceanicII => 0.30,
            JerlovWaterType::OceanicIII => 0.24,
            JerlovWaterType::Coastal1C => 0.20,
            JerlovWaterType::Coastal3C => 0.16,
            JerlovWaterType::Coastal5C => 0.12,
            JerlovWaterType::Coastal7C => 0.08,
            JerlovWaterType::Coastal9C => 0.05,
        }
    }
}

/// Complete underwater participating medium supporting Beer-Lambert depth filtering,
/// Snell's window refraction/TIR, Duntley contrast decay, and Petzold-like forward scattering.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct UnderwaterMedium {
    pub water_type: JerlovWaterType,
    pub n_water: f64,
    pub n_air: f64,
    /// Depth of the observer below the water surface `[m]` (`>= 0`).
    pub observer_depth_m: f64,
    /// Overhead sky lighting above the surface.
    pub sky: RayleighSky,
}

impl UnderwaterMedium {
    pub fn new(water_type: JerlovWaterType, observer_depth_m: f64, sky: RayleighSky) -> Self {
        Self {
            water_type,
            n_water: 1.333,
            n_air: 1.0,
            observer_depth_m: observer_depth_m.max(0.0),
            sky,
        }
    }

    /// Exact Snell's window critical half-angle `theta_c = asin(n_air / n_water)` (~48.6 deg).
    pub fn snells_window_half_angle_rad(&self) -> f64 {
        snells_window_critical_angle_rad(self.n_air, self.n_water)
    }

    /// Downwelling Beer-Lambert transmittance at depth `depth_m`: `exp(-K_d(lambda) * depth_m)`.
    pub fn downwelling_transmittance(&self, depth_m: f64, wavelength_nm: f64) -> f64 {
        (-self.water_type.kd_per_m(wavelength_nm) * depth_m.max(0.0)).exp()
    }

    /// Duntley's radiance transfer equation along a path of length `distance_m` at zenith angle `look_zenith_rad`:
    /// `L(d) = L_0 * exp(-c_eff * d) + L_b * (1 - exp(-c_eff * d))`
    /// where `c_eff = c(lambda) - K_d(lambda) * cos(theta)` (clamped >= 0).
    pub fn duntley_radiance(
        &self,
        l0: f64,
        l_bg: f64,
        distance_m: f64,
        look_zenith_rad: f64,
        wavelength_nm: f64,
    ) -> f64 {
        let c = self.water_type.beam_attenuation_c_per_m(wavelength_nm);
        let kd = self.water_type.kd_per_m(wavelength_nm);
        let c_eff = (c - kd * look_zenith_rad.cos()).max(0.0);
        let t = (-c_eff * distance_m.max(0.0)).exp();
        l0 * t + l_bg * (1.0 - t)
    }

    /// Duntley horizontal Weber contrast decay `C(d) = C_0 * exp(-c(lambda) * d)`.
    pub fn duntley_horizontal_contrast(&self, c0: f64, distance_m: f64, wavelength_nm: f64) -> f64 {
        let c = self.water_type.beam_attenuation_c_per_m(wavelength_nm);
        c0 * (-c * distance_m.max(0.0)).exp()
    }

    /// Two-term Henyey-Greenstein approximation to Petzold marine particulate phase function
    /// (strongly forward-peaked `g1 ~ 0.92`, slight backscatter lobe `g2 ~ -0.45`).
    pub fn petzold_phase_function(cos_theta: f64) -> f64 {
        let hg = |g: f64, mu: f64| {
            let denom = (1.0 + g * g - 2.0 * g * mu).max(1e-9);
            (1.0 - g * g) / (4.0 * std::f64::consts::PI * denom * denom.sqrt())
        };
        0.96 * hg(0.92, cos_theta) + 0.04 * hg(-0.45, cos_theta)
    }

    /// Background horizontal underwater space-light (partially horizontally polarized).
    pub fn background_spacelight(&self, view_dir: Vec3, wavelength_nm: f64) -> PolarizedPhotonSample {
        let k = view_dir.normalized();
        let downwelling = self.sky.evaluate(Vec3::Y, wavelength_nm).stokes.s[0]
            * self.downwelling_transmittance(self.observer_depth_m, wavelength_nm);
        // Space-light is roughly 8-15% of downwelling irradiance depending on look elevation
        let elev_factor = 0.08 + 0.07 * (0.5 * (k.y + 1.0));
        let intensity = downwelling * elev_factor;
        // Horizontal polarization axis perpendicular to zenith & look direction
        let horiz = Vec3::Y.cross(k);
        let ref_axis = if horiz.length_sq() > 1e-12 {
            horiz.normalized()
        } else {
            Vec3::X
        };
        let dolp = self.water_type.background_horizontal_dolp() * (1.0 - k.y * k.y).max(0.0);
        PolarizedPhotonSample {
            wavelength_nm,
            stokes: StokesVec::new(intensity, intensity * dolp, 0.0, 0.0),
            ref_axis,
        }
    }

    /// Trace an upward-looking ray from underwater through the flat air-water interface (`+y` is up).
    ///
    /// - Inside Snell's window (`theta < theta_c`): refracts into the sky and applies Fresnel transmission Mueller matrix + Beer-Lambert path attenuation.
    /// - Outside Snell's window (`theta >= theta_c`): undergoes **total internal reflection (TIR)**, applying the exact TIR Fresnel phase-retarding Mueller matrix to oblique underwater light (producing circular/elliptical polarization `S3 != 0`).
    pub fn evaluate_upward_water_surface(
        &self,
        view_dir: Vec3,
        wavelength_nm: f64,
    ) -> (bool, PolarizedPhotonSample) {
        let k = view_dir.normalized();
        let cos_i = k.y.clamp(0.0, 1.0);
        let theta_i = cos_i.acos();
        let theta_c = self.snells_window_half_angle_rad();
        let path_len = if cos_i > 1e-4 {
            self.observer_depth_m / cos_i
        } else {
            self.observer_depth_m * 1e4
        };
        let atten = (-self.water_type.kd_per_m(wavelength_nm) * path_len).exp();

        // Reference axis s = perpendicular to plane of incidence (horizontal)
        let s_axis = Vec3::Y.cross(k);
        let s_axis = if s_axis.length_sq() > 1e-12 {
            s_axis.normalized()
        } else {
            Vec3::X
        };

        if theta_i < theta_c {
            // Inside Snell's window: refract into air
            let sin_i = (1.0 - cos_i * cos_i).max(0.0).sqrt();
            let sin_air = (self.n_water / self.n_air) * sin_i;
            let cos_air = (1.0 - sin_air * sin_air).max(0.0).sqrt();
            let horiz_dir = Vec3::new(k.x, 0.0, k.z);
            let h_unit = if horiz_dir.length_sq() > 1e-12 {
                horiz_dir.normalized()
            } else {
                Vec3::Z
            };
            let sky_dir = (h_unit * sin_air + Vec3::Y * cos_air).normalized();
            let sky_sample = self.sky.evaluate(sky_dir, wavelength_nm);
            let sky_in_s = sky_sample.in_reference_frame(sky_dir, s_axis);
            let m_t = fresnel_transmission_mueller(cos_air, self.n_air, self.n_water);
            let transmitted = m_t.mul_vec(sky_in_s.stokes);
            let scaled = StokesVec::new(
                transmitted.s[0] * atten,
                transmitted.s[1] * atten,
                transmitted.s[2] * atten,
                transmitted.s[3] * atten,
            );
            (
                true,
                PolarizedPhotonSample {
                    wavelength_nm,
                    stokes: scaled,
                    ref_axis: s_axis,
                },
            )
        } else {
            // Outside Snell's window: Total Internal Reflection off underside of water surface.
            // Oblique upwelling light (modeled with +45 deg linear component) acquires circular polarization via TIR phase shift.
            let refl_dir = Vec3::new(k.x, -k.y, k.z).normalized();
            let bg = self.background_spacelight(refl_dir, wavelength_nm);
            // Represent oblique scattered underwater light with small U component before TIR
            let oblique_in = StokesVec::new(
                bg.stokes.s[0],
                bg.stokes.s[1] * 0.7,
                bg.stokes.s[0] * self.water_type.background_horizontal_dolp() * 0.5,
                0.0,
            );
            let m_tir = fresnel_reflection_mueller(cos_i, self.n_water, self.n_air);
            let reflected = m_tir.mul_vec(oblique_in);
            let scaled = StokesVec::new(
                reflected.s[0] * atten,
                reflected.s[1] * atten,
                reflected.s[2] * atten,
                reflected.s[3] * atten,
            );
            (
                false,
                PolarizedPhotonSample {
                    wavelength_nm,
                    stokes: scaled,
                    ref_axis: s_axis,
                },
            )
        }
    }
}

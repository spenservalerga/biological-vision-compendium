//! Polarimetric Fresnel Mueller matrices and spectral biological surface materials.

use crate::math::Vec3;
use crate::spectral::{PhotonSpectrum, SpectralCurve};
use bio_optics::{MuellerMatrix, StokesVec};
use serde::{Deserialize, Serialize};

/// Exact Brewster's angle `atan(n2 / n1)` `[rad]` at which dielectric reflection is 100% s-polarized.
pub fn brewster_angle_rad(n1: f64, n2: f64) -> f64 {
    (n2 / n1).atan()
}

/// Exact Snell's window / total-internal-reflection critical angle `asin(n_air / n_water)` `[rad]`.
pub fn snells_window_critical_angle_rad(n_air: f64, n_water: f64) -> f64 {
    assert!(n_air > 0.0 && n_water > n_air);
    (n_air / n_water).asin()
}

/// Exact 4x4 Fresnel dielectric **reflection** Mueller matrix in the plane-of-incidence `(s, p)` frame,
/// where `Q = +1` denotes `s`-polarization (perpendicular to the plane of incidence).
///
/// Handles both external/internal normal reflection (including Brewster's angle `R_p = 0 -> DoLP = 1`)
/// and **total internal reflection (TIR)** (`R_s = R_p = 1` with exact phase retardance `Delta`,
/// converting oblique linear polarization into circular/elliptical polarization `S3 != 0`).
pub fn fresnel_reflection_mueller(cos_theta_i: f64, n1: f64, n2: f64) -> MuellerMatrix {
    let ci = cos_theta_i.clamp(0.0, 1.0);
    let sin2_i = (1.0 - ci * ci).max(0.0);
    let eta = n1 / n2;
    let sin2_t = eta * eta * sin2_i;

    if sin2_t > 1.0 {
        // Total internal reflection (n1 > n2 and theta_i > theta_c): R_s = R_p = 1
        let n_rel = n2 / n1;
        let beta = (sin2_i - n_rel * n_rel).max(0.0).sqrt();
        // Fresnel rhomb phase difference Delta = phi_p - phi_s
        let delta = 2.0 * ((ci * beta) / sin2_i.max(1e-15)).atan();
        let cd = delta.cos();
        let sd = delta.sin();
        return MuellerMatrix {
            m: [
                [1.0, 0.0, 0.0, 0.0],
                [0.0, 1.0, 0.0, 0.0],
                [0.0, 0.0, cd, sd],
                [0.0, 0.0, -sd, cd],
            ],
        };
    }

    let ct = (1.0 - sin2_t).max(0.0).sqrt();
    let rs = (n1 * ci - n2 * ct) / (n1 * ci + n2 * ct).max(1e-15);
    let rp = (n2 * ci - n1 * ct) / (n2 * ci + n1 * ct).max(1e-15);
    let cap_rs = rs * rs;
    let cap_rp = rp * rp;
    let a = 0.5 * (cap_rs + cap_rp);
    let b = 0.5 * (cap_rs - cap_rp);
    let c = rs * rp; // = sqrt(R_s * R_p) * cos(Delta); sin(Delta) = 0 below TIR

    MuellerMatrix {
        m: [
            [a, b, 0.0, 0.0],
            [b, a, 0.0, 0.0],
            [0.0, 0.0, c, 0.0],
            [0.0, 0.0, 0.0, c],
        ],
    }
}

/// Exact 4x4 Fresnel dielectric **transmission** Mueller matrix in the `(s, p)` frame.
/// Conserves energy with `fresnel_reflection_mueller`: `R_s + T_s = 1`, `R_p + T_p = 1`.
pub fn fresnel_transmission_mueller(cos_theta_i: f64, n1: f64, n2: f64) -> MuellerMatrix {
    let ci = cos_theta_i.clamp(0.0, 1.0);
    let sin2_i = (1.0 - ci * ci).max(0.0);
    let eta = n1 / n2;
    let sin2_t = eta * eta * sin2_i;

    if sin2_t >= 1.0 {
        return MuellerMatrix { m: [[0.0; 4]; 4] };
    }

    let ct = (1.0 - sin2_t).max(0.0).sqrt();
    let rs = (n1 * ci - n2 * ct) / (n1 * ci + n2 * ct).max(1e-15);
    let rp = (n2 * ci - n1 * ct) / (n2 * ci + n1 * ct).max(1e-15);
    let ts = (1.0 - rs * rs).max(0.0);
    let tp = (1.0 - rp * rp).max(0.0);
    let a = 0.5 * (ts + tp);
    let b = 0.5 * (ts - tp);
    let c = (ts * tp).sqrt();

    MuellerMatrix {
        m: [
            [a, b, 0.0, 0.0],
            [b, a, 0.0, 0.0],
            [0.0, 0.0, c, 0.0],
            [0.0, 0.0, 0.0, c],
        ],
    }
}

/// Physical spectral & polarimetric surface materials.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub enum Material {
    /// Energy-conserving depolarizing Lambertian surface (`R(lambda) in [0, 1]`).
    Lambertian {
        name: String,
        reflectance: SpectralCurve,
    },
    /// Smooth dispersive dielectric interface (Cauchy `n(lambda_um) = ior_a + ior_b / lambda_um^2`).
    Dielectric {
        name: String,
        ior_a: f64,
        ior_b: f64,
        /// Optional dark diffuse under-layer reflectance (e.g., deep water body below surface).
        subsurface_reflectance: SpectralCurve,
    },
    /// Biological chiral helicoidal cuticle (e.g., mantis shrimp telson / scarab beetle)
    /// that reflects circularly polarized light (`handedness = +1.0` RCP, `-1.0` LCP).
    ChiralCircularReflector {
        name: String,
        reflectance: SpectralCurve,
        handedness: f64,
        docp: f64,
    },
    /// Self-luminous spectral emitter (calibration patch or bioluminescent target).
    Emissive {
        name: String,
        photon_radiance: PhotonSpectrum,
        /// Optional normalized polarization `(q/i, u/i, v/i)` with `q^2 + u^2 + v^2 <= 1`.
        polarization: [f64; 3],
    },
    /// Procedural radial Siemens star target (achromatic high-contrast spokes).
    SiemensStar {
        spokes: u32,
        reflectance_high: f64,
        reflectance_low: f64,
    },
    /// Procedural USAF-1951 3-bar resolution target.
    Usaf1951Target {
        reflectance_high: f64,
        reflectance_low: f64,
    },
    /// Biological flower with uniform human-visible yellow reflectance (`500-700 nm`)
    /// and a sharp UV-A absorbing nectar-guide bullseye (`320-380 nm`) invisible to humans.
    UvNectarGuideFlower {
        bullseye_radius_uv: f64,
        outer_petal: SpectralCurve,
        inner_bullseye: SpectralCurve,
    },
    /// Smooth procedural 3D spectral material blending two physical `SpectralCurve`s
    /// in world coordinates `(x, y, z)` (never RGB) with optional dielectric specular sheen.
    ProceduralSurface {
        name: String,
        primary: SpectralCurve,
        secondary: SpectralCurve,
        pattern: SurfacePattern,
        /// Optional glossy dielectric sheen strength in `[0, 1]`.
        specularity: f64,
    },
    /// Rippled dielectric water surface with analytical multi-wave normal perturbation
    /// and exact Stokes-Mueller Fresnel reflection + 1-bounce 3D reflections.
    RippledWater {
        name: String,
        ior_a: f64,
        ior_b: f64,
        subsurface_reflectance: SpectralCurve,
        ripple_amplitude: f64,
        ripple_freq: f64,
    },
}

/// Procedural 3D world-space blending patterns for spectral surfaces.
#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub enum SurfacePattern {
    /// Organic meadow grass / clover variation across `(x, z)`.
    MeadowGrass,
    /// Two-lane night road asphalt (`primary`) with dashed centerline & edge markings (`secondary`).
    AsphaltRoad,
    /// Rippled marine seabed sand with subtle sunlight caustic bands across `(x, z)`.
    SeabedSand,
    /// Mountain rock (`primary`) transitioning to snow-capped peaks (`secondary`) above `y > snow_y`.
    SnowMountain { snow_y: f64 },
    /// Dappled 3D tree canopy foliage variation.
    TreeFoliage,
    /// Glossy vehicle body paint (`specularity` drives specular highlight).
    GlossyPaint,
}

impl SurfacePattern {
    /// Evaluate spectral blend factor `t in [0, 1]` (`0 = primary`, `1 = secondary`) at world point `p`.
    pub fn blend_at(self, p: Vec3, normal: Vec3) -> f64 {
        match self {
            SurfacePattern::MeadowGrass => {
                let n1 = (p.x * 3.1).sin() * (p.z * 2.7).cos();
                let n2 = ((p.x * 7.3 + p.z * 5.9).sin() * 0.5 + 0.5) * 0.45;
                let n3 = ((p.x * 19.0).sin() * (p.z * 17.0).sin()) * 0.2;
                (0.45 + 0.30 * n1 + n2 + n3).clamp(0.0, 1.0)
            }
            SurfacePattern::AsphaltRoad => {
                // Dashed yellow/white centerline near x = 0, solid shoulder stripes at |x| ~ 2.7 m
                let in_center_dash =
                    p.x.abs() < 0.08 && ((p.z * 0.45).rem_euclid(1.0) < 0.48);
                let in_edge_line = (p.x.abs() - 2.65).abs() < 0.09;
                if in_center_dash || in_edge_line {
                    1.0
                } else {
                    // Subtle asphalt aggregate micro-grain
                    let grain = 0.08 * ((p.x * 23.0).sin() * (p.z * 29.0).cos());
                    grain.clamp(0.0, 0.12)
                }
            }
            SurfacePattern::SeabedSand => {
                // Sand ripples + shimmering underwater light caustic web
                let ripple = 0.5 + 0.5 * (p.z * 4.5 + (p.x * 1.4).sin() * 1.2).sin();
                let caustic = ((p.x * 3.8 + p.z * 2.9).sin() * (p.x * 2.7 - p.z * 4.1).cos())
                    .abs()
                    .powf(2.5);
                (0.25 * ripple + 0.75 * caustic).clamp(0.0, 1.0)
            }
            SurfacePattern::SnowMountain { snow_y } => {
                let noise = 0.55 * (p.x * 0.35).sin() + 0.35 * (p.z * 0.25).cos();
                let slope_bonus = (normal.y - 0.55).max(0.0) * 1.8;
                let h = (p.y + noise + slope_bonus - snow_y) / 1.4;
                (1.0 / (1.0 + (-h * 2.5).exp())).clamp(0.0, 1.0)
            }
            SurfacePattern::TreeFoliage => {
                let dapple =
                    0.5 + 0.3 * (p.x * 6.5 + p.y * 5.2).sin() + 0.2 * (p.z * 7.1 - p.y * 4.3).cos();
                dapple.clamp(0.0, 1.0)
            }
            SurfacePattern::GlossyPaint => 0.0,
        }
    }
}

impl Material {
    /// Evaluate Cauchy refractive index at `wavelength_nm` for dielectric interfaces.
    pub fn dielectric_ior(ior_a: f64, ior_b: f64, wavelength_nm: f64) -> f64 {
        let lam_um = wavelength_nm * 1e-3;
        ior_a + ior_b / (lam_um * lam_um)
    }

    /// Evaluate diffuse spectral reflectance in `[0, 1]` at surface UV `(u, v) in [0, 1]^2`.
    pub fn diffuse_reflectance(&self, wavelength_nm: f64, uv: (f64, f64)) -> f64 {
        match self {
            Material::Lambertian { reflectance, .. } => reflectance.eval(wavelength_nm),
            Material::Dielectric {
                subsurface_reflectance,
                ..
            } => subsurface_reflectance.eval(wavelength_nm),
            Material::ChiralCircularReflector { reflectance, .. } => reflectance.eval(wavelength_nm),
            Material::Emissive { .. } => 0.0,
            Material::SiemensStar {
                spokes,
                reflectance_high,
                reflectance_low,
            } => {
                let dx = uv.0 - 0.5;
                let dy = uv.1 - 0.5;
                let angle = dy.atan2(dx);
                let val = ((*spokes as f64) * angle).cos();
                if val >= 0.0 {
                    *reflectance_high
                } else {
                    *reflectance_low
                }
            }
            Material::Usaf1951Target {
                reflectance_high,
                reflectance_low,
            } => {
                // Multi-frequency 3-bar horizontal & vertical resolution groups across UV space
                let u = uv.0.clamp(0.0, 1.0);
                let v = uv.1.clamp(0.0, 1.0);
                let is_bar = if u < 0.5 && v < 0.5 {
                    // Group 0: coarse vertical 3-bar pattern
                    let phase = ((u - 0.1) * 20.0).floor() as i32;
                    (0.1..=0.35).contains(&u)
                        && (0.15..=0.40).contains(&v)
                        && (0..5).contains(&phase)
                        && phase % 2 == 0
                } else if u >= 0.5 && v < 0.5 {
                    // Group 1: medium horizontal 3-bar pattern
                    let phase = ((v - 0.12) * 40.0).floor() as i32;
                    (0.55..=0.85).contains(&u)
                        && (0.12..=0.245).contains(&v)
                        && (0..5).contains(&phase)
                        && phase % 2 == 0
                } else if u < 0.5 && v >= 0.5 {
                    // Group 2: fine vertical 3-bar pattern
                    let phase = ((u - 0.15) * 80.0).floor() as i32;
                    (0.15..=0.2125).contains(&u)
                        && (0.60..=0.85).contains(&v)
                        && (0..5).contains(&phase)
                        && phase % 2 == 0
                } else {
                    // Group 3: ultra-fine horizontal 3-bar pattern
                    let phase = ((v - 0.65) * 160.0).floor() as i32;
                    (0.60..=0.80).contains(&u)
                        && (0.65..=0.68125).contains(&v)
                        && (0..5).contains(&phase)
                        && phase % 2 == 0
                };
                if is_bar {
                    *reflectance_low
                } else {
                    *reflectance_high
                }
            }
            Material::UvNectarGuideFlower {
                bullseye_radius_uv,
                outer_petal,
                inner_bullseye,
            } => {
                let r = (uv.0 - 0.5).hypot(uv.1 - 0.5);
                if r <= *bullseye_radius_uv {
                    inner_bullseye.eval(wavelength_nm)
                } else {
                    outer_petal.eval(wavelength_nm)
                }
            }
            Material::ProceduralSurface { primary, .. } => primary.eval(wavelength_nm),
            Material::RippledWater {
                subsurface_reflectance,
                ..
            } => subsurface_reflectance.eval(wavelength_nm),
        }
    }

    /// Evaluate diffuse spectral reflectance at 3D world point `point`, surface normal `normal`, and `(u, v)`.
    pub fn diffuse_reflectance_3d(
        &self,
        wavelength_nm: f64,
        uv: (f64, f64),
        point: Vec3,
        normal: Vec3,
    ) -> f64 {
        match self {
            Material::ProceduralSurface {
                primary,
                secondary,
                pattern,
                ..
            } => {
                let t = pattern.blend_at(point, normal);
                let r0 = primary.eval(wavelength_nm);
                let r1 = secondary.eval(wavelength_nm);
                r0 * (1.0 - t) + r1 * t
            }
            _ => self.diffuse_reflectance(wavelength_nm, uv),
        }
    }

    /// Evaluate Stokes reflectance transformation for chiral circular reflectors.
    pub fn chiral_stokes_from_unpolarized(&self, incident_intensity: f64, wavelength_nm: f64) -> StokesVec {
        match self {
            Material::ChiralCircularReflector {
                reflectance,
                handedness,
                docp,
                ..
            } => {
                let r = reflectance.eval(wavelength_nm);
                let i_out = incident_intensity * r;
                let s3 = i_out * docp.clamp(0.0, 1.0) * handedness.signum();
                StokesVec::new(i_out, 0.0, 0.0, s3)
            }
            _ => StokesVec::unpolarized(incident_intensity * self.diffuse_reflectance(wavelength_nm, (0.5, 0.5))),
        }
    }
}

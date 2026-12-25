//! Front-End B: 3D Aquatic Spherical GRIN, Multifocal Chromatic, and *Anableps* Dual-Zone Optics.

use crate::aperture::ApertureMask;
use crate::camera_eye::{rk4_grin_step_3d, snell_3d, OpticalRay3};
use serde::{Deserialize, Serialize};

/// Result of tracing a 3D ray through a spherical aquatic GRIN lens.
#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub struct AquaticRayResult {
    pub exit_pos_mm: [f64; 3],
    pub exit_dir: [f64; 3],
    pub z_focus_from_center_mm: f64,
    pub matthiessen_ratio: f64,
    pub passed_pupil: bool,
}

/// 3D Matthiessen spherical aquatic GRIN lens (teleost fish, cephalopods, marine mammals)
/// supporting axial translation accommodation (`lens_shift_mm`) and quartic/sextic Jagger GRIN profiles.
#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub struct Matthiessen3DEye {
    pub radius_mm: f64,
    pub n_center: f64,
    pub n_edge: f64,
    pub n_water: f64,
    pub c2: f64,
    pub c4: f64,
    pub c6: f64,
    /// Axial lens translation `[mm]` driven by retractor lentis muscle (`< 0` pulls toward retina for far focus).
    pub lens_shift_mm: f64,
    pub aperture: ApertureMask,
}

impl Default for Matthiessen3DEye {
    fn default() -> Self {
        Self {
            radius_mm: 1.0,
            n_center: 1.51,
            n_edge: 1.38,
            n_water: 1.333,
            c2: -0.13,
            c4: 0.0,
            c6: 0.0,
            lens_shift_mm: 0.0,
            aperture: ApertureMask::Circular {
                radius_mm: 0.95,
                nasal_decentration_mm: 0.0,
            },
        }
    }
}

impl Matthiessen3DEye {
    /// Trace a 3D collimated or oblique ray through the spherical GRIN lens centered at `(0, 0, lens_shift_mm)`.
    pub fn trace_ray(&self, ray_in: OpticalRay3) -> Result<AquaticRayResult, String> {
        let center = [0.0, 0.0, self.lens_shift_mm];
        let oc = [
            ray_in.pos_mm[0] - center[0],
            ray_in.pos_mm[1] - center[1],
            ray_in.pos_mm[2] - center[2],
        ];
        let b = oc[0] * ray_in.dir[0] + oc[1] * ray_in.dir[1] + oc[2] * ray_in.dir[2];
        let c = oc[0] * oc[0] + oc[1] * oc[1] + oc[2] * oc[2] - self.radius_mm * self.radius_mm;
        let disc = b * b - c;
        if disc <= 0.0 {
            return Err("3D ray misses aquatic spherical lens".into());
        }
        let s_entry = -b - disc.sqrt();
        let p_entry = [
            ray_in.pos_mm[0] + s_entry * ray_in.dir[0],
            ray_in.pos_mm[1] + s_entry * ray_in.dir[1],
            ray_in.pos_mm[2] + s_entry * ray_in.dir[2],
        ];
        let passed_pupil = self.aperture.contains(p_entry[0], p_entry[1]);

        let r2_lens = self.radius_mm * self.radius_mm;
        let grad_sphere = |pp: [f64; 3]| {
            let rx = pp[0] - center[0];
            let ry = pp[1] - center[1];
            let rz = pp[2] - center[2];
            let r2 = rx * rx + ry * ry + rz * rz;
            let rho2 = r2 / r2_lens;
            let n = self.n_center + self.c2 * rho2 + self.c4 * rho2 * rho2 + self.c6 * rho2.powi(3);
            let dn_dr2 =
                (self.c2 + 2.0 * self.c4 * rho2 + 3.0 * self.c6 * rho2 * rho2) / r2_lens;
            (
                n.max(self.n_edge),
                [2.0 * rx * dn_dr2, 2.0 * ry * dn_dr2, 2.0 * rz * dn_dr2],
            )
        };

        let n_normal_in = [p_entry[0] - center[0], p_entry[1] - center[1], p_entry[2] - center[2]];
        let (n0, _) = grad_sphere(p_entry);
        let d0 = snell_3d(ray_in.dir, n_normal_in, self.n_water, n0);
        let mut p = p_entry;
        let mut t = [n0 * d0[0], n0 * d0[1], n0 * d0[2]];

        let dt = 0.02 * self.radius_mm;
        for _ in 0..500 {
            let (pn, tn) = rk4_grin_step_3d(p, t, dt, &grad_sphere);
            let dx = pn[0] - center[0];
            let dy = pn[1] - center[1];
            let dz = pn[2] - center[2];
            if dx * dx + dy * dy + dz * dz >= r2_lens && dz > 0.0 {
                let (mut lo, mut hi) = (0.0, dt);
                for _ in 0..28 {
                    let mid = 0.5 * (lo + hi);
                    let (pm, _) = rk4_grin_step_3d(p, t, mid, &grad_sphere);
                    let mx = pm[0] - center[0];
                    let my = pm[1] - center[1];
                    let mz = pm[2] - center[2];
                    if mx * mx + my * my + mz * mz >= r2_lens {
                        hi = mid;
                    } else {
                        lo = mid;
                    }
                }
                (p, t) = rk4_grin_step_3d(p, t, 0.5 * (lo + hi), &grad_sphere);
                break;
            }
            (p, t) = (pn, tn);
        }

        let (n_exit, _) = grad_sphere(p);
        let n_normal_out = [p[0] - center[0], p[1] - center[1], p[2] - center[2]];
        let d_exit = snell_3d(t, n_normal_out, n_exit, self.n_water);
        let z_rel = p[2] - center[2];
        let z_focus = if p[1].abs() >= p[0].abs() && d_exit[1].abs() > 1e-12 {
            z_rel - p[1] * (d_exit[2] / d_exit[1])
        } else if d_exit[0].abs() > 1e-12 {
            z_rel - p[0] * (d_exit[2] / d_exit[0])
        } else {
            f64::INFINITY
        };

        Ok(AquaticRayResult {
            exit_pos_mm: p,
            exit_dir: d_exit,
            z_focus_from_center_mm: z_focus,
            matthiessen_ratio: z_focus / self.radius_mm,
            passed_pupil,
        })
    }
}

// ---------------------------------------------------------------------------
// Multifocal Concentric Chromatic Lens (Kröger et al. 1999; Malmström & Kröger 2006)
// ---------------------------------------------------------------------------

/// Concentric annular refractive zone in a multifocal vertebrate lens.
#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub struct MultifocalZone {
    /// Normalized radial interval `[rho_min, rho_max]` (`0.0..=1.0`).
    pub rho_min: f64,
    pub rho_max: f64,
    /// Target wavelength `[nm]` brought into sharp focus by this annular ring.
    pub tuned_wavelength_nm: f64,
    /// Effective paraxial focal length `[mm]` of this zone at `555 nm`.
    pub base_focal_length_555_mm: f64,
}

/// Multifocal lens paired with a biological aperture (e.g., cat/gecko vertical slit vs circular stop)
/// demonstrating why slit pupils preserve chromatic multi-zone focus in bright light.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct MultifocalLensModel {
    pub lens_radius_mm: f64,
    pub retina_z_mm: f64,
    pub zones: Vec<MultifocalZone>,
}

impl MultifocalLensModel {
    /// Representative 3-zone multifocal lens (cat / teleost / gecko) tuned for blue (`450 nm`),
    /// green (`550 nm`), and red (`650 nm`) onto a common retinal plane (`12.5 mm`).
    pub fn feline_three_zone() -> Self {
        Self {
            lens_radius_mm: 6.0,
            retina_z_mm: 12.5,
            zones: vec![
                MultifocalZone {
                    rho_min: 0.0,
                    rho_max: 0.45,
                    tuned_wavelength_nm: 450.0,
                    base_focal_length_555_mm: 12.92, // Compensates shorter blue LCA focal length
                },
                MultifocalZone {
                    rho_min: 0.45,
                    rho_max: 0.75,
                    tuned_wavelength_nm: 550.0,
                    base_focal_length_555_mm: 12.50,
                },
                MultifocalZone {
                    rho_min: 0.75,
                    rho_max: 1.00,
                    tuned_wavelength_nm: 650.0,
                    base_focal_length_555_mm: 12.22, // Compensates longer red LCA focal length
                },
            ],
        }
    }

    /// Evaluate the chromatic defocus `[mm]` for a ray entering at normalized radius `rho` and `wavelength_nm`.
    pub fn zone_defocus_mm(&self, rho: f64, wavelength_nm: f64) -> f64 {
        let zone = self
            .zones
            .iter()
            .find(|z| rho >= z.rho_min && rho <= z.rho_max)
            .unwrap_or_else(|| self.zones.last().unwrap());
        // Chromatic focal shift relative to 555 nm (~0.0028 mm/nm for a 12.5 mm lens)
        let f_lam = zone.base_focal_length_555_mm + 0.0028 * (wavelength_nm - 555.0);
        f_lam - self.retina_z_mm
    }

    /// Count how many distinct chromatic focal zones remain uncovered by a given `ApertureMask`.
    pub fn active_zones_through_aperture(&self, aperture: ApertureMask) -> usize {
        self.zones
            .iter()
            .filter(|z| {
                let rho_mid = 0.5 * (z.rho_min + z.rho_max);
                let r_mm = rho_mid * self.lens_radius_mm;
                // Test cardinal & diagonal rays around the annular ring
                (0..16).any(|k| {
                    let ang = (k as f64) * std::f64::consts::TAU / 16.0;
                    aperture.contains(r_mm * ang.cos(), r_mm * ang.sin())
                })
            })
            .count()
    }
}

// ---------------------------------------------------------------------------
// Four-Eyed Fish (*Anableps anableps*) Dual-Zone Aerial/Aquatic Eye
// ---------------------------------------------------------------------------

/// Optical ray channel for *Anableps anableps* (simultaneous air & water vision).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum AnablepsZone {
    /// Upper pupil -> aerial world (cornea refracts in air + flatter lens axis -> ventral retina).
    AerialToVentralRetina,
    /// Lower pupil -> underwater world (cornea neutralized in water + steeper lens axis -> dorsal retina).
    AquaticToDorsalRetina,
}

/// *Anableps anableps* pyriform (egg-shaped) lens & split cornea focusing air and water simultaneously.
#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub struct AnablepsDualZoneEye {
    pub cornea_radius_mm: f64,
    pub lens_radius_aerial_mm: f64,
    pub lens_radius_aquatic_mm: f64,
    pub n_cornea: f64,
    pub n_lens_eff: f64,
    pub n_water: f64,
    pub ventral_retina_dist_mm: f64,
    pub dorsal_retina_dist_mm: f64,
}

impl Default for AnablepsDualZoneEye {
    fn default() -> Self {
        Self {
            cornea_radius_mm: 3.2,
            lens_radius_aerial_mm: 1.55,  // Flatter curvature for aerial rays (cornea already refracts!)
            lens_radius_aquatic_mm: 1.15, // Steeper curvature for underwater rays (cornea power ~0)
            n_cornea: 1.376,
            n_lens_eff: 1.50,
            n_water: 1.333,
            ventral_retina_dist_mm: 3.10,
            dorsal_retina_dist_mm: 2.95,
        }
    }
}

impl AnablepsDualZoneEye {
    /// Compute effective optical power `[diopters]` and back focal length `[mm]` for either zone.
    pub fn zone_focal_length_mm(&self, zone: AnablepsZone) -> f64 {
        let p_cornea_d = match zone {
            AnablepsZone::AerialToVentralRetina => {
                (self.n_cornea - 1.0) / (self.cornea_radius_mm * 1e-3)
            }
            AnablepsZone::AquaticToDorsalRetina => {
                (self.n_cornea - self.n_water) / (self.cornea_radius_mm * 1e-3)
            }
        };
        let r_lens_m = match zone {
            AnablepsZone::AerialToVentralRetina => self.lens_radius_aerial_mm * 1e-3,
            AnablepsZone::AquaticToDorsalRetina => self.lens_radius_aquatic_mm * 1e-3,
        };
        // Thick spherical-like lens effective power P_lens ≈ 2*(n_lens - n_water)/R * (1 / 0.88)
        let p_lens_d = 2.0 * (self.n_lens_eff - self.n_water) / r_lens_m * 1.14;
        let p_total = p_cornea_d + p_lens_d;
        // Posterior focal length in aqueous/vitreous medium f' = n_water / P_total [m -> mm]
        (self.n_water / p_total) * 1e3
    }
}

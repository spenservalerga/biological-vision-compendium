//! Front-End D: Catadioptric Bragg-Mirror & Exotic Telephoto Optics:
//! - Bay scallop (*Pecten*) concave quarter-wave guanine Bragg mirror + dual retina (Palmer et al. 2017)
//! - Brownsnout spookfish (*Dolichopteryx longipes*) hybrid refractive tubular + ventral mirror eye
//! - Jumping spider (*Hasarius adansoni* / *Portia*) Galilean telephoto + Nagata (2012) tiered depth-from-defocus.

use crate::camera_eye::{conic_sag_and_grad_3d, intersect_conic_3d, snell_3d, OpticalRay3};
use serde::{Deserialize, Serialize};
use std::f64::consts::PI;

// ---------------------------------------------------------------------------
// 1. Bay Scallop (*Pecten*) Quarter-Wave Guanine Multilayer Bragg Mirror Eye
// ---------------------------------------------------------------------------

/// Concave multilayer guanine Bragg mirror eye (*Pecten maximus* / *Argopecten*).
#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub struct ScallopBraggMirrorEye {
    /// Concave mirror radius of curvature `[mm]` (`R < 0`, center of curvature toward front `-z`).
    pub mirror_radius_mm: f64,
    /// Mirror vertex axial position `[mm]`.
    pub mirror_z_mm: f64,
    /// Distal retina axial plane `[mm]` (sharp focused image, OFF looming shadow detector).
    pub distal_retina_z_mm: f64,
    /// Proximal retina axial plane `[mm]` (wider-field slightly defocused luminance detector).
    pub proximal_retina_z_mm: f64,
    /// High-index guanine crystal layer refractive index (`~1.83`).
    pub n_guanine: f64,
    /// Low-index cytoplasm spacer refractive index (`~1.33`).
    pub n_cytoplasm: f64,
    /// Number of alternating quarter-wave high/low bilayers (typically `20-30`).
    pub num_bilayers: u32,
    /// Bragg design peak wavelength `[nm]` (`~500 nm` blue-green).
    pub peak_wavelength_nm: f64,
}

impl Default for ScallopBraggMirrorEye {
    fn default() -> Self {
        // Mirror at z = 1.0 mm with R = -1.0 mm -> focal point at z = 1.0 - 0.5 = 0.50 mm (distal retina)
        Self {
            mirror_radius_mm: -1.0,
            mirror_z_mm: 1.0,
            distal_retina_z_mm: 0.50,
            proximal_retina_z_mm: 0.72,
            n_guanine: 1.83,
            n_cytoplasm: 1.33,
            num_bilayers: 24,
            peak_wavelength_nm: 500.0,
        }
    }
}

/// Ray trace result through the scallop Bragg-mirror catadioptric eye.
#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub struct ScallopTraceResult {
    pub mirror_hit_mm: [f64; 3],
    pub distal_retina_hit_mm: [f64; 3],
    pub proximal_retina_hit_mm: [f64; 3],
    /// Spectral Bragg mirror reflectance `R(lambda)` in `[0, 1]`.
    pub bragg_reflectance: f64,
    /// Axial focus coordinate `z` along the backward-reflected ray.
    pub z_focus_mm: f64,
}

impl ScallopBraggMirrorEye {
    /// Compute exact normal-incidence transfer-matrix reflectance `R(lambda)` of an alternating
    /// quarter-wave dielectric Bragg stack (`N` bilayers of `n_H / n_L` tuned to `peak_wavelength_nm`).
    pub fn bragg_reflectance(&self, wavelength_nm: f64) -> f64 {
        let phase = 0.5 * PI * (self.peak_wavelength_nm / wavelength_nm.max(100.0));
        let cp = phase.cos();
        let sp = phase.sin();
        let nh = self.n_guanine;
        let nl = self.n_cytoplasm;

        // Characteristic matrix of a single (H, L) bilayer in 2x2 real-imaginary form:
        // M_layer = [[cos p, i sin p / n], [i n sin p, cos p]]
        // Product M_HL = M_H * M_L has real diagonal A, D and pure-imaginary off-diagonals i*B, i*C
        let a = cp * cp - (nl / nh) * sp * sp;
        let d = cp * cp - (nh / nl) * sp * sp;
        let b = cp * sp * (1.0 / nh + 1.0 / nl);
        let c = cp * sp * (nh + nl);

        // Raise 2x2 matrix [[a, i*b], [i*c, d]] to power N via repeated multiplication
        let mut m = (1.0, 0.0, 0.0, 1.0); // (m00_re, m01_im, m10_im, m11_re)
        for _ in 0..self.num_bilayers {
            let n00 = m.0 * a - m.1 * c;
            let n01 = m.0 * b + m.1 * d;
            let n10 = m.2 * a + m.3 * c;
            let n11 = -m.2 * b + m.3 * d;
            m = (n00, n01, n10, n11);
        }

        // Reflection coefficient between ambient n0 = n_cytoplasm and substrate ns = n_cytoplasm:
        // r = (n0*m00 + i*n0*ns*m01 - i*m10 - ns*m11) / (n0*m00 + i*n0*ns*m01 + i*m10 + ns*m11)
        let n0 = self.n_cytoplasm;
        let ns = self.n_cytoplasm;
        let num_re = n0 * m.0 - ns * m.3;
        let num_im = n0 * ns * m.1 - m.2;
        let den_re = n0 * m.0 + ns * m.3;
        let den_im = n0 * ns * m.1 + m.2;
        let num2 = num_re * num_re + num_im * num_im;
        let den2 = (den_re * den_re + den_im * den_im).max(1e-30);
        (num2 / den2).clamp(0.0, 1.0)
    }

    /// Trace an incoming ray (`+z`) onto the concave Bragg mirror, reflect backward (`-z`),
    /// and intersect both proximal and distal retinas.
    pub fn trace_ray(&self, ray_in: OpticalRay3, wavelength_nm: f64) -> Result<ScallopTraceResult, String> {
        let (p_m, g_m) = intersect_conic_3d(ray_in, self.mirror_z_mm, self.mirror_radius_mm, 0.0)?;
        // Normalize mirror normal pointing toward incoming ray
        let glen = (g_m[0] * g_m[0] + g_m[1] * g_m[1] + g_m[2] * g_m[2]).sqrt().max(1e-15);
        let mut n = [g_m[0] / glen, g_m[1] / glen, g_m[2] / glen];
        let mut dot = ray_in.dir[0] * n[0] + ray_in.dir[1] * n[1] + ray_in.dir[2] * n[2];
        if dot > 0.0 {
            n = [-n[0], -n[1], -n[2]];
            dot = -dot;
        }
        // Specular reflection r = d - 2*(d.n)*n
        let d_refl = [
            ray_in.dir[0] - 2.0 * dot * n[0],
            ray_in.dir[1] - 2.0 * dot * n[1],
            ray_in.dir[2] - 2.0 * dot * n[2],
        ];

        let s_prox = (self.proximal_retina_z_mm - p_m[2]) / d_refl[2];
        let s_dist = (self.distal_retina_z_mm - p_m[2]) / d_refl[2];
        let prox_hit = [
            p_m[0] + s_prox * d_refl[0],
            p_m[1] + s_prox * d_refl[1],
            self.proximal_retina_z_mm,
        ];
        let dist_hit = [
            p_m[0] + s_dist * d_refl[0],
            p_m[1] + s_dist * d_refl[1],
            self.distal_retina_z_mm,
        ];
        let z_focus_mm = if p_m[1].abs() >= p_m[0].abs() && d_refl[1].abs() > 1e-12 {
            p_m[2] - p_m[1] * (d_refl[2] / d_refl[1])
        } else if d_refl[0].abs() > 1e-12 {
            p_m[2] - p_m[0] * (d_refl[2] / d_refl[0])
        } else {
            f64::INFINITY
        };

        Ok(ScallopTraceResult {
            mirror_hit_mm: p_m,
            distal_retina_hit_mm: dist_hit,
            proximal_retina_hit_mm: prox_hit,
            bragg_reflectance: self.bragg_reflectance(wavelength_nm),
            z_focus_mm,
        })
    }
}

// ---------------------------------------------------------------------------
// 2. Brownsnout Spookfish (*Dolichopteryx longipes*) Hybrid Tubular-Mirror Eye
// ---------------------------------------------------------------------------

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum SpookfishLobe {
    /// Upward-pointing refractive tubular lobe for silhouetting against downwelling `~480 nm` skylight.
    DorsalTubularRefractive,
    /// Downward-pointing guanine-crystal mirror diverticulum for ventral bioluminescence.
    VentralDiverticularMirror,
}

#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub struct SpookfishHybridEye {
    pub tubular_focal_length_mm: f64,
    pub mirror_eye: ScallopBraggMirrorEye,
}

impl Default for SpookfishHybridEye {
    fn default() -> Self {
        Self {
            tubular_focal_length_mm: 5.5,
            mirror_eye: ScallopBraggMirrorEye {
                mirror_radius_mm: -2.6,
                mirror_z_mm: 2.6,
                distal_retina_z_mm: 1.30,
                proximal_retina_z_mm: 1.45,
                n_guanine: 1.83,
                n_cytoplasm: 1.34,
                num_bilayers: 22,
                peak_wavelength_nm: 480.0, // Deep-sea bioluminescence peak
            },
        }
    }
}

impl SpookfishHybridEye {
    /// Route a world viewing direction (`+y` up toward ocean surface, `-y` down toward abyss)
    /// to either the dorsal refractive tube or the ventral guanine-plate mirror lobe.
    pub fn classify_world_direction(&self, world_dir: [f64; 3]) -> SpookfishLobe {
        if world_dir[1] >= 0.0 {
            SpookfishLobe::DorsalTubularRefractive
        } else {
            SpookfishLobe::VentralDiverticularMirror
        }
    }
}

// ---------------------------------------------------------------------------
// 3. Jumping Spider (*Hasarius adansoni*) Galilean Telephoto + Tiered Depth-from-Defocus
// ---------------------------------------------------------------------------

/// Jumping spider AME (Anterior Median Eye) Galilean telephoto with 4-tiered retina.
///
/// Strong longitudinal chromatic aberration focuses UV on Tier 4, blue on Tier 3, and green (`532 nm`)
/// sharply on Tier 1 while systematically defocusing Tier 2 (which expresses the identical green opsin)
/// to extract monocular range via image defocus ratio (Nagata et al., 2012, *Science*).
#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub struct JumpingSpiderTelephotoEye {
    /// Steep front corneal lens radius `[mm]`.
    pub cornea_radius_mm: f64,
    /// Negative retinal pit radius `[mm]` creating Galilean telephoto magnification (`R_pit < 0` concave toward tube).
    pub pit_radius_mm: f64,
    /// Axial positions `[mm]` of retinal tiers 1 (deepest, sharp green) through 4 (most anterior, UV).
    pub tier_z_mm: [f64; 4],
    pub n_cornea_532: f64,
    pub n_vitreous_532: f64,
    pub n_retina_tissue: f64,
}

impl Default for JumpingSpiderTelephotoEye {
    fn default() -> Self {
        // Scaled representative Hasarius adansoni AME geometry (focal length ~0.77 mm, tube ~1.1 mm)
        Self {
            cornea_radius_mm: 0.28,
            pit_radius_mm: 0.14,
            // Tier 1 (deepest green sharp), Tier 2 (defocused green ~22 um anterior), Tier 3 (blue), Tier 4 (UV)
            tier_z_mm: [1.060, 1.038, 1.015, 0.985],
            n_cornea_532: 1.44,
            n_vitreous_532: 1.335,
            n_retina_tissue: 1.37,
        }
    }
}

/// Depth-from-defocus blur comparison across the jumping spider's tiered green retinas.
#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub struct SpiderDefocusMeasurement {
    pub z_focus_mm: f64,
    /// Geometric blur spot radius `[um]` on Tier 1 (sharp green layer).
    pub tier1_blur_radius_um: f64,
    /// Geometric blur spot radius `[um]` on Tier 2 (defocused green layer).
    pub tier2_blur_radius_um: f64,
    /// Monocular depth cue ratio `(blur_tier2 - blur_tier1) / (blur_tier2 + blur_tier1)`.
    pub defocus_cue_ratio: f64,
}

impl JumpingSpiderTelephotoEye {
    /// Strong Cauchy dispersion inside the spider corneal lens (`360-600 nm`).
    pub fn cornea_index(&self, wavelength_nm: f64) -> f64 {
        let lam = wavelength_nm * 1e-3;
        let ref_term = 0.011 / (0.532 * 0.532);
        self.n_cornea_532 + (0.011 / (lam * lam) - ref_term)
    }

    /// Trace a meridional ray from an object at distance `object_distance_mm` (`f64::INFINITY` for collimated)
    /// entering at pupil height `y0_mm` and wavelength `wavelength_nm`, returning the defocus ratio across Tiers 1 & 2.
    pub fn evaluate_tiered_defocus(
        &self,
        object_distance_mm: f64,
        y0_mm: f64,
        wavelength_nm: f64,
    ) -> Result<SpiderDefocusMeasurement, String> {
        let n_c = self.cornea_index(wavelength_nm);
        let n_v = self.n_vitreous_532;
        let slope0 = if object_distance_mm.is_finite() {
            y0_mm / object_distance_mm
        } else {
            0.0
        };
        let ray_in = OpticalRay3::new([0.0, y0_mm, -0.5], [0.0, slope0, 1.0]);
        let (p1, g1) = intersect_conic_3d(ray_in, 0.0, self.cornea_radius_mm, -0.1)?;
        let d1 = snell_3d(ray_in.dir, g1, 1.0, n_c);

        // Posterior corneal surface (nearly flat/weakly curved into vitreous tube at z = 0.14 mm)
        let (p2, g2) = intersect_conic_3d(OpticalRay3::new(p1, d1), 0.14, 1.8, 0.0)?;
        let d2 = snell_3d(d1, g2, n_c, n_v);

        // Negative pit lens at z = 0.90 mm (Galilean diverging interface magnifies image onto tiers 1..4)
        let (p3, g3) = intersect_conic_3d(OpticalRay3::new(p2, d2), 0.90, self.pit_radius_mm, 0.0)?;
        let d3 = snell_3d(d2, g3, n_v, self.n_retina_tissue);

        let _ = conic_sag_and_grad_3d(0.0, 0.0, self.cornea_radius_mm, -0.1)?;
        let z_focus_mm = if d3[1].abs() > 1e-12 {
            p3[2] - p3[1] * (d3[2] / d3[1])
        } else {
            f64::INFINITY
        };

        // Ray transverse intercept height at Tier 1 and Tier 2 gives exact geometric blur radius
        let y_at_z = |z_target: f64| {
            let s = (z_target - p3[2]) / d3[2];
            (p3[1] + s * d3[1]).abs() * 1000.0 // mm -> um
        };
        let b1 = y_at_z(self.tier_z_mm[0]);
        let b2 = y_at_z(self.tier_z_mm[1]);
        let ratio = (b2 - b1) / (b2 + b1).max(1e-9);

        Ok(SpiderDefocusMeasurement {
            z_focus_mm,
            tier1_blur_radius_um: b1,
            tier2_blur_radius_um: b2,
            defocus_cue_ratio: ratio,
        })
    }
}

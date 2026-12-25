//! Spatially non-uniform photoreceptor mosaic generators avoiding Cartesian Moire aliasing:
//! - Human foveated mosaic (Curcio 1990 + Watson 2014 density, blind spot, S-cone-free & rod-free foveola)
//! - Avian bifoveate tetrachromatic mosaic (central + temporal strike fovea)
//! - Prey horizontal visual streak (horse / dog / ungulate)
//! - Peacock mantis shrimp 6-row horizontal midband + hemispheres
//! - Jumping spider 4-tiered scanning strip.

use crate::{watson_2014_mrgcf_density, Meridian};
use serde::{Deserialize, Serialize};
use std::f64::consts::{FRAC_PI_4, PI};

/// Deterministic SplitMix64 PRNG for reproducible mosaic & Poisson sampling.
#[derive(Debug, Clone, Copy)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    pub const fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    /// Uniform float in `[0, 1)`.
    pub fn next_f64(&mut self) -> f64 {
        ((self.next_u64() >> 11) as f64) * (1.0 / ((1u64 << 53) as f64))
    }
}

/// Photoreceptor mosaic specialization archetype.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum MosaicKind {
    HumanFoveated,
    AvianBifoveate,
    VisualStreak,
    MantisShrimpMidband,
    JumpingSpiderTiered,
}

/// Individual photoreceptor site in visual-field angular coordinates `(x_deg, y_deg)`.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ReceptorSite {
    /// Horizontal visual-field angle `[deg]` (`+x` = temporal VF for right eye).
    pub x_deg: f64,
    /// Vertical visual-field angle `[deg]` (`+y` = superior VF).
    pub y_deg: f64,
    /// Photoreceptor class label (e.g., `"L"`, `"M"`, `"S"`, `"Rod"`, `"UVS"`, `"Midband_R5_RCP"`).
    pub class_label: String,
    /// Peak opsin wavelength `[nm]`.
    pub lambda_max_nm: f64,
    /// Effective inner-segment / rhabdom collecting area `[um^2]`.
    pub collecting_area_um2: f64,
    /// Retinal depth tier (`0` for single-layer retinas; `1..=4` for jumping spider / scallop).
    pub tier: u8,
    /// Microvillar linear polarization axis `[rad]` (`None` for polarization-insensitive vertebrate receptors).
    pub pol_axis_rad: Option<f64>,
    /// Circular polarization handedness (`Some(+1.0)` RCP, `Some(-1.0)` LCP, `None` otherwise).
    pub circular_handedness: Option<f64>,
}

/// Complete irregular photoreceptor mosaic ready for Stage 1 sampling.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct RetinalMosaic {
    pub kind: MosaicKind,
    pub half_fov_deg: f64,
    pub sites: Vec<ReceptorSite>,
}

impl RetinalMosaic {
    /// Check whether a visual-field point `(x_deg, y_deg)` falls inside the human physiological blind spot
    /// (optic disc: centered at `+15.0 deg` temporal VF, `-1.5 deg` inferior VF, semi-axes `2.5 deg x 3.5 deg`).
    pub fn in_human_blind_spot(x_deg: f64, y_deg: f64) -> bool {
        let dx = (x_deg - 15.0) / 2.5;
        let dy = (y_deg + 1.5) / 3.5;
        dx * dx + dy * dy <= 1.0
    }

    /// Interpolate Watson (2014) visual-field mRGCf density smoothly across all 4 meridians at `(x_deg, y_deg)`.
    pub fn human_local_mrgcf_density(x_deg: f64, y_deg: f64) -> f64 {
        let r = x_deg.hypot(y_deg);
        if r < 1e-6 {
            return watson_2014_mrgcf_density(0.0, Meridian::Temporal);
        }
        let wx = (x_deg / r).powi(2);
        let wy = (y_deg / r).powi(2);
        let d_h = if x_deg >= 0.0 {
            watson_2014_mrgcf_density(r, Meridian::Temporal)
        } else {
            watson_2014_mrgcf_density(r, Meridian::Nasal)
        };
        let d_v = if y_deg >= 0.0 {
            watson_2014_mrgcf_density(r, Meridian::Superior)
        } else {
            watson_2014_mrgcf_density(r, Meridian::Inferior)
        };
        wx * d_h + wy * d_v
    }

    /// Generate a radially warped human foveated mosaic spanning `[-half_fov_deg, +half_fov_deg]`
    /// following Curcio (1990) & Watson (2014):
    /// - Concentrates receptor density steeply toward the fovea (`r = 0`)
    /// - Excludes the physiological blind spot (`+15 deg` temporal VF, `-1.5 deg` inferior VF)
    /// - Enforces the S-cone-free tritanopic foveola (`r < 0.165 deg`, central `20 arcmin`)
    /// - Enforces the rod-free foveola (`r < 0.625 deg`, central `1.25 deg`) with rod surge outside
    /// - Applies organic hexagonal jitter to eliminate Cartesian Moire aliasing.
    pub fn human_foveated(half_fov_deg: f64, target_sites: usize, seed: u64) -> Self {
        let mut rng = SplitMix64::new(seed);
        let mut sites = Vec::with_capacity(target_sites);
        let golden_angle = PI * (3.0 - 5.0_f64.sqrt());
        let mut s_cone_positions: Vec<(f64, f64)> = Vec::new();

        // Radial warping: u in [0, 1] -> r = half_fov * (exp(k*u) - 1) / (exp(k) - 1)
        // Gives steep foveal packing matching Curcio/Watson falloff without Cartesian grid artifacts
        let k_warp = 4.2_f64;
        let denom = k_warp.exp() - 1.0;

        for i in 0..target_sites {
            let u = (i as f64 + 0.5) / (target_sites as f64);
            let r_base = half_fov_deg * ((k_warp * u).exp() - 1.0) / denom;
            let theta = golden_angle * (i as f64) + (rng.next_f64() - 0.5) * 0.08;
            let r = (r_base * (1.0 + (rng.next_f64() - 0.5) * 0.06)).min(half_fov_deg);
            let x_deg = r * theta.cos();
            let y_deg = r * theta.sin();

            if Self::in_human_blind_spot(x_deg, y_deg) {
                continue;
            }

            // Decide Rod vs Cone outside rod-free foveola (r > 0.625 deg)
            // Rod probability increases smoothly toward peak near 18-20 deg
            let rod_prob = if r < 0.625 {
                0.0
            } else {
                let t = ((r - 0.625) / 18.0).clamp(0.0, 1.0);
                0.78 * t.sqrt()
            };

            let draw = rng.next_f64();
            let (class_label, lambda_max_nm, area_um2) = if draw < rod_prob {
                ("Rod".to_string(), 498.0, 3.1)
            } else {
                // Cone class assignment: S-cone-free tritanopic foveola (r < 0.165 deg)
                // plus semi-regular S-cone repulsion outside
                let can_be_s = r >= 0.165 && {
                    let min_s_sep = (0.12 + 0.03 * r).max(0.12);
                    !s_cone_positions
                        .iter()
                        .any(|&(sx, sy)| (sx - x_deg).hypot(sy - y_deg) < min_s_sep)
                };
                let c_draw = rng.next_f64();
                if can_be_s && c_draw < 0.08 {
                    s_cone_positions.push((x_deg, y_deg));
                    ("S".to_string(), 420.7, 4.9 + 0.35 * r)
                } else if c_draw < 0.39 {
                    ("M".to_string(), 530.3, 4.5 + 0.35 * r)
                } else {
                    ("L".to_string(), 558.9, 4.5 + 0.35 * r)
                }
            };

            sites.push(ReceptorSite {
                x_deg,
                y_deg,
                class_label,
                lambda_max_nm,
                collecting_area_um2: area_um2,
                tier: 0,
                pol_axis_rad: None,
                circular_handedness: None,
            });
        }

        Self {
            kind: MosaicKind::HumanFoveated,
            half_fov_deg,
            sites,
        }
    }

    /// Generate an avian bifoveate tetrachromatic mosaic (central fovea at `(0, 0)` + temporal
    /// binocular strike fovea at `(+22 deg, 0)`), with UVS/VS, SWS2, MWS, LWS, and Double cones.
    pub fn avian_bifoveate(half_fov_deg: f64, target_sites: usize, uvs_clade: bool, seed: u64) -> Self {
        let mut rng = SplitMix64::new(seed);
        let mut sites = Vec::with_capacity(target_sites);
        let golden = PI * (3.0 - 5.0_f64.sqrt());
        let sws1_peak = if uvs_clade { 365.0 } else { 412.0 };
        let sws1_label = if uvs_clade { "UVS" } else { "VS" };

        for i in 0..target_sites {
            let u = (i as f64 + 0.5) / (target_sites as f64);
            let use_temporal_fovea = i % 3 == 0;
            let (cx, cy, local_max) = if use_temporal_fovea {
                (22.0_f64.min(half_fov_deg * 0.65), 0.0, half_fov_deg * 0.45)
            } else {
                (0.0, 0.0, half_fov_deg)
            };
            let r = local_max * u.powf(1.8);
            let theta = golden * (i as f64);
            let x_deg = (cx + r * theta.cos()).clamp(-half_fov_deg, half_fov_deg);
            let y_deg = (cy + r * theta.sin()).clamp(-half_fov_deg, half_fov_deg);

            let d = rng.next_f64();
            let (label, lam) = if d < 0.40 {
                ("Double", 565.0)
            } else if d < 0.52 {
                (sws1_label, sws1_peak)
            } else if d < 0.66 {
                ("SWS2", 448.0)
            } else if d < 0.82 {
                ("MWS", 507.0)
            } else {
                ("LWS", 567.0)
            };

            sites.push(ReceptorSite {
                x_deg,
                y_deg,
                class_label: label.into(),
                lambda_max_nm: lam,
                collecting_area_um2: 3.2,
                tier: 0,
                pol_axis_rad: None,
                circular_handedness: None,
            });
        }

        Self {
            kind: MosaicKind::AvianBifoveate,
            half_fov_deg,
            sites,
        }
    }

    /// Generate a grazing-prey horizontal visual streak mosaic (dense along `y ≈ 0 deg` horizon).
    pub fn visual_streak(half_fov_deg: f64, target_sites: usize, seed: u64) -> Self {
        let mut rng = SplitMix64::new(seed);
        let mut sites = Vec::with_capacity(target_sites);
        for _ in 0..target_sites {
            let x_deg = (rng.next_f64() * 2.0 - 1.0) * half_fov_deg;
            // Cubic vertical warp concentrates receptors tightly along the horizontal horizon band
            let vy = rng.next_f64() * 2.0 - 1.0;
            let y_deg = vy * vy * vy * half_fov_deg;
            let draw = rng.next_f64();
            let (label, lam) = if draw < 0.70 {
                ("Rod", 500.0)
            } else if draw < 0.76 {
                ("S", 428.0)
            } else {
                ("L_M", 539.0)
            };
            sites.push(ReceptorSite {
                x_deg,
                y_deg,
                class_label: label.into(),
                lambda_max_nm: lam,
                collecting_area_um2: 8.5,
                tier: 0,
                pol_axis_rad: None,
                circular_handedness: None,
            });
        }
        Self {
            kind: MosaicKind::VisualStreak,
            half_fov_deg,
            sites,
        }
    }

    /// Generate the peacock mantis shrimp (*Odontodactylus scyllarus*) 6-row midband + hemispheres:
    /// Rows 1-4 carry 12 narrow spectral channels (`313-700 nm`); Rows 5-6 carry linear (`0, 45, 90, 135 deg`)
    /// and circular (`RCP`, `LCP`) polarization channels.
    pub fn mantis_shrimp_midband(half_fov_deg: f64, columns: usize) -> Self {
        let mut sites = Vec::new();
        let spectral_12 = [
            313.0, 326.0, 345.0, 386.0, 405.0, 445.0, 470.0, 505.0, 520.0, 550.0, 610.0, 690.0,
        ];
        for col in 0..columns {
            let x_deg = -half_fov_deg
                + (2.0 * half_fov_deg) * ((col as f64 + 0.5) / (columns.max(1) as f64));
            // Rows 1..=4: 3 tiered channels per row = 12 spectral channels
            for row in 0..4usize {
                let y_deg = -3.0 + (row as f64) * 1.2;
                for sub in 0..3usize {
                    let idx = row * 3 + sub;
                    sites.push(ReceptorSite {
                        x_deg,
                        y_deg,
                        class_label: format!("MB_S{:02}", idx + 1),
                        lambda_max_nm: spectral_12[idx],
                        collecting_area_um2: 12.0,
                        tier: (sub + 1) as u8,
                        pol_axis_rad: None,
                        circular_handedness: None,
                    });
                }
            }
            // Rows 5 & 6: 4 linear + 2 circular polarization channels
            for (k, &ang) in [0.0, FRAC_PI_4, PI * 0.5, 3.0 * FRAC_PI_4].iter().enumerate() {
                sites.push(ReceptorSite {
                    x_deg,
                    y_deg: 2.0,
                    class_label: format!("MB_LP_{}", k * 45),
                    lambda_max_nm: 500.0,
                    collecting_area_um2: 14.0,
                    tier: 1,
                    pol_axis_rad: Some(ang),
                    circular_handedness: None,
                });
            }
            sites.push(ReceptorSite {
                x_deg,
                y_deg: 3.2,
                class_label: "MB_CP_RCP".into(),
                lambda_max_nm: 500.0,
                collecting_area_um2: 14.0,
                tier: 1,
                pol_axis_rad: Some(FRAC_PI_4),
                circular_handedness: Some(1.0),
            });
            sites.push(ReceptorSite {
                x_deg,
                y_deg: 3.2,
                class_label: "MB_CP_LCP".into(),
                lambda_max_nm: 500.0,
                collecting_area_um2: 14.0,
                tier: 1,
                pol_axis_rad: Some(-FRAC_PI_4),
                circular_handedness: Some(-1.0),
            });
        }
        Self {
            kind: MosaicKind::MantisShrimpMidband,
            half_fov_deg,
            sites,
        }
    }

    /// Generate the jumping spider (*Hasarius adansoni*) narrow boomerang-shaped 4-tiered AME retina
    /// (Tier 1 sharp green 532 nm, Tier 2 defocused green 532 nm, Tier 3 blue 440 nm, Tier 4 UV 360 nm).
    pub fn jumping_spider_tiered(strip_points: usize) -> Self {
        let mut sites = Vec::with_capacity(strip_points * 4);
        let tiers = [
            (1u8, "Tier1_Green_Sharp", 532.0),
            (2u8, "Tier2_Green_Defocus", 532.0),
            (3u8, "Tier3_Blue", 440.0),
            (4u8, "Tier4_UV", 360.0),
        ];
        for i in 0..strip_points {
            let t = -1.0 + 2.0 * ((i as f64) / (strip_points.saturating_sub(1).max(1) as f64));
            let y_deg = t * 10.0; // narrow vertical boomerang scanning strip (~20 deg tall)
            let x_deg = 1.5 * t * t; // gentle boomerang curvature
            for &(tier, label, lam) in &tiers {
                sites.push(ReceptorSite {
                    x_deg,
                    y_deg,
                    class_label: label.into(),
                    lambda_max_nm: lam,
                    collecting_area_um2: 2.0,
                    tier,
                    pol_axis_rad: None,
                    circular_handedness: None,
                });
            }
        }
        Self {
            kind: MosaicKind::JumpingSpiderTiered,
            half_fov_deg: 10.0,
            sites,
        }
    }
}

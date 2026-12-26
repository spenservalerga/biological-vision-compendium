//! Biological pupil aperture shapes (Banks et al. 2015) and Stiles-Crawford I amplitude apodization.

use serde::{Deserialize, Serialize};

/// Physically parameterized biological pupil aperture shapes in pupil-plane coordinates `(x_mm, y_mm)`.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub enum ApertureMask {
    /// Standard circular pupil with optional horizontal nasal decentration (`+0.5 mm` in Liou-Brennan).
    Circular {
        radius_mm: f64,
        nasal_decentration_mm: f64,
    },
    /// Ambush predator vertical slit (cat, fox, viper) preserving concentric multifocal zones.
    VerticalSlit {
        half_width_mm: f64,
        half_height_mm: f64,
    },
    /// Grazing prey horizontal slit (horse, goat, sheep) with cyclovergence roll angle `[rad]`.
    HorizontalSlit {
        half_width_mm: f64,
        half_height_mm: f64,
        cyclovergence_rad: f64,
    },
    /// Tokay gecko (*Gekko gecko*) daylight 4-pinhole stenopeic pupil along vertical meridian.
    FourPinholeStenopeic {
        vertical_spacing_mm: f64,
        pinhole_radius_mm: f64,
    },
    /// Cuttlefish / octopus W-shaped off-axis lobed pupil (`lobe_depth` in `0.2..0.9`).
    WShaped {
        outer_radius_mm: f64,
        lobe_depth: f64,
    },
    /// Four-eyed fish (*Anableps anableps*) split aerial/aquatic double pupil.
    SplitAirWater {
        radius_mm: f64,
        divider_half_width_mm: f64,
    },
}

impl ApertureMask {
    /// Return `true` if pupil-plane coordinate `(x_mm, y_mm)` lies inside the open aperture.
    pub fn contains(&self, x_mm: f64, y_mm: f64) -> bool {
        match *self {
            ApertureMask::Circular {
                radius_mm,
                nasal_decentration_mm,
            } => {
                let dx = x_mm - nasal_decentration_mm;
                dx * dx + y_mm * y_mm <= radius_mm * radius_mm
            }
            ApertureMask::VerticalSlit {
                half_width_mm,
                half_height_mm,
            } => {
                if y_mm.abs() > half_height_mm {
                    return false;
                }
                // Elliptical/lenticular slit boundary tapering cleanly at top & bottom tips
                let y_norm = y_mm / half_height_mm.max(1e-9);
                let local_hw = half_width_mm * (1.0 - y_norm * y_norm).max(0.0).sqrt();
                x_mm.abs() <= local_hw
            }
            ApertureMask::HorizontalSlit {
                half_width_mm,
                half_height_mm,
                cyclovergence_rad,
            } => {
                let c = cyclovergence_rad.cos();
                let s = cyclovergence_rad.sin();
                let xr = c * x_mm + s * y_mm;
                let yr = -s * x_mm + c * y_mm;
                if xr.abs() > half_width_mm {
                    return false;
                }
                let x_norm = xr / half_width_mm.max(1e-9);
                let local_hh = half_height_mm * (1.0 - x_norm * x_norm).max(0.0).sqrt();
                yr.abs() <= local_hh
            }
            ApertureMask::FourPinholeStenopeic {
                vertical_spacing_mm,
                pinhole_radius_mm,
            } => {
                let offsets = [-1.5, -0.5, 0.5, 1.5];
                offsets.iter().any(|&k| {
                    let dy = y_mm - k * vertical_spacing_mm;
                    x_mm * x_mm + dy * dy <= pinhole_radius_mm * pinhole_radius_mm
                })
            }
            ApertureMask::WShaped {
                outer_radius_mm,
                lobe_depth,
            } => {
                let r = x_mm.hypot(y_mm);
                if r > outer_radius_mm {
                    return false;
                }
                let xn = x_mm / outer_radius_mm.max(1e-9);
                let yn = y_mm / outer_radius_mm.max(1e-9);
                // Smooth W-curve centerline: y_w(x) = -0.35 + lobe_depth * cos(pi * x) * (1 - 0.3 x^2)
                let y_center = -0.25 + 0.45 * lobe_depth * (std::f64::consts::PI * xn).cos();
                let band_half = 0.24 * (1.0 - 0.25 * xn * xn);
                (yn - y_center).abs() <= band_half
            }
            ApertureMask::SplitAirWater {
                radius_mm,
                divider_half_width_mm,
            } => {
                x_mm * x_mm + y_mm * y_mm <= radius_mm * radius_mm
                    && y_mm.abs() >= divider_half_width_mm
            }
        }
    }

    /// Bounding radius `[mm]` enclosing the entire aperture.
    pub fn bounding_radius_mm(&self) -> f64 {
        match *self {
            ApertureMask::Circular {
                radius_mm,
                nasal_decentration_mm,
            } => radius_mm + nasal_decentration_mm.abs(),
            ApertureMask::VerticalSlit {
                half_width_mm,
                half_height_mm,
            } => half_width_mm.max(half_height_mm),
            ApertureMask::HorizontalSlit {
                half_width_mm,
                half_height_mm,
                ..
            } => half_width_mm.max(half_height_mm),
            ApertureMask::FourPinholeStenopeic {
                vertical_spacing_mm,
                pinhole_radius_mm,
            } => 1.5 * vertical_spacing_mm + pinhole_radius_mm,
            ApertureMask::WShaped { outer_radius_mm, .. } => outer_radius_mm,
            ApertureMask::SplitAirWater { radius_mm, .. } => radius_mm,
        }
    }

    /// Coherent amplitude transmittance `A(x, y)` incorporating optional Stiles-Crawford Effect I
    /// (`rho_sce = 0.05 mm^-2` for human cones -> amplitude factor `10^(-0.5 * rho * r^2)`; `0.0` for rods/invertebrates).
    pub fn amplitude_apodization(&self, x_mm: f64, y_mm: f64, rho_sce_per_mm2: f64) -> f64 {
        if !self.contains(x_mm, y_mm) {
            return 0.0;
        }
        if rho_sce_per_mm2 <= 0.0 {
            1.0
        } else {
            let r2 = x_mm * x_mm + y_mm * y_mm;
            10.0_f64.powf(-0.5 * rho_sce_per_mm2 * r2)
        }
    }

    /// Numerically integrate open pupil area `[mm^2]` on a deterministic `N x N` grid.
    pub fn area_mm2(&self) -> f64 {
        match *self {
            ApertureMask::Circular { radius_mm, .. } => {
                std::f64::consts::PI * radius_mm * radius_mm
            }
            ApertureMask::VerticalSlit {
                half_width_mm,
                half_height_mm,
            } => std::f64::consts::PI * half_width_mm * half_height_mm,
            ApertureMask::HorizontalSlit {
                half_width_mm,
                half_height_mm,
                ..
            } => std::f64::consts::PI * half_width_mm * half_height_mm,
            ApertureMask::FourPinholeStenopeic {
                pinhole_radius_mm, ..
            } => 4.0 * std::f64::consts::PI * pinhole_radius_mm * pinhole_radius_mm,
            _ => {
                let r = self.bounding_radius_mm();
                let n = 128usize;
                let step = (2.0 * r) / (n as f64);
                let mut inside = 0usize;
                for iy in 0..n {
                    let y = -r + (iy as f64 + 0.5) * step;
                    for ix in 0..n {
                        let x = -r + (ix as f64 + 0.5) * step;
                        if self.contains(x, y) {
                            inside += 1;
                        }
                    }
                }
                (inside as f64) * step * step
            }
        }
    }

    /// Equivalent circular diameter `2 * sqrt(area / pi)` `[mm]`.
    pub fn equivalent_diameter_mm(&self) -> f64 {
        2.0 * (self.area_mm2() / std::f64::consts::PI).sqrt()
    }

    /// Deterministically map uniform random pair `(u1, u2) in [0, 1)^2` onto an open point
    /// `(x_mm, y_mm)` inside this biological pupil aperture for finite-aperture depth-of-field,
    /// anisotropic bokeh (slit / W-shaped / 4-pinhole pupils), and Stiles-Crawford I weighting.
    pub fn sample_point_mm(&self, u1: f64, u2: f64) -> (f64, f64) {
        let u1c = u1.clamp(0.0, 1.0 - 1e-12);
        let u2c = u2.clamp(0.0, 1.0 - 1e-12);
        let two_pi = 2.0 * std::f64::consts::PI;
        match *self {
            ApertureMask::Circular {
                radius_mm,
                nasal_decentration_mm,
            } => {
                let r = radius_mm * u1c.sqrt();
                let th = two_pi * u2c;
                (nasal_decentration_mm + r * th.cos(), r * th.sin())
            }
            ApertureMask::VerticalSlit {
                half_width_mm,
                half_height_mm,
            } => {
                let r = u1c.sqrt();
                let th = two_pi * u2c;
                (half_width_mm * r * th.cos(), half_height_mm * r * th.sin())
            }
            ApertureMask::HorizontalSlit {
                half_width_mm,
                half_height_mm,
                cyclovergence_rad,
            } => {
                let r = u1c.sqrt();
                let th = two_pi * u2c;
                let xl = half_width_mm * r * th.cos();
                let yl = half_height_mm * r * th.sin();
                let c = cyclovergence_rad.cos();
                let s = cyclovergence_rad.sin();
                (c * xl - s * yl, s * xl + c * yl)
            }
            ApertureMask::FourPinholeStenopeic {
                vertical_spacing_mm,
                pinhole_radius_mm,
            } => {
                let offsets = [-1.5, -0.5, 0.5, 1.5];
                let scaled = u1c * 4.0;
                let idx = (scaled.floor() as usize).min(3);
                let u_local = scaled - (idx as f64);
                let r = pinhole_radius_mm * u_local.sqrt();
                let th = two_pi * u2c;
                (r * th.cos(), offsets[idx] * vertical_spacing_mm + r * th.sin())
            }
            ApertureMask::WShaped {
                outer_radius_mm,
                lobe_depth,
            } => {
                let xn = (2.0 * u1c - 1.0) * 0.92;
                let y_center = -0.25 + 0.45 * lobe_depth * (std::f64::consts::PI * xn).cos();
                let band_half = 0.24 * (1.0 - 0.25 * xn * xn);
                let yn = (y_center + (2.0 * u2c - 1.0) * band_half).clamp(-0.98, 0.98);
                let mut x = xn * outer_radius_mm;
                let mut y = yn * outer_radius_mm;
                let rad = x.hypot(y);
                if rad > outer_radius_mm && rad > 1e-12 {
                    let s = outer_radius_mm / rad;
                    x *= s;
                    y *= s;
                }
                (x, y)
            }
            ApertureMask::SplitAirWater {
                radius_mm,
                divider_half_width_mm,
            } => {
                let r = radius_mm * u1c.sqrt();
                let th = two_pi * u2c;
                let x = r * th.cos();
                let mut y = r * th.sin();
                if y.abs() < divider_half_width_mm {
                    let sign = if y >= 0.0 { 1.0 } else { -1.0 };
                    y = sign * divider_half_width_mm.min(radius_mm);
                }
                (x, y)
            }
        }
    }
}

//! Front-End A: 3D Vertebrate Corneal Camera & Dual-GRIN Schematic Eyes
//! (Gullstrand Exact, Navarro 1985 accommodating + Hofstetter presbyopia,
//! Liou & Brennan 1997 3D GRIN, and Atchison 2006 toric-retina GRIN).

use crate::aperture::ApertureMask;
use crate::{liou_brennan_dispersion_shift, stiles_crawford_efficiency};
use serde::{Deserialize, Serialize};

/// 3D optical ray in eye-local millimeter coordinates (`+z` runs anterior cornea -> retina).
#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub struct OpticalRay3 {
    pub pos_mm: [f64; 3],
    pub dir: [f64; 3],
}

impl OpticalRay3 {
    pub fn new(pos_mm: [f64; 3], dir: [f64; 3]) -> Self {
        let len = (dir[0] * dir[0] + dir[1] * dir[1] + dir[2] * dir[2]).sqrt().max(1e-15);
        Self {
            pos_mm,
            dir: [dir[0] / len, dir[1] / len, dir[2] / len],
        }
    }
}

/// Result of tracing a 3D ray through a vertebrate camera/GRIN schematic eye onto the retina.
#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub struct CameraEyeTraceResult {
    pub retinal_pos_mm: [f64; 3],
    pub exit_dir: [f64; 3],
    pub pupil_pos_mm: [f64; 2],
    /// Axial paraxial-equivalent focus intercept `z` (measured where `x` or `y` crosses 0).
    pub z_focus_mm: f64,
    /// Stiles-Crawford I intensity efficiency weight at the pupil plane (`1.0` if disabled).
    pub sce_weight: f64,
    /// `true` if the ray passed cleanly through the biological `ApertureMask`.
    pub passed_pupil: bool,
}

/// Chromatic dispersion model for ocular media.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum DispersionModel {
    /// Liou & Brennan (1997) polynomial — clamped to `[400, 700] nm` to prevent spurious >757 nm upturn.
    LiouBrennan,
    /// Thibos et al. (1992) Indiana reduced chromatic eye formula (`n(lam_um) = a + b/(lam - c)`).
    Thibos1992,
    /// Atchison & Smith (2005) Cauchy dispersion scaled to base `n_555` (safe across `350-1000 nm`).
    AtchisonSmithCauchy,
}

impl DispersionModel {
    /// Refractive index offset relative to `555 nm` for a medium with base index `n_555`.
    pub fn index_at(self, n_555: f64, wavelength_nm: f64) -> f64 {
        match self {
            DispersionModel::LiouBrennan => {
                let lam = wavelength_nm.clamp(400.0, 700.0);
                n_555 + liou_brennan_dispersion_shift(lam)
            }
            DispersionModel::Thibos1992 => {
                let n_ref = thibos_1992_index(555.0);
                let n_cur = thibos_1992_index(wavelength_nm);
                n_555 + (n_cur - n_ref)
            }
            DispersionModel::AtchisonSmithCauchy => {
                // Reference Cauchy curve calibrated to water/aqueous dispersion across 350-1000 nm
                let cauchy = |lam_nm: f64| {
                    let l = (lam_nm * 1e-3).max(0.30);
                    1.31848 + 0.006662 / (l * l) - 0.0001292 / l.powi(4) + 0.0000105 / l.powi(6)
                };
                n_555 * (cauchy(wavelength_nm) / cauchy(555.0))
            }
        }
    }
}

/// Thibos et al. (1992) chromatic eye refractive index `n(lambda)`.
pub fn thibos_1992_index(wavelength_nm: f64) -> f64 {
    let lam_um = wavelength_nm * 1e-3;
    1.320_535 + 0.004_685 / (lam_um - 0.214_102)
}

/// Thibos et al. (1992) human longitudinal chromatic aberration `R_x(lambda)` `[diopters]`
/// (`R_x(589 nm) ~ 0.0 D`, `R_x(400 nm) ~ -1.72 D`, `R_x(700 nm) ~ +0.38 D`).
pub fn thibos_1992_lca_diopters(wavelength_nm: f64) -> f64 {
    let lam_um = wavelength_nm * 1e-3;
    1.685_24 - 0.633_46 / (lam_um - 0.214_10)
}

/// Hofstetter's (1950) presbyopia accommodative amplitude `(min_d, mean_d, max_d)` `[diopters]` vs age.
pub fn hofstetter_accommodative_amplitude(age_years: f64) -> (f64, f64, f64) {
    let a_min = (15.0 - 0.25 * age_years).max(0.0);
    let a_mean = (18.5 - 0.30 * age_years).max(0.0);
    let a_max = (25.0 - 0.40 * age_years).max(0.0);
    (a_min, a_mean, a_max)
}

// ---------------------------------------------------------------------------
// 3D Conicoid / Toric Intersection, Vector Snell, and Sharma RK4 GRIN
// ---------------------------------------------------------------------------

pub(crate) fn conic_sag_and_grad_3d(
    x: f64,
    y: f64,
    radius: f64,
    conic_q: f64,
) -> Result<(f64, [f64; 3]), String> {
    let c = 1.0 / radius;
    let r2 = x * x + y * y;
    let rad = 1.0 - (1.0 + conic_q) * c * c * r2;
    if rad <= 0.0 {
        return Err(format!(
            "3D ray radius r={} exceeds conicoid domain (R={radius}, Q={conic_q})",
            r2.sqrt()
        ));
    }
    let s = rad.sqrt();
    let sag = (c * r2) / (1.0 + s);
    let grad = [-c * x / s, -c * y / s, 1.0];
    Ok((sag, grad))
}

pub(crate) fn toric_sag_and_grad_3d(
    x: f64,
    y: f64,
    rx: f64,
    ry: f64,
    qx: f64,
    qy: f64,
) -> Result<(f64, [f64; 3]), String> {
    let cx = 1.0 / rx;
    let cy = 1.0 / ry;
    let rad = 1.0 - (1.0 + qx) * cx * cx * x * x - (1.0 + qy) * cy * cy * y * y;
    if rad <= 0.0 {
        return Err("3D ray exceeds toric retina domain".into());
    }
    let s = rad.sqrt();
    let num = cx * x * x + cy * y * y;
    let sag = num / (1.0 + s);
    let df_dx = -(cx * x) / s;
    let df_dy = -(cy * y) / s;
    Ok((sag, [df_dx, df_dy, 1.0]))
}

pub(crate) fn snell_3d(d: [f64; 3], n_raw: [f64; 3], n1: f64, n2: f64) -> [f64; 3] {
    let d_len = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt().max(1e-15);
    let d = [d[0] / d_len, d[1] / d_len, d[2] / d_len];
    let n_len = (n_raw[0] * n_raw[0] + n_raw[1] * n_raw[1] + n_raw[2] * n_raw[2])
        .sqrt()
        .max(1e-15);
    let mut n = [n_raw[0] / n_len, n_raw[1] / n_len, n_raw[2] / n_len];
    let mut cos_i = -(d[0] * n[0] + d[1] * n[1] + d[2] * n[2]);
    if cos_i < 0.0 {
        n = [-n[0], -n[1], -n[2]];
        cos_i = -cos_i;
    }
    let eta = n1 / n2;
    let k = 1.0 - eta * eta * (1.0 - cos_i * cos_i);
    if k < 0.0 {
        // Total internal reflection
        return [
            d[0] + 2.0 * cos_i * n[0],
            d[1] + 2.0 * cos_i * n[1],
            d[2] + 2.0 * cos_i * n[2],
        ];
    }
    let c2 = k.sqrt();
    let f = eta * cos_i - c2;
    let t = [eta * d[0] + f * n[0], eta * d[1] + f * n[1], eta * d[2] + f * n[2]];
    let t_len = (t[0] * t[0] + t[1] * t[1] + t[2] * t[2]).sqrt().max(1e-15);
    [t[0] / t_len, t[1] / t_len, t[2] / t_len]
}

pub(crate) fn intersect_conic_3d(
    ray: OpticalRay3,
    z_vertex: f64,
    radius: f64,
    conic_q: f64,
) -> Result<([f64; 3], [f64; 3]), String> {
    let mut s = (z_vertex - ray.pos_mm[2]) / ray.dir[2];
    for _ in 0..14 {
        let p = [
            ray.pos_mm[0] + s * ray.dir[0],
            ray.pos_mm[1] + s * ray.dir[1],
            ray.pos_mm[2] + s * ray.dir[2],
        ];
        let (sag, grad) = conic_sag_and_grad_3d(p[0], p[1], radius, conic_q)?;
        let f = (p[2] - z_vertex) - sag;
        let df_ds = grad[0] * ray.dir[0] + grad[1] * ray.dir[1] + grad[2] * ray.dir[2];
        let step = f / df_ds;
        s -= step;
        if step.abs() < 1e-12 {
            break;
        }
    }
    let p = [
        ray.pos_mm[0] + s * ray.dir[0],
        ray.pos_mm[1] + s * ray.dir[1],
        ray.pos_mm[2] + s * ray.dir[2],
    ];
    let (_, grad) = conic_sag_and_grad_3d(p[0], p[1], radius, conic_q)?;
    Ok((p, grad))
}

fn intersect_toric_3d(
    ray: OpticalRay3,
    z_vertex: f64,
    rx: f64,
    ry: f64,
    qx: f64,
    qy: f64,
) -> Result<([f64; 3], [f64; 3]), String> {
    let mut s = (z_vertex - ray.pos_mm[2]) / ray.dir[2];
    for _ in 0..14 {
        let p = [
            ray.pos_mm[0] + s * ray.dir[0],
            ray.pos_mm[1] + s * ray.dir[1],
            ray.pos_mm[2] + s * ray.dir[2],
        ];
        let (sag, grad) = toric_sag_and_grad_3d(p[0], p[1], rx, ry, qx, qy)?;
        let f = (p[2] - z_vertex) - sag;
        let df_ds = grad[0] * ray.dir[0] + grad[1] * ray.dir[1] + grad[2] * ray.dir[2];
        let step = f / df_ds;
        s -= step;
        if step.abs() < 1e-12 {
            break;
        }
    }
    let p = [
        ray.pos_mm[0] + s * ray.dir[0],
        ray.pos_mm[1] + s * ray.dir[1],
        ray.pos_mm[2] + s * ray.dir[2],
    ];
    let (_, grad) = toric_sag_and_grad_3d(p[0], p[1], rx, ry, qx, qy)?;
    Ok((p, grad))
}

pub(crate) fn rk4_grin_step_3d<F>(
    p: [f64; 3],
    t: [f64; 3],
    dt: f64,
    grad_fn: &F,
) -> ([f64; 3], [f64; 3])
where
    F: Fn([f64; 3]) -> (f64, [f64; 3]),
{
    let deriv = |pp: [f64; 3], tt: [f64; 3]| {
        let (n, g) = grad_fn(pp);
        (tt, [n * g[0], n * g[1], n * g[2]])
    };
    let (k1p, k1t) = deriv(p, t);
    let (k2p, k2t) = deriv(
        [
            p[0] + 0.5 * dt * k1p[0],
            p[1] + 0.5 * dt * k1p[1],
            p[2] + 0.5 * dt * k1p[2],
        ],
        [
            t[0] + 0.5 * dt * k1t[0],
            t[1] + 0.5 * dt * k1t[1],
            t[2] + 0.5 * dt * k1t[2],
        ],
    );
    let (k3p, k3t) = deriv(
        [
            p[0] + 0.5 * dt * k2p[0],
            p[1] + 0.5 * dt * k2p[1],
            p[2] + 0.5 * dt * k2p[2],
        ],
        [
            t[0] + 0.5 * dt * k2t[0],
            t[1] + 0.5 * dt * k2t[1],
            t[2] + 0.5 * dt * k2t[2],
        ],
    );
    let (k4p, k4t) = deriv(
        [
            p[0] + dt * k3p[0],
            p[1] + dt * k3p[1],
            p[2] + dt * k3p[2],
        ],
        [
            t[0] + dt * k3t[0],
            t[1] + dt * k3t[1],
            t[2] + dt * k3t[2],
        ],
    );
    let p_n = [
        p[0] + (dt / 6.0) * (k1p[0] + 2.0 * k2p[0] + 2.0 * k3p[0] + k4p[0]),
        p[1] + (dt / 6.0) * (k1p[1] + 2.0 * k2p[1] + 2.0 * k3p[1] + k4p[1]),
        p[2] + (dt / 6.0) * (k1p[2] + 2.0 * k2p[2] + 2.0 * k3p[2] + k4p[2]),
    ];
    let t_n = [
        t[0] + (dt / 6.0) * (k1t[0] + 2.0 * k2t[0] + 2.0 * k3t[0] + k4t[0]),
        t[1] + (dt / 6.0) * (k1t[1] + 2.0 * k2t[1] + 2.0 * k3t[1] + k4t[1]),
        t[2] + (dt / 6.0) * (k1t[2] + 2.0 * k2t[2] + 2.0 * k3t[2] + k4t[2]),
    ];
    (p_n, t_n)
}

fn axial_focus_from_exit(p: [f64; 3], d: [f64; 3]) -> f64 {
    if p[1].abs() >= p[0].abs() && d[1].abs() > 1e-12 {
        p[2] - p[1] * (d[2] / d[1])
    } else if d[0].abs() > 1e-12 {
        p[2] - p[0] * (d[2] / d[0])
    } else {
        f64::INFINITY
    }
}

// ---------------------------------------------------------------------------
// 1. Liou & Brennan (1997) 3D Dual-GRIN Schematic Eye
// ---------------------------------------------------------------------------

#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub struct LiouBrennan3DEye {
    pub aperture: ApertureMask,
    pub dispersion: DispersionModel,
    pub sce_rho_per_mm2: f64,
}

impl Default for LiouBrennan3DEye {
    fn default() -> Self {
        Self {
            aperture: ApertureMask::Circular {
                radius_mm: 2.0,
                nasal_decentration_mm: 0.50,
            },
            dispersion: DispersionModel::LiouBrennan,
            sce_rho_per_mm2: 0.05,
        }
    }
}

impl LiouBrennan3DEye {
    pub fn trace_ray(&self, ray_in: OpticalRay3, wavelength_nm: f64) -> Result<CameraEyeTraceResult, String> {
        let n_air = 1.0;
        let n_cornea = self.dispersion.index_at(1.376, wavelength_nm);
        let n_aqueous = self.dispersion.index_at(1.336, wavelength_nm);
        let n_vitreous = self.dispersion.index_at(1.336, wavelength_nm);
        let dn_grin = self.dispersion.index_at(1.368, wavelength_nm) - 1.368;

        let (z_c1, z_c2, z_l1, z_eq, z_l2, z_ret) = (0.0, 0.50, 3.66, 5.25, 7.68, 23.95);

        let (p1, g1) = intersect_conic_3d(ray_in, z_c1, 7.77, -0.18)?;
        let d1 = snell_3d(ray_in.dir, g1, n_air, n_cornea);

        let (p2, g2) = intersect_conic_3d(OpticalRay3::new(p1, d1), z_c2, 6.40, -0.60)?;
        let d2 = snell_3d(d1, g2, n_cornea, n_aqueous);

        // Pupil stop check at z = z_l1 (3.66 mm)
        let s_pup = (z_l1 - p2[2]) / d2[2];
        let pupil_pos = [p2[0] + s_pup * d2[0], p2[1] + s_pup * d2[1]];
        let passed_pupil = self.aperture.contains(pupil_pos[0], pupil_pos[1]);
        let r_pup = pupil_pos[0].hypot(pupil_pos[1]);
        let sce_weight = if self.sce_rho_per_mm2 > 0.0 {
            stiles_crawford_efficiency(r_pup, self.sce_rho_per_mm2)
        } else {
            1.0
        };

        let (p3, g3) = intersect_conic_3d(OpticalRay3::new(p2, d2), z_l1, 12.40, -0.94)?;

        let grad_a = |pp: [f64; 3]| {
            let za = pp[2] - z_l1;
            let r2 = pp[0] * pp[0] + pp[1] * pp[1];
            let n = (1.368 + dn_grin) + 0.049057 * za - 0.015427 * za * za - 0.001978 * r2;
            (
                n,
                [
                    -2.0 * 0.001978 * pp[0],
                    -2.0 * 0.001978 * pp[1],
                    0.049057 - 2.0 * 0.015427 * za,
                ],
            )
        };
        let grad_p = |pp: [f64; 3]| {
            let zp = pp[2] - z_eq;
            let r2 = pp[0] * pp[0] + pp[1] * pp[1];
            let n = (1.407 + dn_grin) - 0.006605 * zp * zp - 0.001978 * r2;
            (
                n,
                [
                    -2.0 * 0.001978 * pp[0],
                    -2.0 * 0.001978 * pp[1],
                    -2.0 * 0.006605 * zp,
                ],
            )
        };

        let (n_entry, _) = grad_a(p3);
        let d3 = snell_3d(d2, g3, n_aqueous, n_entry);
        let mut p = p3;
        let mut t = [n_entry * d3[0], n_entry * d3[1], n_entry * d3[2]];

        let dt = 0.04;
        for _ in 0..400 {
            let use_a = p[2] < z_eq;
            let (pn, tn) = if use_a {
                rk4_grin_step_3d(p, t, dt, &grad_a)
            } else {
                rk4_grin_step_3d(p, t, dt, &grad_p)
            };
            let (sag_l2, _) = conic_sag_and_grad_3d(pn[0], pn[1], -8.10, 0.96)?;
            if pn[2] >= z_l2 + sag_l2 {
                let (mut lo, mut hi) = (0.0, dt);
                for _ in 0..28 {
                    let mid = 0.5 * (lo + hi);
                    let (pm, _) = if use_a {
                        rk4_grin_step_3d(p, t, mid, &grad_a)
                    } else {
                        rk4_grin_step_3d(p, t, mid, &grad_p)
                    };
                    if pm[2] >= z_l2 + conic_sag_and_grad_3d(pm[0], pm[1], -8.10, 0.96)?.0 {
                        hi = mid;
                    } else {
                        lo = mid;
                    }
                }
                let mid = 0.5 * (lo + hi);
                (p, t) = if use_a {
                    rk4_grin_step_3d(p, t, mid, &grad_a)
                } else {
                    rk4_grin_step_3d(p, t, mid, &grad_p)
                };
                break;
            }
            (p, t) = (pn, tn);
        }

        let (n_exit, _) = grad_p(p);
        let (_, g_exit) = conic_sag_and_grad_3d(p[0], p[1], -8.10, 0.96)?;
        let d_exit = snell_3d(t, g_exit, n_exit, n_vitreous);
        let z_focus_mm = axial_focus_from_exit(p, d_exit);

        let (ret_pos, _) = intersect_conic_3d(OpticalRay3::new(p, d_exit), z_ret, -12.0, 0.0)?;
        Ok(CameraEyeTraceResult {
            retinal_pos_mm: ret_pos,
            exit_dir: d_exit,
            pupil_pos_mm: pupil_pos,
            z_focus_mm,
            sce_weight,
            passed_pupil,
        })
    }
}

// ---------------------------------------------------------------------------
// 2. Navarro (1985) / Escudero-Sanz (1999) Accommodating Eye + Hofstetter Presbyopia
// ---------------------------------------------------------------------------

#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub struct NavarroAccommodatingEye {
    /// Requested accommodation demand `[diopters]`.
    pub requested_accommodation_d: f64,
    /// Actual realized accommodation `[diopters]` clamped by Hofstetter's mean amplitude for `age_years`.
    pub realized_accommodation_d: f64,
    pub age_years: f64,
    pub aperture: ApertureMask,
    pub dispersion: DispersionModel,
}

impl NavarroAccommodatingEye {
    pub fn new(requested_accommodation_d: f64, age_years: f64, aperture: ApertureMask) -> Self {
        let (_, max_mean_d, _) = hofstetter_accommodative_amplitude(age_years);
        let realized = requested_accommodation_d.max(0.0).min(max_mean_d);
        Self {
            requested_accommodation_d: requested_accommodation_d.max(0.0),
            realized_accommodation_d: realized,
            age_years,
            aperture,
            dispersion: DispersionModel::AtchisonSmithCauchy,
        }
    }

    pub fn trace_ray(&self, ray_in: OpticalRay3, wavelength_nm: f64) -> Result<CameraEyeTraceResult, String> {
        let d_acc = self.realized_accommodation_d;
        let ln_d = (d_acc + 1.0).ln();

        let r_a_lens = 10.2 - 1.75 * ln_d;
        let q_a_lens = -3.1316 - 0.34 * ln_d;
        let r_p_lens = -6.0 + 0.2294 * ln_d;
        let q_p_lens = -1.0 - 0.125 * ln_d;
        let t_aq = 3.05 - 0.05 * ln_d;
        let t_lens = 4.0 + 0.1 * ln_d;
        let t_vit = 16.3203 - 0.05 * ln_d;
        let n_lens_base = 1.42 + 9e-5 * (10.0 * d_acc + d_acc * d_acc);

        let n_cornea = self.dispersion.index_at(1.376, wavelength_nm);
        let n_aq = self.dispersion.index_at(1.3374, wavelength_nm);
        let n_lens = self.dispersion.index_at(n_lens_base, wavelength_nm);
        let n_vit = self.dispersion.index_at(1.336, wavelength_nm);

        let z_c1 = 0.0;
        let z_c2 = 0.55;
        let z_l1 = z_c2 + t_aq;
        let z_l2 = z_l1 + t_lens;
        let z_ret = z_l2 + t_vit;

        let (p1, g1) = intersect_conic_3d(ray_in, z_c1, 7.72, -0.26)?;
        let d1 = snell_3d(ray_in.dir, g1, 1.0, n_cornea);

        let (p2, g2) = intersect_conic_3d(OpticalRay3::new(p1, d1), z_c2, 6.50, 0.0)?;
        let d2 = snell_3d(d1, g2, n_cornea, n_aq);

        let s_pup = (z_l1 - p2[2]) / d2[2];
        let pupil_pos = [p2[0] + s_pup * d2[0], p2[1] + s_pup * d2[1]];
        let passed_pupil = self.aperture.contains(pupil_pos[0], pupil_pos[1]);

        let (p3, g3) = intersect_conic_3d(OpticalRay3::new(p2, d2), z_l1, r_a_lens, q_a_lens)?;
        let d3 = snell_3d(d2, g3, n_aq, n_lens);

        let (p4, g4) = intersect_conic_3d(OpticalRay3::new(p3, d3), z_l2, r_p_lens, q_p_lens)?;
        let d_exit = snell_3d(d3, g4, n_lens, n_vit);
        let z_focus_mm = axial_focus_from_exit(p4, d_exit);

        let (ret_pos, _) = intersect_conic_3d(OpticalRay3::new(p4, d_exit), z_ret, -12.0, 0.0)?;
        Ok(CameraEyeTraceResult {
            retinal_pos_mm: ret_pos,
            exit_dir: d_exit,
            pupil_pos_mm: pupil_pos,
            z_focus_mm,
            sce_weight: stiles_crawford_efficiency(pupil_pos[0].hypot(pupil_pos[1]), 0.05),
            passed_pupil,
        })
    }
}

// ---------------------------------------------------------------------------
// 3. Atchison (2006) Model 1 3D Dual-GRIN Eye with Toric Retina
// ---------------------------------------------------------------------------

#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub struct Atchison2006Eye {
    pub aperture: ApertureMask,
    pub dispersion: DispersionModel,
}

impl Default for Atchison2006Eye {
    fn default() -> Self {
        Self {
            aperture: ApertureMask::Circular {
                radius_mm: 2.0,
                nasal_decentration_mm: 0.0,
            },
            dispersion: DispersionModel::AtchisonSmithCauchy,
        }
    }
}

impl Atchison2006Eye {
    pub fn trace_ray(&self, ray_in: OpticalRay3, wavelength_nm: f64) -> Result<CameraEyeTraceResult, String> {
        let n_cornea = self.dispersion.index_at(1.376, wavelength_nm);
        let n_aq = self.dispersion.index_at(1.336, wavelength_nm);
        let n_vit = self.dispersion.index_at(1.336, wavelength_nm);
        let scale_grin = self.dispersion.index_at(1.371, wavelength_nm) / 1.371;

        let (z_c1, z_c2, z_l1, z_eq, z_l2, z_ret) = (0.0, 0.55, 3.70, 5.14, 7.30, 23.58);

        let (p1, g1) = intersect_conic_3d(ray_in, z_c1, 7.77, -0.15)?;
        let d1 = snell_3d(ray_in.dir, g1, 1.0, n_cornea);

        let (p2, g2) = intersect_conic_3d(OpticalRay3::new(p1, d1), z_c2, 6.40, -0.275)?;
        let d2 = snell_3d(d1, g2, n_cornea, n_aq);

        let s_pup = (z_l1 - p2[2]) / d2[2];
        let pupil_pos = [p2[0] + s_pup * d2[0], p2[1] + s_pup * d2[1]];
        let passed_pupil = self.aperture.contains(pupil_pos[0], pupil_pos[1]);

        let (p3, g3) = intersect_conic_3d(OpticalRay3::new(p2, d2), z_l1, 11.48, -5.0)?;

        let grad_a = |pp: [f64; 3]| {
            let za = pp[2] - z_l1;
            let r2 = pp[0] * pp[0] + pp[1] * pp[1];
            let n0 = 1.371 + 0.0652778 * za - 0.0226659 * za * za - 0.0020399 * r2;
            (
                n0 * scale_grin,
                [
                    -2.0 * 0.0020399 * pp[0] * scale_grin,
                    -2.0 * 0.0020399 * pp[1] * scale_grin,
                    (0.0652778 - 2.0 * 0.0226659 * za) * scale_grin,
                ],
            )
        };
        let grad_b = |pp: [f64; 3]| {
            let zb = pp[2] - z_eq;
            let r2 = pp[0] * pp[0] + pp[1] * pp[1];
            let n0 = 1.418 - 0.0100737 * zb * zb - 0.0020399 * r2;
            (
                n0 * scale_grin,
                [
                    -2.0 * 0.0020399 * pp[0] * scale_grin,
                    -2.0 * 0.0020399 * pp[1] * scale_grin,
                    (-2.0 * 0.0100737 * zb) * scale_grin,
                ],
            )
        };

        let (n_entry, _) = grad_a(p3);
        let d3 = snell_3d(d2, g3, n_aq, n_entry);
        let mut p = p3;
        let mut t = [n_entry * d3[0], n_entry * d3[1], n_entry * d3[2]];

        let dt = 0.04;
        for _ in 0..400 {
            let use_a = p[2] < z_eq;
            let (pn, tn) = if use_a {
                rk4_grin_step_3d(p, t, dt, &grad_a)
            } else {
                rk4_grin_step_3d(p, t, dt, &grad_b)
            };
            let (sag_l2, _) = conic_sag_and_grad_3d(pn[0], pn[1], -5.90, -2.0)?;
            if pn[2] >= z_l2 + sag_l2 {
                let (mut lo, mut hi) = (0.0, dt);
                for _ in 0..28 {
                    let mid = 0.5 * (lo + hi);
                    let (pm, _) = if use_a {
                        rk4_grin_step_3d(p, t, mid, &grad_a)
                    } else {
                        rk4_grin_step_3d(p, t, mid, &grad_b)
                    };
                    if pm[2] >= z_l2 + conic_sag_and_grad_3d(pm[0], pm[1], -5.90, -2.0)?.0 {
                        hi = mid;
                    } else {
                        lo = mid;
                    }
                }
                let mid = 0.5 * (lo + hi);
                (p, t) = if use_a {
                    rk4_grin_step_3d(p, t, mid, &grad_a)
                } else {
                    rk4_grin_step_3d(p, t, mid, &grad_b)
                };
                break;
            }
            (p, t) = (pn, tn);
        }

        let (n_exit, _) = grad_b(p);
        let (_, g_exit) = conic_sag_and_grad_3d(p[0], p[1], -5.90, -2.0)?;
        let d_exit = snell_3d(t, g_exit, n_exit, n_vit);
        let z_focus_mm = axial_focus_from_exit(p, d_exit);

        let (ret_pos, _) =
            intersect_toric_3d(OpticalRay3::new(p, d_exit), z_ret, -12.91, -12.72, 0.25, 0.27)?;
        Ok(CameraEyeTraceResult {
            retinal_pos_mm: ret_pos,
            exit_dir: d_exit,
            pupil_pos_mm: pupil_pos,
            z_focus_mm,
            sce_weight: stiles_crawford_efficiency(pupil_pos[0].hypot(pupil_pos[1]), 0.05),
            passed_pupil,
        })
    }
}

// ---------------------------------------------------------------------------
// 4. Gullstrand No. 1 Exact 6-Surface Schematic Eye
// ---------------------------------------------------------------------------

#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub struct GullstrandExactEye {
    pub aperture: ApertureMask,
}

impl Default for GullstrandExactEye {
    fn default() -> Self {
        Self {
            aperture: ApertureMask::Circular {
                radius_mm: 2.0,
                nasal_decentration_mm: 0.0,
            },
        }
    }
}

impl GullstrandExactEye {
    pub fn trace_ray(&self, ray_in: OpticalRay3) -> Result<CameraEyeTraceResult, String> {
        let surfaces: [(f64, f64, f64, f64); 6] = [
            (0.0, 7.70, 1.0, 1.376),
            (0.50, 6.80, 1.376, 1.336),
            (3.60, 10.00, 1.336, 1.386),
            (4.146, 7.911, 1.386, 1.406),
            (6.565, -5.76, 1.406, 1.386),
            (7.20, -6.00, 1.386, 1.336),
        ];

        let mut ray = ray_in;
        let mut pupil_pos = [0.0, 0.0];
        let mut passed_pupil = true;
        for (idx, &(zv, r, n1, n2)) in surfaces.iter().enumerate() {
            if idx == 2 {
                let s_pup = (3.60 - ray.pos_mm[2]) / ray.dir[2];
                pupil_pos = [
                    ray.pos_mm[0] + s_pup * ray.dir[0],
                    ray.pos_mm[1] + s_pup * ray.dir[1],
                ];
                passed_pupil = self.aperture.contains(pupil_pos[0], pupil_pos[1]);
            }
            let (p, g) = intersect_conic_3d(ray, zv, r, 0.0)?;
            let d = snell_3d(ray.dir, g, n1, n2);
            ray = OpticalRay3::new(p, d);
        }

        let z_focus_mm = axial_focus_from_exit(ray.pos_mm, ray.dir);
        let (ret_pos, _) = intersect_conic_3d(ray, 24.0, -12.0, 0.0)?;
        Ok(CameraEyeTraceResult {
            retinal_pos_mm: ret_pos,
            exit_dir: ray.dir,
            pupil_pos_mm: pupil_pos,
            z_focus_mm,
            sce_weight: 1.0,
            passed_pupil,
        })
    }
}

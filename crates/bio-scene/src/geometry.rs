//! Analytical primitives, BVH-accelerated scene queries, and polarimetric photon-flux ray evaluation.

use crate::material::{fresnel_reflection_mueller, Material};
use crate::math::{Aabb, Bvh, Ray, Vec3};
use crate::media::{RayleighSky, UnderwaterMedium};
use crate::spectral::{PolarizedPhotonSample, PhotonSpectrum};
use bio_optics::StokesVec;
use serde::{Deserialize, Serialize};

/// Analytical geometric primitives with exact surface normals and UV coordinates.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub enum Shape {
    Sphere {
        center: Vec3,
        radius: f64,
    },
    /// Finite parallelogram quad defined by `origin` and edge vectors `u_vec`, `v_vec`.
    Quad {
        origin: Vec3,
        u_vec: Vec3,
        v_vec: Vec3,
    },
    /// Circular disk centered at `center` with unit `normal` and `radius`.
    Disk {
        center: Vec3,
        normal: Vec3,
        radius: f64,
    },
}

/// Ray-primitive intersection record.
#[derive(Debug, Clone, Copy)]
pub struct HitRecord {
    pub t: f64,
    pub point: Vec3,
    pub normal: Vec3,
    pub uv: (f64, f64),
    pub prim_index: usize,
}

impl Shape {
    pub fn bounds(&self) -> Aabb {
        let eps = Vec3::new(1e-5, 1e-5, 1e-5);
        match *self {
            Shape::Sphere { center, radius } => {
                let r = Vec3::new(radius, radius, radius);
                Aabb::new(center - r, center + r)
            }
            Shape::Quad {
                origin,
                u_vec,
                v_vec,
            } => {
                let p0 = origin;
                let p1 = origin + u_vec;
                let p2 = origin + v_vec;
                let p3 = origin + u_vec + v_vec;
                let b = Aabb::empty()
                    .expand_point(p0)
                    .expand_point(p1)
                    .expand_point(p2)
                    .expand_point(p3);
                Aabb::new(b.min - eps, b.max + eps)
            }
            Shape::Disk {
                center,
                radius,
                ..
            } => {
                let r = Vec3::new(radius, radius, radius) + eps;
                Aabb::new(center - r, center + r)
            }
        }
    }

    pub fn intersect(&self, ray: &Ray, t_max: f64, prim_index: usize) -> Option<HitRecord> {
        match *self {
            Shape::Sphere { center, radius } => {
                let oc = ray.origin - center;
                let b = oc.dot(ray.direction);
                let c = oc.length_sq() - radius * radius;
                let disc = b * b - c;
                if disc < 0.0 {
                    return None;
                }
                let sq = disc.sqrt();
                let mut t = -b - sq;
                if t < ray.t_min || t > t_max {
                    t = -b + sq;
                    if t < ray.t_min || t > t_max {
                        return None;
                    }
                }
                let point = ray.at(t);
                let normal = (point - center) / radius;
                let u = 0.5 + normal.z.atan2(normal.x) / (2.0 * std::f64::consts::PI);
                let v = 0.5 - normal.y.clamp(-1.0, 1.0).asin() / std::f64::consts::PI;
                Some(HitRecord {
                    t,
                    point,
                    normal,
                    uv: (u, v),
                    prim_index,
                })
            }
            Shape::Quad {
                origin,
                u_vec,
                v_vec,
            } => {
                let n_raw = u_vec.cross(v_vec);
                let n_len = n_raw.length();
                if n_len < 1e-15 {
                    return None;
                }
                let normal = n_raw / n_len;
                let denom = ray.direction.dot(normal);
                if denom.abs() < 1e-12 {
                    return None;
                }
                let t = (origin - ray.origin).dot(normal) / denom;
                if t < ray.t_min || t > t_max {
                    return None;
                }
                let p = ray.at(t);
                let d = p - origin;
                let uu = u_vec.dot(u_vec);
                let uv_dot = u_vec.dot(v_vec);
                let vv = v_vec.dot(v_vec);
                let du = d.dot(u_vec);
                let dv = d.dot(v_vec);
                let det = uu * vv - uv_dot * uv_dot;
                if det.abs() < 1e-15 {
                    return None;
                }
                let u = (du * vv - dv * uv_dot) / det;
                let v = (uu * dv - uv_dot * du) / det;
                if (0.0..=1.0).contains(&u) && (0.0..=1.0).contains(&v) {
                    let oriented_n = if denom < 0.0 { normal } else { -normal };
                    Some(HitRecord {
                        t,
                        point: p,
                        normal: oriented_n,
                        uv: (u, v),
                        prim_index,
                    })
                } else {
                    None
                }
            }
            Shape::Disk {
                center,
                normal,
                radius,
            } => {
                let n = normal.normalized();
                let denom = ray.direction.dot(n);
                if denom.abs() < 1e-12 {
                    return None;
                }
                let t = (center - ray.origin).dot(n) / denom;
                if t < ray.t_min || t > t_max {
                    return None;
                }
                let p = ray.at(t);
                let d = p - center;
                if d.length_sq() > radius * radius {
                    return None;
                }
                let (e1, e2) = n.orthonormal_basis();
                let u = 0.5 + d.dot(e1) / (2.0 * radius);
                let v = 0.5 + d.dot(e2) / (2.0 * radius);
                let oriented_n = if denom < 0.0 { n } else { -n };
                Some(HitRecord {
                    t,
                    point: p,
                    normal: oriented_n,
                    uv: (u, v),
                    prim_index,
                })
            }
        }
    }
}

/// Scene object pairing an analytical `Shape` with a spectral/polarimetric `Material`.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Primitive {
    pub label: String,
    pub shape: Shape,
    pub material: Material,
}

/// Environmental background and ambient medium of a scene.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub enum Environment {
    /// Terrestrial Rayleigh sky with sun direction & polarization compass.
    TerrestrialSky {
        sky: RayleighSky,
        /// Direct solar/hemispheric photon irradiance illuminating diffuse surfaces.
        ambient_irradiance: PhotonSpectrum,
        ambient_ior: f64,
    },
    /// Submerged aquatic environment (Jerlov water + Snell's window + Duntley space-light).
    Underwater {
        medium: UnderwaterMedium,
        /// Downwelling photon irradiance at surface (`z = 0^-`).
        surface_irradiance: PhotonSpectrum,
    },
    /// Laboratory controlled uniform illuminant (for Macbeth, Siemens star, USAF targets).
    Laboratory {
        illuminant: PhotonSpectrum,
        background_irradiance_scale: f64,
        ambient_ior: f64,
    },
}

/// Complete spectral + polarimetric 3D scene accelerated by a BVH.
#[derive(Debug, Clone)]
pub struct Scene {
    pub name: String,
    pub primitives: Vec<Primitive>,
    pub environment: Environment,
    bvh: Bvh,
}

impl Scene {
    pub fn new(name: impl Into<String>, primitives: Vec<Primitive>, environment: Environment) -> Self {
        let bounds: Vec<Aabb> = primitives.iter().map(|p| p.shape.bounds()).collect();
        let bvh = Bvh::build(&bounds);
        Self {
            name: name.into(),
            primitives,
            environment,
            bvh,
        }
    }

    /// Find the closest ray-scene intersection via BVH traversal.
    pub fn intersect(&self, ray: &Ray) -> Option<HitRecord> {
        let mut closest: Option<HitRecord> = None;
        self.bvh.traverse(ray, |prim_idx, t_max| {
            if let Some(hit) = self.primitives[prim_idx].shape.intersect(ray, t_max, prim_idx) {
                let better = closest.is_none_or(|c| hit.t < c.t);
                if better {
                    closest = Some(hit);
                    return Some(hit.t);
                }
            }
            None
        });
        closest
    }

    /// Reference brute-force intersection (used for BVH verification tests).
    pub fn intersect_brute_force(&self, ray: &Ray) -> Option<HitRecord> {
        let mut closest: Option<HitRecord> = None;
        let mut t_max = ray.t_max;
        for (idx, prim) in self.primitives.iter().enumerate() {
            if let Some(hit) = prim.shape.intersect(ray, t_max, idx) {
                t_max = hit.t;
                closest = Some(hit);
            }
        }
        closest
    }

    /// Evaluate polarized photon radiance `[photons / (s * m^2 * sr * nm)]` along a viewing ray
    /// at a single wavelength `wavelength_nm`, including Fresnel reflection polarization,
    /// chiral circular polarization, Rayleigh skylight, Snell's window, and Duntley water attenuation.
    pub fn evaluate_ray(&self, ray: &Ray, wavelength_nm: f64) -> PolarizedPhotonSample {
        let hit = match self.intersect(ray) {
            Some(h) => h,
            None => return self.evaluate_background(ray.direction, wavelength_nm),
        };

        let prim = &self.primitives[hit.prim_index];
        let view_out = -ray.direction; // from surface toward camera
        let n = hit.normal.normalized();

        // Ambient irradiance arriving at the hit point (with underwater depth filtering if submerged)
        let (irrad_q, ambient_ior) = match &self.environment {
            Environment::TerrestrialSky {
                ambient_irradiance,
                ambient_ior,
                ..
            } => (ambient_irradiance.eval(wavelength_nm), *ambient_ior),
            Environment::Underwater {
                medium,
                surface_irradiance,
            } => {
                let depth_here = (medium.observer_depth_m - hit.point.y).max(0.0);
                let t_depth = medium.downwelling_transmittance(depth_here, wavelength_nm);
                (surface_irradiance.eval(wavelength_nm) * t_depth, medium.n_water)
            }
            Environment::Laboratory {
                illuminant,
                ambient_ior,
                ..
            } => (illuminant.eval(wavelength_nm), *ambient_ior),
        };

        // Surface reference frame
        let s_axis = {
            let perp = n.cross(view_out);
            if perp.length_sq() > 1e-12 {
                perp.normalized()
            } else {
                view_out.orthonormal_basis().0
            }
        };

        let surface_sample = match &prim.material {
            Material::Emissive {
                photon_radiance,
                polarization,
                ..
            } => {
                let i = photon_radiance.eval(wavelength_nm).max(0.0);
                let [q_f, u_f, v_f] = *polarization;
                PolarizedPhotonSample {
                    wavelength_nm,
                    stokes: StokesVec::new(i, i * q_f, i * u_f, i * v_f),
                    ref_axis: s_axis,
                }
            }
            Material::Dielectric {
                ior_a,
                ior_b,
                subsurface_reflectance,
                ..
            } => {
                let n2 = Material::dielectric_ior(*ior_a, *ior_b, wavelength_nm);
                let cos_i = view_out.dot(n).clamp(0.0, 1.0);
                // Specular reflection direction from surface into environment
                let refl_dir = (n * (2.0 * cos_i) - view_out).normalized();
                let env_in = self.evaluate_background(refl_dir, wavelength_nm);
                // Align incoming Stokes vector to plane-of-incidence s_axis
                let env_in_s = env_in.in_reference_frame(refl_dir, s_axis);
                let m_r = fresnel_reflection_mueller(cos_i, ambient_ior, n2);
                let spec_stokes = m_r.mul_vec(env_in_s.stokes);

                // Unpolarized subsurface diffuse backscatter (e.g. water body)
                let sub_r = subsurface_reflectance.eval(wavelength_nm);
                let sub_i = (irrad_q * sub_r) / std::f64::consts::PI;
                let total = StokesVec::new(
                    spec_stokes.s[0] + sub_i,
                    spec_stokes.s[1],
                    spec_stokes.s[2],
                    spec_stokes.s[3],
                );
                PolarizedPhotonSample {
                    wavelength_nm,
                    stokes: total,
                    ref_axis: s_axis,
                }
            }
            Material::ChiralCircularReflector { .. } => {
                let inc = irrad_q / std::f64::consts::PI;
                let stokes = prim.material.chiral_stokes_from_unpolarized(inc, wavelength_nm);
                PolarizedPhotonSample {
                    wavelength_nm,
                    stokes,
                    ref_axis: s_axis,
                }
            }
            _ => {
                // Lambertian, SiemensStar, Usaf1951Target, UvNectarGuideFlower
                let r = prim.material.diffuse_reflectance(wavelength_nm, hit.uv);
                let l_q = (irrad_q * r) / std::f64::consts::PI;
                PolarizedPhotonSample::unpolarized(wavelength_nm, l_q, s_axis)
            }
        };

        // Apply Duntley underwater path attenuation & in-scattered space-light if submerged
        if let Environment::Underwater { medium, .. } = &self.environment {
            let look_zenith = ray.direction.y.clamp(-1.0, 1.0).acos();
            let bg = medium.background_spacelight(ray.direction, wavelength_nm);
            let bg_in_s = bg.in_reference_frame(ray.direction, surface_sample.ref_axis);
            let c = medium.water_type.beam_attenuation_c_per_m(wavelength_nm);
            let kd = medium.water_type.kd_per_m(wavelength_nm);
            let c_eff = (c - kd * look_zenith.cos()).max(0.0);
            let t_path = (-c_eff * hit.t).exp();
            let stokes = StokesVec::new(
                surface_sample.stokes.s[0] * t_path + bg_in_s.stokes.s[0] * (1.0 - t_path),
                surface_sample.stokes.s[1] * t_path + bg_in_s.stokes.s[1] * (1.0 - t_path),
                surface_sample.stokes.s[2] * t_path + bg_in_s.stokes.s[2] * (1.0 - t_path),
                surface_sample.stokes.s[3] * t_path + bg_in_s.stokes.s[3] * (1.0 - t_path),
            );
            return PolarizedPhotonSample {
                wavelength_nm,
                stokes,
                ref_axis: surface_sample.ref_axis,
            };
        }

        surface_sample
    }

    /// Evaluate the environmental background along ray direction `dir` at `wavelength_nm`.
    pub fn evaluate_background(&self, dir: Vec3, wavelength_nm: f64) -> PolarizedPhotonSample {
        let k = dir.normalized();
        match &self.environment {
            Environment::TerrestrialSky { sky, .. } => {
                if k.y >= 0.0 {
                    sky.evaluate(k, wavelength_nm)
                } else {
                    // Ground albedo fallback (unpolarized 15% soil/foliage reflectance)
                    let sky_q = sky.evaluate(Vec3::Y, wavelength_nm).stokes.s[0];
                    PolarizedPhotonSample::unpolarized(
                        wavelength_nm,
                        sky_q * 0.15,
                        k.orthonormal_basis().0,
                    )
                }
            }
            Environment::Underwater { medium, .. } => {
                if k.y > 0.0 {
                    medium.evaluate_upward_water_surface(k, wavelength_nm).1
                } else {
                    medium.background_spacelight(k, wavelength_nm)
                }
            }
            Environment::Laboratory {
                illuminant,
                background_irradiance_scale,
                ..
            } => {
                let q = illuminant.eval(wavelength_nm) * *background_irradiance_scale / std::f64::consts::PI;
                PolarizedPhotonSample::unpolarized(wavelength_nm, q, k.orthonormal_basis().0)
            }
        }
    }
}

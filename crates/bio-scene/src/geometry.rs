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
    /// 3D triangle defined by vertices `v0, v1, v2` (Möller–Trumbore intersection).
    Triangle {
        v0: Vec3,
        v1: Vec3,
        v2: Vec3,
    },
    /// Finite capped 3D cylinder extending from `base` along unit `axis` for `height` with `radius`.
    Cylinder {
        base: Vec3,
        axis: Vec3,
        radius: f64,
        height: f64,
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
            Shape::Triangle { v0, v1, v2 } => {
                let b = Aabb::empty()
                    .expand_point(v0)
                    .expand_point(v1)
                    .expand_point(v2);
                Aabb::new(b.min - eps, b.max + eps)
            }
            Shape::Cylinder {
                base,
                axis,
                radius,
                height,
            } => {
                let a = axis.normalized();
                let top = base + a * height;
                let r = Vec3::new(radius, radius, radius) + eps;
                Aabb::empty()
                    .expand_point(base - r)
                    .expand_point(base + r)
                    .expand_point(top - r)
                    .expand_point(top + r)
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
            Shape::Triangle { v0, v1, v2 } => {
                let e1 = v1 - v0;
                let e2 = v2 - v0;
                let pvec = ray.direction.cross(e2);
                let det = e1.dot(pvec);
                if det.abs() < 1e-12 {
                    return None;
                }
                let inv_det = 1.0 / det;
                let tvec = ray.origin - v0;
                let u = tvec.dot(pvec) * inv_det;
                if !(0.0..=1.0).contains(&u) {
                    return None;
                }
                let qvec = tvec.cross(e1);
                let v = ray.direction.dot(qvec) * inv_det;
                if v < 0.0 || u + v > 1.0 {
                    return None;
                }
                let t = e2.dot(qvec) * inv_det;
                if t < ray.t_min || t > t_max {
                    return None;
                }
                let n_raw = e1.cross(e2);
                let n_len = n_raw.length();
                if n_len < 1e-15 {
                    return None;
                }
                let mut n = n_raw / n_len;
                if ray.direction.dot(n) > 0.0 {
                    n = -n;
                }
                Some(HitRecord {
                    t,
                    point: ray.at(t),
                    normal: n,
                    uv: (u, v),
                    prim_index,
                })
            }
            Shape::Cylinder {
                base,
                axis,
                radius,
                height,
            } => {
                let a = axis.normalized();
                let oc = ray.origin - base;
                let d_dot_a = ray.direction.dot(a);
                let oc_dot_a = oc.dot(a);
                let d_perp = ray.direction - a * d_dot_a;
                let oc_perp = oc - a * oc_dot_a;

                let qa = d_perp.length_sq();
                let qb = 2.0 * d_perp.dot(oc_perp);
                let qc = oc_perp.length_sq() - radius * radius;

                let mut best_t = t_max;
                let mut best_hit: Option<HitRecord> = None;

                // Side wall intersection
                if qa > 1e-15 {
                    let disc = qb * qb - 4.0 * qa * qc;
                    if disc >= 0.0 {
                        let sq = disc.sqrt();
                        for t in [(-qb - sq) / (2.0 * qa), (-qb + sq) / (2.0 * qa)] {
                            if t >= ray.t_min && t <= best_t {
                                let p = ray.at(t);
                                let h = (p - base).dot(a);
                                if h >= 0.0 && h <= height {
                                    let radial = (p - (base + a * h)).normalized();
                                    let normal = if ray.direction.dot(radial) < 0.0 {
                                        radial
                                    } else {
                                        -radial
                                    };
                                    best_t = t;
                                    best_hit = Some(HitRecord {
                                        t,
                                        point: p,
                                        normal,
                                        uv: (0.5, (h / height.max(1e-9)).clamp(0.0, 1.0)),
                                        prim_index,
                                    });
                                }
                            }
                        }
                    }
                }

                // Bottom and top end caps
                if d_dot_a.abs() > 1e-12 {
                    for (cap_h, cap_n) in [(0.0, -a), (height, a)] {
                        let cap_center = base + a * cap_h;
                        let t = (cap_center - ray.origin).dot(a) / d_dot_a;
                        if t >= ray.t_min && t <= best_t {
                            let p = ray.at(t);
                            if (p - cap_center).length_sq() <= radius * radius {
                                let normal = if ray.direction.dot(cap_n) < 0.0 {
                                    cap_n
                                } else {
                                    -cap_n
                                };
                                best_t = t;
                                best_hit = Some(HitRecord {
                                    t,
                                    point: p,
                                    normal,
                                    uv: (0.5, 0.5),
                                    prim_index,
                                });
                            }
                        }
                    }
                }

                best_hit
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

/// Spectral point light source (e.g., nighttime vehicle headlights, bioluminescent lanterns)
/// emitting photon intensity `[photons / (s * sr * nm)]`.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PointLight {
    pub position: Vec3,
    pub intensity: PhotonSpectrum,
    /// Softening radius `[m]` preventing inverse-square singularity near emitters.
    pub radius_m: f64,
}

/// Complete spectral + polarimetric 3D scene accelerated by a BVH.
#[derive(Debug, Clone)]
pub struct Scene {
    pub name: String,
    pub primitives: Vec<Primitive>,
    pub environment: Environment,
    pub point_lights: Vec<PointLight>,
    /// When `true`, enables directional sun + BVH cast shadows, hemisphere fill, point lights,
    /// Blinn-Phong specular sheen, and 1-bounce 3D Fresnel reflections (off by default for flat calibration scenes).
    pub realistic_3d_shading: bool,
    /// Optional terrestrial atmospheric visibility distance `[m]` for subtle Rayleigh aerial perspective.
    pub aerial_visibility_m: Option<f64>,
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
            point_lights: Vec::new(),
            realistic_3d_shading: false,
            aerial_visibility_m: None,
            bvh,
        }
    }

    /// Enable physically shaded 3D lighting (sun + BVH cast shadows + hemisphere sky fill + 1-bounce reflections).
    pub fn with_realistic_3d_shading(mut self, enabled: bool) -> Self {
        self.realistic_3d_shading = enabled;
        self
    }

    /// Attach spectral point lights (e.g., car headlights) to the scene.
    pub fn with_point_lights(mut self, lights: Vec<PointLight>) -> Self {
        self.point_lights = lights;
        self
    }

    /// Set terrestrial atmospheric aerial-perspective visibility range `[m]`.
    pub fn with_aerial_visibility(mut self, visibility_m: f64) -> Self {
        self.aerial_visibility_m = Some(visibility_m.max(1.0));
        self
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

    /// Fast shadow-ray occlusion test via BVH (ignores emissive primitives so lights don't self-shadow).
    pub fn is_occluded(&self, origin: Vec3, dir: Vec3, max_dist: f64) -> bool {
        let mut shadow_ray = Ray::new(origin, dir);
        shadow_ray.t_min = 1e-3;
        shadow_ray.t_max = max_dist;
        let mut occluded = false;
        self.bvh.traverse(&shadow_ray, |prim_idx, t_max| {
            if occluded {
                return Some(0.0);
            }
            if matches!(self.primitives[prim_idx].material, Material::Emissive { .. }) {
                return None;
            }
            if let Some(hit) = self.primitives[prim_idx].shape.intersect(&shadow_ray, t_max, prim_idx) {
                if hit.t < max_dist {
                    occluded = true;
                    return Some(hit.t);
                }
            }
            None
        });
        occluded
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
        self.evaluate_ray_depth(ray, wavelength_nm, 2)
    }

    fn evaluate_ray_depth(
        &self,
        ray: &Ray,
        wavelength_nm: f64,
        depth: u8,
    ) -> PolarizedPhotonSample {
        let hit = match self.intersect(ray) {
            Some(h) => h,
            None => return self.evaluate_background(ray.direction, wavelength_nm),
        };

        let prim = &self.primitives[hit.prim_index];
        let view_out = -ray.direction; // from surface toward camera
        let mut n = hit.normal.normalized();

        // Perturb surface normal smoothly for rippled dielectric water
        if let Material::RippledWater {
            ripple_amplitude,
            ripple_freq,
            ..
        } = &prim.material
        {
            if *ripple_amplitude > 0.0 {
                let p = hit.point;
                let f = *ripple_freq;
                let dx = ripple_amplitude
                    * ((p.x * f + p.z * f * 0.7).cos()
                        + 0.6 * (p.x * f * 1.9 - p.z * f * 1.3).cos());
                let dz = ripple_amplitude
                    * (0.8 * (p.z * f * 1.2 - p.x * f * 0.5).cos()
                        + 0.5 * (p.x * f * 1.5 + p.z * f * 2.1).cos());
                n = (n + Vec3::new(dx, 0.0, dz)).normalized();
                if n.dot(view_out) < 0.02 {
                    n = hit.normal.normalized();
                }
            }
        }

        // Ambient irradiance arriving at the hit point (with underwater depth filtering if submerged)
        let (irrad_q, ambient_ior, sun_dir_opt) = match &self.environment {
            Environment::TerrestrialSky {
                sky,
                ambient_irradiance,
                ambient_ior,
            } => (
                ambient_irradiance.eval(wavelength_nm),
                *ambient_ior,
                Some(sky.sun_dir.normalized()),
            ),
            Environment::Underwater {
                medium,
                surface_irradiance,
            } => {
                let depth_here = (medium.observer_depth_m - hit.point.y).max(0.0);
                let t_depth = medium.downwelling_transmittance(depth_here, wavelength_nm);
                (
                    surface_irradiance.eval(wavelength_nm) * t_depth,
                    medium.n_water,
                    Some(medium.sky.sun_dir.normalized()),
                )
            }
            Environment::Laboratory {
                illuminant,
                ambient_ior,
                ..
            } => (illuminant.eval(wavelength_nm), *ambient_ior, None),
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

        // Helper for realistic 3D diffuse + specular irradiance when `realistic_3d_shading` is active
        let shade_3d_irradiance = |specularity: f64| -> (f64, f64) {
            if !self.realistic_3d_shading {
                return (irrad_q, 0.0);
            }
            // Sky hemisphere ambient fill (softly grounded by surface normal y)
            let hemi = 0.24 * (0.45 + 0.55 * n.y.clamp(-1.0, 1.0)).max(0.08);
            let mut diff_q = irrad_q * hemi;
            let mut spec_q = 0.0;

            if let Some(sun_dir) = sun_dir_opt {
                if sun_dir.y > 0.0 {
                    let ndotl = n.dot(sun_dir).max(0.0);
                    if ndotl > 0.0 {
                        let shadow_origin = hit.point + n * 2e-3;
                        if !self.is_occluded(shadow_origin, sun_dir, 1e5) {
                            diff_q += irrad_q * 0.92 * ndotl;
                            if specularity > 0.0 {
                                let half_v = (sun_dir + view_out).normalized();
                                let ndoth = n.dot(half_v).max(0.0);
                                spec_q += irrad_q * specularity * ndoth.powf(40.0) * 0.35;
                            }
                        }
                    }
                }
            }

            // Direct illumination from all spectral point lights (e.g., car headlights)
            for pl in &self.point_lights {
                let to_l = pl.position - hit.point;
                let dist = to_l.length();
                if dist > 1e-4 {
                    let l_dir = to_l / dist;
                    let ndotl = n.dot(l_dir).max(0.0);
                    if ndotl > 0.0 {
                        let shadow_origin = hit.point + n * 2e-3;
                        if !self.is_occluded(shadow_origin, l_dir, (dist - pl.radius_m - 2e-2).max(0.05))
                        {
                            let atten = 1.0 / (dist * dist + pl.radius_m * pl.radius_m);
                            let pt_q = pl.intensity.eval(wavelength_nm) * atten;
                            diff_q += pt_q * ndotl;
                            if specularity > 0.0 {
                                let half_v = (l_dir + view_out).normalized();
                                let ndoth = n.dot(half_v).max(0.0);
                                spec_q += pt_q * specularity * ndoth.powf(48.0) * 0.45;
                            }
                        }
                    }
                }
            }

            (diff_q, spec_q)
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
            }
            | Material::RippledWater {
                ior_a,
                ior_b,
                subsurface_reflectance,
                ..
            } => {
                let n2 = Material::dielectric_ior(*ior_a, *ior_b, wavelength_nm);
                let cos_i = view_out.dot(n).clamp(0.0, 1.0);
                let refl_dir = (n * (2.0 * cos_i) - view_out).normalized();
                // Trace real 1-bounce 3D reflection ray when realistic 3D shading is enabled
                let env_in = if self.realistic_3d_shading && depth > 0 {
                    let mut r_ray = Ray::new(hit.point + n * 2e-3, refl_dir);
                    r_ray.t_min = 1e-3;
                    self.evaluate_ray_depth(&r_ray, wavelength_nm, depth - 1)
                } else {
                    self.evaluate_background(refl_dir, wavelength_nm)
                };
                // Align incoming Stokes vector to plane-of-incidence s_axis
                let env_in_s = env_in.in_reference_frame(refl_dir, s_axis);
                let m_r = fresnel_reflection_mueller(cos_i, ambient_ior, n2);
                let spec_stokes = m_r.mul_vec(env_in_s.stokes);

                // Unpolarized subsurface diffuse backscatter (water body)
                let (eff_irrad, _) = shade_3d_irradiance(0.0);
                let sub_r = subsurface_reflectance.eval(wavelength_nm);
                let sub_i = (eff_irrad * sub_r) / std::f64::consts::PI;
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
                let (eff_irrad, _) = shade_3d_irradiance(0.15);
                let inc = eff_irrad / std::f64::consts::PI;
                let stokes = prim.material.chiral_stokes_from_unpolarized(inc, wavelength_nm);
                PolarizedPhotonSample {
                    wavelength_nm,
                    stokes,
                    ref_axis: s_axis,
                }
            }
            Material::ProceduralSurface { specularity, .. } => {
                let (eff_irrad, spec_q) = shade_3d_irradiance(*specularity);
                let r = prim
                    .material
                    .diffuse_reflectance_3d(wavelength_nm, hit.uv, hit.point, n);
                let l_q = (eff_irrad * r + spec_q) / std::f64::consts::PI;
                PolarizedPhotonSample::unpolarized(wavelength_nm, l_q, s_axis)
            }
            _ => {
                // Lambertian, SiemensStar, Usaf1951Target, UvNectarGuideFlower
                let (eff_irrad, _) = shade_3d_irradiance(0.08);
                let r = prim.material.diffuse_reflectance(wavelength_nm, hit.uv);
                let l_q = (eff_irrad * r) / std::f64::consts::PI;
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

        // Apply subtle terrestrial Rayleigh aerial perspective when configured
        if let (Some(vis_m), Environment::TerrestrialSky { sky, .. }) =
            (self.aerial_visibility_m, &self.environment)
        {
            // Rayleigh scattering scales strongly as (550 / lambda)^4
            let rayleigh_scale = (550.0 / wavelength_nm.max(300.0)).powi(2).min(4.0);
            let t_air = (-(hit.t / vis_m) * rayleigh_scale).exp().clamp(0.0, 1.0);
            let horizon_dir = Vec3::new(ray.direction.x, 0.08, ray.direction.z).normalized();
            let haze = sky.evaluate(horizon_dir, wavelength_nm);
            let haze_in_s = haze.in_reference_frame(ray.direction, surface_sample.ref_axis);
            let stokes = StokesVec::new(
                surface_sample.stokes.s[0] * t_air + haze_in_s.stokes.s[0] * (1.0 - t_air),
                surface_sample.stokes.s[1] * t_air + haze_in_s.stokes.s[1] * (1.0 - t_air),
                surface_sample.stokes.s[2] * t_air + haze_in_s.stokes.s[2] * (1.0 - t_air),
                surface_sample.stokes.s[3] * t_air + haze_in_s.stokes.s[3] * (1.0 - t_air),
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
                    let mut sample = sky.evaluate(k, wavelength_nm);
                    // Add realistic solar disc glow when realistic_3d_shading is active
                    if self.realistic_3d_shading && sky.sun_dir.y > 0.0 {
                        let cos_s = k.dot(sky.sun_dir).clamp(-1.0, 1.0);
                        if cos_s > 0.996 {
                            let sun_glow = 18.0 * ((cos_s - 0.996) / 0.004).powi(2);
                            sample.stokes.s[0] *= 1.0 + sun_glow;
                        }
                    }
                    sample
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
                let q =
                    illuminant.eval(wavelength_nm) * *background_irradiance_scale / std::f64::consts::PI;
                PolarizedPhotonSample::unpolarized(wavelength_nm, q, k.orthonormal_basis().0)
            }
        }
    }
}

//! Lifelike, physically shaded 3D spectral & polarimetric scenes (`300–750 nm`, Stokes `S0..S3`):
//! 1. `meadow_3d_scene`: Sunlit 3D wildflower meadow with sculpted UV nectar-guide blooms, pine trees, hills & cast shadows.
//! 2. `night_road_3d_scene`: 3D nighttime wet highway with oncoming sedan, HDR Planckian headlights, point-light pools & wet puddle reflection.
//! 3. `coral_reef_3d_scene`: Submerged 3D tropical coral reef (Jerlov Oceanic I, Duntley depth fog, caustics) with sculpted Peacock Mantis Shrimp chiral signals.
//! 4. `lakeside_3d_scene`: 3D alpine lake reflecting snow-capped mountains, shoreline pines, wooden dock & polarized Rayleigh sky.

use crate::geometry::{Environment, PointLight, Primitive, Scene, Shape};
use crate::material::{Material, SurfacePattern};
use crate::math::Vec3;
use crate::media::{JerlovWaterType, RayleighSky, UnderwaterMedium};
use crate::spectral::{
    daylight_d65_photon_spectrum, planck_spectral_radiance_energy, EnergySpectrum, PhotonSpectrum,
    SpectralCurve, SpectralGrid,
};
use std::f64::consts::PI;

fn make_curve(fn_eval: impl Fn(f64) -> f64) -> SpectralCurve {
    let grid = SpectralGrid::coarse_bio_10nm();
    let vals: Vec<f64> = grid
        .wavelengths_nm
        .iter()
        .map(|&lam| fn_eval(lam).clamp(0.015, 0.96))
        .collect();
    SpectralCurve::from_samples(grid.wavelengths_nm, vals)
}

fn gauss(lam: f64, mu: f64, sigma: f64) -> f64 {
    let d = (lam - mu) / sigma;
    (-0.5 * d * d).exp()
}

fn sigmoid(lam: f64, cut: f64, width: f64) -> f64 {
    1.0 / (1.0 + (-(lam - cut) / width).exp())
}

/// True biological chlorophyll foliage reflectance (green peak ~550 nm, UV-dark, strong 705 nm NIR red-edge).
fn chlorophyll_curve(brightness: f64) -> SpectralCurve {
    make_curve(|l| {
        let green = 0.24 * brightness * gauss(l, 550.0, 38.0);
        let red_edge = 0.45 * brightness * sigmoid(l, 705.0, 12.0);
        0.03 + green + red_edge
    })
}

/// Helper: add an axis-aligned 3D box composed of 6 `Quad`s.
fn push_box(
    prims: &mut Vec<Primitive>,
    label: &str,
    min: Vec3,
    max: Vec3,
    material: Material,
) {
    let dx = Vec3::new(max.x - min.x, 0.0, 0.0);
    let dy = Vec3::new(0.0, max.y - min.y, 0.0);
    let dz = Vec3::new(0.0, 0.0, max.z - min.z);
    let faces = [
        (Vec3::new(min.x, min.y, max.z), dx, dy), // front (+z)
        (Vec3::new(min.x, min.y, min.z), dx, dy), // back (-z)
        (Vec3::new(min.x, max.y, min.z), dx, dz), // top (+y)
        (Vec3::new(min.x, min.y, min.z), dx, dz), // bottom (-y)
        (Vec3::new(min.x, min.y, min.z), dz, dy), // left (-x)
        (Vec3::new(max.x, min.y, min.z), dz, dy), // right (+x)
    ];
    for (idx, (o, u, v)) in faces.into_iter().enumerate() {
        prims.push(Primitive {
            label: format!("{label}_f{idx}"),
            shape: Shape::Quad {
                origin: o,
                u_vec: u,
                v_vec: v,
            },
            material: material.clone(),
        });
    }
}

/// Helper: add a sculpted 3D pine tree (cylindrical bark trunk + 3 stacked 6-sided conical needle tiers).
fn push_pine_tree(
    prims: &mut Vec<Primitive>,
    label: &str,
    base: Vec3,
    height: f64,
    radius: f64,
    bark: &Material,
    needles: &Material,
) {
    let trunk_h = height * 0.34;
    prims.push(Primitive {
        label: format!("{label}_trunk"),
        shape: Shape::Cylinder {
            base,
            axis: Vec3::Y,
            radius: radius * 0.14,
            height: trunk_h,
        },
        material: bark.clone(),
    });

    // 3 overlapping conical tiers made of triangles
    let tiers = [
        (0.24, 0.62, 1.00),
        (0.46, 0.84, 0.76),
        (0.68, 1.00, 0.48),
    ];
    let sides = 7usize;
    for (ti, &(y_lo_f, y_hi_f, r_f)) in tiers.iter().enumerate() {
        let y_lo = base.y + height * y_lo_f;
        let y_hi = base.y + height * y_hi_f;
        let r = radius * r_f;
        let apex = Vec3::new(base.x, y_hi, base.z);
        for s in 0..sides {
            let a0 = (s as f64) * 2.0 * PI / (sides as f64) + (ti as f64) * 0.4;
            let a1 = ((s + 1) as f64) * 2.0 * PI / (sides as f64) + (ti as f64) * 0.4;
            let v0 = Vec3::new(base.x + r * a0.cos(), y_lo, base.z + r * a0.sin());
            let v1 = Vec3::new(base.x + r * a1.cos(), y_lo, base.z + r * a1.sin());
            prims.push(Primitive {
                label: format!("{label}_t{ti}_s{s}"),
                shape: Shape::Triangle { v0, v1, v2: apex },
                material: needles.clone(),
            });
        }
    }
}

/// Helper: add a sculpted 3D faceted mountain peak built from 8 sloped ridges.
fn push_mountain_peak(
    prims: &mut Vec<Primitive>,
    label: &str,
    center_xz: Vec3,
    base_radius_x: f64,
    base_radius_z: f64,
    peak_height: f64,
    mat: &Material,
) {
    let apex = Vec3::new(center_xz.x, center_xz.y + peak_height, center_xz.z);
    let sides = 8usize;
    for s in 0..sides {
        let a0 = (s as f64) * 2.0 * PI / (sides as f64) + 0.15;
        let a1 = ((s + 1) as f64) * 2.0 * PI / (sides as f64) + 0.15;
        let j0 = 1.0 + 0.14 * (a0 * 3.0).sin();
        let j1 = 1.0 + 0.14 * (a1 * 3.0).sin();
        let v0 = Vec3::new(
            center_xz.x + base_radius_x * j0 * a0.cos(),
            center_xz.y,
            center_xz.z + base_radius_z * j0 * a0.sin(),
        );
        let v1 = Vec3::new(
            center_xz.x + base_radius_x * j1 * a1.cos(),
            center_xz.y,
            center_xz.z + base_radius_z * j1 * a1.sin(),
        );
        prims.push(Primitive {
            label: format!("{label}_f{s}"),
            shape: Shape::Triangle { v0, v1, v2: apex },
            material: mat.clone(),
        });
    }
}

/// Helper: add a sculpted 3D wildflower with stem, leaves, raised seed dome, and 10 tilted 3D UV-guided petals!
#[allow(clippy::too_many_arguments)]
fn push_3d_uv_flower(
    prims: &mut Vec<Primitive>,
    label: &str,
    base: Vec3,
    stem_height: f64,
    bloom_radius: f64,
    tilt_toward: Vec3,
    stem_mat: &Material,
    seed_mat: &Material,
    petal_inner_uv_dark: &Material,
    petal_outer_uv_bright: &Material,
) {
    let top = base + Vec3::new(0.0, stem_height, 0.0);
    prims.push(Primitive {
        label: format!("{label}_stem"),
        shape: Shape::Cylinder {
            base,
            axis: Vec3::Y,
            radius: bloom_radius * 0.065,
            height: stem_height,
        },
        material: stem_mat.clone(),
    });

    // Two angled 3D stem leaves
    for (li, side) in [-1.0_f64, 1.0].iter().enumerate() {
        let ly = base.y + stem_height * (0.38 + 0.14 * (li as f64));
        let root = Vec3::new(base.x, ly, base.z);
        let tip = root + Vec3::new(side * bloom_radius * 0.95, bloom_radius * 0.25, bloom_radius * 0.25);
        let mid_a = root + Vec3::new(side * bloom_radius * 0.45, bloom_radius * 0.28, -bloom_radius * 0.18);
        let mid_b = root + Vec3::new(side * bloom_radius * 0.45, bloom_radius * 0.06, bloom_radius * 0.34);
        prims.push(Primitive {
            label: format!("{label}_leaf{li}_a"),
            shape: Shape::Triangle { v0: root, v1: mid_a, v2: tip },
            material: stem_mat.clone(),
        });
        prims.push(Primitive {
            label: format!("{label}_leaf{li}_b"),
            shape: Shape::Triangle { v0: root, v1: tip, v2: mid_b },
            material: stem_mat.clone(),
        });
    }

    // Orthonormal bloom frame facing `tilt_toward`
    let fwd = tilt_toward.normalized();
    let (u_ax, v_ax) = fwd.orthonormal_basis();

    // Raised 3D dark-brown seed dome at bloom center
    let dome_r = bloom_radius * 0.24;
    prims.push(Primitive {
        label: format!("{label}_seed_dome"),
        shape: Shape::Sphere {
            center: top + fwd * (dome_r * 0.35),
            radius: dome_r,
        },
        material: seed_mat.clone(),
    });

    // 10 sculpted 3D cupped petals: inner half absorbs UV (bullseye), outer half strongly reflects UV!
    // Both halves share the EXACT SAME human-visible yellow reflectance curve (500-700 nm).
    let n_petals = 10usize;
    for p in 0..n_petals {
        let ang = (p as f64) * 2.0 * PI / (n_petals as f64);
        let radial = u_ax * ang.cos() + v_ax * ang.sin();
        let tangent = -u_ax * ang.sin() + v_ax * ang.cos();

        let p_root = top + radial * (bloom_radius * 0.16);
        let p_mid_l = top
            + radial * (bloom_radius * 0.56)
            + tangent * (bloom_radius * 0.20)
            + fwd * (bloom_radius * 0.06);
        let p_mid_r = top
            + radial * (bloom_radius * 0.56)
            - tangent * (bloom_radius * 0.20)
            + fwd * (bloom_radius * 0.06);
        let p_tip = top + radial * bloom_radius + fwd * (bloom_radius * 0.16);

        // Inner UV-absorbing bullseye half
        prims.push(Primitive {
            label: format!("{label}_p{p}_in"),
            shape: Shape::Triangle {
                v0: p_root,
                v1: p_mid_l,
                v2: p_mid_r,
            },
            material: petal_inner_uv_dark.clone(),
        });
        // Outer UV-reflecting petal tip
        prims.push(Primitive {
            label: format!("{label}_p{p}_out"),
            shape: Shape::Triangle {
                v0: p_mid_l,
                v1: p_tip,
                v2: p_mid_r,
            },
            material: petal_outer_uv_bright.clone(),
        });
    }
}

/// Sunlit 3D Wildflower Meadow Scene (`meadow_3d`) with sculpted 3D UV nectar-guide blooms,
/// cast sun shadows, rolling hills, pine forest, and Rayleigh sky.
pub fn meadow_3d_scene() -> Scene {
    let grid = SpectralGrid::default_bio_5nm();
    let d65 = daylight_d65_photon_spectrum(&grid, 3200.0);
    let sky = RayleighSky::clear_day(38.0, 52.0, 0.78);

    let grass_mat = Material::ProceduralSurface {
        name: "meadow_grass".into(),
        primary: chlorophyll_curve(0.85),
        secondary: chlorophyll_curve(1.25),
        pattern: SurfacePattern::MeadowGrass,
        specularity: 0.08,
    };
    let stem_mat = Material::Lambertian {
        name: "flower_stem_chlorophyll".into(),
        reflectance: chlorophyll_curve(0.95),
    };
    let bark_mat = Material::Lambertian {
        name: "pine_bark".into(),
        reflectance: make_curve(|l| 0.04 + 0.16 * sigmoid(l, 560.0, 45.0)),
    };
    let pine_needles = Material::ProceduralSurface {
        name: "pine_canopy".into(),
        primary: chlorophyll_curve(0.55),
        secondary: chlorophyll_curve(0.90),
        pattern: SurfacePattern::TreeFoliage,
        specularity: 0.05,
    };
    let hill_mat = Material::ProceduralSurface {
        name: "distant_hill".into(),
        primary: chlorophyll_curve(0.70),
        secondary: chlorophyll_curve(1.05),
        pattern: SurfacePattern::MeadowGrass,
        specularity: 0.02,
    };
    let seed_mat = Material::Lambertian {
        name: "flower_seed_head".into(),
        reflectance: make_curve(|l| 0.025 + 0.09 * sigmoid(l, 590.0, 35.0)),
    };
    let stone_mat = Material::Lambertian {
        name: "river_stone".into(),
        reflectance: make_curve(|l| 0.18 + 0.10 * sigmoid(l, 520.0, 60.0)),
    };

    // Identical visible yellow (500-700 nm), contrasting UV-A (320-380 nm)
    let vis_yellow = |l: f64| 0.035 + 0.76 * sigmoid(l, 505.0, 12.0);
    let petal_inner = Material::Lambertian {
        name: "petal_uv_absorbing_bullseye".into(),
        reflectance: make_curve(vis_yellow),
    };
    let petal_outer = Material::Lambertian {
        name: "petal_uv_reflecting_tip".into(),
        reflectance: make_curve(|l| (vis_yellow(l) + 0.68 * gauss(l, 350.0, 26.0)).min(0.95)),
    };

    let mut prims = Vec::new();

    // Meadow ground plane
    prims.push(Primitive {
        label: "meadow_ground".into(),
        shape: Shape::Quad {
            origin: Vec3::new(-60.0, 0.0, -70.0),
            u_vec: Vec3::new(120.0, 0.0, 0.0),
            v_vec: Vec3::new(0.0, 0.0, 90.0),
        },
        material: grass_mat,
    });

    // Distant sunlit green hills
    push_mountain_peak(
        &mut prims,
        "hill_left",
        Vec3::new(-18.0, 0.0, -34.0),
        22.0,
        14.0,
        7.5,
        &hill_mat,
    );
    push_mountain_peak(
        &mut prims,
        "hill_right",
        Vec3::new(20.0, 0.0, -38.0),
        24.0,
        15.0,
        9.0,
        &hill_mat,
    );

    // Midground pine treeline
    let trees = [
        (-9.5, -18.0, 6.2, 2.0),
        (-5.2, -16.5, 5.4, 1.7),
        (-1.4, -19.5, 6.8, 2.1),
        (3.8, -17.0, 5.8, 1.9),
        (7.8, -15.5, 6.4, 2.0),
        (11.5, -20.0, 7.2, 2.2),
    ];
    for (i, &(x, z, h, r)) in trees.iter().enumerate() {
        push_pine_tree(
            &mut prims,
            &format!("pine_{i}"),
            Vec3::new(x, 0.0, z),
            h,
            r,
            &bark_mat,
            &pine_needles,
        );
    }

    // Foreground smooth pebbles for depth & scale
    for (i, &(x, z, r)) in [(-0.75, 0.45, 0.10), (0.85, 0.25, 0.13), (0.35, -0.55, 0.09)]
        .iter()
        .enumerate()
    {
        prims.push(Primitive {
            label: format!("stone_{i}"),
            shape: Shape::Sphere {
                center: Vec3::new(x, r * 0.65, z),
                radius: r,
            },
            material: stone_mat.clone(),
        });
    }

    // 6 sculpted 3D wildflowers at varied positions, heights, and tilts facing the camera/sun
    let flowers = [
        (Vec3::new(-0.02, 0.0, 0.15), 0.56, 0.29, Vec3::new(0.05, 0.42, 0.90)),
        (Vec3::new(-0.56, 0.0, -0.15), 0.48, 0.25, Vec3::new(0.28, 0.46, 0.84)),
        (Vec3::new(0.54, 0.0, -0.05), 0.52, 0.26, Vec3::new(-0.24, 0.44, 0.86)),
        (Vec3::new(-0.34, 0.0, -0.85), 0.64, 0.27, Vec3::new(0.12, 0.35, 0.93)),
        (Vec3::new(0.38, 0.0, -1.05), 0.68, 0.28, Vec3::new(-0.15, 0.36, 0.92)),
        (Vec3::new(0.95, 0.0, -0.95), 0.58, 0.24, Vec3::new(-0.30, 0.42, 0.85)),
    ];
    for (i, &(base, h, rad, tilt)) in flowers.iter().enumerate() {
        push_3d_uv_flower(
            &mut prims,
            &format!("flower_{i}"),
            base,
            h,
            rad,
            tilt,
            &stem_mat,
            &seed_mat,
            &petal_inner,
            &petal_outer,
        );
    }

    Scene::new(
        "meadow_3d",
        prims,
        Environment::TerrestrialSky {
            sky,
            ambient_irradiance: d65,
            ambient_ior: 1.0,
        },
    )
    .with_realistic_3d_shading(true)
    .with_aerial_visibility(280.0)
}

/// 3D Nighttime Wet Highway with Oncoming Car Headlights (`night_road_3d`).
/// Showcases HDR CIE 146:2002 disability glare, van de Kraats lens yellowing,
/// Fresnel wet-puddle headlight reflections, and nocturnal cat tapetum sensitivity!
pub fn night_road_3d_scene() -> Scene {
    let grid = SpectralGrid::default_bio_5nm();
    // Moonlit midnight ambient (~0.32 cd/m^2) so dark roadside trees sit in scotopic/low-mesopic rod vision
    let moonlight = daylight_d65_photon_spectrum(&grid, 0.32);
    let mut night_sky = RayleighSky::clear_day(8.0, 210.0, 0.25);
    night_sky.zenith_luminance_cd_m2 *= 0.000_045;
    for v in &mut night_sky.base_daylight.values {
        *v *= 0.000_045;
    }

    // Warm 3600K halogen/LED headlight Planckian photon spectrum — true HDR point source (~2200x moonlight)!
    let headlight_emissive: PhotonSpectrum = {
        let vals: Vec<f64> = grid
            .wavelengths_nm
            .iter()
            .map(|&lam| planck_spectral_radiance_energy(lam, 3600.0))
            .collect();
        let e_spec = EnergySpectrum::new(grid.clone(), vals);
        let q_raw = e_spec.to_photon_spectrum();
        let peak = q_raw.eval(555.0).max(1e-12);
        let target_peak = moonlight.eval(555.0) * 2200.0; // Physically intense HDR headlight core driving CIE 146 glare!
        PhotonSpectrum::new(
            grid.clone(),
            q_raw
                .values
                .into_iter()
                .map(|v| v * (target_peak / peak))
                .collect(),
        )
    };

    // Point-light intensity illuminating asphalt, lane lines, and car hood into warm photopic/upper-mesopic range
    let headlight_pt: PhotonSpectrum = PhotonSpectrum::new(
        grid.clone(),
        headlight_emissive.values.iter().map(|&v| v * 1.15).collect(),
    );

    let asphalt = Material::ProceduralSurface {
        name: "wet_asphalt".into(),
        primary: make_curve(|l| 0.055 + 0.015 * sigmoid(l, 520.0, 80.0)),
        secondary: make_curve(|l| 0.12 + 0.68 * sigmoid(l, 500.0, 18.0)), // yellow-white lane markings
        pattern: SurfacePattern::AsphaltRoad,
        specularity: 0.42,
    };
    let puddle_mat = Material::RippledWater {
        name: "road_rain_puddle".into(),
        ior_a: 1.333,
        ior_b: 0.003,
        subsurface_reflectance: SpectralCurve::constant(0.025),
        ripple_amplitude: 0.008,
        ripple_freq: 9.0,
    };
    let shoulder_grass = Material::ProceduralSurface {
        name: "night_roadside_grass".into(),
        primary: chlorophyll_curve(0.45),
        secondary: chlorophyll_curve(0.75),
        pattern: SurfacePattern::MeadowGrass,
        specularity: 0.04,
    };
    let car_paint = Material::ProceduralSurface {
        name: "sedan_metallic_crimson".into(),
        primary: make_curve(|l| 0.05 + 0.42 * sigmoid(l, 585.0, 20.0)),
        secondary: make_curve(|l| 0.05 + 0.42 * sigmoid(l, 585.0, 20.0)),
        pattern: SurfacePattern::GlossyPaint,
        specularity: 0.85,
    };
    let windshield_mat = Material::Dielectric {
        name: "car_windshield".into(),
        ior_a: 1.52,
        ior_b: 0.004,
        subsurface_reflectance: SpectralCurve::constant(0.03),
    };
    let tire_mat = Material::Lambertian {
        name: "rubber_tire".into(),
        reflectance: SpectralCurve::constant(0.03),
    };
    let post_mat = Material::Lambertian {
        name: "roadside_reflector_post".into(),
        reflectance: make_curve(|l| 0.25 + 0.55 * sigmoid(l, 540.0, 25.0)),
    };
    let bark_mat = Material::Lambertian {
        name: "night_bark".into(),
        reflectance: make_curve(|l| 0.04 + 0.12 * sigmoid(l, 560.0, 45.0)),
    };
    let pine_mat = Material::ProceduralSurface {
        name: "night_pines".into(),
        primary: chlorophyll_curve(0.42),
        secondary: chlorophyll_curve(0.68),
        pattern: SurfacePattern::TreeFoliage,
        specularity: 0.04,
    };

    let mut prims = Vec::with_capacity(64);

    // Two-lane highway surface (x in [-3.2, 3.2], z in [-55, 10])
    prims.push(Primitive {
        label: "asphalt_highway".into(),
        shape: Shape::Quad {
            origin: Vec3::new(-3.2, 0.0, -55.0),
            u_vec: Vec3::new(6.4, 0.0, 0.0),
            v_vec: Vec3::new(0.0, 0.0, 65.0),
        },
        material: asphalt,
    });

    // Grassy shoulders flanking the road
    prims.push(Primitive {
        label: "shoulder_left".into(),
        shape: Shape::Quad {
            origin: Vec3::new(-45.0, -0.01, -55.0),
            u_vec: Vec3::new(41.8, 0.0, 0.0),
            v_vec: Vec3::new(0.0, 0.0, 65.0),
        },
        material: shoulder_grass.clone(),
    });
    prims.push(Primitive {
        label: "shoulder_right".into(),
        shape: Shape::Quad {
            origin: Vec3::new(3.2, -0.01, -55.0),
            u_vec: Vec3::new(41.8, 0.0, 0.0),
            v_vec: Vec3::new(0.0, 0.0, 65.0),
        },
        material: shoulder_grass,
    });

    // Rainwater puddle in foreground reflecting the oncoming headlights!
    prims.push(Primitive {
        label: "wet_road_puddle".into(),
        shape: Shape::Disk {
            center: Vec3::new(-0.35, 0.008, -2.8),
            normal: Vec3::Y,
            radius: 2.3,
        },
        material: puddle_mat,
    });

    // Roadside delineator posts & silhouetted pine trees on both sides
    for (i, z) in [-2.0, -7.0, -13.0, -20.0, -28.0].iter().enumerate() {
        prims.push(Primitive {
            label: format!("post_r_{i}"),
            shape: Shape::Cylinder {
                base: Vec3::new(3.15, 0.0, *z),
                axis: Vec3::Y,
                radius: 0.06,
                height: 0.95,
            },
            material: post_mat.clone(),
        });
        prims.push(Primitive {
            label: format!("post_l_{i}"),
            shape: Shape::Cylinder {
                base: Vec3::new(-3.15, 0.0, *z),
                axis: Vec3::Y,
                radius: 0.06,
                height: 0.95,
            },
            material: post_mat.clone(),
        });
    }
    for (i, &(x, z, h, r)) in [
        (-6.2, -9.5, 5.2, 1.7),
        (-7.5, -18.5, 6.2, 2.0),
        (5.4, -7.5, 4.8, 1.6),
        (6.8, -14.5, 5.8, 1.9),
        (5.9, -23.0, 6.6, 2.1),
    ]
    .iter()
    .enumerate()
    {
        push_pine_tree(
            &mut prims,
            &format!("road_pine_{i}"),
            Vec3::new(x, 0.0, z),
            h,
            r,
            &bark_mat,
            &pine_mat,
        );
    }

    // 3D Oncoming Sedan in left lane (centered at x = -1.25, z = -10.0)
    let cx = -1.25;
    let cz = -10.0;
    // Lower chassis body
    push_box(
        &mut prims,
        "car_body",
        Vec3::new(cx - 0.92, 0.34, cz - 2.2),
        Vec3::new(cx + 0.92, 0.92, cz + 1.9),
        car_paint.clone(),
    );
    // Upper cabin
    push_box(
        &mut prims,
        "car_cabin",
        Vec3::new(cx - 0.76, 0.92, cz - 1.5),
        Vec3::new(cx + 0.76, 1.46, cz + 0.55),
        car_paint,
    );
    // Slanted reflective windshield
    prims.push(Primitive {
        label: "car_windshield".into(),
        shape: Shape::Quad {
            origin: Vec3::new(cx - 0.74, 0.92, cz + 0.92),
            u_vec: Vec3::new(1.48, 0.0, 0.0),
            v_vec: Vec3::new(0.0, 0.52, -0.37),
        },
        material: windshield_mat,
    });
    // Tires
    for (ti, &(wx, wz)) in [
        (cx - 0.85, cz + 1.2),
        (cx + 0.85, cz + 1.2),
        (cx - 0.85, cz - 1.3),
        (cx + 0.85, cz - 1.3),
    ]
    .iter()
    .enumerate()
    {
        prims.push(Primitive {
            label: format!("car_wheel_{ti}"),
            shape: Shape::Cylinder {
                base: Vec3::new(wx - 0.12, 0.34, wz),
                axis: Vec3::X,
                radius: 0.34,
                height: 0.24,
            },
            material: tire_mat.clone(),
        });
    }

    // Two intensely bright HDR headlights (emissive spheres + real 3D PointLights!)
    let hl_l = Vec3::new(cx - 0.62, 0.72, cz + 1.98);
    let hl_r = Vec3::new(cx + 0.62, 0.72, cz + 1.98);
    for (hi, pos) in [hl_l, hl_r].into_iter().enumerate() {
        prims.push(Primitive {
            label: format!("headlight_{hi}"),
            shape: Shape::Sphere {
                center: pos,
                radius: 0.15,
            },
            material: Material::Emissive {
                name: format!("hdr_headlight_{hi}"),
                photon_radiance: headlight_emissive.clone(),
                polarization: [0.0, 0.0, 0.0],
            },
        });
    }

    let lights = vec![
        PointLight {
            position: hl_l + Vec3::new(0.0, 0.05, 0.45),
            intensity: headlight_pt.clone(),
            radius_m: 0.6,
        },
        PointLight {
            position: hl_r + Vec3::new(0.0, 0.05, 0.45),
            intensity: headlight_pt,
            radius_m: 0.6,
        },
    ];

    Scene::new(
        "night_road_3d",
        prims,
        Environment::TerrestrialSky {
            sky: night_sky,
            ambient_irradiance: moonlight,
            ambient_ior: 1.0,
        },
    )
    .with_realistic_3d_shading(true)
    .with_point_lights(lights)
}

/// 3D Underwater Tropical Coral Reef Scene (`coral_reef_3d`) in Jerlov Oceanic I marine water (`4 m` depth).
/// Features caustic-rippled sandy seabed, branching 3D staghorn corals, reef boulders, Duntley depth fog,
/// and a sculpted 3D Peacock Mantis Shrimp displaying chiral circularly polarized (`+RCP` / `-LCP`) beacons!
pub fn coral_reef_3d_scene() -> Scene {
    let sky = RayleighSky::clear_day(62.0, 35.0, 0.75);
    let grid = SpectralGrid::default_bio_5nm();
    let surf_irrad = daylight_d65_photon_spectrum(&grid, 4800.0);
    let medium = UnderwaterMedium::new(JerlovWaterType::OceanicI, 4.0, sky);

    let sand_mat = Material::ProceduralSurface {
        name: "caustic_coral_sand".into(),
        primary: make_curve(|l| 0.30 + 0.32 * sigmoid(l, 480.0, 45.0)),
        secondary: make_curve(|l| 0.58 + 0.34 * sigmoid(l, 450.0, 40.0)),
        pattern: SurfacePattern::SeabedSand,
        specularity: 0.05,
    };
    let reef_rock = Material::Lambertian {
        name: "coralline_reef_rock".into(),
        reflectance: make_curve(|l| 0.12 + 0.14 * gauss(l, 520.0, 65.0) + 0.08 * sigmoid(l, 610.0, 35.0)),
    };
    let coral_orange = Material::Lambertian {
        name: "staghorn_coral_orange".into(),
        reflectance: make_curve(|l| 0.06 + 0.72 * sigmoid(l, 560.0, 20.0)),
    };
    let coral_magenta = Material::Lambertian {
        name: "sea_fan_magenta".into(),
        reflectance: make_curve(|l| 0.08 + 0.40 * gauss(l, 440.0, 38.0) + 0.56 * sigmoid(l, 600.0, 22.0)),
    };
    let coral_yellow = Material::Lambertian {
        name: "brain_coral_gold".into(),
        reflectance: make_curve(|l| 0.06 + 0.68 * sigmoid(l, 515.0, 18.0)),
    };
    let mantis_shell = Material::ProceduralSurface {
        name: "mantis_emerald_carapace".into(),
        primary: make_curve(|l| 0.05 + 0.55 * gauss(l, 515.0, 42.0)),
        secondary: make_curve(|l| 0.06 + 0.48 * gauss(l, 495.0, 35.0) + 0.28 * sigmoid(l, 610.0, 25.0)),
        pattern: SurfacePattern::TreeFoliage,
        specularity: 0.45,
    };
    // Identical visible reflectance across RCP, LCP, and unpolarized control on the mantis shrimp!
    let chiral_curve = make_curve(|l| 0.08 + 0.58 * gauss(l, 515.0, 58.0));
    let rcp_mat = Material::ChiralCircularReflector {
        name: "mantis_rcp_scale".into(),
        reflectance: chiral_curve.clone(),
        handedness: 1.0,
        docp: 0.92,
    };
    let lcp_mat = Material::ChiralCircularReflector {
        name: "mantis_lcp_scale".into(),
        reflectance: chiral_curve,
        handedness: -1.0,
        docp: 0.92,
    };

    let mut prims = Vec::new();

    // Sandy caustic seabed
    prims.push(Primitive {
        label: "seabed_sand".into(),
        shape: Shape::Quad {
            origin: Vec3::new(-30.0, 0.0, -35.0),
            u_vec: Vec3::new(60.0, 0.0, 0.0),
            v_vec: Vec3::new(0.0, 0.0, 45.0),
        },
        material: sand_mat,
    });

    // Layered 3D reef boulders & brain corals (near, mid, and deep for Duntley blue depth fade)
    let boulders = [
        (Vec3::new(-1.35, 0.25, -1.2), 0.58, &reef_rock),
        (Vec3::new(1.45, 0.28, -1.5), 0.65, &reef_rock),
        (Vec3::new(-0.95, 0.16, -0.55), 0.28, &coral_yellow),
        (Vec3::new(1.05, 0.18, -0.75), 0.30, &coral_yellow),
        (Vec3::new(-2.4, 0.55, -4.8), 1.25, &reef_rock),
        (Vec3::new(0.4, 0.45, -5.8), 1.10, &reef_rock),
        (Vec3::new(2.9, 0.65, -5.2), 1.35, &reef_rock),
        (Vec3::new(-0.8, 0.80, -10.5), 1.95, &reef_rock),
        (Vec3::new(2.5, 0.90, -12.0), 2.10, &reef_rock),
    ];
    for (i, &(c, r, mat)) in boulders.iter().enumerate() {
        prims.push(Primitive {
            label: format!("reef_boulder_{i}"),
            shape: Shape::Sphere { center: c, radius: r },
            material: mat.clone(),
        });
    }

    // 3D Branching Staghorn Coral clusters
    let coral_clusters = [
        (Vec3::new(-1.15, 0.55, -1.05), &coral_orange),
        (Vec3::new(1.25, 0.62, -1.35), &coral_magenta),
        (Vec3::new(0.35, 0.72, -4.90), &coral_orange),
        (Vec3::new(-2.0, 0.95, -4.40), &coral_magenta),
    ];
    for (ci, &(root, mat)) in coral_clusters.iter().enumerate() {
        let branches = [
            (Vec3::new(-0.35, 0.92, 0.12), 0.65, 0.055),
            (Vec3::new(0.05, 0.98, -0.15), 0.78, 0.060),
            (Vec3::new(0.40, 0.88, 0.18), 0.62, 0.050),
            (Vec3::new(-0.18, 0.86, 0.44), 0.52, 0.045),
            (Vec3::new(0.28, 0.84, -0.40), 0.55, 0.048),
        ];
        for (bi, &(axis, h, rad)) in branches.iter().enumerate() {
            prims.push(Primitive {
                label: format!("coral_{ci}_b{bi}"),
                shape: Shape::Cylinder {
                    base: root,
                    axis: axis.normalized(),
                    radius: rad,
                    height: h,
                },
                material: mat.clone(),
            });
            let tip = root + axis.normalized() * h;
            prims.push(Primitive {
                label: format!("coral_{ci}_t{bi}"),
                shape: Shape::Sphere {
                    center: tip,
                    radius: rad * 1.15,
                },
                material: mat.clone(),
            });
        }
    }

    // Hero 3D Sculpted Peacock Mantis Shrimp in foreground center (z = 0.05, perched on sandy reef shelf)
    let m_base = Vec3::new(0.0, 0.22, 0.10);
    // Segmented body carapace
    for seg in 0..5 {
        let sz = m_base.z - (seg as f64) * 0.16;
        let sy = m_base.y + (seg as f64) * 0.02;
        let r = 0.145 - (seg as f64) * 0.012;
        prims.push(Primitive {
            label: format!("mantis_seg_{seg}"),
            shape: Shape::Sphere {
                center: Vec3::new(m_base.x, sy, sz),
                radius: r,
            },
            material: mantis_shell.clone(),
        });
    }
    // Stalked compound eyes
    for (ei, side) in [-1.0_f64, 1.0].iter().enumerate() {
        let stalk_base = Vec3::new(m_base.x + side * 0.06, m_base.y + 0.10, m_base.z + 0.12);
        let stalk_dir = Vec3::new(side * 0.35, 0.90, 0.25).normalized();
        prims.push(Primitive {
            label: format!("mantis_eyestalk_{ei}"),
            shape: Shape::Cylinder {
                base: stalk_base,
                axis: stalk_dir,
                radius: 0.018,
                height: 0.11,
            },
            material: mantis_shell.clone(),
        });
        prims.push(Primitive {
            label: format!("mantis_eye_{ei}"),
            shape: Shape::Sphere {
                center: stalk_base + stalk_dir * 0.12,
                radius: 0.042,
            },
            material: coral_magenta.clone(),
        });
    }
    // Left (+RCP) and Right (-LCP) chiral circularly polarized antennal scales / display shields!
    prims.push(Primitive {
        label: "mantis_left_rcp_scale".into(),
        shape: Shape::Disk {
            center: Vec3::new(m_base.x - 0.32, m_base.y + 0.08, m_base.z + 0.14),
            normal: Vec3::new(-0.18, 0.15, 0.97).normalized(),
            radius: 0.17,
        },
        material: rcp_mat,
    });
    prims.push(Primitive {
        label: "mantis_right_lcp_scale".into(),
        shape: Shape::Disk {
            center: Vec3::new(m_base.x + 0.32, m_base.y + 0.08, m_base.z + 0.14),
            normal: Vec3::new(0.18, 0.15, 0.97).normalized(),
            radius: 0.17,
        },
        material: lcp_mat,
    });

    Scene::new(
        "coral_reef_3d",
        prims,
        Environment::Underwater {
            medium,
            surface_irradiance: surf_irrad,
        },
    )
    .with_realistic_3d_shading(true)
}

/// 3D Alpine Lake & Snow-Capped Mountains at Golden Afternoon (`lakeside_3d`).
/// Rippled dielectric lake (`n = 1.333`) traces 1-bounce Fresnel-Mueller reflections of 3D mountains,
/// shoreline pines, wooden dock, and the Rayleigh-polarized sky!
pub fn lakeside_3d_scene() -> Scene {
    let grid = SpectralGrid::default_bio_5nm();
    let d65 = daylight_d65_photon_spectrum(&grid, 3400.0);
    // Cross-lit afternoon sun (elevation 28 deg, azimuth 115 deg) for dramatic mountain relief & sky polarization
    let sky = RayleighSky::clear_day(28.0, 115.0, 0.80);

    let lake_mat = Material::RippledWater {
        name: "alpine_lake_water".into(),
        ior_a: 1.333,
        ior_b: 0.003,
        subsurface_reflectance: make_curve(|l| 0.015 + 0.045 * gauss(l, 485.0, 55.0)),
        ripple_amplitude: 0.016,
        ripple_freq: 3.4,
    };
    let mountain_mat = Material::ProceduralSurface {
        name: "alpine_granite_snow".into(),
        primary: make_curve(|l| 0.12 + 0.09 * sigmoid(l, 540.0, 60.0)), // slate granite
        secondary: SpectralCurve::constant(0.91),                        // bright alpine snow
        pattern: SurfacePattern::SnowMountain { snow_y: 4.8 },
        specularity: 0.12,
    };
    let shore_grass = Material::ProceduralSurface {
        name: "lakeshore_meadow".into(),
        primary: chlorophyll_curve(0.68),
        secondary: chlorophyll_curve(1.05),
        pattern: SurfacePattern::MeadowGrass,
        specularity: 0.04,
    };
    let bark_mat = Material::Lambertian {
        name: "alpine_bark".into(),
        reflectance: make_curve(|l| 0.04 + 0.14 * sigmoid(l, 560.0, 40.0)),
    };
    let pine_mat = Material::ProceduralSurface {
        name: "alpine_pine".into(),
        primary: chlorophyll_curve(0.42),
        secondary: chlorophyll_curve(0.75),
        pattern: SurfacePattern::TreeFoliage,
        specularity: 0.04,
    };
    let wood_dock = Material::Lambertian {
        name: "weathered_cedar_dock".into(),
        reflectance: make_curve(|l| 0.08 + 0.28 * sigmoid(l, 545.0, 42.0)),
    };
    let boulder_mat = Material::Lambertian {
        name: "shore_boulder".into(),
        reflectance: make_curve(|l| 0.15 + 0.10 * sigmoid(l, 530.0, 55.0)),
    };

    let mut prims = Vec::new();

    // Calm rippled alpine lake (y = 0)
    prims.push(Primitive {
        label: "alpine_lake".into(),
        shape: Shape::Quad {
            origin: Vec3::new(-70.0, 0.0, -55.0),
            u_vec: Vec3::new(140.0, 0.0, 0.0),
            v_vec: Vec3::new(0.0, 0.0, 70.0),
        },
        material: lake_mat,
    });

    // Far shoreline bank rising softly behind the lake
    prims.push(Primitive {
        label: "far_shore_bank".into(),
        shape: Shape::Quad {
            origin: Vec3::new(-65.0, -0.05, -26.0),
            u_vec: Vec3::new(130.0, 0.0, 0.0),
            v_vec: Vec3::new(0.0, 1.4, -12.0),
        },
        material: shore_grass,
    });

    // 5 dramatic 3D snow-capped alpine peaks reflected cleanly in the lake!
    let peaks = [
        ("peak_far_l", Vec3::new(-24.0, 0.0, -39.0), 16.0, 11.0, 11.5),
        ("peak_mid_l", Vec3::new(-10.5, 0.0, -35.0), 13.5, 10.0, 13.8),
        ("peak_center", Vec3::new(2.0, 0.0, -37.0), 15.0, 11.0, 15.2),
        ("peak_mid_r", Vec3::new(15.5, 0.0, -34.0), 13.5, 10.0, 12.6),
        ("peak_far_r", Vec3::new(28.0, 0.0, -40.0), 16.0, 12.0, 10.8),
    ];
    for &(name, pos, rx, rz, h) in &peaks {
        push_mountain_peak(&mut prims, name, pos, rx, rz, h, &mountain_mat);
    }

    // Alpine pine forest lining the far shore
    let shore_pines = [
        (-15.5, -24.5, 4.6, 1.4),
        (-12.2, -23.8, 5.2, 1.5),
        (-8.8, -24.2, 4.4, 1.3),
        (-5.6, -24.8, 5.0, 1.5),
        (-2.2, -24.5, 3.8, 1.2),
        (5.4, -24.0, 4.8, 1.4),
        (8.8, -23.5, 5.4, 1.6),
        (12.2, -24.2, 4.5, 1.3),
        (15.8, -23.8, 5.1, 1.5),
    ];
    for (i, &(x, z, h, r)) in shore_pines.iter().enumerate() {
        push_pine_tree(
            &mut prims,
            &format!("shore_pine_{i}"),
            Vec3::new(x, 0.0, z),
            h,
            r,
            &bark_mat,
            &pine_mat,
        );
    }

    // Foreground wooden dock jutting into the lake on the bottom-right + shoreline boulders on left
    push_box(
        &mut prims,
        "dock_deck",
        Vec3::new(1.2, 0.35, -3.5),
        Vec3::new(2.9, 0.48, 3.5),
        wood_dock.clone(),
    );
    for (pi, &(px, pz)) in [(1.35, -3.2), (2.75, -3.2), (1.35, -0.5), (2.75, -0.5)]
        .iter()
        .enumerate()
    {
        prims.push(Primitive {
            label: format!("dock_post_{pi}"),
            shape: Shape::Cylinder {
                base: Vec3::new(px, -0.5, pz),
                axis: Vec3::Y,
                radius: 0.09,
                height: 1.45,
            },
            material: wood_dock.clone(),
        });
    }
    for (bi, &(bx, bz, br)) in [(-2.6, -1.2, 0.55), (-3.3, -2.1, 0.72), (-1.9, -0.5, 0.34)]
        .iter()
        .enumerate()
    {
        prims.push(Primitive {
            label: format!("shore_rock_{bi}"),
            shape: Shape::Sphere {
                center: Vec3::new(bx, br * 0.42, bz),
                radius: br,
            },
            material: boulder_mat.clone(),
        });
    }

    Scene::new(
        "lakeside_3d",
        prims,
        Environment::TerrestrialSky {
            sky,
            ambient_irradiance: d65,
            ambient_ior: 1.0,
        },
    )
    .with_realistic_3d_shading(true)
    .with_aerial_visibility(280.0)
}

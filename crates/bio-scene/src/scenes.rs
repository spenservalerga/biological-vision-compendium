//! Standardized optical, spectral, and polarimetric calibration test scenes.
//!
//! All scenes operate strictly in photon radiance (`300-750 nm`) and 4-element Stokes vectors,
//! never upsampling sRGB textures to UV or baking human V(lambda) into scene radiance.

use crate::geometry::{Environment, Primitive, Scene, Shape};
use crate::material::{brewster_angle_rad, Material};
use crate::math::Vec3;
use crate::media::{JerlovWaterType, RayleighSky, UnderwaterMedium};
use crate::spectral::{daylight_d65_photon_spectrum, SpectralCurve, SpectralGrid};

/// Build a smooth physically plausible spectral reflectance curve from Gaussian/sigmoid basis terms
/// sampled across `300-750 nm` (10 nm steps), guaranteed in `[0.02, 0.96]`.
fn make_spectral_patch(fn_eval: impl Fn(f64) -> f64) -> SpectralCurve {
    let grid = SpectralGrid::coarse_bio_10nm();
    let vals: Vec<f64> = grid
        .wavelengths_nm
        .iter()
        .map(|&lam| fn_eval(lam).clamp(0.02, 0.96))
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

/// Macbeth ColorChecker (24 spectral reflectance patches, 4 rows x 6 cols, `300-750 nm`)
/// placed on the `z = -2.0 m` plane under D65 daylight (`1000 cd/m^2` reference).
pub fn macbeth_colorchecker_scene() -> Scene {
    let grid = SpectralGrid::default_bio_5nm();
    let d65 = daylight_d65_photon_spectrum(&grid, 1000.0);

    // 24 spectral reflectance profiles (realistic visible + UV behavior, never RGB-upsampled)
    let patches: [(&str, SpectralCurve); 24] = [
        ("dark_skin", make_spectral_patch(|l| 0.05 + 0.14 * sigmoid(l, 590.0, 45.0))),
        ("light_skin", make_spectral_patch(|l| 0.08 + 0.48 * sigmoid(l, 540.0, 50.0))),
        ("blue_sky", make_spectral_patch(|l| 0.08 + 0.30 * gauss(l, 455.0, 55.0))),
        ("foliage", make_spectral_patch(|l| 0.05 + 0.13 * gauss(l, 550.0, 35.0) + 0.35 * sigmoid(l, 705.0, 14.0))),
        ("blue_flower", make_spectral_patch(|l| 0.12 + 0.32 * gauss(l, 440.0, 45.0) + 0.25 * sigmoid(l, 660.0, 25.0))),
        ("bluish_green", make_spectral_patch(|l| 0.08 + 0.44 * gauss(l, 510.0, 60.0))),
        ("orange", make_spectral_patch(|l| 0.05 + 0.60 * sigmoid(l, 570.0, 22.0))),
        ("purplish_blue", make_spectral_patch(|l| 0.06 + 0.36 * gauss(l, 440.0, 40.0) + 0.18 * sigmoid(l, 690.0, 20.0))),
        ("moderate_red", make_spectral_patch(|l| 0.06 + 0.56 * sigmoid(l, 605.0, 20.0))),
        ("purple", make_spectral_patch(|l| 0.05 + 0.16 * gauss(l, 430.0, 35.0) + 0.22 * sigmoid(l, 675.0, 22.0))),
        ("yellow_green", make_spectral_patch(|l| 0.06 + 0.45 * sigmoid(l, 515.0, 22.0) * (1.0 - 0.3 * sigmoid(l, 650.0, 35.0)))),
        ("orange_yellow", make_spectral_patch(|l| 0.06 + 0.68 * sigmoid(l, 535.0, 20.0))),
        ("blue", make_spectral_patch(|l| 0.04 + 0.34 * gauss(l, 445.0, 35.0))),
        ("green", make_spectral_patch(|l| 0.05 + 0.30 * gauss(l, 535.0, 40.0))),
        ("red", make_spectral_patch(|l| 0.04 + 0.64 * sigmoid(l, 615.0, 16.0))),
        ("yellow", make_spectral_patch(|l| 0.05 + 0.78 * sigmoid(l, 510.0, 18.0))),
        ("magenta", make_spectral_patch(|l| 0.07 + 0.30 * gauss(l, 435.0, 40.0) + 0.55 * sigmoid(l, 615.0, 22.0))),
        ("cyan", make_spectral_patch(|l| 0.06 + 0.42 * gauss(l, 485.0, 50.0))),
        ("white_9_5", SpectralCurve::constant(0.90)),
        ("neutral_8", SpectralCurve::constant(0.59)),
        ("neutral_6_5", SpectralCurve::constant(0.36)),
        ("neutral_5", SpectralCurve::constant(0.19)),
        ("neutral_3_5", SpectralCurve::constant(0.09)),
        ("black_2", SpectralCurve::constant(0.032)),
    ];

    let mut prims = Vec::with_capacity(24);
    let patch_size = 0.22;
    let gap = 0.04;
    let step = patch_size + gap;
    let total_w = 6.0 * patch_size + 5.0 * gap;
    let total_h = 4.0 * patch_size + 3.0 * gap;

    for (idx, (name, curve)) in patches.into_iter().enumerate() {
        let row = idx / 6;
        let col = idx % 6;
        let x0 = -0.5 * total_w + (col as f64) * step;
        let y0 = 0.5 * total_h - ((row + 1) as f64) * patch_size - (row as f64) * gap;
        prims.push(Primitive {
            label: format!("macbeth_{idx:02}_{name}"),
            shape: Shape::Quad {
                origin: Vec3::new(x0, y0, -2.0),
                u_vec: Vec3::new(patch_size, 0.0, 0.0),
                v_vec: Vec3::new(0.0, patch_size, 0.0),
            },
            material: Material::Lambertian {
                name: name.into(),
                reflectance: curve,
            },
        });
    }

    Scene::new(
        "macbeth_colorchecker",
        prims,
        Environment::Laboratory {
            illuminant: d65,
            background_irradiance_scale: 0.05,
            ambient_ior: 1.0,
        },
    )
}

/// 2. Radial Siemens Star resolution/MTF target on `z = -2.0 m` (`1 m x 1 m`).
pub fn siemens_star_scene(spokes: u32) -> Scene {
    let grid = SpectralGrid::default_bio_5nm();
    let d65 = daylight_d65_photon_spectrum(&grid, 500.0);
    let prim = Primitive {
        label: format!("siemens_star_{spokes}_spokes"),
        shape: Shape::Quad {
            origin: Vec3::new(-0.5, -0.5, -2.0),
            u_vec: Vec3::new(1.0, 0.0, 0.0),
            v_vec: Vec3::new(0.0, 1.0, 0.0),
        },
        material: Material::SiemensStar {
            spokes,
            reflectance_high: 0.92,
            reflectance_low: 0.03,
        },
    };
    Scene::new(
        "siemens_star",
        vec![prim],
        Environment::Laboratory {
            illuminant: d65,
            background_irradiance_scale: 0.1,
            ambient_ior: 1.0,
        },
    )
}

/// 3. USAF-1951 3-bar optical acuity calibration target on `z = -2.0 m`.
pub fn usaf_1951_target_scene() -> Scene {
    let grid = SpectralGrid::default_bio_5nm();
    let d65 = daylight_d65_photon_spectrum(&grid, 500.0);
    let prim = Primitive {
        label: "usaf_1951_chart".into(),
        shape: Shape::Quad {
            origin: Vec3::new(-0.5, -0.5, -2.0),
            u_vec: Vec3::new(1.0, 0.0, 0.0),
            v_vec: Vec3::new(0.0, 1.0, 0.0),
        },
        material: Material::Usaf1951Target {
            reflectance_high: 0.92,
            reflectance_low: 0.03,
        },
    };
    Scene::new(
        "usaf_1951_target",
        vec![prim],
        Environment::Laboratory {
            illuminant: d65,
            background_irradiance_scale: 0.1,
            ambient_ior: 1.0,
        },
    )
}

/// 4. Polarized Rayleigh Sky + Calm Dielectric Water Plane (`y = 0`, `n = 1.333`).
///
/// Looking downward onto the water plane at Brewster's angle (`atan(1.333) = 53.12 deg` from vertical)
/// yields `DoLP = 1.000` purely horizontally polarized glare (when subsurface reflectance = 0).
pub fn polarized_sky_water_glare_scene(sun_elevation_deg: f64, pure_surface_glare: bool) -> Scene {
    let sky = RayleighSky::clear_day(sun_elevation_deg, 180.0, 0.78);
    let grid = SpectralGrid::default_bio_5nm();
    let ambient = daylight_d65_photon_spectrum(&grid, 3000.0);
    let sub_r = if pure_surface_glare { 0.0 } else { 0.015 };

    let water_plane = Primitive {
        label: "calm_water_surface".into(),
        shape: Shape::Quad {
            origin: Vec3::new(-50.0, 0.0, -100.0),
            u_vec: Vec3::new(100.0, 0.0, 0.0),
            v_vec: Vec3::new(0.0, 0.0, 100.0),
        },
        material: Material::Dielectric {
            name: "water_n1_333".into(),
            ior_a: 1.333,
            ior_b: 0.0,
            subsurface_reflectance: SpectralCurve::constant(sub_r),
        },
    };
    Scene::new(
        "polarized_sky_water_glare",
        vec![water_plane],
        Environment::TerrestrialSky {
            sky,
            ambient_irradiance: ambient,
            ambient_ior: 1.0,
        },
    )
}

/// Helper returning a camera ray aimed directly at Brewster's angle on `y = 0` from height `eye_height_m`.
pub fn brewster_water_glare_ray(eye_height_m: f64, n_water: f64) -> crate::math::Ray {
    let theta_b = brewster_angle_rad(1.0, n_water);
    let dir = Vec3::new(0.0, -theta_b.cos(), -theta_b.sin()).normalized();
    crate::math::Ray::new(Vec3::new(0.0, eye_height_m, 0.0), dir)
}

/// 5. UV Nectar-Guide Flower Scene (inspired by *Rudbeckia* / *Potentilla* bee-pollinated flowers).
///
/// Outer petals and inner bullseye have **identical reflectance across 450-700 nm** (uniform yellow to humans),
/// while the outer petals strongly reflect UV-A (`320-380 nm`, `R ~ 0.65`) and the bullseye absorbs UV-A (`R ~ 0.03`).
pub fn uv_nectar_guide_flower_scene() -> Scene {
    let grid = SpectralGrid::default_bio_5nm();
    let d65 = daylight_d65_photon_spectrum(&grid, 2000.0);

    // Human-visible yellow reflectance curve shared by both zones (flat 0.75 above 510 nm, low blue 400-480 nm)
    let vis_yellow = |l: f64| 0.04 + 0.72 * sigmoid(l, 505.0, 12.0);
    let outer_petal = make_spectral_patch(|l| {
        let uv_band = 0.62 * gauss(l, 350.0, 26.0);
        (vis_yellow(l) + uv_band).min(0.95)
    });
    let inner_bullseye = make_spectral_patch(vis_yellow);

    let flower = Primitive {
        label: "uv_nectar_guide_flower".into(),
        shape: Shape::Disk {
            center: Vec3::new(0.0, 0.0, -1.0),
            normal: Vec3::Z,
            radius: 0.20,
        },
        material: Material::UvNectarGuideFlower {
            bullseye_radius_uv: 0.22,
            outer_petal,
            inner_bullseye,
        },
    };
    Scene::new(
        "uv_nectar_guide_flower",
        vec![flower],
        Environment::Laboratory {
            illuminant: d65,
            background_irradiance_scale: 0.08,
            ambient_ior: 1.0,
        },
    )
}

/// Mantis Shrimp Circular Polarization Signaling Scene in clear Jerlov Oceanic I marine water (`depth = 5 m`).
/// Contains a right-circularly polarized cuticle patch (`RCP`), left-circular patch (`LCP`), and unpolarized control.
pub fn mantis_shrimp_circular_signal_scene(depth_m: f64) -> Scene {
    let sky = RayleighSky::clear_day(60.0, 0.0, 0.75);
    let grid = SpectralGrid::default_bio_5nm();
    let surf_irrad = daylight_d65_photon_spectrum(&grid, 4000.0);
    let medium = UnderwaterMedium::new(JerlovWaterType::OceanicI, depth_m, sky);
    let red_cuticle = make_spectral_patch(|l| 0.08 + 0.55 * gauss(l, 520.0, 65.0));

    let prims = vec![
        Primitive {
            label: "mantis_rcp_patch".into(),
            shape: Shape::Disk {
                center: Vec3::new(-0.35, 0.0, -1.2),
                normal: Vec3::Z,
                radius: 0.14,
            },
            material: Material::ChiralCircularReflector {
                name: "rcp_chitin".into(),
                reflectance: red_cuticle.clone(),
                handedness: 1.0,
                docp: 0.90,
            },
        },
        Primitive {
            label: "mantis_lcp_patch".into(),
            shape: Shape::Disk {
                center: Vec3::new(0.0, 0.0, -1.2),
                normal: Vec3::Z,
                radius: 0.14,
            },
            material: Material::ChiralCircularReflector {
                name: "lcp_chitin".into(),
                reflectance: red_cuticle.clone(),
                handedness: -1.0,
                docp: 0.90,
            },
        },
        Primitive {
            label: "unpolarized_control".into(),
            shape: Shape::Disk {
                center: Vec3::new(0.35, 0.0, -1.2),
                normal: Vec3::Z,
                radius: 0.14,
            },
            material: Material::Lambertian {
                name: "control_matte".into(),
                reflectance: red_cuticle,
            },
        },
    ];

    Scene::new(
        "mantis_shrimp_circular_signal",
        prims,
        Environment::Underwater {
            medium,
            surface_irradiance: surf_irrad,
        },
    )
}

/// 7. Underwater Snell's Window + Duntley Horizontal Contrast Scene at configurable depth & Jerlov water type.
pub fn underwater_snells_window_scene(depth_m: f64, water_type: JerlovWaterType) -> Scene {
    let sky = RayleighSky::clear_day(55.0, 0.0, 0.75);
    let grid = SpectralGrid::default_bio_5nm();
    let surf_irrad = daylight_d65_photon_spectrum(&grid, 4000.0);
    let medium = UnderwaterMedium::new(water_type, depth_m, sky);

    // High-contrast horizontal target at 5 m distance for Duntley contrast verification
    let target = Primitive {
        label: "duntley_contrast_target".into(),
        shape: Shape::Disk {
            center: Vec3::new(0.0, 0.0, -5.0),
            normal: Vec3::Z,
            radius: 0.4,
        },
        material: Material::Lambertian {
            name: "white_target".into(),
            reflectance: SpectralCurve::constant(0.90),
        },
    };

    Scene::new(
        "underwater_snells_window",
        vec![target],
        Environment::Underwater {
            medium,
            surface_irradiance: surf_irrad,
        },
    )
}

//! `bio-scene`: Spectral photon-flux (`300-750 nm`) and Stokes-Mueller polarimetric
//! 3D scene representation, participating media, and calibration test scenes.

pub mod geometry;
pub mod material;
pub mod math;
pub mod media;
pub mod scenes;
pub mod scenes_3d;
pub mod spectral;

pub use geometry::{Environment, HitRecord, PointLight, Primitive, Scene, Shape};
pub use material::{
    brewster_angle_rad, fresnel_reflection_mueller, fresnel_transmission_mueller,
    snells_window_critical_angle_rad, Material, SurfacePattern,
};
pub use math::{Aabb, Bvh, Ray, Vec3};
pub use media::{JerlovWaterType, RayleighSky, UnderwaterMedium};
pub use spectral::{
    bioluminescence_photon_spectrum, daylight_d65_photon_spectrum, human_cie_v_lambda,
    human_cie_v_prime_lambda, human_photopic_luminance_cd_m2,
    human_photopic_luminance_from_photons, human_scotopic_luminance_cd_m2,
    planck_spectral_radiance_energy, rotate_stokes_basis, EnergySpectrum, PhotonSpectrum,
    PolarizedPhotonSample, PolarizedPhotonSpectrum, SpectralCurve, SpectralGrid,
};

#[cfg(test)]
mod tests {
    use super::*;
    use bio_optics::{mantis_shrimp_circular_analyzer, StokesVec};
    use std::f64::consts::{FRAC_PI_2, FRAC_PI_4};

    #[test]
    fn fresnel_energy_conservation_and_brewster_dolp() {
        let n1 = 1.0;
        let n2 = 1.333;
        let theta_b = brewster_angle_rad(n1, n2);
        assert!((theta_b.to_degrees() - 53.123).abs() < 0.02);

        // Energy conservation across incidence angles 0..89 deg
        for deg in [0.0, 15.0, 35.0, 53.123, 75.0, 88.0_f64] {
            let ci = deg.to_radians().cos();
            let mr = fresnel_reflection_mueller(ci, n1, n2);
            let mt = fresnel_transmission_mueller(ci, n1, n2);
            let unpol = StokesVec::unpolarized(1.0);
            let r_i = mr.mul_vec(unpol).s[0];
            let t_i = mt.mul_vec(unpol).s[0];
            assert!(
                ((r_i + t_i) - 1.0).abs() < 1e-12,
                "Energy conservation violated at {deg} deg: R={r_i}, T={t_i}"
            );
        }

        // Exact Brewster glare yields DoLP = 1.0000 +/- 1e-4
        let scene = scenes::polarized_sky_water_glare_scene(40.0, true);
        let ray = scenes::brewster_water_glare_ray(1.5, 1.333);
        let sample = scene.evaluate_ray(&ray, 555.0);
        assert!(sample.is_physically_realizable());
        assert!(
            (sample.stokes.dolp() - 1.0).abs() < 1e-4,
            "Expected Brewster DoLP=1.0, got {}",
            sample.stokes.dolp()
        );
    }

    #[test]
    fn snells_window_critical_angle_and_tir_circular_polarization() {
        let theta_c_deg = snells_window_critical_angle_rad(1.0, 1.333).to_degrees();
        assert!((theta_c_deg - 48.606).abs() < 0.05);

        let sky = RayleighSky::clear_day(60.0, 0.0, 0.75);
        let water = UnderwaterMedium::new(JerlovWaterType::OceanicI, 5.0, sky);

        // Inside Snell's window (30 deg from zenith)
        let dir_in = Vec3::new(30.0_f64.to_radians().sin(), 30.0_f64.to_radians().cos(), 0.0);
        let (inside, sample_in) = water.evaluate_upward_water_surface(dir_in, 475.0);
        assert!(inside);
        assert!(sample_in.is_physically_realizable());
        assert!(sample_in.stokes.s[0] > 0.0);

        // Outside Snell's window (65 deg from zenith -> TIR produces circular polarization S3 != 0)
        let dir_out = Vec3::new(65.0_f64.to_radians().sin(), 65.0_f64.to_radians().cos(), 0.0);
        let (inside_out, sample_out) = water.evaluate_upward_water_surface(dir_out, 475.0);
        assert!(!inside_out);
        assert!(sample_out.is_physically_realizable());
        assert!(
            sample_out.stokes.docp().abs() > 0.01,
            "Expected non-zero TIR circular polarization, got DoCP={}",
            sample_out.stokes.docp()
        );
    }

    #[test]
    fn jerlov_depth_filtering_and_duntley_contrast() {
        let sky = RayleighSky::clear_day(60.0, 0.0, 0.75);
        let water = UnderwaterMedium::new(JerlovWaterType::OceanicI, 20.0, sky);
        let t_blue = water.downwelling_transmittance(20.0, 475.0);
        let t_red = water.downwelling_transmittance(20.0, 650.0);
        assert!(t_blue > 0.65 && t_red < 0.002);

        let c_10m = water.duntley_horizontal_contrast(1.0, 10.0, 475.0);
        let expected = (-JerlovWaterType::OceanicI.beam_attenuation_c_per_m(475.0) * 10.0).exp();
        assert!((c_10m - expected).abs() < 1e-12);
    }

    #[test]
    fn rayleigh_sky_peak_polarization_at_90_deg() {
        let sky = RayleighSky::clear_day(30.0, 0.0, 0.80);
        let look_90 = Vec3::new(0.0, 60.0_f64.to_radians().sin(), -60.0_f64.to_radians().cos());
        let s = sky.evaluate(look_90, 450.0);
        assert!(s.is_physically_realizable());
        assert!((s.stokes.dolp() - 0.80).abs() < 1e-6);
        // E-vector must be perpendicular to both view and sun
        assert!(s.ref_axis.dot(look_90.normalized()).abs() < 1e-12);
        assert!(s.ref_axis.dot(sky.sun_dir).abs() < 1e-12);
    }

    #[test]
    fn uv_nectar_guide_flower_invisible_in_vis_high_contrast_in_uv() {
        let scene = scenes::uv_nectar_guide_flower_scene();
        let ray_center = Ray::new(Vec3::ZERO, Vec3::new(0.0, 0.0, -1.0));
        let ray_outer = Ray::new(Vec3::ZERO, Vec3::new(0.14, 0.0, -1.0));

        // Visible 555 nm: identical yellow reflectance -> ~0 contrast
        let vis_c = scene.evaluate_ray(&ray_center, 555.0).stokes.s[0];
        let vis_o = scene.evaluate_ray(&ray_outer, 555.0).stokes.s[0];
        let vis_contrast = (vis_o - vis_c).abs() / (vis_o + vis_c);
        assert!(vis_contrast < 1e-3, "Expected uniform visible petals, got contrast={vis_contrast}");

        // UV-A 350 nm: stark bullseye contrast (> 0.8 Michelson contrast)
        let uv_c = scene.evaluate_ray(&ray_center, 350.0).stokes.s[0];
        let uv_o = scene.evaluate_ray(&ray_outer, 350.0).stokes.s[0];
        let uv_contrast = (uv_o - uv_c).abs() / (uv_o + uv_c);
        assert!(uv_contrast > 0.80, "Expected strong UV nectar-guide contrast, got {uv_contrast}");
    }

    #[test]
    fn mantis_shrimp_scene_discriminates_rcp_vs_lcp() {
        let scene = scenes::mantis_shrimp_circular_signal_scene(3.0);
        let ray_rcp = Ray::new(Vec3::ZERO, Vec3::new(-0.35, 0.0, -1.2));
        let ray_lcp = Ray::new(Vec3::ZERO, Vec3::new(0.0, 0.0, -1.2));
        let s_rcp = scene.evaluate_ray(&ray_rcp, 520.0);
        let s_lcp = scene.evaluate_ray(&ray_lcp, 520.0);
        assert!(s_rcp.is_physically_realizable() && s_lcp.is_physically_realizable());

        let catch_rcp = mantis_shrimp_circular_analyzer(
            s_rcp.stokes,
            0.0,
            FRAC_PI_4,
            FRAC_PI_2,
            f64::INFINITY,
        );
        let catch_lcp = mantis_shrimp_circular_analyzer(
            s_lcp.stokes,
            0.0,
            FRAC_PI_4,
            FRAC_PI_2,
            f64::INFINITY,
        );
        assert!(catch_rcp > catch_lcp * 5.0);
    }

    #[test]
    fn bvh_matches_brute_force_on_24_patch_macbeth_scene() {
        let scene = scenes::macbeth_colorchecker_scene();
        assert_eq!(scene.primitives.len(), 24);
        let mut hits = 0usize;
        for ix in -8..=8 {
            for iy in -6..=6 {
                let dir = Vec3::new(ix as f64 * 0.1, iy as f64 * 0.1, -2.0);
                let ray = Ray::new(Vec3::ZERO, dir);
                let h_bvh = scene.intersect(&ray);
                let h_bf = scene.intersect_brute_force(&ray);
                assert_eq!(h_bvh.map(|h| h.prim_index), h_bf.map(|h| h.prim_index));
                if h_bvh.is_some() {
                    hits += 1;
                }
            }
        }
        assert!(hits > 50);
    }

    #[test]
    fn cie_luminous_efficiency_and_photon_flux_roundtrip() {
        let grid = SpectralGrid::default_bio_5nm();
        let d65_q = daylight_d65_photon_spectrum(&grid, 1000.0);
        let lum = human_photopic_luminance_from_photons(&d65_q);
        assert!((lum - 1000.0).abs() < 1e-6);

        // 1 W of 555 nm light -> 2.794e18 photons/s
        let q555 = bio_optics::energy_to_photon_flux(1.0, 555.0);
        assert!((q555 / 2.793_93e18 - 1.0).abs() < 1e-4);
    }
}

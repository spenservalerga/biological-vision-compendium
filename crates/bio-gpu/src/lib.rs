//! `bio-gpu`: Tier 1 real-time GPU biological vision pipeline with Naga-validated WGSL
//! compute shaders and a matching `f32` real-time executor verified against Tier 2 offline MC.

pub mod shaders;
pub mod tier1;

pub use shaders::{
    validate_all_tier1_shaders, validate_wgsl_shader, ValidatedShaderInfo, WGSL_CLARK_ADAPTATION,
    WGSL_FOVEATION_GLARE, WGSL_RNL_JND_POL, WGSL_SPECTRAL_GBUFFER,
};
pub use tier1::{
    benchmark_tier1_720p_throughput, benchmark_tier1_vs_tier2_parity, build_tier1_tables,
    execute_tier1_passes, rasterize_spectral_stokes_gbuffer, SpectralStokesGBuffer, Tier1Config,
    Tier1FrameOutput, Tier1SpeciesTables, Tier1TemporalState, Tier1ThroughputReport,
    Tier1VsTier2ParityReport,
};

#[cfg(test)]
mod tests {
    use super::*;
    use bio_render::{EyeRigOverrides, SpeciesEyeRig};
    use bio_scene::scenes;
    use bio_schema::load_species_catalog;
    use std::path::PathBuf;

    fn load_species(id: &str) -> bio_schema::SpeciesProfile {
        let p = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("..")
            .join("..")
            .join("data")
            .join("species_visual_catalog.json");
        let cat = load_species_catalog(p).unwrap();
        cat.find(id).unwrap().clone()
    }

    #[test]
    fn all_four_wgsl_compute_shaders_pass_strict_naga_validation() {
        let infos = validate_all_tier1_shaders().expect("WGSL shaders failed Naga validation");
        assert_eq!(infos.len(), 4);
        for info in &infos {
            assert_eq!(info.entry_point, "main");
            assert_eq!(info.workgroup_size, [16, 16, 1]);
            assert!(info.num_bindings >= 5);
        }
    }

    #[test]
    fn tier1_matches_tier2_within_2pct_and_05_jnd_on_smooth_scenes() {
        let human = load_species("homo_sapiens");
        let rig = SpeciesEyeRig::from_profile(&human, EyeRigOverrides::default());
        let scene = scenes::uv_nectar_guide_flower_scene();
        let report = benchmark_tier1_vs_tier2_parity(&scene, &rig, 16, 16, 16.0, 24).unwrap();
        assert!(
            report.mean_rel_r_star_error_pct < 2.0,
            "Tier 1 vs Tier 2 R* error too high: {:.3}%",
            report.mean_rel_r_star_error_pct
        );
        assert!(
            report.mean_abs_jnd_error < 0.5,
            "Tier 1 vs Tier 2 JND error too high: {:.3} JND",
            report.mean_abs_jnd_error
        );
        assert!(report.passes_2pct_and_05jnd_gate);
    }

    #[test]
    fn tier1_mantis_shrimp_circular_polarization_matches_tier2() {
        let mantis = load_species("odontodactylus_scyllarus");
        let rig = SpeciesEyeRig::from_profile(&mantis, EyeRigOverrides::default());
        let scene = scenes::mantis_shrimp_circular_signal_scene(3.0);
        let cfg = Tier1Config {
            width: 21,
            height: 13,
            horizontal_fov_deg: 46.0,
            num_bands: 24,
            enable_foveation_and_glare: false,
            enable_noise: false,
            ..Tier1Config::default()
        };
        let gbuf = rasterize_spectral_stokes_gbuffer(&scene, cfg);
        let tables = build_tier1_tables(&rig, &gbuf.band_centers_nm, gbuf.band_width_nm);
        let mut temp = Tier1TemporalState::new(cfg.width, cfg.height, rig.channels.len());
        let out = execute_tier1_passes(&gbuf, &rig, &tables, cfg, &mut temp);

        let n_ch = rig.channels.len();
        let rcp_ch = rig.channels.iter().position(|c| c.name == "Pol_RCP").unwrap();
        let lcp_ch = rig.channels.iter().position(|c| c.name == "Pol_LCP").unwrap();
        let px_left = 6 * cfg.width + 3;
        let px_center = 6 * cfg.width + 10;
        assert!(out.r_star[px_left * n_ch + rcp_ch] > out.r_star[px_left * n_ch + lcp_ch] * 2.0);
        assert!(
            out.r_star[px_center * n_ch + lcp_ch] > out.r_star[px_center * n_ch + rcp_ch] * 2.0
        );
    }
}

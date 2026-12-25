//! `bio-render`: Tier 2 offline multi-threaded (`rayon`) spectral + polarimetric Monte Carlo
//! biological vision renderer driven directly by any `SpeciesProfile`, outputting Stage 1
//! scientific biological tensors (`.bioframe` & NumPy `.npy`) and temporal oculomotor sequences.

pub mod bioframe;
pub mod oculomotor;
pub mod renderer;
pub mod species_rig;

pub use bioframe::{
    read_npy_f64, write_npy_f64, BioFrameMetadata, ChannelStats, Stage1BioFrame,
};
pub use oculomotor::{
    bahill_saccade_duration_ms, render_temporal_sequence, OculomotorConfig, OculomotorController,
    OculomotorPose, TemporalSequenceSummary,
};
pub use renderer::{render_stage1_frame, CameraPose, RenderConfig};
pub use species_rig::{ChannelPolarization, EyeRigOverrides, ReceptorChannelSpec, SpeciesEyeRig};

#[cfg(test)]
mod tests {
    use super::*;
    use bio_scene::{scenes, JerlovWaterType};
    use bio_schema::{load_species_catalog, SpeciesCatalog};
    use std::path::PathBuf;

    fn load_catalog() -> SpeciesCatalog {
        let data_path = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("..")
            .join("..")
            .join("data")
            .join("species_visual_catalog.json");
        load_species_catalog(data_path).expect("Failed to load species catalog")
    }

    #[test]
    fn flagship_1_human_age25_vs_age75_yellowing_and_determinism() {
        let cat = load_catalog();
        let human = cat.find("homo_sapiens").unwrap();
        let scene = scenes::macbeth_colorchecker_scene();

        let rig25 = SpeciesEyeRig::from_profile(
            human,
            EyeRigOverrides {
                age_years: 25.0,
                ..EyeRigOverrides::default()
            },
        );
        let rig75 = SpeciesEyeRig::from_profile(
            human,
            EyeRigOverrides {
                age_years: 75.0,
                ..EyeRigOverrides::default()
            },
        );
        let cfg = RenderConfig {
            width: 16,
            height: 16,
            samples_per_pixel: 4,
            seed: 42,
            ..RenderConfig::default()
        };

        let f25_a = render_stage1_frame(&scene, &rig25, cfg).unwrap();
        let f25_b = render_stage1_frame(&scene, &rig25, cfg).unwrap();
        let f75 = render_stage1_frame(&scene, &rig75, cfg).unwrap();

        // Bit-for-bit determinism across parallel rayon runs
        assert_eq!(f25_a.expected_r_star, f25_b.expected_r_star);
        assert_eq!(f25_a.noisy_r_star, f25_b.noisy_r_star);

        // S-cone (index 0, 420.7 nm) is strongly attenuated by aged lens yellowing at age 75 vs 25
        let s25 = f25_a.metadata.channel_stats[0].mean_r_star;
        let s75 = f75.metadata.channel_stats[0].mean_r_star;
        assert!(
            s25 > s75 * 1.5,
            "Expected aged lens yellowing to attenuate S-cone catch: s25={s25}, s75={s75}"
        );
    }

    #[test]
    fn flagship_2_cat_nocturnal_slit_and_tapetum() {
        let cat_catalog = load_catalog();
        let cat = cat_catalog.find("felis_catus").unwrap();
        let rig = SpeciesEyeRig::from_profile(
            cat,
            EyeRigOverrides {
                adapting_luminance_cd_m2: 0.05,
                ..EyeRigOverrides::default()
            },
        );
        assert!(rig.channels[0].pre_receptor.has_tapetum_double_pass);
        let scene = scenes::siemens_star_scene(24);
        let frame = render_stage1_frame(
            &scene,
            &rig,
            RenderConfig {
                width: 16,
                height: 16,
                samples_per_pixel: 4,
                seed: 101,
                ..RenderConfig::default()
            },
        )
        .unwrap();
        assert_eq!(frame.metadata.species_id, "felis_catus");
        assert!(frame.metadata.channel_stats[0].mean_r_star > 0.0);
    }

    #[test]
    fn flagship_3_honeybee_sees_uv_nectar_guide_human_misses() {
        let cat = load_catalog();
        let bee = cat.find("apis_mellifera").unwrap();
        let human = cat.find("homo_sapiens").unwrap();
        let flower = scenes::uv_nectar_guide_flower_scene();

        let cfg = RenderConfig {
            width: 17,
            height: 17,
            horizontal_fov_deg: 24.0,
            samples_per_pixel: 8,
            seed: 77,
            enable_poisson_noise: false,
            enable_cie_glare: false,
            ..RenderConfig::default()
        };

        let bee_rig = SpeciesEyeRig::from_profile(bee, EyeRigOverrides::default());
        let human_rig = SpeciesEyeRig::from_profile(human, EyeRigOverrides::default());
        let bee_frame = render_stage1_frame(&flower, &bee_rig, cfg).unwrap();
        let human_frame = render_stage1_frame(&flower, &human_rig, cfg).unwrap();

        // Compare center (UV-absorbing bullseye) vs outer petal pixel (px=13, py=8)
        let bee_c = bee_frame.pixel_r_star(8, 8)[0]; // UV receptor (344 nm)
        let bee_o = bee_frame.pixel_r_star(13, 8)[0];
        let bee_uv_contrast = (bee_o - bee_c).abs() / (bee_o + bee_c).max(1e-9);

        let hum_c = human_frame.pixel_r_star(8, 8)[2]; // L-cone (558.9 nm)
        let hum_o = human_frame.pixel_r_star(13, 8)[2];
        let hum_vis_contrast = (hum_o - hum_c).abs() / (hum_o + hum_c).max(1e-9);

        assert!(
            bee_uv_contrast > 0.35 && bee_uv_contrast > hum_vis_contrast * 3.0,
            "Expected honeybee UV contrast ({bee_uv_contrast}) >> human visible contrast ({hum_vis_contrast})"
        );
    }

    #[test]
    fn flagship_4_5_6_zebra_finch_goldfish_and_mantis_shrimp() {
        let cat = load_catalog();
        let cfg = RenderConfig {
            width: 16,
            height: 16,
            samples_per_pixel: 4,
            seed: 55,
            enable_poisson_noise: false,
            enable_cie_glare: false,
            ..RenderConfig::default()
        };

        // 4. Zebra finch tetrachromat + oil droplets on Macbeth ColorChecker
        let finch = cat.find("taeniopygia_guttata").unwrap();
        let finch_rig = SpeciesEyeRig::from_profile(finch, EyeRigOverrides::default());
        let finch_frame =
            render_stage1_frame(&scenes::macbeth_colorchecker_scene(), &finch_rig, cfg).unwrap();
        assert!(finch_frame.metadata.num_channels >= 4);
        assert!(finch_frame.metadata.mean_jnd_vs_center > 0.5);

        // 5. Goldfish aquatic GRIN + A2 porphyropsin underwater
        let fish = cat.find("carassius_auratus").unwrap();
        let fish_rig = SpeciesEyeRig::from_profile(fish, EyeRigOverrides::default());
        let fish_scene = scenes::underwater_snells_window_scene(3.0, JerlovWaterType::OceanicI);
        let fish_frame = render_stage1_frame(&fish_scene, &fish_rig, cfg).unwrap();
        assert!(fish_frame.metadata.optical_family.contains("Front-End B"));
        assert!(fish_frame.metadata.channel_stats[0].mean_r_star > 0.0);

        // 6. Peacock mantis shrimp 12 spectral + 4 linear + 2 circular polarization channels
        let mantis = cat.find("odontodactylus_scyllarus").unwrap();
        let mantis_rig = SpeciesEyeRig::from_profile(mantis, EyeRigOverrides::default());
        let mantis_scene = scenes::mantis_shrimp_circular_signal_scene(3.0);
        let mantis_frame = render_stage1_frame(
            &mantis_scene,
            &mantis_rig,
            RenderConfig {
                width: 21,
                height: 13,
                horizontal_fov_deg: 46.0,
                samples_per_pixel: 4,
                seed: 88,
                enable_poisson_noise: false,
                enable_cie_glare: false,
                ..RenderConfig::default()
            },
        )
        .unwrap();
        assert!(mantis_frame.mantis_barcode_winner.is_some());
        let rcp_ch = mantis_rig
            .channels
            .iter()
            .position(|c| c.name == "Pol_RCP")
            .unwrap();
        let lcp_ch = mantis_rig
            .channels
            .iter()
            .position(|c| c.name == "Pol_LCP")
            .unwrap();
        // Left disk is RCP patch (x=-0.35, z=-1.2 -> ~ -16.3 deg -> px ~ 3, py = 6)
        // Center disk is LCP patch (x=0, z=-1.2 -> 0 deg -> px = 10, py = 6)
        let left_px = mantis_frame.pixel_r_star(3, 6);
        let center_px = mantis_frame.pixel_r_star(10, 6);
        assert!(
            left_px[rcp_ch] > left_px[lcp_ch] * 2.0,
            "Expected Pol_RCP > Pol_LCP on RCP disk: {:?}",
            (left_px[rcp_ch], left_px[lcp_ch])
        );
        assert!(
            center_px[lcp_ch] > center_px[rcp_ch] * 2.0,
            "Expected Pol_LCP > Pol_RCP on LCP disk: {:?}",
            (center_px[lcp_ch], center_px[rcp_ch])
        );
    }

    #[test]
    fn npy_binary_export_and_temporal_oculomotor_sequence() {
        let cat = load_catalog();
        let human = cat.find("homo_sapiens").unwrap();
        let rig = SpeciesEyeRig::from_profile(human, EyeRigOverrides::default());
        let scene = scenes::siemens_star_scene(16);

        let cfg = RenderConfig {
            width: 12,
            height: 12,
            samples_per_pixel: 2,
            seed: 9,
            enable_cie_glare: false,
            ..RenderConfig::default()
        };
        let frame = render_stage1_frame(&scene, &rig, cfg).unwrap();

        let tmp_dir = std::env::temp_dir().join("bio_vision_phase4_test");
        frame.save_bioframe(&tmp_dir, "test_human").unwrap();
        let (shape, vals) = read_npy_f64(tmp_dir.join("test_human_r_star.npy")).unwrap();
        assert_eq!(shape, vec![12, 12, frame.metadata.num_channels]);
        assert_eq!(vals, frame.expected_r_star);
        let _ = std::fs::remove_dir_all(&tmp_dir);

        // Temporal drift + microsaccades + Clark adaptation sequence
        let seq = render_temporal_sequence(
            &scene,
            &rig,
            cfg,
            OculomotorConfig::default(),
            6,
            10.0,
        )
        .unwrap();
        assert_eq!(seq.num_frames, 6);
        assert_eq!(seq.poses.len(), 6);
        assert!(seq.frame_adapted_spatial_std.iter().all(|&s| s.is_finite() && s >= 0.0));
    }
}

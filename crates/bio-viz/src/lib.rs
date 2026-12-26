//! `bio-viz`: Stage 2 human-viewable projections (strictly separated from Stage 1 raw tensors),
//! zero-dependency PNG/PPM export with mandatory legends, and the 24-species Interactive Workbench.

pub mod comparison;
pub mod image_io;
pub mod projections;
pub mod workbench;

pub use comparison::{
    compose_labeled_strip, generate_flagship_comparison_gallery,
    generate_lifelike_3d_comparison_gallery, render_standard_rgb_pinhole,
};
pub use image_io::{
    compose_side_by_side, encode_png_bytes, save_stage2_with_legend, write_png, write_ppm,
};
pub use projections::{
    apply_cvd_lms, linear_to_srgb_u8, lms_to_linear_srgb, project_stage1_to_stage2, HumanCvdMode,
    ProjectionMode, Stage2Image, Stage2Legend,
};
pub use workbench::{generate_workbench_html, write_workbench_html};

#[cfg(test)]
mod tests {
    use super::*;
    use bio_render::{render_stage1_frame, EyeRigOverrides, RenderConfig, SpeciesEyeRig};
    use bio_scene::scenes;
    use bio_schema::load_species_catalog;
    use std::path::PathBuf;

    fn catalog_path() -> PathBuf {
        PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("..")
            .join("..")
            .join("data")
            .join("species_visual_catalog.json")
    }

    #[test]
    fn all_24_species_render_stage1_and_project_to_labeled_stage2_png() {
        let catalog = load_species_catalog(catalog_path()).unwrap();
        assert_eq!(catalog.species.len(), 24);
        let scene = scenes::uv_nectar_guide_flower_scene();
        let cfg = RenderConfig {
            width: 8,
            height: 8,
            samples_per_pixel: 2,
            seed: 42,
            enable_poisson_noise: false,
            enable_cie_glare: false,
            ..RenderConfig::default()
        };

        for sp in &catalog.species {
            let rig = SpeciesEyeRig::from_profile(sp, EyeRigOverrides::default());
            let s1 = render_stage1_frame(&scene, &rig, cfg).unwrap();
            let mode = if sp.species_id == "homo_sapiens" {
                ProjectionMode::HumanTrichromatSrgb(HumanCvdMode::NormalTrichromat)
            } else if sp.species_id == "odontodactylus_scyllarus" {
                ProjectionMode::MantisBarcodeCategorical
            } else {
                ProjectionMode::UvFalseColor
            };
            let s2 = project_stage1_to_stage2(&s1, mode);
            assert_eq!(s2.legend.stage, "stage2_human_viewable_projection");
            assert!(!s2.legend.channel_mapping.is_empty());
            assert!(!s2.legend.scientific_disclaimer.is_empty());

            let png = encode_png_bytes(s2.width, s2.height, &s2.rgb8).unwrap();
            assert_eq!(&png[0..8], &[137, 80, 78, 71, 13, 10, 26, 10]);
        }
    }

    #[test]
    fn cvd_projections_and_side_by_side_comparison_work() {
        let catalog = load_species_catalog(catalog_path()).unwrap();
        let human = catalog.find("homo_sapiens").unwrap();
        let bee = catalog.find("apis_mellifera").unwrap();
        let scene = scenes::uv_nectar_guide_flower_scene();
        let cfg = RenderConfig {
            width: 12,
            height: 12,
            samples_per_pixel: 2,
            seed: 7,
            enable_poisson_noise: false,
            enable_cie_glare: false,
            ..RenderConfig::default()
        };

        let f_hum =
            render_stage1_frame(&scene, &SpeciesEyeRig::from_profile(human, EyeRigOverrides::default()), cfg)
                .unwrap();
        let f_bee =
            render_stage1_frame(&scene, &SpeciesEyeRig::from_profile(bee, EyeRigOverrides::default()), cfg)
                .unwrap();

        let img_norm = project_stage1_to_stage2(
            &f_hum,
            ProjectionMode::HumanTrichromatSrgb(HumanCvdMode::NormalTrichromat),
        );
        let img_protan = project_stage1_to_stage2(
            &f_hum,
            ProjectionMode::HumanTrichromatSrgb(HumanCvdMode::Protanopia),
        );
        let img_bee = project_stage1_to_stage2(&f_bee, ProjectionMode::UvFalseColor);
        let img_jnd =
            project_stage1_to_stage2(&f_bee, ProjectionMode::RnlJndHeatmap { max_jnd: 20.0 });
        assert_eq!(img_protan.rgb8.len(), 12 * 12 * 3);
        assert_eq!(img_jnd.rgb8.len(), 12 * 12 * 3);

        let split = compose_side_by_side(&img_norm, &img_bee, 4).unwrap();
        assert_eq!(split.width, 28);
        assert_eq!(split.height, 12);
        assert!(split.legend.species_id.contains("homo_sapiens__vs__apis_mellifera"));

        // Verify white-point invariance of LMS -> sRGB
        let white_rgb = lms_to_linear_srgb([1.0, 1.0, 1.0]);
        assert!((white_rgb[0] - 1.0).abs() < 1e-3);
        assert!((white_rgb[1] - 1.0).abs() < 1e-3);
        assert!((white_rgb[2] - 1.0).abs() < 1e-3);
    }

    #[test]
    fn workbench_html_embeds_all_24_species_cleanly() {
        let catalog = load_species_catalog(catalog_path()).unwrap();
        let html = generate_workbench_html(&catalog).unwrap();
        assert!(!html.contains("__SPECIES_CATALOG_JSON__"));
        assert!(html.contains("homo_sapiens"));
        assert!(html.contains("odontodactylus_scyllarus"));
        assert!(html.contains("tripedalia_cystophora"));
        assert!(html.contains("tailwindcss.min.js"));
        assert!(html.contains("themechange"));
    }
}

//! Stage 2 Comparison Gallery: Standard RGB Pinhole Camera Baseline vs. Biological Vision Engine.
//!
//! Explicitly renders a **conventional 3-wavelength RGB pinhole camera** (no UV `<400 nm`,
//! no Stokes polarization, no ocular media yellowing/MPOD/oil droplets, no CIE 146 disability glare,
//! no photoreceptor self-screening or shot noise) side-by-side against our biologically accurate
//! pipeline, with crisp bitmap-labeled panel banners and mandatory `.stage2.json` legends.

use crate::image_io::save_stage2_with_legend;
use crate::projections::{
    linear_to_srgb_u8, project_stage1_to_stage2, HumanCvdMode, ProjectionMode, Stage2Image,
    Stage2Legend,
};
use bio_optics::HC_J_NM;
use bio_render::{render_stage1_frame, CameraPose, EyeRigOverrides, RenderConfig, SpeciesEyeRig};
use bio_scene::{scenes, JerlovWaterType, Ray, Scene, Vec3};
use bio_schema::SpeciesCatalog;
use rayon::prelude::*;
use std::path::Path;

/// Render a conventional **Standard RGB Pinhole Camera** baseline for side-by-side comparison.
///
/// Deliberately reflects standard non-biological graphics rendering:
/// - Samples only 3 fixed visible RGB wavelengths (`R = 610 nm`, `G = 540 nm`, `B = 460 nm`) in energy units
/// - Completely blind to UV (`< 400 nm`) and linear/circular polarization (`S1`, `S2`, `S3`)
/// - Zero ocular media yellowing, macular pigment, oil droplets, tapetum, CIE 146 glare, or shot noise
/// - Applies simple Reinhard auto-exposure + sRGB gamma.
pub fn render_standard_rgb_pinhole(
    scene: &Scene,
    width: usize,
    height: usize,
    horizontal_fov_deg: f64,
    pose: CameraPose,
) -> Stage2Image {
    let fwd = pose.forward.normalized();
    let right = fwd.cross(pose.up).normalized();
    let up = right.cross(fwd).normalized();
    let aspect = (height as f64) / (width as f64);
    let half_w_tan = (0.5 * horizontal_fov_deg.to_radians()).tan();
    let half_h_tan = half_w_tan * aspect;

    // 3 standard visible RGB wavelengths (energy radiance = photon_radiance * h*c / lambda)
    const RGB_LAM_NM: [f64; 3] = [610.0, 540.0, 460.0];

    let lin_pixels: Vec<[f64; 3]> = (0..(width * height))
        .into_par_iter()
        .map(|px| {
            let x = px % width;
            let y = px / width;
            let ndc_x = ((x as f64 + 0.5) / (width as f64)) * 2.0 - 1.0;
            let ndc_y = 1.0 - ((y as f64 + 0.5) / (height as f64)) * 2.0;
            let dir = (fwd + right * (ndc_x * half_w_tan) + up * (ndc_y * half_h_tan)).normalized();
            let ray = Ray::new(pose.origin, dir);

            let mut rgb_e = [0.0_f64; 3];
            for (ch, &lam) in RGB_LAM_NM.iter().enumerate() {
                let sample = scene.evaluate_ray(&ray, lam);
                // Convert S0 photon radiance back to energy radiance (ignores S1/S2/S3 & UV!)
                rgb_e[ch] = (sample.stokes.s[0].max(0.0)) * (HC_J_NM / lam);
            }
            rgb_e
        })
        .collect();

    // Auto-expose using the 95th percentile of linear luminance (typical standard camera auto-exposure)
    let mut lums: Vec<f64> = lin_pixels
        .iter()
        .map(|c| 0.2126 * c[0] + 0.7152 * c[1] + 0.0722 * c[2])
        .collect();
    lums.sort_by(|a, b| a.total_cmp(b));
    let p95 = lums[(lums.len() * 95 / 100).min(lums.len() - 1)].max(1e-18);
    let scale = 1.8 / p95;

    let mut rgb8 = vec![0u8; width * height * 3];
    for (px, c) in lin_pixels.iter().enumerate() {
        for ch in 0..3 {
            let v = c[ch] * scale;
            let tone = v / (1.0 + v);
            rgb8[px * 3 + ch] = linear_to_srgb_u8(tone);
        }
    }

    Stage2Image {
        width,
        height,
        rgb8,
        legend: Stage2Legend {
            stage: "stage2_standard_rgb_pinhole_baseline".into(),
            species_id: "standard_rgb_pinhole".into(),
            scene_name: scene.name.clone(),
            projection_mode: ProjectionMode::HumanTrichromatSrgb(HumanCvdMode::NormalTrichromat),
            display_gamut: "sRGB (IEC 61966-2-1)".into(),
            channel_mapping: "Conventional 3-wavelength RGB pinhole (R=610nm, G=540nm, B=460nm; no UV, no Stokes, no optics/glare/aging)".into(),
            scientific_disclaimer:
                "Baseline non-biological RGB pinhole render included strictly to contrast against physically and biologically modeled vision."
                    .into(),
        },
    }
}

/// Compose multiple equal-height Stage 2 panels horizontally with crisp labeled header bars.
pub fn compose_labeled_strip(
    panels: &[(&str, &Stage2Image)],
    gap_px: usize,
) -> Result<Stage2Image, String> {
    if panels.is_empty() {
        return Err("compose_labeled_strip requires at least one panel".into());
    }
    let img_h = panels[0].1.height;
    for (_, img) in panels {
        if img.height != img_h {
            return Err("All panels in a labeled strip must share identical height".into());
        }
    }

    let header_h = 28usize;
    let border = 2usize;
    let total_h = header_h + img_h + border * 2;
    let total_w: usize = panels.iter().map(|(_, p)| p.width + border * 2).sum::<usize>()
        + gap_px * (panels.len().saturating_sub(1));

    // Dark neutral slate background (#141821)
    let mut rgb8 = vec![0u8; total_w * total_h * 3];
    for px in 0..(total_w * total_h) {
        rgb8[px * 3] = 20;
        rgb8[px * 3 + 1] = 24;
        rgb8[px * 3 + 2] = 33;
    }

    // Pick a single uniform bitmap font scale across all panels in this strip
    let uniform_scale = if panels
        .iter()
        .all(|(title, p)| title.len() * 6 * 2 + 12 <= p.width)
    {
        2
    } else {
        1
    };

    let mut x_cursor = 0usize;
    let mut mapping_parts = Vec::with_capacity(panels.len());
    let mut ids = Vec::with_capacity(panels.len());

    for (title, panel) in panels {
        let box_w = panel.width + border * 2;

        // Draw subtle 1px border frame (#333c4d) around panel + header
        fill_rect(&mut rgb8, total_w, total_h, x_cursor, 0, box_w, total_h, [51, 60, 77]);
        // Header interior (#1e2533)
        fill_rect(
            &mut rgb8,
            total_w,
            total_h,
            x_cursor + 1,
            1,
            box_w - 2,
            header_h,
            [30, 37, 51],
        );

        // Draw centered crisp bitmap title with uniform scale across the strip
        let upper = title.to_uppercase();
        let text_w = upper.len() * 6 * uniform_scale;
        let text_h = 7 * uniform_scale;
        let tx = x_cursor + (box_w.saturating_sub(text_w)) / 2;
        let ty = 1 + (header_h.saturating_sub(text_h)) / 2;
        draw_text(
            &mut rgb8,
            total_w,
            total_h,
            tx,
            ty,
            &upper,
            uniform_scale,
            [238, 242, 248],
        );

        // Blit panel image below header
        for y in 0..img_h {
            let src_start = y * panel.width * 3;
            let dst_y = header_h + border + y;
            let dst_start = (dst_y * total_w + (x_cursor + border)) * 3;
            rgb8[dst_start..dst_start + panel.width * 3]
                .copy_from_slice(&panel.rgb8[src_start..src_start + panel.width * 3]);
        }

        mapping_parts.push(format!("[{}]: {}", title, panel.legend.channel_mapping));
        ids.push(panel.legend.species_id.clone());
        x_cursor += box_w + gap_px;
    }

    Ok(Stage2Image {
        width: total_w,
        height: total_h,
        rgb8,
        legend: Stage2Legend {
            stage: "stage2_labeled_comparison_strip".into(),
            species_id: ids.join("__vs__"),
            scene_name: panels[0].1.legend.scene_name.clone(),
            projection_mode: ProjectionMode::UvFalseColor,
            display_gamut: "sRGB (IEC 61966-2-1)".into(),
            channel_mapping: mapping_parts.join(" || "),
            scientific_disclaimer:
                "Stage 2 comparative visualization strip contrasting standard RGB pinhole rendering against biological vision models. Quantitative scientific metrics live in Stage 1 .npy tensors."
                    .into(),
        },
    })
}

/// Project a human `Stage1BioFrame` using raw `expected_r_star` normalized against a shared
/// young-eye reference white `[ref_l, ref_m, ref_s]` so physical lens yellowing (van de Kraats
/// S-cone attenuation) and CIE 146 disability glare veil are preserved without auto-white-balance.
fn project_human_fixed_white_balance(
    frame: &bio_render::Stage1BioFrame,
    ref_lms: [f64; 3],
    label_note: &str,
) -> Stage2Image {
    use crate::projections::lms_to_linear_srgb;
    let w = frame.metadata.width;
    let h = frame.metadata.height;
    let n_ch = frame.metadata.num_channels;
    let n_px = w * h;
    let stats = &frame.metadata.channel_stats;

    let mut spectral: Vec<(usize, f64)> = stats
        .iter()
        .enumerate()
        .filter(|(_, s)| {
            let n = s.name.to_ascii_lowercase();
            !n.contains("rod") && !n.starts_with("pol_")
        })
        .map(|(i, s)| (i, s.lambda_max_nm))
        .collect();
    spectral.sort_by(|a, b| a.1.total_cmp(&b.1));
    let s_idx = spectral[0].0;
    let m_idx = spectral[spectral.len() / 2].0;
    let l_idx = spectral[spectral.len() - 1].0;

    let mut rgb8 = vec![0u8; n_px * 3];
    for px in 0..n_px {
        let row = &frame.expected_r_star[px * n_ch..(px + 1) * n_ch];
        // Shared Reinhard compression anchored to the young-eye white patch
        let nl = (row[l_idx] / ref_lms[0].max(1e-9)).max(0.0);
        let nm = (row[m_idx] / ref_lms[1].max(1e-9)).max(0.0);
        let ns = (row[s_idx] / ref_lms[2].max(1e-9)).max(0.0);
        let lms_disp = [
            nl / (0.65 + nl),
            nm / (0.65 + nm),
            ns / (0.65 + ns),
        ];
        let lin = lms_to_linear_srgb(lms_disp);
        rgb8[px * 3] = linear_to_srgb_u8(lin[0]);
        rgb8[px * 3 + 1] = linear_to_srgb_u8(lin[1]);
        rgb8[px * 3 + 2] = linear_to_srgb_u8(lin[2]);
    }

    Stage2Image {
        width: w,
        height: h,
        rgb8,
        legend: Stage2Legend {
            stage: "stage2_human_viewable_projection".into(),
            species_id: frame.metadata.species_id.clone(),
            scene_name: frame.metadata.scene_name.clone(),
            projection_mode: ProjectionMode::HumanTrichromatSrgb(HumanCvdMode::NormalTrichromat),
            display_gamut: "sRGB (IEC 61966-2-1)".into(),
            channel_mapping: format!(
                "Fixed Age-25 white-balanced LMS ({}, {}, {}) -> sRGB ({label_note})",
                stats[l_idx].name, stats[m_idx].name, stats[s_idx].name
            ),
            scientific_disclaimer:
                "Stage 2 fixed-white-balance comparison preserving physical ocular lens yellowing and CIE 146 glare differences across age."
                    .into(),
        },
    }
}

/// Generate all 6 flagship side-by-side comparison plates (`samples/*.png` + `.stage2.json`)
/// contrasting conventional RGB pinhole rendering against biologically modeled vision.
pub fn generate_flagship_comparison_gallery<P: AsRef<Path>>(
    out_dir: P,
    catalog: &SpeciesCatalog,
) -> Result<Vec<String>, String> {
    let out = out_dir.as_ref();
    let human = catalog.find("homo_sapiens").ok_or("Missing homo_sapiens")?;
    let bee = catalog.find("apis_mellifera").ok_or("Missing apis_mellifera")?;
    let mantis = catalog
        .find("odontodactylus_scyllarus")
        .ok_or("Missing odontodactylus_scyllarus")?;
    let goldfish = catalog
        .find("carassius_auratus")
        .ok_or("Missing carassius_auratus")?;
    let finch = catalog
        .find("taeniopygia_guttata")
        .ok_or("Missing taeniopygia_guttata")?;

    let mut saved = Vec::new();

    // -----------------------------------------------------------------------
    // 1. UV Nectar-Guide Flower: Standard RGB vs Human vs Honeybee UV & JND
    // -----------------------------------------------------------------------
    {
        let scene = scenes::uv_nectar_guide_flower_scene();
        let (w, h, fov) = (192, 192, 28.0);
        let cfg = RenderConfig {
            width: w,
            height: h,
            horizontal_fov_deg: fov,
            samples_per_pixel: 24,
            seed: 101,
            enable_poisson_noise: false,
            enable_cie_glare: false,
            ..RenderConfig::default()
        };
        let p_rgb = render_standard_rgb_pinhole(&scene, w, h, fov, cfg.pose);
        let f_hum = render_stage1_frame(
            &scene,
            &SpeciesEyeRig::from_profile(human, EyeRigOverrides::default()),
            cfg,
        )?;
        let f_bee = render_stage1_frame(
            &scene,
            &SpeciesEyeRig::from_profile(bee, EyeRigOverrides::default()),
            cfg,
        )?;
        let p_hum = project_stage1_to_stage2(
            &f_hum,
            ProjectionMode::HumanTrichromatSrgb(HumanCvdMode::NormalTrichromat),
        );
        let p_bee_uv = project_stage1_to_stage2(&f_bee, ProjectionMode::UvFalseColor);
        let p_bee_jnd =
            project_stage1_to_stage2(&f_bee, ProjectionMode::RnlJndHeatmap { max_jnd: 20.0 });

        let strip = compose_labeled_strip(
            &[
                ("STD RGB PINHOLE", &p_rgb),
                ("HUMAN AGE 25", &p_hum),
                ("HONEYBEE UV MAP", &p_bee_uv),
                ("HONEYBEE RNL JND", &p_bee_jnd),
            ],
            8,
        )?;
        let stem = "01_uv_flower_rgb_vs_human_vs_honeybee";
        save_stage2_with_legend(out, stem, &strip)?;
        saved.push(format!("{stem}.png"));
    }

    // -----------------------------------------------------------------------
    // 2. Human Aging & CIE 146 Glare: Standard RGB vs Age 25 vs Age 75 + Glare
    // -----------------------------------------------------------------------
    {
        let scene = scenes::macbeth_colorchecker_scene();
        let (w, h, fov) = (224, 160, 44.0);
        let base_cfg = RenderConfig {
            width: w,
            height: h,
            horizontal_fov_deg: fov,
            samples_per_pixel: 12,
            seed: 202,
            enable_poisson_noise: false,
            enable_cie_glare: true,
            ..RenderConfig::default()
        };
        let p_rgb = render_standard_rgb_pinhole(&scene, w, h, fov, base_cfg.pose);
        let f_25 = render_stage1_frame(
            &scene,
            &SpeciesEyeRig::from_profile(
                human,
                EyeRigOverrides {
                    age_years: 25.0,
                    adapting_luminance_cd_m2: 100.0,
                    ..EyeRigOverrides::default()
                },
            ),
            base_cfg,
        )?;
        let f_75 = render_stage1_frame(
            &scene,
            &SpeciesEyeRig::from_profile(
                human,
                EyeRigOverrides {
                    age_years: 75.0,
                    adapting_luminance_cd_m2: 100.0,
                    cataract_multiplier: 6.0,
                    ..EyeRigOverrides::default()
                },
            ),
            base_cfg,
        )?;
        // Anchor both Age 25 and Age 75 to Age 25's 95th-percentile LMS so lens yellowing + glare are preserved!
        let ref_s = f_25.metadata.channel_stats[0].max_r_star * 0.72;
        let ref_m = f_25.metadata.channel_stats[1].max_r_star * 0.72;
        let ref_l = f_25.metadata.channel_stats[2].max_r_star * 0.72;
        let p_25 = project_human_fixed_white_balance(&f_25, [ref_l, ref_m, ref_s], "Age 25");
        let p_75 =
            project_human_fixed_white_balance(&f_75, [ref_l, ref_m, ref_s], "Age 75 + Cataract");

        let strip = compose_labeled_strip(
            &[
                ("STD RGB PINHOLE", &p_rgb),
                ("HUMAN AGE 25 + GLARE", &p_25),
                ("AGE 75 YELLOWING + GLARE", &p_75),
            ],
            8,
        )?;
        let stem = "02_aging_and_glare_rgb_vs_age25_vs_age75";
        save_stage2_with_legend(out, stem, &strip)?;
        saved.push(format!("{stem}.png"));
    }

    // -----------------------------------------------------------------------
    // 3. Human CVD (Brettel/Vienot) + Avian Tetrachromat on Macbeth
    // -----------------------------------------------------------------------
    {
        let scene = scenes::macbeth_colorchecker_scene();
        let (w, h, fov) = (224, 160, 44.0);
        let cfg = RenderConfig {
            width: w,
            height: h,
            horizontal_fov_deg: fov,
            samples_per_pixel: 12,
            seed: 303,
            enable_poisson_noise: false,
            enable_cie_glare: false,
            ..RenderConfig::default()
        };
        let f_hum = render_stage1_frame(
            &scene,
            &SpeciesEyeRig::from_profile(human, EyeRigOverrides::default()),
            cfg,
        )?;
        let f_finch = render_stage1_frame(
            &scene,
            &SpeciesEyeRig::from_profile(finch, EyeRigOverrides::default()),
            cfg,
        )?;
        let p_norm = project_stage1_to_stage2(
            &f_hum,
            ProjectionMode::HumanTrichromatSrgb(HumanCvdMode::NormalTrichromat),
        );
        let p_prot = project_stage1_to_stage2(
            &f_hum,
            ProjectionMode::HumanTrichromatSrgb(HumanCvdMode::Protanopia),
        );
        let p_deut = project_stage1_to_stage2(
            &f_hum,
            ProjectionMode::HumanTrichromatSrgb(HumanCvdMode::Deuteranopia),
        );
        let p_finch = project_stage1_to_stage2(&f_finch, ProjectionMode::UvFalseColor);

        let strip = compose_labeled_strip(
            &[
                ("HUMAN TRICHROMAT", &p_norm),
                ("PROTANOPIA (NO L)", &p_prot),
                ("DEUTERANOPIA (NO M)", &p_deut),
                ("ZEBRA FINCH (4CH+OIL)", &p_finch),
            ],
            8,
        )?;
        let stem = "03_human_cvd_and_avian_tetrachromat_macbeth";
        save_stage2_with_legend(out, stem, &strip)?;
        saved.push(format!("{stem}.png"));
    }

    // -----------------------------------------------------------------------
    // 4. Polarized Skylight & Brewster Water Glare: RGB vs Linear Polarization
    // -----------------------------------------------------------------------
    {
        let scene = scenes::polarized_sky_water_glare_scene(35.0, false);
        let (w, h, fov) = (224, 160, 72.0);
        let pose = CameraPose {
            origin: Vec3::new(0.0, 1.5, 0.0),
            forward: Vec3::new(0.0, -0.18, -0.984).normalized(),
            up: Vec3::Y,
        };
        let cfg = RenderConfig {
            width: w,
            height: h,
            horizontal_fov_deg: fov,
            samples_per_pixel: 8,
            seed: 404,
            enable_poisson_noise: false,
            enable_cie_glare: false,
            pose,
        };
        let p_rgb = render_standard_rgb_pinhole(&scene, w, h, fov, pose);
        let f_hum = render_stage1_frame(
            &scene,
            &SpeciesEyeRig::from_profile(human, EyeRigOverrides::default()),
            cfg,
        )?;
        let f_bee = render_stage1_frame(
            &scene,
            &SpeciesEyeRig::from_profile(bee, EyeRigOverrides::default()),
            cfg,
        )?;
        let p_hum = project_stage1_to_stage2(
            &f_hum,
            ProjectionMode::HumanTrichromatSrgb(HumanCvdMode::NormalTrichromat),
        );
        let p_pol = project_stage1_to_stage2(&f_bee, ProjectionMode::PolarizationLinearHsv);

        let strip = compose_labeled_strip(
            &[
                ("STD RGB PINHOLE", &p_rgb),
                ("HUMAN (NO POLARIZATION)", &p_hum),
                ("LINEAR POL (AOLP/DOLP)", &p_pol),
            ],
            8,
        )?;
        let stem = "04_water_glare_rgb_vs_linear_polarization";
        save_stage2_with_legend(out, stem, &strip)?;
        saved.push(format!("{stem}.png"));
    }

    // -----------------------------------------------------------------------
    // 5. Mantis Shrimp Circular Polarization & 12-Bin Barcode vs Standard RGB
    // -----------------------------------------------------------------------
    {
        let scene = scenes::mantis_shrimp_circular_signal_scene(3.0);
        let (w, h, fov) = (224, 160, 52.0);
        let cfg = RenderConfig {
            width: w,
            height: h,
            horizontal_fov_deg: fov,
            samples_per_pixel: 24,
            seed: 505,
            enable_poisson_noise: false,
            enable_cie_glare: false,
            ..RenderConfig::default()
        };
        let p_rgb = render_standard_rgb_pinhole(&scene, w, h, fov, cfg.pose);
        let f_mantis = render_stage1_frame(
            &scene,
            &SpeciesEyeRig::from_profile(mantis, EyeRigOverrides::default()),
            cfg,
        )?;
        let p_circ = project_stage1_to_stage2(&f_mantis, ProjectionMode::PolarizationCircularSigned);
        let p_bar = project_stage1_to_stage2(&f_mantis, ProjectionMode::MantisBarcodeCategorical);

        let strip = compose_labeled_strip(
            &[
                ("STD RGB (BLIND TO CP)", &p_rgb),
                ("MANTIS CIRCULAR RCP/LCP", &p_circ),
                ("MANTIS 12-BIN BARCODE", &p_bar),
            ],
            8,
        )?;
        let stem = "05_mantis_shrimp_rgb_vs_circular_pol_vs_barcode";
        save_stage2_with_legend(out, stem, &strip)?;
        saved.push(format!("{stem}.png"));
    }

    // -----------------------------------------------------------------------
    // 6. Underwater Snell's Window & TIR Circular Polarization (Goldfish)
    // -----------------------------------------------------------------------
    {
        let scene = scenes::underwater_snells_window_scene(3.0, JerlovWaterType::OceanicI);
        let (w, h, fov) = (192, 192, 128.0);
        let pose = CameraPose {
            origin: Vec3::ZERO,
            forward: Vec3::Y,
            up: Vec3::new(0.0, 0.0, -1.0),
        };
        let cfg = RenderConfig {
            width: w,
            height: h,
            horizontal_fov_deg: fov,
            samples_per_pixel: 12,
            seed: 606,
            enable_poisson_noise: false,
            enable_cie_glare: false,
            pose,
        };
        let p_rgb = render_standard_rgb_pinhole(&scene, w, h, fov, pose);
        let f_fish = render_stage1_frame(
            &scene,
            &SpeciesEyeRig::from_profile(goldfish, EyeRigOverrides::default()),
            cfg,
        )?;
        let p_fish_uv = project_stage1_to_stage2(&f_fish, ProjectionMode::UvFalseColor);
        let p_tir_cp =
            project_stage1_to_stage2(&f_fish, ProjectionMode::PolarizationCircularSigned);

        let strip = compose_labeled_strip(
            &[
                ("STD RGB (UPWARD)", &p_rgb),
                ("GOLDFISH SNELL WINDOW", &p_fish_uv),
                ("TIR CIRCULAR POL (DOCP)", &p_tir_cp),
            ],
            8,
        )?;
        let stem = "06_underwater_snells_window_rgb_vs_goldfish_tir";
        save_stage2_with_legend(out, stem, &strip)?;
        saved.push(format!("{stem}.png"));
    }

    Ok(saved)
}

// ---------------------------------------------------------------------------
// Minimal Zero-Dependency 5x7 Bitmap Font & Drawing Helpers
// ---------------------------------------------------------------------------

#[allow(clippy::too_many_arguments)]
fn fill_rect(
    buf: &mut [u8],
    img_w: usize,
    img_h: usize,
    x0: usize,
    y0: usize,
    w: usize,
    h: usize,
    color: [u8; 3],
) {
    let x_end = (x0 + w).min(img_w);
    let y_end = (y0 + h).min(img_h);
    for y in y0..y_end {
        for x in x0..x_end {
            let idx = (y * img_w + x) * 3;
            buf[idx..idx + 3].copy_from_slice(&color);
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn draw_text(
    buf: &mut [u8],
    img_w: usize,
    img_h: usize,
    x0: usize,
    y0: usize,
    text: &str,
    scale: usize,
    color: [u8; 3],
) {
    let mut cx = x0;
    for ch in text.chars() {
        let rows = glyph_5x7(ch);
        for (ry, &bits) in rows.iter().enumerate() {
            for rx in 0..5 {
                if (bits & (1 << (4 - rx))) != 0 {
                    fill_rect(
                        buf,
                        img_w,
                        img_h,
                        cx + rx * scale,
                        y0 + ry * scale,
                        scale,
                        scale,
                        color,
                    );
                }
            }
        }
        cx += 6 * scale;
    }
}

fn glyph_5x7(ch: char) -> [u8; 7] {
    match ch {
        'A' => [0b01110, 0b10001, 0b10001, 0b11111, 0b10001, 0b10001, 0b10001],
        'B' => [0b11110, 0b10001, 0b10001, 0b11110, 0b10001, 0b10001, 0b11110],
        'C' => [0b01110, 0b10001, 0b10000, 0b10000, 0b10000, 0b10001, 0b01110],
        'D' => [0b11100, 0b10010, 0b10001, 0b10001, 0b10001, 0b10010, 0b11100],
        'E' => [0b11111, 0b10000, 0b10000, 0b11110, 0b10000, 0b10000, 0b11111],
        'F' => [0b11111, 0b10000, 0b10000, 0b11110, 0b10000, 0b10000, 0b10000],
        'G' => [0b01110, 0b10001, 0b10000, 0b10111, 0b10001, 0b10001, 0b01111],
        'H' => [0b10001, 0b10001, 0b10001, 0b11111, 0b10001, 0b10001, 0b10001],
        'I' => [0b01110, 0b00100, 0b00100, 0b00100, 0b00100, 0b00100, 0b01110],
        'J' => [0b00111, 0b00010, 0b00010, 0b00010, 0b10010, 0b10010, 0b01100],
        'K' => [0b10001, 0b10010, 0b10100, 0b11000, 0b10100, 0b10010, 0b10001],
        'L' => [0b10000, 0b10000, 0b10000, 0b10000, 0b10000, 0b10000, 0b11111],
        'M' => [0b10001, 0b11011, 0b10101, 0b10101, 0b10001, 0b10001, 0b10001],
        'N' => [0b10001, 0b11001, 0b10101, 0b10011, 0b10001, 0b10001, 0b10001],
        'O' => [0b01110, 0b10001, 0b10001, 0b10001, 0b10001, 0b10001, 0b01110],
        'P' => [0b11110, 0b10001, 0b10001, 0b11110, 0b10000, 0b10000, 0b10000],
        'Q' => [0b01110, 0b10001, 0b10001, 0b10001, 0b10101, 0b10010, 0b01101],
        'R' => [0b11110, 0b10001, 0b10001, 0b11110, 0b10100, 0b10010, 0b10001],
        'S' => [0b01111, 0b10000, 0b10000, 0b01110, 0b00001, 0b00001, 0b11110],
        'T' => [0b11111, 0b00100, 0b00100, 0b00100, 0b00100, 0b00100, 0b00100],
        'U' => [0b10001, 0b10001, 0b10001, 0b10001, 0b10001, 0b10001, 0b01110],
        'V' => [0b10001, 0b10001, 0b10001, 0b10001, 0b10001, 0b01010, 0b00100],
        'W' => [0b10001, 0b10001, 0b10001, 0b10101, 0b10101, 0b11011, 0b10001],
        'X' => [0b10001, 0b10001, 0b01010, 0b00100, 0b01010, 0b10001, 0b10001],
        'Y' => [0b10001, 0b10001, 0b01010, 0b00100, 0b00100, 0b00100, 0b00100],
        'Z' => [0b11111, 0b00001, 0b00010, 0b00100, 0b01000, 0b10000, 0b11111],
        '0' => [0b01110, 0b10001, 0b10011, 0b10101, 0b11001, 0b10001, 0b01110],
        '1' => [0b00100, 0b01100, 0b00100, 0b00100, 0b00100, 0b00100, 0b01110],
        '2' => [0b01110, 0b10001, 0b00001, 0b00110, 0b01000, 0b10000, 0b11111],
        '3' => [0b11110, 0b00001, 0b00001, 0b01110, 0b00001, 0b00001, 0b11110],
        '4' => [0b00010, 0b00110, 0b01010, 0b10010, 0b11111, 0b00010, 0b00010],
        '5' => [0b11111, 0b10000, 0b11110, 0b00001, 0b00001, 0b10001, 0b01110],
        '6' => [0b01110, 0b10000, 0b11110, 0b10001, 0b10001, 0b10001, 0b01110],
        '7' => [0b11111, 0b00001, 0b00010, 0b00100, 0b01000, 0b01000, 0b01000],
        '8' => [0b01110, 0b10001, 0b10001, 0b01110, 0b10001, 0b10001, 0b01110],
        '9' => [0b01110, 0b10001, 0b10001, 0b01111, 0b00001, 0b00001, 0b01110],
        '+' => [0b00000, 0b00100, 0b00100, 0b11111, 0b00100, 0b00100, 0b00000],
        '-' => [0b00000, 0b00000, 0b00000, 0b11111, 0b00000, 0b00000, 0b00000],
        '/' => [0b00001, 0b00010, 0b00010, 0b00100, 0b01000, 0b01000, 0b10000],
        '(' => [0b00010, 0b00100, 0b01000, 0b01000, 0b01000, 0b00100, 0b00010],
        ')' => [0b01000, 0b00100, 0b00010, 0b00010, 0b00010, 0b00100, 0b01000],
        ':' => [0b00000, 0b00100, 0b00100, 0b00000, 0b00100, 0b00100, 0b00000],
        '.' => [0b00000, 0b00000, 0b00000, 0b00000, 0b00000, 0b01100, 0b01100],
        '>' => [0b01000, 0b00100, 0b00010, 0b00001, 0b00010, 0b00100, 0b01000],
        _ => [0b00000; 7],
    }
}

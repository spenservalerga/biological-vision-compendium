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
            let mut rgb_e = [0.0_f64; 3];
            // 2x2 supersampling for clean anti-aliased 3D silhouettes
            for sy in 0..2 {
                for sx in 0..2 {
                    let ox = 0.25 + 0.5 * (sx as f64);
                    let oy = 0.25 + 0.5 * (sy as f64);
                    let ndc_x = ((x as f64 + ox) / (width as f64)) * 2.0 - 1.0;
                    let ndc_y = 1.0 - ((y as f64 + oy) / (height as f64)) * 2.0;
                    let dir =
                        (fwd + right * (ndc_x * half_w_tan) + up * (ndc_y * half_h_tan)).normalized();
                    let ray = Ray::new(pose.origin, dir);
                    for (ch, &lam) in RGB_LAM_NM.iter().enumerate() {
                        let sample = scene.evaluate_ray(&ray, lam);
                        // Convert S0 photon radiance back to energy radiance (ignores S1/S2/S3 & UV!)
                        rgb_e[ch] += (sample.stokes.s[0].max(0.0)) * (HC_J_NM / lam) * 0.25;
                    }
                }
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
            ..RenderConfig::default()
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
            ..RenderConfig::default()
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

fn channel_percentile(frame: &bio_render::Stage1BioFrame, ch_idx: usize, pct: f64) -> f64 {
    let n_ch = frame.metadata.num_channels;
    let n_px = frame.metadata.width * frame.metadata.height;
    let mut vals: Vec<f64> = (0..n_px)
        .map(|px| frame.expected_r_star[px * n_ch + ch_idx].max(0.0))
        .collect();
    vals.sort_by(|a, b| a.total_cmp(b));
    let idx = ((vals.len() as f64 * pct).floor() as usize).min(vals.len().saturating_sub(1));
    vals[idx].max(1e-9)
}

/// Vivid Stage 2 UV false-color projection anchored to scene percentiles (avoids washing out
/// 3D natural scenes to pale gray while clearly highlighting UV-bright regions in electric magenta-violet).
fn project_uv_false_color_vivid(frame: &bio_render::Stage1BioFrame) -> Stage2Image {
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

    let uv_idx = spectral[0].0;
    let mid_idx = spectral[spectral.len() / 2].0;
    let long_idx = spectral[spectral.len() - 1].0;

    let p_uv = channel_percentile(frame, uv_idx, 0.97);
    let p_mid = channel_percentile(frame, mid_idx, 0.96);
    let p_long = channel_percentile(frame, long_idx, 0.94);

    let mut rgb8 = vec![0u8; n_px * 3];
    for px in 0..n_px {
        let row = &frame.expected_r_star[px * n_ch..(px + 1) * n_ch];
        let u = (row[uv_idx] / p_uv).max(0.0);
        let m = (row[mid_idx] / p_mid).max(0.0);
        let l = (row[long_idx] / p_long).max(0.0);

        let ut = (1.35 * u) / (0.85 + 1.35 * u);
        let mt = (1.25 * m) / (0.85 + 1.25 * m);
        let lt = (1.35 * l) / (0.85 + 1.35 * l);

        // False-color mapping: UV -> deep electric magenta/violet, Blue -> indigo-blue, Green -> rich chlorophyll green
        // Emphasize UV-over-Blue spectral ratio so UV-reflecting petal tips glow vivid magenta while UV-dark bullseyes stay deep green!
        let uv_pop = (ut - 0.35 * mt).max(0.0);
        let r = (0.72 * ut + 0.65 * uv_pop + 0.14 * lt).clamp(0.0, 1.0);
        let g = (0.04 * ut + 0.18 * mt + 0.84 * lt).clamp(0.0, 1.0);
        let b = (0.88 * ut + 0.55 * mt + 0.04 * lt).clamp(0.0, 1.0);
        rgb8[px * 3] = linear_to_srgb_u8(r);
        rgb8[px * 3 + 1] = linear_to_srgb_u8(g);
        rgb8[px * 3 + 2] = linear_to_srgb_u8(b);
    }

    Stage2Image {
        width: w,
        height: h,
        rgb8,
        legend: Stage2Legend {
            stage: "stage2_human_viewable_projection".into(),
            species_id: frame.metadata.species_id.clone(),
            scene_name: frame.metadata.scene_name.clone(),
            projection_mode: ProjectionMode::UvFalseColor,
            display_gamut: "sRGB (IEC 61966-2-1)".into(),
            channel_mapping: format!(
                "UV False-Color: {} ({:.0}nm)->Violet/Magenta, {} ({:.0}nm)->Blue, {} ({:.0}nm)->Yellow-Green",
                stats[uv_idx].name,
                stats[uv_idx].lambda_max_nm,
                stats[mid_idx].name,
                stats[mid_idx].lambda_max_nm,
                stats[long_idx].name,
                stats[long_idx].lambda_max_nm
            ),
            scientific_disclaimer:
                "Stage 2 pedagogical false-color projection mapping non-human UV photoreceptor catches into violet/magenta."
                    .into(),
        },
    }
}

/// Stage 2 nocturnal feline projection preserving cat tapetum scotopic lift, quantum shot noise,
/// vertical-slit aperture physics, and blue-green dichromacy (`450 / 555 nm`).
fn project_nocturnal_cat_dichromat(
    frame: &bio_render::Stage1BioFrame,
    ref_rod_or_m: f64,
    use_noisy: bool,
) -> Stage2Image {
    let w = frame.metadata.width;
    let h = frame.metadata.height;
    let n_ch = frame.metadata.num_channels;
    let n_px = w * h;
    let stats = &frame.metadata.channel_stats;
    let buf = if use_noisy {
        &frame.noisy_r_star
    } else {
        &frame.expected_r_star
    };

    let mut cones: Vec<(usize, f64)> = stats
        .iter()
        .enumerate()
        .filter(|(_, s)| !s.name.to_ascii_lowercase().contains("rod"))
        .map(|(i, s)| (i, s.lambda_max_nm))
        .collect();
    cones.sort_by(|a, b| a.1.total_cmp(&b.1));
    let rod_idx = stats
        .iter()
        .position(|s| s.name.to_ascii_lowercase().contains("rod"));
    let s_idx = cones.first().map(|x| x.0).unwrap_or(0);
    let m_idx = cones.last().map(|x| x.0).unwrap_or(s_idx);

    let mut rgb8 = vec![0u8; n_px * 3];
    for px in 0..n_px {
        let exp_row = &frame.expected_r_star[px * n_ch..(px + 1) * n_ch];
        let row = &buf[px * n_ch..(px + 1) * n_ch];
        let s_raw = exp_row[s_idx].max(0.0);
        let m_raw = exp_row[m_idx].max(0.0);
        // Rods carry real Poisson photon shot noise (`0.01 Hz` thermal dark rate)
        let rod_raw = rod_idx.map(|ri| row[ri].max(0.0)).unwrap_or(m_raw);

        // Tapetum + rod-dominated nocturnal sensitivity gives cat ~2.5x stronger dark-road signal
        let lum = ((0.68 * rod_raw + 0.32 * m_raw) / ref_rod_or_m.max(1e-9)).max(0.0);
        let lum_t = (2.6 * lum) / (0.65 + 2.6 * lum);
        let blue_ratio = (s_raw / (s_raw + m_raw + 1e-9)).clamp(0.15, 0.85);

        // Cat dichromatic blue-yellow/green perceptual projection (no red-green opponency)
        let r = (lum_t * (0.62 * (1.0 - blue_ratio) + 0.20)).clamp(0.0, 1.0);
        let g = (lum_t * (0.95 * (1.0 - 0.35 * blue_ratio))).clamp(0.0, 1.0);
        let b = (lum_t * (0.55 + 0.75 * blue_ratio)).clamp(0.0, 1.0);
        rgb8[px * 3] = linear_to_srgb_u8(r);
        rgb8[px * 3 + 1] = linear_to_srgb_u8(g);
        rgb8[px * 3 + 2] = linear_to_srgb_u8(b);
    }

    Stage2Image {
        width: w,
        height: h,
        rgb8,
        legend: Stage2Legend {
            stage: "stage2_human_viewable_projection".into(),
            species_id: frame.metadata.species_id.clone(),
            scene_name: frame.metadata.scene_name.clone(),
            projection_mode: ProjectionMode::UvFalseColor,
            display_gamut: "sRGB (IEC 61966-2-1)".into(),
            channel_mapping: "Domestic Cat vertical-slit aperture + nocturnal tapetum-boosted rod & dichromatic S(450nm)/M(555nm) projection".into(),
            scientific_disclaimer:
                "Stage 2 pedagogical projection showing vertical-slit nocturnal optics, tapetum double-pass rod gain, and feline blue-green dichromacy."
                    .into(),
        },
    }
}

/// Stage 2 CIE 191:2010 mesopic Purkinje rod-cone projection using real `noisy_r_star` rod photon
/// shot noise + nocturnal AII-amacrine rod summation (`apply_nocturnal_summation_2d`) and cone
/// resting dark-current baseline subtraction: bright headlight-lit regions remain warm photopic
/// trichromatic (L/M/S cones), while dim moonlit shadows transition smoothly to cool blue-silver
/// `498 nm` scotopic rod vision.
fn project_human_mesopic_d65(
    frame: &bio_render::Stage1BioFrame,
    ref_lms: [f64; 3],
    ref_rod: f64,
    ref_luminance_cd_m2: f64,
    label_note: &str,
) -> Stage2Image {
    use crate::projections::lms_to_linear_srgb;
    use bio_retina::{apply_nocturnal_summation_2d, mesopic_adaptation_weight, HUMAN_CONE_DARK_RATE_HZ};

    let w = frame.metadata.width;
    let h = frame.metadata.height;
    let n_ch = frame.metadata.num_channels;
    let n_px = w * h;
    let stats = &frame.metadata.channel_stats;
    let dt_s = frame.metadata.integration_time_ms * 1e-3;
    let cone_dark_baseline = HUMAN_CONE_DARK_RATE_HZ * dt_s;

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
    let rod_idx = stats
        .iter()
        .position(|s| s.name.to_ascii_lowercase().contains("rod"));

    // Biological rod-bipolar / AII-amacrine spatial summation (~9-16 rods pooled) preserves real
    // quantum photon shot noise in dim moonlight without single-receptor digital confetti!
    let pooled_rod: Vec<f64> = if let Some(ri) = rod_idx {
        let raw_rod: Vec<f64> = (0..n_px)
            .map(|px| frame.noisy_r_star[px * n_ch + ri].max(0.0))
            .collect();
        apply_nocturnal_summation_2d(&raw_rod, w, h, 0.85, 1.0)
    } else {
        (0..n_px)
            .map(|px| frame.expected_r_star[px * n_ch + m_idx].max(0.0))
            .collect()
    };

    let mut rgb8 = vec![0u8; n_px * 3];
    for px in 0..n_px {
        let exp_row = &frame.expected_r_star[px * n_ch..(px + 1) * n_ch];
        let noisy_row = &frame.noisy_r_star[px * n_ch..(px + 1) * n_ch];

        // True local adapting luminance (unaffected by resting thermal cone dark current) drives CIE 191:2010
        let el = (exp_row[l_idx] / ref_lms[0].max(1e-9)).max(0.0);
        let em = (exp_row[m_idx] / ref_lms[1].max(1e-9)).max(0.0);
        let es = (exp_row[s_idx] / ref_lms[2].max(1e-9)).max(0.0);
        let local_lum_cd_m2 = (0.60 * el + 0.40 * em) * ref_luminance_cd_m2;
        let m_cone = mesopic_adaptation_weight(local_lum_cd_m2.max(1e-5));

        // Bipolar-cell baseline subtraction of resting cone dark current, blended gently with expected catch
        let nl_sig = ((noisy_row[l_idx] - cone_dark_baseline).max(0.0) / ref_lms[0].max(1e-9)).max(0.0);
        let nm_sig = ((noisy_row[m_idx] - cone_dark_baseline).max(0.0) / ref_lms[1].max(1e-9)).max(0.0);
        let ns_sig = ((noisy_row[s_idx] - cone_dark_baseline).max(0.0) / ref_lms[2].max(1e-9)).max(0.0);
        let nl = 0.80 * el + 0.20 * nl_sig;
        let nm = 0.80 * em + 0.20 * nm_sig;
        let ns = 0.80 * es + 0.20 * ns_sig;

        let cone_lms = [
            nl / (0.65 + nl),
            nm / (0.65 + nm),
            ns / (0.65 + ns),
        ];
        let cone_rgb = lms_to_linear_srgb(cone_lms);

        // Scotopic rod channel: achromatic cool moonlit blue-silver Purkinje shift carrying real rod shot noise
        let nrod = (pooled_rod[px] / ref_rod.max(1e-9)).max(0.0);
        let rod_tone = (1.15 * nrod) / (0.65 + 1.15 * nrod);
        let rod_rgb = [rod_tone * 0.56, rod_tone * 0.78, rod_tone * 1.06];

        let lin = [
            m_cone * cone_rgb[0] + (1.0 - m_cone) * rod_rgb[0],
            m_cone * cone_rgb[1] + (1.0 - m_cone) * rod_rgb[1],
            m_cone * cone_rgb[2] + (1.0 - m_cone) * rod_rgb[2],
        ];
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
                "CIE 191:2010 mesopic Purkinje blend of L/M/S cones + summed noisy 498nm rods with CIE 146 glare ({label_note})"
            ),
            scientific_disclaimer:
                "Stage 2 mesopic projection combining photopic trichromatic cones in lit regions with scotopic blue-shifted rods and Poisson shot noise in dim regions."
                    .into(),
        },
    }
}

/// Compute the relative D65 neutral-white quantal catches `[L_w, M_w, S_w]` of a young human rig
/// directly through the exact Stage 1 renderer so Stage 2 human displays preserve true physical
/// color casts (blue skies, oceanic Jerlov blue-shift, warm headlights, Age-75 yellowing).
fn human_d65_white_ratios(rig: &SpeciesEyeRig) -> [f64; 3] {
    use bio_scene::{daylight_d65_photon_spectrum, Environment, Scene, SpectralGrid};
    let grid = SpectralGrid::default_bio_5nm();
    let d65 = daylight_d65_photon_spectrum(&grid, 1000.0);
    let white_scene = Scene::new(
        "d65_neutral_cal",
        Vec::new(),
        Environment::Laboratory {
            illuminant: d65,
            background_irradiance_scale: 1.0,
            ambient_ior: 1.0,
        },
    );
    let cal = render_stage1_frame(
        &white_scene,
        rig,
        RenderConfig {
            width: 4,
            height: 4,
            samples_per_pixel: 8,
            seed: 1,
            enable_poisson_noise: false,
            enable_cie_glare: false,
            ..RenderConfig::default()
        },
    )
    .expect("D65 calibration render failed");
    let s = cal.metadata.channel_stats[0].mean_r_star.max(1e-12);
    let m = cal.metadata.channel_stats[1].mean_r_star.max(1e-12);
    let l = cal.metadata.channel_stats[2].mean_r_star.max(1e-12);
    let mean = (l + m + s) / 3.0;
    [l / mean, m / mean, s / mean]
}

/// Render all 4 lifelike, physically shaded 3D natural & nighttime side-by-side comparison plates
/// (`samples/3d_*.png` + `.stage2.json`) contrasting Standard RGB Pinhole against our full Biological
/// Eye Engine (finite pupil DoF + Hofstetter presbyopia, Stiles-Crawford I, Thibos LCA, Watson
/// foveation, arbitrary-size CIE 146 glare, mesopic Purkinje rod-cone shift, and hexagonal ommatidia).
pub fn generate_lifelike_3d_comparison_gallery<P: AsRef<Path>>(
    out_dir: P,
    catalog: &SpeciesCatalog,
) -> Result<Vec<String>, String> {
    use bio_scene::scenes_3d;

    let out = out_dir.as_ref();
    let human = catalog.find("homo_sapiens").ok_or("Missing homo_sapiens")?;
    let bee = catalog.find("apis_mellifera").ok_or("Missing apis_mellifera")?;
    let cat = catalog.find("felis_catus").ok_or("Missing felis_catus")?;
    let octo = catalog
        .find("octopus_vulgaris")
        .ok_or("Missing octopus_vulgaris")?;
    let mantis = catalog
        .find("odontodactylus_scyllarus")
        .ok_or("Missing odontodactylus_scyllarus")?;

    let mut saved = Vec::new();
    let (w, h) = (288usize, 208usize);

    let mut base_human_rig = SpeciesEyeRig::from_profile(human, EyeRigOverrides::default());
    base_human_rig.has_blind_spot = false;
    let d65_ratios = human_d65_white_ratios(&base_human_rig);

    // -----------------------------------------------------------------------
    // 3D Plate 1: Sunlit 3D Wildflower Meadow — RGB vs Foveated Human Eye vs Hexagonal Honeybee
    // -----------------------------------------------------------------------
    {
        let scene = scenes_3d::meadow_3d_scene();
        let fov = 54.0;
        let pose = CameraPose {
            origin: Vec3::new(0.0, 0.84, 1.85),
            forward: Vec3::new(0.0, -0.17, -0.985).normalized(),
            up: Vec3::Y,
        };
        let cfg = RenderConfig {
            width: w,
            height: h,
            horizontal_fov_deg: fov,
            samples_per_pixel: 16,
            seed: 701,
            enable_poisson_noise: false,
            enable_cie_glare: false,
            pose,
            ..RenderConfig::default()
        }
        // Focus directly on the central hero wildflower (~1.72 m ahead), enabling real pupil DoF,
        // Thibos chromatic LCA, Watson (2014) peripheral foveation, and hexagonal honeybee ommatidia!
        .with_biological_optics(1.72);

        let p_rgb = render_standard_rgb_pinhole(&scene, w, h, fov, pose);
        let f_hum = render_stage1_frame(&scene, &base_human_rig, cfg)?;
        let l_scale = channel_percentile(&f_hum, 2, 0.95) / d65_ratios[0];
        let ref_lms = [
            l_scale * d65_ratios[0],
            l_scale * d65_ratios[1],
            l_scale * d65_ratios[2],
        ];
        let p_hum = project_human_fixed_white_balance(
            &f_hum,
            ref_lms,
            "Age 25 Foveated + Finite Pupil DoF + LCA",
        );

        let b_rig = SpeciesEyeRig::from_profile(bee, EyeRigOverrides::default());
        let f_bee = render_stage1_frame(&scene, &b_rig, cfg)?;
        let p_bee_uv = project_uv_false_color_vivid(&f_bee);
        let p_bee_jnd =
            project_stage1_to_stage2(&f_bee, ProjectionMode::RnlJndHeatmap { max_jnd: 18.0 });

        let strip = compose_labeled_strip(
            &[
                ("STD RGB PINHOLE", &p_rgb),
                ("HUMAN 25 FOVEATED", &p_hum),
                ("BEE HEX FACETS UV", &p_bee_uv),
                ("BEE HEX RNL JND", &p_bee_jnd),
            ],
            8,
        )?;
        let stem = "3d_01_meadow_rgb_vs_human_vs_honeybee";
        save_stage2_with_legend(out, stem, &strip)?;
        saved.push(format!("{stem}.png"));
    }

    // -----------------------------------------------------------------------
    // 3D Plate 2: Nighttime Wet Road + HDR Headlights — RGB vs Mesopic+Glare vs Age 75 Cataract vs Cat
    // -----------------------------------------------------------------------
    {
        let scene = scenes_3d::night_road_3d_scene();
        let fov = 54.0;
        let pose = CameraPose {
            origin: Vec3::new(1.10, 1.25, 4.4),
            forward: Vec3::new(-0.07, -0.06, -0.996).normalized(),
            up: Vec3::Y,
        };
        let cfg_night = RenderConfig {
            width: w,
            height: h,
            horizontal_fov_deg: fov,
            samples_per_pixel: 12,
            seed: 702,
            enable_poisson_noise: true,
            enable_cie_glare: true,
            pose,
            ..RenderConfig::default()
        }
        // Focus on oncoming sedan at ~12.5 m with dilated nocturnal pupil, Thibos LCA, CIE 146 glare,
        // Watson foveation, and real Poisson quantum shot noise!
        .with_biological_optics(12.5);

        let p_rgb = render_standard_rgb_pinhole(&scene, w, h, fov, pose);

        let mut h25_rig = SpeciesEyeRig::from_profile(
            human,
            EyeRigOverrides {
                age_years: 25.0,
                adapting_luminance_cd_m2: 0.4,
                ..EyeRigOverrides::default()
            },
        );
        h25_rig.has_blind_spot = false;
        let f_25 = render_stage1_frame(&scene, &h25_rig, cfg_night)?;

        let mut h75_rig = SpeciesEyeRig::from_profile(
            human,
            EyeRigOverrides {
                age_years: 75.0,
                adapting_luminance_cd_m2: 0.4,
                cataract_multiplier: 14.0,
                ..EyeRigOverrides::default()
            },
        );
        h75_rig.has_blind_spot = false;
        let f_75 = render_stage1_frame(&scene, &h75_rig, cfg_night)?;

        // Anchor both Age 25 and Age 75 to Age 25's lit road surface (88th percentile) with D65 neutral ratios!
        let l_scale = channel_percentile(&f_25, 2, 0.88) / d65_ratios[0];
        let ref_lms = [
            l_scale * d65_ratios[0],
            l_scale * d65_ratios[1],
            l_scale * d65_ratios[2],
        ];
        let ref_rod = channel_percentile(&f_25, 3, 0.88);
        let p_25 = project_human_mesopic_d65(
            &f_25,
            ref_lms,
            ref_rod,
            1.4,
            "Night Age 25 + CIE 146 Glare + Purkinje",
        );
        let p_75 = project_human_mesopic_d65(
            &f_75,
            ref_lms,
            ref_rod,
            1.4,
            "Night Age 75 Cataract + Glare + Yellowing",
        );

        let cat_rig = SpeciesEyeRig::from_profile(
            cat,
            EyeRigOverrides {
                adapting_luminance_cd_m2: 0.1,
                ..EyeRigOverrides::default()
            },
        );
        let f_cat = render_stage1_frame(
            &scene,
            &cat_rig,
            RenderConfig {
                enable_cie_glare: false,
                enable_foveation: false,
                ..cfg_night
            },
        )?;
        let cat_ref = channel_percentile(&f_cat, 1, 0.88);
        let p_cat = project_nocturnal_cat_dichromat(&f_cat, cat_ref, true);

        let strip = compose_labeled_strip(
            &[
                ("STD RGB PINHOLE", &p_rgb),
                ("HUMAN 25 NIGHT+GLARE", &p_25),
                ("AGE 75 CATARACT", &p_75),
                ("CAT SLIT+TAPETUM", &p_cat),
            ],
            8,
        )?;
        let stem = "3d_02_night_road_rgb_vs_glare_vs_cat";
        save_stage2_with_legend(out, stem, &strip)?;
        saved.push(format!("{stem}.png"));
    }

    // -----------------------------------------------------------------------
    // 3D Plate 3: Underwater Tropical Coral Reef + Mantis Shrimp Hexagonal Compound Eye
    // -----------------------------------------------------------------------
    {
        let scene = scenes_3d::coral_reef_3d_scene();
        let fov = 56.0;
        let pose = CameraPose {
            origin: Vec3::new(0.0, 0.72, 2.35),
            forward: Vec3::new(0.0, -0.15, -0.988).normalized(),
            up: Vec3::Y,
        };
        let cfg = RenderConfig {
            width: w,
            height: h,
            horizontal_fov_deg: fov,
            samples_per_pixel: 16,
            seed: 703,
            enable_poisson_noise: false,
            enable_cie_glare: false,
            pose,
            ..RenderConfig::default()
        }
        // Focus on the mantis shrimp in the coral reef (~2.25 m); mantis shrimp renders via hexagonal facets!
        .with_biological_optics(2.25);

        let p_rgb = render_standard_rgb_pinhole(&scene, w, h, fov, pose);
        let f_hum = render_stage1_frame(&scene, &base_human_rig, cfg)?;
        // D65 surface white balance preserves true Jerlov underwater blue-cyan attenuation!
        let m_scale = channel_percentile(&f_hum, 1, 0.95) / d65_ratios[1];
        let ref_lms = [
            m_scale * d65_ratios[0],
            m_scale * d65_ratios[1],
            m_scale * d65_ratios[2],
        ];
        let p_hum =
            project_human_fixed_white_balance(&f_hum, ref_lms, "Human Diver Foveated + Jerlov 4m");

        let m_rig = SpeciesEyeRig::from_profile(mantis, EyeRigOverrides::default());
        let f_mantis = render_stage1_frame(&scene, &m_rig, cfg)?;
        let p_cp = project_stage1_to_stage2(&f_mantis, ProjectionMode::PolarizationCircularSigned);

        let strip = compose_labeled_strip(
            &[
                ("STD RGB (NO CP)", &p_rgb),
                ("HUMAN DIVER EYE", &p_hum),
                ("MANTIS HEX RCP/LCP", &p_cp),
            ],
            8,
        )?;
        let stem = "3d_03_coral_reef_rgb_vs_diver_vs_mantis";
        save_stage2_with_legend(out, stem, &strip)?;
        saved.push(format!("{stem}.png"));
    }

    // -----------------------------------------------------------------------
    // 3D Plate 4: Alpine Lake & Snow Mountains — RGB vs Foveated Human vs Octopus W-Pupil Polarization
    // -----------------------------------------------------------------------
    {
        let scene = scenes_3d::lakeside_3d_scene();
        let fov = 58.0;
        let pose = CameraPose {
            origin: Vec3::new(0.0, 1.68, 5.4),
            forward: Vec3::new(0.0, -0.05, -0.998).normalized(),
            up: Vec3::Y,
        };
        let cfg = RenderConfig {
            width: w,
            height: h,
            horizontal_fov_deg: fov,
            samples_per_pixel: 16,
            seed: 704,
            enable_poisson_noise: false,
            enable_cie_glare: false,
            pose,
            ..RenderConfig::default()
        }
        // Focus on distant alpine peak (~28 m) with Watson foveation, LCA, and Octopus W-shaped pupil!
        .with_biological_optics(28.0);

        let p_rgb = render_standard_rgb_pinhole(&scene, w, h, fov, pose);
        let f_hum = render_stage1_frame(&scene, &base_human_rig, cfg)?;
        let l_scale = channel_percentile(&f_hum, 2, 0.96) / d65_ratios[0];
        let ref_lms = [
            l_scale * d65_ratios[0],
            l_scale * d65_ratios[1],
            l_scale * d65_ratios[2],
        ];
        let p_hum = project_human_fixed_white_balance(
            &f_hum,
            ref_lms,
            "Age 25 Foveated + LCA + Far Focus",
        );

        // Octopus vulgaris W-shaped off-axis pupil + orthogonal linear polarization microvilli!
        let octo_rig = SpeciesEyeRig::from_profile(octo, EyeRigOverrides::default());
        let f_pol = render_stage1_frame(&scene, &octo_rig, cfg)?;
        let p_pol = project_stage1_to_stage2(&f_pol, ProjectionMode::PolarizationLinearHsv);

        let strip = compose_labeled_strip(
            &[
                ("STD RGB PINHOLE", &p_rgb),
                ("HUMAN 25 FOVEATED", &p_hum),
                ("OCTOPUS W-PUPIL POL", &p_pol),
            ],
            8,
        )?;
        let stem = "3d_04_alpine_lake_rgb_vs_human_vs_polarization";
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

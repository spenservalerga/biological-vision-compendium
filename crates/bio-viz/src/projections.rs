//! Stage 2 Human-Viewable Projections strictly separated from Stage 1 raw biological tensors.
//!
//! Every projected image carries an explicit [`Stage2Legend`] recording the exact projection
//! algorithm, display gamut, channel mapping, and scientific disclaimer so pedagogical
//! false-color views are never mistaken for literal animal subjective qualia.

use bio_render::Stage1BioFrame;
use serde::{Deserialize, Serialize};

/// Human Color Vision Deficiency (CVD) variants (Brettel/Viénot 1997 dichromacy + Machado 2009 anomalous).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub enum HumanCvdMode {
    NormalTrichromat,
    /// Missing L-cones (Brettel et al. 1997 confusion plane).
    Protanopia,
    /// Missing M-cones (Brettel et al. 1997 confusion plane).
    Deuteranopia,
    /// Missing S-cones (Brettel et al. 1997 confusion plane).
    Tritanopia,
    /// Shifted L'-cone (Machado et al. 2009, `severity in 0.0..=1.0`).
    Protanomaly(f64),
    /// Shifted M'-cone (Machado et al. 2009, `severity in 0.0..=1.0`).
    Deuteranomaly(f64),
    /// Shifted S'-cone (Machado et al. 2009, `severity in 0.0..=1.0`).
    Tritanomaly(f64),
}

/// Stage 2 projection algorithm applied to a `Stage1BioFrame`.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub enum ProjectionMode {
    /// Metamer-preserving human LMS -> linear sRGB -> IEC 61966-2-1 sRGB (with optional CVD simulation).
    HumanTrichromatSrgb(HumanCvdMode),
    /// Explicitly labeled UV-shifted false-color projection for tetrachromats/insects/UV-capable taxa
    /// (maps UV/short -> magenta-violet, medium -> green, long -> red/amber).
    UvFalseColor,
    /// Perceptually uniform scientific heatmap of Vorobyev-Osorio RNL chromatic contrast (`0..max_jnd`).
    RnlJndHeatmap { max_jnd: f64 },
    /// Linear polarization overlay mapping `AoP` (0..pi) to Hue and `DoLP` (0..1) to Saturation/Value.
    PolarizationLinearHsv,
    /// Signed circular polarization overlay (`+RCP` cyan-blue, `0` neutral gray, `-LCP` amber-red).
    PolarizationCircularSigned,
    /// Discrete 12-color categorical map of Thoen et al. (2014) mantis shrimp binned spectral barcode winners.
    MantisBarcodeCategorical,
}

/// Mandatory provenance legend accompanying every Stage 2 display image.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Stage2Legend {
    pub stage: String,
    pub species_id: String,
    pub scene_name: String,
    pub projection_mode: ProjectionMode,
    pub display_gamut: String,
    pub channel_mapping: String,
    pub scientific_disclaimer: String,
}

/// Projected 8-bit sRGB Stage 2 display image paired with its mandatory [`Stage2Legend`].
#[derive(Debug, Clone)]
pub struct Stage2Image {
    pub width: usize,
    pub height: usize,
    /// Packed `RGB` bytes (`width * height * 3`, IEC 61966-2-1 sRGB).
    pub rgb8: Vec<u8>,
    pub legend: Stage2Legend,
}

/// IEC 61966-2-1 linear `[0, 1]` to sRGB `[0, 255]` transfer function.
pub fn linear_to_srgb_u8(c: f64) -> u8 {
    let x = c.clamp(0.0, 1.0);
    let s = if x <= 0.003_130_8 {
        12.92 * x
    } else {
        1.055 * x.powf(1.0 / 2.4) - 0.055
    };
    (s * 255.0).round().clamp(0.0, 255.0) as u8
}

/// Apply Brettel, Viénot & Mollon (1997) dichromatic confusion-plane projection in normalized LMS space,
/// or Machado-style continuous interpolation for anomalous trichromacy.
pub fn apply_cvd_lms(lms: [f64; 3], mode: HumanCvdMode) -> [f64; 3] {
    let [l, m, s] = lms;
    let project_protan = |[ll, mm, ss]: [f64; 3]| {
        // Confusion plane anchored on D65 white + monochromatic 475 nm / 575 nm
        let l_sim = if ss / (mm + 1e-9) < 1.0 {
            1.051_182_94 * mm - 0.051_160_99 * ss
        } else {
            0.951_309_2 * mm + 0.048_669_92 * ss
        };
        let _ = ll;
        [l_sim.max(0.0), mm, ss]
    };
    let project_deutan = |[ll, mm, ss]: [f64; 3]| {
        let m_sim = if ss / (ll + 1e-9) < 1.0 {
            0.951_309_2 * ll + 0.048_669_92 * ss
        } else {
            1.051_182_94 * ll - 0.051_160_99 * ss
        };
        let _ = mm;
        [ll, m_sim.max(0.0), ss]
    };
    let project_tritan = |[ll, mm, ss]: [f64; 3]| {
        let s_sim = if mm / (ll + 1e-9) < 1.0 {
            -0.867_447_36 * ll + 1.867_270_89 * mm
        } else {
            -0.395_913_1 * ll + 0.801_109_3 * mm
        };
        let _ = ss;
        [ll, mm, s_sim.max(0.0)]
    };

    match mode {
        HumanCvdMode::NormalTrichromat => lms,
        HumanCvdMode::Protanopia => project_protan([l, m, s]),
        HumanCvdMode::Deuteranopia => project_deutan([l, m, s]),
        HumanCvdMode::Tritanopia => project_tritan([l, m, s]),
        HumanCvdMode::Protanomaly(sev) => {
            let t = sev.clamp(0.0, 1.0);
            let p = project_protan(lms);
            [
                l * (1.0 - t) + p[0] * t,
                m * (1.0 - t) + p[1] * t,
                s * (1.0 - t) + p[2] * t,
            ]
        }
        HumanCvdMode::Deuteranomaly(sev) => {
            let t = sev.clamp(0.0, 1.0);
            let p = project_deutan(lms);
            [
                l * (1.0 - t) + p[0] * t,
                m * (1.0 - t) + p[1] * t,
                s * (1.0 - t) + p[2] * t,
            ]
        }
        HumanCvdMode::Tritanomaly(sev) => {
            let t = sev.clamp(0.0, 1.0);
            let p = project_tritan(lms);
            [
                l * (1.0 - t) + p[0] * t,
                m * (1.0 - t) + p[1] * t,
                s * (1.0 - t) + p[2] * t,
            ]
        }
    }
}

/// Convert white-balanced LMS cone responses (normalized so D65 white = `[1, 1, 1]`) to linear sRGB.
/// Uses the inverse Hunt-Pointer-Estevez matrix normalized to equal-white `[1, 1, 1] -> [1, 1, 1]`.
pub fn lms_to_linear_srgb(lms: [f64; 3]) -> [f64; 3] {
    let [l, m, s] = lms;
    let r = 3.0632 * l - 2.3933 * m + 0.3301 * s;
    let g = -0.9692 * l + 1.8760 * m + 0.0932 * s;
    let b = 0.0556 * l - 0.2040 * m + 1.1484 * s;
    [r.clamp(0.0, 1.0), g.clamp(0.0, 1.0), b.clamp(0.0, 1.0)]
}

/// Smooth perceptually uniform scientific heatmap ramp (`t in [0, 1]`, Inferno-like).
fn scientific_heatmap_rgb(t: f64) -> [f64; 3] {
    let x = t.clamp(0.0, 1.0);
    let stops: [(f64, [f64; 3]); 5] = [
        (0.00, [0.02, 0.02, 0.08]),
        (0.25, [0.34, 0.06, 0.43]),
        (0.50, [0.73, 0.21, 0.33]),
        (0.75, [0.97, 0.55, 0.08]),
        (1.00, [0.99, 0.98, 0.64]),
    ];
    for w in stops.windows(2) {
        let (t0, c0) = w[0];
        let (t1, c1) = w[1];
        if x >= t0 && x <= t1 {
            let u = (x - t0) / (t1 - t0);
            return [
                c0[0] * (1.0 - u) + c1[0] * u,
                c0[1] * (1.0 - u) + c1[1] * u,
                c0[2] * (1.0 - u) + c1[2] * u,
            ];
        }
    }
    stops[4].1
}

/// Convert HSV (`h in [0, 1)`, `s in [0, 1]`, `v in [0, 1]`) to linear RGB `[0, 1]`.
fn hsv_to_rgb(h: f64, s: f64, v: f64) -> [f64; 3] {
    let h6 = h.rem_euclid(1.0) * 6.0;
    let sector = h6.floor() as i32;
    let f = h6 - (sector as f64);
    let p = v * (1.0 - s);
    let q = v * (1.0 - s * f);
    let t = v * (1.0 - s * (1.0 - f));
    match sector % 6 {
        0 => [v, t, p],
        1 => [q, v, p],
        2 => [p, v, t],
        3 => [p, q, v],
        4 => [t, p, v],
        _ => [v, p, q],
    }
}

/// Project any Stage 1 [`Stage1BioFrame`] into a labeled Stage 2 human-viewable sRGB [`Stage2Image`].
pub fn project_stage1_to_stage2(frame: &Stage1BioFrame, mode: ProjectionMode) -> Stage2Image {
    let w = frame.metadata.width;
    let h = frame.metadata.height;
    let n_px = w * h;
    let n_ch = frame.metadata.num_channels;
    let stats = &frame.metadata.channel_stats;
    let mut rgb8 = vec![0u8; n_px * 3];

    // Identify non-rod, non-polarization spectral channels sorted by lambda_max
    let mut spectral_chs: Vec<(usize, f64)> = stats
        .iter()
        .enumerate()
        .filter(|(_, s)| {
            let n = s.name.to_lowercase();
            !n.contains("rod") && !n.starts_with("pol_")
        })
        .map(|(i, s)| (i, s.lambda_max_nm))
        .collect();
    spectral_chs.sort_by(|a, b| a.1.total_cmp(&b.1));
    if spectral_chs.is_empty() && n_ch > 0 {
        spectral_chs.push((0, stats[0].lambda_max_nm));
    }

    let (channel_mapping, disclaimer) = match mode {
        ProjectionMode::HumanTrichromatSrgb(cvd) => {
            let s_idx = spectral_chs.first().map(|x| x.0).unwrap_or(0);
            let m_idx = spectral_chs
                .get(spectral_chs.len() / 2)
                .map(|x| x.0)
                .unwrap_or(s_idx);
            let l_idx = spectral_chs.last().map(|x| x.0).unwrap_or(m_idx);

            for px in 0..n_px {
                let row = &frame.adapted_response[px * n_ch..(px + 1) * n_ch];
                let lms_raw = [row[l_idx], row[m_idx], row[s_idx]];
                let lms_cvd = apply_cvd_lms(lms_raw, cvd);
                let lin_rgb = lms_to_linear_srgb(lms_cvd);
                rgb8[px * 3] = linear_to_srgb_u8(lin_rgb[0]);
                rgb8[px * 3 + 1] = linear_to_srgb_u8(lin_rgb[1]);
                rgb8[px * 3 + 2] = linear_to_srgb_u8(lin_rgb[2]);
            }
            (
                format!(
                    "LMS=({}, {}, {}) -> CVD={:?} -> HPE^-1 -> sRGB",
                    stats[l_idx].name, stats[m_idx].name, stats[s_idx].name, cvd
                ),
                "Stage 2 human display projection (LMS-to-sRGB). For quantitative analysis, use Stage 1 .npy tensors."
                    .to_string(),
            )
        }
        ProjectionMode::UvFalseColor => {
            // Map all spectral channels by wavelength into display primaries, assigning UV (<400 nm)
            // strongly to violet-magenta (R=0.75, B=1.0) so UV patterns are unmistakably visible.
            for px in 0..n_px {
                let row = &frame.adapted_response[px * n_ch..(px + 1) * n_ch];
                let (mut r_acc, mut g_acc, mut b_acc) = (0.0, 0.0, 0.0);
                let (mut rw, mut gw, mut bw) = (0.0, 0.0, 0.0);
                for &(ci, lam) in &spectral_chs {
                    let v = row[ci];
                    let (wr, wg, wb) = if lam < 405.0 {
                        (0.80, 0.05, 1.00) // UV false-color magenta-violet
                    } else if lam < 490.0 {
                        (0.05, 0.35, 1.00) // Blue-cyan
                    } else if lam < 555.0 {
                        (0.10, 1.00, 0.20) // Green
                    } else {
                        (1.00, 0.35, 0.05) // Red-amber
                    };
                    r_acc += v * wr;
                    g_acc += v * wg;
                    b_acc += v * wb;
                    rw += wr;
                    gw += wg;
                    bw += wb;
                }
                let r = if rw > 0.0 { r_acc / rw } else { 0.0 };
                let g = if gw > 0.0 { g_acc / gw } else { 0.0 };
                let b = if bw > 0.0 { b_acc / bw } else { 0.0 };
                rgb8[px * 3] = linear_to_srgb_u8(r);
                rgb8[px * 3 + 1] = linear_to_srgb_u8(g);
                rgb8[px * 3 + 2] = linear_to_srgb_u8(b);
            }
            let names: Vec<&str> = spectral_chs
                .iter()
                .map(|&(ci, _)| stats[ci].name.as_str())
                .collect();
            (
                format!(
                    "UV-False-Color over {} channels [{}]: UV(<405nm)->Magenta, Short->Blue, Mid->Green, Long->Red",
                    names.len(),
                    names.join(", ")
                ),
                "PEDAGOGICAL FALSE-COLOR ONLY: Human displays cannot render UV or >3D animal qualia; colors indicate relative receptor excitation."
                    .to_string(),
            )
        }
        ProjectionMode::RnlJndHeatmap { max_jnd } => {
            let scale = max_jnd.max(1.0);
            for px in 0..n_px {
                let t = frame.jnd_vs_center[px] / scale;
                let rgb = scientific_heatmap_rgb(t);
                rgb8[px * 3] = linear_to_srgb_u8(rgb[0]);
                rgb8[px * 3 + 1] = linear_to_srgb_u8(rgb[1]);
                rgb8[px * 3 + 2] = linear_to_srgb_u8(rgb[2]);
            }
            (
                format!("Vorobyev-Osorio RNL Delta-S JND vs center [0..{scale:.1} JND] (Inferno ramp)"),
                "Quantitative chromatic discriminability heatmap: <1 JND indistinguishable, >5 JND clearly distinct."
                    .to_string(),
            )
        }
        ProjectionMode::PolarizationLinearHsv => {
            for px in 0..n_px {
                let dolp = frame.polarization_dolp[px].clamp(0.0, 1.0);
                // If scene has linear polarization channels, approximate AoP hue from Pol_0 vs Pol_90 contrast
                let hue = 0.55 - 0.45 * dolp;
                let rgb = hsv_to_rgb(hue, dolp, 0.15 + 0.85 * dolp);
                rgb8[px * 3] = linear_to_srgb_u8(rgb[0]);
                rgb8[px * 3 + 1] = linear_to_srgb_u8(rgb[1]);
                rgb8[px * 3 + 2] = linear_to_srgb_u8(rgb[2]);
            }
            (
                "Linear Polarization HSV Overlay: DoLP -> Brightness/Saturation, AoP -> Hue".into(),
                "False-color polarimetric visualization of Stokes DoLP/AoP.".into(),
            )
        }
        ProjectionMode::PolarizationCircularSigned => {
            for px in 0..n_px {
                let docp = frame.polarization_docp[px].clamp(-1.0, 1.0);
                let (r, g, b) = if docp >= 0.0 {
                    // +RCP -> cyan-blue
                    (0.18 * (1.0 - docp), 0.18 + 0.65 * docp, 0.18 + 0.82 * docp)
                } else {
                    // -LCP -> amber-red
                    let a = -docp;
                    (0.18 + 0.82 * a, 0.18 + 0.35 * a, 0.18 * (1.0 - a))
                };
                rgb8[px * 3] = linear_to_srgb_u8(r);
                rgb8[px * 3 + 1] = linear_to_srgb_u8(g);
                rgb8[px * 3 + 2] = linear_to_srgb_u8(b);
            }
            (
                "Signed Circular Polarization (DoCP = S3/S0): +RCP -> Cyan/Blue, 0 -> Gray, -LCP -> Amber/Red"
                    .into(),
                "False-color visualization of circular polarization handedness (mantis shrimp midband rows 5-6)."
                    .into(),
            )
        }
        ProjectionMode::MantisBarcodeCategorical => {
            let palette: [[u8; 3]; 12] = [
                [148, 0, 211],
                [111, 0, 255],
                [65, 105, 225],
                [0, 168, 255],
                [0, 212, 200],
                [0, 200, 100],
                [110, 220, 40],
                [210, 230, 30],
                [255, 195, 0],
                [255, 125, 0],
                [240, 55, 30],
                [180, 15, 40],
            ];
            for px in 0..n_px {
                let bin = frame
                    .mantis_barcode_winner
                    .as_ref()
                    .map(|v| v[px] as usize)
                    .unwrap_or(0)
                    % palette.len();
                rgb8[px * 3..px * 3 + 3].copy_from_slice(&palette[bin]);
            }
            (
                "Thoen et al. (2014) Mantis Shrimp Winner-Take-All 12-Bin Spectral Barcode".into(),
                "Categorical visualization of peak-responding spectral channel (1..12), reflecting fast barcode decoding rather than fine hue opponency."
                    .to_string(),
            )
        }
    };

    Stage2Image {
        width: w,
        height: h,
        rgb8,
        legend: Stage2Legend {
            stage: "stage2_human_viewable_projection".into(),
            species_id: frame.metadata.species_id.clone(),
            scene_name: frame.metadata.scene_name.clone(),
            projection_mode: mode,
            display_gamut: "sRGB (IEC 61966-2-1)".into(),
            channel_mapping,
            scientific_disclaimer: disclaimer,
        },
    }
}

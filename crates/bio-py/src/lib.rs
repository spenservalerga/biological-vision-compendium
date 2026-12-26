//! `bio-py`: Native C-ABI shared library (`libbio_py`) exposing the Rust Biological Vision Engine
//! to Python (`bio_vision_rs`) and C/C++ consumers with zero external Python build dependencies.
//!
//! All string-returning functions allocate UTF-8 NUL-terminated strings that callers MUST release
//! via [`bio_free_string`]. All `extern "C"` entrypoints catch Rust panics at the FFI boundary.

use bio_gpu::benchmark_tier1_vs_tier2_parity;
use bio_optics::{
    cie_disability_glare_psf, energy_to_photon_flux, macular_pigment_od,
    mantis_shrimp_circular_analyzer, stiles_crawford_efficiency, trace_liou_brennan_ray,
    trace_matthiessen_fish_lens, van_de_kraats_media_od, watson_yellott_2012_pupil_diameter,
    StokesVec,
};
use bio_render::{render_stage1_frame, EyeRigOverrides, RenderConfig, SpeciesEyeRig};
use bio_retina::{
    absorptance_beer_lambert, clark_photoreceptor_step, govardovskii_a1, govardovskii_a2,
    mrgcf_nyquist_cpd, oil_droplet_transmittance, vorobyev_osorio_rnl_jnd,
    watson_2014_rgcf_density, ClarkPhotoreceptorState, Meridian,
};
use bio_scene::{scenes, JerlovWaterType, Scene};
use bio_schema::load_species_catalog;
use bio_viz::{project_stage1_to_stage2, save_stage2_with_legend, HumanCvdMode, ProjectionMode};
use serde::Serialize;
use std::ffi::{c_char, CStr, CString};
use std::panic::{catch_unwind, AssertUnwindSafe};
use std::path::Path;
use std::slice;

#[derive(Serialize)]
struct FfiEnvelope<T: Serialize> {
    ok: bool,
    #[serde(skip_serializing_if = "Option::is_none")]
    data: Option<T>,
    #[serde(skip_serializing_if = "Option::is_none")]
    error: Option<String>,
}

fn to_c_string(s: String) -> *mut c_char {
    // Strip interior NUL bytes if any so CString never fails
    let sanitized = if s.contains('\0') {
        s.replace('\0', " ")
    } else {
        s
    };
    CString::new(sanitized)
        .expect("sanitized string has no interior NUL")
        .into_raw()
}

fn json_ok<T: Serialize>(value: T) -> *mut c_char {
    let env = FfiEnvelope {
        ok: true,
        data: Some(value),
        error: None,
    };
    to_c_string(serde_json::to_string(&env).unwrap_or_else(|e| {
        format!(r#"{{"ok":false,"error":"JSON serialization failed: {e}"}}"#)
    }))
}

fn json_err(msg: impl Into<String>) -> *mut c_char {
    let env: FfiEnvelope<()> = FfiEnvelope {
        ok: false,
        data: None,
        error: Some(msg.into()),
    };
    to_c_string(
        serde_json::to_string(&env)
            .unwrap_or_else(|_| r#"{"ok":false,"error":"JSON error serialization failed"}"#.into()),
    )
}

unsafe fn read_c_str(ptr: *const c_char, name: &str) -> Result<String, String> {
    if ptr.is_null() {
        return Err(format!("Null pointer passed for `{name}`"));
    }
    CStr::from_ptr(ptr)
        .to_str()
        .map(String::from)
        .map_err(|e| format!("Invalid UTF-8 in `{name}`: {e}"))
}

fn meridian_from_code(code: u8) -> Result<Meridian, String> {
    match code {
        0 => Ok(Meridian::Temporal),
        1 => Ok(Meridian::Superior),
        2 => Ok(Meridian::Nasal),
        3 => Ok(Meridian::Inferior),
        _ => Err(format!("Invalid meridian code {code} (expected 0..=3)")),
    }
}

fn build_named_scene(name: &str) -> Result<Scene, String> {
    match name {
        "macbeth" | "macbeth_colorchecker" => Ok(scenes::macbeth_colorchecker_scene()),
        "siemens" | "siemens_star" => Ok(scenes::siemens_star_scene(24)),
        "usaf" | "usaf_1951" => Ok(scenes::usaf_1951_target_scene()),
        "glare" | "water_glare" | "polarized_sky_water_glare" => {
            Ok(scenes::polarized_sky_water_glare_scene(40.0, true))
        }
        "flower" | "uv_flower" | "uv_nectar_guide_flower" => {
            Ok(scenes::uv_nectar_guide_flower_scene())
        }
        "mantis" | "mantis_circular" => Ok(scenes::mantis_shrimp_circular_signal_scene(3.0)),
        "underwater" | "underwater_snells_window" => Ok(scenes::underwater_snells_window_scene(
            3.0,
            JerlovWaterType::OceanicI,
        )),
        "meadow_3d" => Ok(bio_scene::scenes_3d::meadow_3d_scene()),
        "night_road_3d" => Ok(bio_scene::scenes_3d::night_road_3d_scene()),
        "coral_reef_3d" => Ok(bio_scene::scenes_3d::coral_reef_3d_scene()),
        "lakeside_3d" => Ok(bio_scene::scenes_3d::lakeside_3d_scene()),
        _ => Err(format!(
            "Unknown scene '{name}'. Supported: macbeth, siemens, usaf, glare, flower/uv_flower, mantis, underwater, meadow_3d, night_road_3d, coral_reef_3d, lakeside_3d"
        )),
    }
}

fn parse_projection_mode(name: &str) -> Result<ProjectionMode, String> {
    match name {
        "srgb" | "normal_trichromat" => Ok(ProjectionMode::HumanTrichromatSrgb(
            HumanCvdMode::NormalTrichromat,
        )),
        "protanopia" => Ok(ProjectionMode::HumanTrichromatSrgb(HumanCvdMode::Protanopia)),
        "deuteranopia" => Ok(ProjectionMode::HumanTrichromatSrgb(
            HumanCvdMode::Deuteranopia,
        )),
        "tritanopia" => Ok(ProjectionMode::HumanTrichromatSrgb(HumanCvdMode::Tritanopia)),
        "uv_false_color" => Ok(ProjectionMode::UvFalseColor),
        "rnl_jnd" | "jnd_heatmap" => Ok(ProjectionMode::RnlJndHeatmap { max_jnd: 20.0 }),
        "pol_linear_hsv" => Ok(ProjectionMode::PolarizationLinearHsv),
        "pol_circular_signed" => Ok(ProjectionMode::PolarizationCircularSigned),
        "mantis_barcode" => Ok(ProjectionMode::MantisBarcodeCategorical),
        _ => Err(format!("Unknown projection_mode '{name}'")),
    }
}

// ---------------------------------------------------------------------------
// Memory Management & Metadata
// ---------------------------------------------------------------------------

/// Return the crate version string (caller must free via [`bio_free_string`]).
#[no_mangle]
pub extern "C" fn bio_version() -> *mut c_char {
    to_c_string(env!("CARGO_PKG_VERSION").to_string())
}

/// Free a UTF-8 C string returned by any `bio_*` function.
///
/// # Safety
/// `ptr` must either be null or a pointer previously returned by a `bio_*` function in this library.
#[no_mangle]
pub unsafe extern "C" fn bio_free_string(ptr: *mut c_char) {
    if !ptr.is_null() {
        let _ = CString::from_raw(ptr);
    }
}

// ---------------------------------------------------------------------------
// Optical Kernels (`bio-optics`)
// ---------------------------------------------------------------------------

#[no_mangle]
pub extern "C" fn bio_energy_to_photon_flux(irradiance_w_m2_nm: f64, wavelength_nm: f64) -> f64 {
    catch_unwind(|| energy_to_photon_flux(irradiance_w_m2_nm, wavelength_nm)).unwrap_or(f64::NAN)
}

#[no_mangle]
pub extern "C" fn bio_van_de_kraats_media_od(wavelength_nm: f64, age_years: f64) -> f64 {
    catch_unwind(|| van_de_kraats_media_od(wavelength_nm, age_years)).unwrap_or(f64::NAN)
}

#[no_mangle]
pub extern "C" fn bio_macular_pigment_od(
    eccentricity_deg: f64,
    peak_od: f64,
    e0_deg: f64,
) -> f64 {
    catch_unwind(|| macular_pigment_od(eccentricity_deg, peak_od, e0_deg)).unwrap_or(f64::NAN)
}

#[no_mangle]
pub extern "C" fn bio_cie_disability_glare_psf(
    theta_deg: f64,
    age_years: f64,
    pigment_factor: f64,
) -> f64 {
    catch_unwind(|| cie_disability_glare_psf(theta_deg, age_years, pigment_factor))
        .unwrap_or(f64::NAN)
}

#[no_mangle]
pub extern "C" fn bio_watson_yellott_pupil(
    luminance_cd_m2: f64,
    field_area_deg2: f64,
    age_years: f64,
    binocular: u8,
) -> f64 {
    catch_unwind(|| {
        watson_yellott_2012_pupil_diameter(luminance_cd_m2, field_area_deg2, age_years, binocular != 0)
    })
    .unwrap_or(f64::NAN)
}

#[no_mangle]
pub extern "C" fn bio_stiles_crawford_efficiency(r_mm: f64, rho_per_mm2: f64) -> f64 {
    catch_unwind(|| stiles_crawford_efficiency(r_mm, rho_per_mm2)).unwrap_or(f64::NAN)
}

#[no_mangle]
pub extern "C" fn bio_mantis_circular_analyzer(
    s0: f64,
    s1: f64,
    s2: f64,
    s3: f64,
    r8_fast_axis_rad: f64,
    r17_axis_rad: f64,
    retardance_rad: f64,
    dichroic_ratio: f64,
) -> f64 {
    catch_unwind(|| {
        mantis_shrimp_circular_analyzer(
            StokesVec::new(s0, s1, s2, s3),
            r8_fast_axis_rad,
            r17_axis_rad,
            retardance_rad,
            dichroic_ratio,
        )
    })
    .unwrap_or(f64::NAN)
}

#[no_mangle]
pub extern "C" fn bio_trace_liou_brennan_json(
    y0_mm: f64,
    slope0: f64,
    wavelength_nm: f64,
    z_start_mm: f64,
) -> *mut c_char {
    match catch_unwind(|| trace_liou_brennan_ray(y0_mm, slope0, wavelength_nm, z_start_mm)) {
        Ok(Ok(res)) => json_ok(res),
        Ok(Err(e)) => json_err(e),
        Err(_) => json_err("Panic in trace_liou_brennan_ray"),
    }
}

#[no_mangle]
pub extern "C" fn bio_trace_matthiessen_json(
    y0_mm: f64,
    radius_mm: f64,
    n_center: f64,
    n_edge: f64,
    n_water: f64,
    c2: f64,
    c4: f64,
) -> *mut c_char {
    match catch_unwind(|| {
        trace_matthiessen_fish_lens(y0_mm, radius_mm, n_center, n_edge, n_water, c2, c4)
    }) {
        Ok(Ok(res)) => json_ok(res),
        Ok(Err(e)) => json_err(e),
        Err(_) => json_err("Panic in trace_matthiessen_fish_lens"),
    }
}

// ---------------------------------------------------------------------------
// Retinal Kernels (`bio-retina`)
// ---------------------------------------------------------------------------

#[no_mangle]
pub extern "C" fn bio_govardovskii_a1(
    wavelength_nm: f64,
    lambda_max_nm: f64,
    include_beta: u8,
) -> f64 {
    catch_unwind(|| govardovskii_a1(wavelength_nm, lambda_max_nm, include_beta != 0))
        .unwrap_or(f64::NAN)
}

#[no_mangle]
pub extern "C" fn bio_govardovskii_a2(
    wavelength_nm: f64,
    lambda_max_nm: f64,
    include_beta: u8,
) -> f64 {
    catch_unwind(|| govardovskii_a2(wavelength_nm, lambda_max_nm, include_beta != 0))
        .unwrap_or(f64::NAN)
}

#[no_mangle]
pub extern "C" fn bio_absorptance_beer_lambert(
    rel_absorbance: f64,
    axial_od: f64,
    double_pass: u8,
) -> f64 {
    catch_unwind(|| absorptance_beer_lambert(rel_absorbance, axial_od, double_pass != 0))
        .unwrap_or(f64::NAN)
}

#[no_mangle]
pub extern "C" fn bio_oil_droplet_transmittance(
    wavelength_nm: f64,
    lambda_0: f64,
    b_mid: f64,
) -> f64 {
    catch_unwind(|| oil_droplet_transmittance(wavelength_nm, lambda_0, b_mid)).unwrap_or(f64::NAN)
}

#[no_mangle]
pub extern "C" fn bio_watson_rgcf_density(eccentricity_deg: f64, meridian_code: u8) -> f64 {
    catch_unwind(|| {
        meridian_from_code(meridian_code)
            .map(|m| watson_2014_rgcf_density(eccentricity_deg, m))
            .unwrap_or(f64::NAN)
    })
    .unwrap_or(f64::NAN)
}

#[no_mangle]
pub extern "C" fn bio_watson_mrgcf_nyquist_cpd(
    eccentricity_deg: f64,
    meridian_code: u8,
    hexagonal: u8,
) -> f64 {
    catch_unwind(|| {
        meridian_from_code(meridian_code)
            .map(|m| mrgcf_nyquist_cpd(eccentricity_deg, m, hexagonal != 0))
            .unwrap_or(f64::NAN)
    })
    .unwrap_or(f64::NAN)
}

/// Evaluate Vorobyev–Osorio (1998) RNL chromatic JND across `len` receptor channels.
///
/// # Safety
/// `q1_ptr`, `q2_ptr`, and `e_ptr` must be valid readable arrays of `len` `f64` values.
#[no_mangle]
pub unsafe extern "C" fn bio_vorobyev_osorio_rnl_jnd(
    q1_ptr: *const f64,
    q2_ptr: *const f64,
    e_ptr: *const f64,
    len: usize,
) -> f64 {
    if q1_ptr.is_null() || q2_ptr.is_null() || e_ptr.is_null() || len < 2 {
        return f64::NAN;
    }
    catch_unwind(|| {
        let q1 = slice::from_raw_parts(q1_ptr, len);
        let q2 = slice::from_raw_parts(q2_ptr, len);
        let e = slice::from_raw_parts(e_ptr, len);
        vorobyev_osorio_rnl_jnd(q1, q2, e).unwrap_or(f64::NAN)
    })
    .unwrap_or(f64::NAN)
}

#[no_mangle]
#[allow(clippy::too_many_arguments)]
pub extern "C" fn bio_clark_step_json(
    y: f64,
    z: f64,
    response: f64,
    stimulus_rate: f64,
    dt_s: f64,
    tau_y_s: f64,
    tau_z_s: f64,
    alpha: f64,
    beta: f64,
) -> *mut c_char {
    match catch_unwind(|| {
        clark_photoreceptor_step(
            ClarkPhotoreceptorState { y, z, response },
            stimulus_rate,
            dt_s,
            tau_y_s,
            tau_z_s,
            alpha,
            beta,
        )
    }) {
        Ok(st) => json_ok(st),
        Err(_) => json_err("Panic in clark_photoreceptor_step"),
    }
}

// ---------------------------------------------------------------------------
// Catalog, Tier 2 Stage 1 Rendering, Tier 1 Parity & Stage 2 Export
// ---------------------------------------------------------------------------

/// Return a JSON array of summary records for all 24 species in `data_dir`.
///
/// # Safety
/// `data_dir` must be a valid NUL-terminated UTF-8 string path to the `data/` directory.
#[no_mangle]
pub unsafe extern "C" fn bio_list_species_json(data_dir: *const c_char) -> *mut c_char {
    let run = catch_unwind(AssertUnwindSafe(|| -> Result<_, String> {
        let dir = read_c_str(data_dir, "data_dir")?;
        let cat = load_species_catalog(Path::new(&dir).join("species_visual_catalog.json"))
            .map_err(|e| e.to_string())?;
        #[derive(Serialize)]
        struct Summary {
            species_id: String,
            common_name: String,
            color_channels: u32,
            peak_acuity_cpd: f64,
            spectral_min_nm: f64,
            spectral_max_nm: f64,
        }
        let items: Vec<Summary> = cat
            .species
            .iter()
            .map(|sp| {
                let spectral_min_nm = sp
                    .photoreceptors
                    .classes
                    .iter()
                    .map(|c| c.lambda_max_nm)
                    .fold(f64::INFINITY, f64::min);
                let spectral_max_nm = sp
                    .photoreceptors
                    .classes
                    .iter()
                    .map(|c| c.lambda_max_nm)
                    .fold(f64::NEG_INFINITY, f64::max);
                Summary {
                    species_id: sp.species_id.clone(),
                    common_name: sp.common_name.clone(),
                    color_channels: sp.photoreceptors.color_channels,
                    peak_acuity_cpd: sp.optical_system.peak_acuity_cpd,
                    spectral_min_nm,
                    spectral_max_nm,
                }
            })
            .collect();
        Ok(items)
    }));
    match run {
        Ok(Ok(items)) => json_ok(items),
        Ok(Err(e)) => json_err(e),
        Err(_) => json_err("Panic in bio_list_species_json"),
    }
}

/// Return the complete JSON `SpeciesProfile` for `species_id`.
///
/// # Safety
/// `data_dir` and `species_id` must be valid NUL-terminated UTF-8 strings.
#[no_mangle]
pub unsafe extern "C" fn bio_inspect_species_json(
    data_dir: *const c_char,
    species_id: *const c_char,
) -> *mut c_char {
    let run = catch_unwind(AssertUnwindSafe(|| -> Result<_, String> {
        let dir = read_c_str(data_dir, "data_dir")?;
        let sid = read_c_str(species_id, "species_id")?;
        let cat = load_species_catalog(Path::new(&dir).join("species_visual_catalog.json"))
            .map_err(|e| e.to_string())?;
        let sp = cat
            .find(&sid)
            .ok_or_else(|| format!("Species '{sid}' not found"))?;
        Ok(sp.clone())
    }));
    match run {
        Ok(Ok(sp)) => json_ok(sp),
        Ok(Err(e)) => json_err(e),
        Err(_) => json_err("Panic in bio_inspect_species_json"),
    }
}

/// Render a Tier 2 Stage 1 biological frame (`.bioframe.json` + `.npy` tensors) to `out_dir`
/// and return the Stage 1 metadata JSON envelope.
///
/// # Safety
/// All `*const c_char` pointers must be valid NUL-terminated UTF-8 strings.
#[no_mangle]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn bio_render_stage1_json(
    data_dir: *const c_char,
    species_id: *const c_char,
    scene_name: *const c_char,
    out_dir: *const c_char,
    width: usize,
    height: usize,
    spp: usize,
    seed: u64,
    age_years: f64,
    luminance_cd_m2: f64,
) -> *mut c_char {
    let run = catch_unwind(AssertUnwindSafe(|| -> Result<_, String> {
        let dir = read_c_str(data_dir, "data_dir")?;
        let sid = read_c_str(species_id, "species_id")?;
        let sname = read_c_str(scene_name, "scene_name")?;
        let odir = read_c_str(out_dir, "out_dir")?;

        let cat = load_species_catalog(Path::new(&dir).join("species_visual_catalog.json"))
            .map_err(|e| e.to_string())?;
        let sp = cat
            .find(&sid)
            .ok_or_else(|| format!("Species '{sid}' not found"))?;
        let scene = build_named_scene(&sname)?;
        let rig = SpeciesEyeRig::from_profile(
            sp,
            EyeRigOverrides {
                age_years,
                adapting_luminance_cd_m2: luminance_cd_m2,
                ..EyeRigOverrides::default()
            },
        );
        let cfg = RenderConfig {
            width: width.max(4),
            height: height.max(4),
            samples_per_pixel: spp.max(1) as u32,
            seed,
            ..RenderConfig::default()
        };
        let frame = render_stage1_frame(&scene, &rig, cfg)?;
        let stem = format!("{sid}_{sname}");
        frame.save_bioframe(&odir, &stem)?;

        #[derive(Serialize)]
        struct RenderResult {
            stem: String,
            out_dir: String,
            metadata: bio_render::BioFrameMetadata,
        }
        Ok(RenderResult {
            stem,
            out_dir: odir,
            metadata: frame.metadata,
        })
    }));
    match run {
        Ok(Ok(res)) => json_ok(res),
        Ok(Err(e)) => json_err(e),
        Err(_) => json_err("Panic in bio_render_stage1_json"),
    }
}

/// Run the Tier 1 vs Tier 2 radiometric & JND parity benchmark for `species_id` on `scene_name`.
///
/// # Safety
/// `data_dir`, `species_id`, and `scene_name` must be valid NUL-terminated UTF-8 strings.
#[no_mangle]
pub unsafe extern "C" fn bio_tier1_parity_json(
    data_dir: *const c_char,
    species_id: *const c_char,
    scene_name: *const c_char,
    width: usize,
    height: usize,
) -> *mut c_char {
    let run = catch_unwind(AssertUnwindSafe(|| -> Result<_, String> {
        let dir = read_c_str(data_dir, "data_dir")?;
        let sid = read_c_str(species_id, "species_id")?;
        let sname = read_c_str(scene_name, "scene_name")?;
        let cat = load_species_catalog(Path::new(&dir).join("species_visual_catalog.json"))
            .map_err(|e| e.to_string())?;
        let sp = cat
            .find(&sid)
            .ok_or_else(|| format!("Species '{sid}' not found"))?;
        let scene = build_named_scene(&sname)?;
        let rig = SpeciesEyeRig::from_profile(sp, EyeRigOverrides::default());
        benchmark_tier1_vs_tier2_parity(&scene, &rig, width.max(8), height.max(8), 16.0, 24)
    }));
    match run {
        Ok(Ok(rep)) => json_ok(rep),
        Ok(Err(e)) => json_err(e),
        Err(_) => json_err("Panic in bio_tier1_parity_json"),
    }
}

/// Render Stage 1 and project into a labeled Stage 2 PNG + `.stage2.json` legend in `out_dir`.
///
/// # Safety
/// All `*const c_char` pointers must be valid NUL-terminated UTF-8 strings.
#[no_mangle]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn bio_export_stage2_png_json(
    data_dir: *const c_char,
    species_id: *const c_char,
    scene_name: *const c_char,
    projection_mode: *const c_char,
    out_dir: *const c_char,
    width: usize,
    height: usize,
    spp: usize,
    seed: u64,
) -> *mut c_char {
    let run = catch_unwind(AssertUnwindSafe(|| -> Result<_, String> {
        let dir = read_c_str(data_dir, "data_dir")?;
        let sid = read_c_str(species_id, "species_id")?;
        let sname = read_c_str(scene_name, "scene_name")?;
        let mode_str = read_c_str(projection_mode, "projection_mode")?;
        let odir = read_c_str(out_dir, "out_dir")?;

        let mode = parse_projection_mode(&mode_str)?;
        let cat = load_species_catalog(Path::new(&dir).join("species_visual_catalog.json"))
            .map_err(|e| e.to_string())?;
        let sp = cat
            .find(&sid)
            .ok_or_else(|| format!("Species '{sid}' not found"))?;
        let scene = build_named_scene(&sname)?;
        let rig = SpeciesEyeRig::from_profile(sp, EyeRigOverrides::default());
        let frame = render_stage1_frame(
            &scene,
            &rig,
            RenderConfig {
                width: width.max(4),
                height: height.max(4),
                samples_per_pixel: spp.max(1) as u32,
                seed,
                ..RenderConfig::default()
            },
        )?;
        let img = project_stage1_to_stage2(&frame, mode);
        let stem = format!("{sid}_{sname}_{mode_str}");
        save_stage2_with_legend(&odir, &stem, &img)?;

        #[derive(Serialize)]
        struct ExportInfo {
            png_path: String,
            legend_path: String,
            legend: bio_viz::Stage2Legend,
        }
        Ok(ExportInfo {
            png_path: Path::new(&odir)
                .join(format!("{stem}.png"))
                .display()
                .to_string(),
            legend_path: Path::new(&odir)
                .join(format!("{stem}.stage2.json"))
                .display()
                .to_string(),
            legend: img.legend,
        })
    }));
    match run {
        Ok(Ok(info)) => json_ok(info),
        Ok(Err(e)) => json_err(e),
        Err(_) => json_err("Panic in bio_export_stage2_png_json"),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::path::PathBuf;

    fn data_dir_c() -> CString {
        let p = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("..")
            .join("..")
            .join("data");
        CString::new(p.to_string_lossy().to_string()).unwrap()
    }

    #[test]
    fn ffi_scalar_and_json_roundtrip() {
        unsafe {
            let v_ptr = bio_version();
            assert!(!v_ptr.is_null());
            let v = CStr::from_ptr(v_ptr).to_str().unwrap().to_string();
            bio_free_string(v_ptr);
            assert_eq!(v, "0.1.0");

            assert!((bio_govardovskii_a1(558.9, 558.9, 1) - 1.0).abs() < 0.02);
            let q1 = [1.0, 1.2, 0.8];
            let q2 = [1.0, 1.0, 1.0];
            let e = [0.02, 0.02, 0.08];
            let jnd = bio_vorobyev_osorio_rnl_jnd(q1.as_ptr(), q2.as_ptr(), e.as_ptr(), 3);
            assert!(jnd > 5.0);

            let dir = data_dir_c();
            let list_ptr = bio_list_species_json(dir.as_ptr());
            let list_str = CStr::from_ptr(list_ptr).to_str().unwrap().to_string();
            bio_free_string(list_ptr);
            let val: serde_json::Value = serde_json::from_str(&list_str).unwrap();
            assert_eq!(val["ok"], true);
            assert_eq!(val["data"].as_array().unwrap().len(), 24);
        }
    }
}

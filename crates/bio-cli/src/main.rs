//! `bio-eye` CLI for inspecting species eye profiles and emitting differential benchmark vectors.

use bio_optics::{
    cie_disability_glare_psf, energy_to_photon_flux, land_nilsson_sensitivity, macular_pigment_od,
    mantis_shrimp_circular_analyzer, stiles_crawford_efficiency, stokes_mueller_linear_analyzer,
    trace_liou_brennan_ray, trace_matthiessen_fish_lens, van_de_kraats_media_od,
    watson_yellott_2012_pupil_diameter, LiouBrennanRayResult, MatthiessenRayResult, StokesVec,
};
use bio_retina::{
    absorptance_beer_lambert, clark_photoreceptor_step, govardovskii_a1, govardovskii_a2,
    mrgcf_nyquist_cpd, oil_droplet_transmittance, vorobyev_osorio_rnl_jnd,
    watson_2014_mrgcf_density, watson_2014_rgcf_density, ClarkPhotoreceptorState, Meridian,
};
use bio_schema::load_species_catalog;
use serde::Serialize;
use std::collections::BTreeMap;
use std::env;
use std::f64::consts::{FRAC_PI_2, FRAC_PI_4};
use std::path::PathBuf;
use std::process;

fn default_data_dir() -> PathBuf {
    let cwd_data = PathBuf::from("data");
    if cwd_data.join("species_visual_catalog.json").exists() {
        return cwd_data;
    }
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("..")
        .join("..")
        .join("data")
}

fn cmd_list_species(data_dir: PathBuf) -> Result<(), String> {
    let catalog = load_species_catalog(data_dir.join("species_visual_catalog.json"))
        .map_err(|e| e.to_string())?;
    println!(
        "{:<28} {:<24} {:<11} {:<26} {:>4} {:>8}",
        "SPECIES_ID", "COMMON_NAME", "GROUP", "ARCHITECTURE", "CH", "ACUITY"
    );
    println!("{}", "-".repeat(107));
    for sp in &catalog.species {
        let arch = serde_json::to_value(sp.optical_system.architecture)
            .ok()
            .and_then(|v| v.as_str().map(String::from))
            .unwrap_or_else(|| format!("{:?}", sp.optical_system.architecture));
        let group = serde_json::to_value(sp.taxonomic_group)
            .ok()
            .and_then(|v| v.as_str().map(String::from))
            .unwrap_or_else(|| format!("{:?}", sp.taxonomic_group));
        println!(
            "{:<28} {:<24} {:<11} {:<26} {:>4} {:>6.2} cpd",
            sp.species_id,
            sp.common_name,
            group,
            arch,
            sp.photoreceptors.color_channels,
            sp.optical_system.peak_acuity_cpd
        );
    }
    println!("\nTotal species: {}", catalog.species.len());
    Ok(())
}

fn cmd_inspect(species_id: &str, data_dir: PathBuf) -> Result<(), String> {
    let catalog = load_species_catalog(data_dir.join("species_visual_catalog.json"))
        .map_err(|e| e.to_string())?;
    let sp = catalog
        .find(species_id)
        .ok_or_else(|| format!("Species '{species_id}' not found in catalog"))?;
    let pretty = serde_json::to_string_pretty(sp).map_err(|e| e.to_string())?;
    println!("{pretty}");
    Ok(())
}

#[derive(Serialize)]
struct BenchOutput {
    energy_to_photon_flux: BTreeMap<String, f64>,
    govardovskii_a1: BTreeMap<String, f64>,
    govardovskii_a2: BTreeMap<String, f64>,
    absorptance_beer_lambert: BTreeMap<String, f64>,
    oil_droplet_transmittance: BTreeMap<String, f64>,
    van_de_kraats_media_od: BTreeMap<String, f64>,
    macular_pigment_od: BTreeMap<String, f64>,
    cie_disability_glare_psf: BTreeMap<String, f64>,
    watson_yellott_2012_pupil: BTreeMap<String, f64>,
    stiles_crawford_efficiency: BTreeMap<String, f64>,
    watson_2014: BTreeMap<String, f64>,
    land_nilsson_sensitivity: BTreeMap<String, f64>,
    liou_brennan: BTreeMap<String, LiouBrennanRayResult>,
    matthiessen_fish_lens: BTreeMap<String, MatthiessenRayResult>,
    stokes_mueller: BTreeMap<String, f64>,
    vorobyev_osorio_rnl_jnd: BTreeMap<String, f64>,
    clark_photoreceptor: BTreeMap<String, ClarkPhotoreceptorState>,
}

fn cmd_bench_json() -> Result<(), String> {
    let mut e2p = BTreeMap::new();
    for lam in [350.0, 450.0, 555.0, 650.0] {
        e2p.insert(format!("lam_{lam:.0}"), energy_to_photon_flux(1.25, lam));
    }

    let mut ga1 = BTreeMap::new();
    for (label, lam, lmax, beta) in [
        ("s_peak", 420.7, 420.7, true),
        ("m_peak", 530.3, 530.3, true),
        ("l_peak", 558.9, 558.9, true),
        ("l_at_480_beta", 480.0, 558.9, true),
        ("l_at_360_beta", 360.0, 558.9, true),
        ("l_at_480_nobeta", 480.0, 558.9, false),
    ] {
        ga1.insert(label.into(), govardovskii_a1(lam, lmax, beta));
    }

    let mut ga2 = BTreeMap::new();
    for (label, lam, lmax, beta) in [
        ("a2_520_peak", 520.0, 520.0, true),
        ("a2_620_peak", 620.0, 620.0, true),
        ("a2_450_620_beta", 450.0, 620.0, true),
        ("a2_450_620_nobeta", 450.0, 620.0, false),
    ] {
        ga2.insert(label.into(), govardovskii_a2(lam, lmax, beta));
    }

    let mut bl = BTreeMap::new();
    bl.insert("single_pass".into(), absorptance_beer_lambert(0.8, 0.4, false));
    bl.insert("double_pass".into(), absorptance_beer_lambert(0.8, 0.4, true));

    let mut oil = BTreeMap::new();
    for lam in [450.0, 515.0, 580.0] {
        oil.insert(
            format!("lam_{lam:.0}"),
            oil_droplet_transmittance(lam, 515.0, 0.08),
        );
    }

    let mut media = BTreeMap::new();
    for age in [25.0, 45.0, 75.0] {
        for lam in [380.0, 420.0, 460.0, 555.0, 650.0] {
            media.insert(
                format!("age_{age:.0}_lam_{lam:.0}"),
                van_de_kraats_media_od(lam, age),
            );
        }
    }

    let mut mpod = BTreeMap::new();
    for ecc in [0.0, 1.0, 2.0, 5.0, 10.0] {
        mpod.insert(format!("ecc_{ecc:.0}"), macular_pigment_od(ecc, 0.35, 1.7));
    }

    let mut glare = BTreeMap::new();
    for age in [25.0, 45.0, 65.0, 75.0] {
        glare.insert(
            format!("th10_age_{age:.0}_p05"),
            cie_disability_glare_psf(10.0, age, 0.5),
        );
    }
    glare.insert(
        "th1_age_65_p10".into(),
        cie_disability_glare_psf(1.0, 65.0, 1.0),
    );

    let area_60 = std::f64::consts::PI * 30.0 * 30.0;
    let mut pupil = BTreeMap::new();
    pupil.insert(
        "dim_25_bino".into(),
        watson_yellott_2012_pupil_diameter(0.001, area_60, 25.0, true),
    );
    pupil.insert(
        "mid_25_bino".into(),
        watson_yellott_2012_pupil_diameter(10.0, area_60, 25.0, true),
    );
    pupil.insert(
        "bright_25_bino".into(),
        watson_yellott_2012_pupil_diameter(10000.0, area_60, 25.0, true),
    );
    pupil.insert(
        "dim_70_bino".into(),
        watson_yellott_2012_pupil_diameter(0.001, area_60, 70.0, true),
    );
    pupil.insert(
        "mid_40_mono".into(),
        watson_yellott_2012_pupil_diameter(10.0, area_60, 40.0, false),
    );

    let mut sce = BTreeMap::new();
    for r in [0.0, 1.5, 3.0, 4.0] {
        sce.insert(format!("r_{r:.1}"), stiles_crawford_efficiency(r, 0.05));
    }

    let mut watson = BTreeMap::new();
    for (m_name, m) in [
        ("temporal", Meridian::Temporal),
        ("superior", Meridian::Superior),
        ("nasal", Meridian::Nasal),
        ("inferior", Meridian::Inferior),
    ] {
        for ecc in [0.0, 5.0, 30.0] {
            watson.insert(
                format!("{m_name}_{ecc:.0}_rgcf"),
                watson_2014_rgcf_density(ecc, m),
            );
            watson.insert(
                format!("{m_name}_{ecc:.0}_mrgcf"),
                watson_2014_mrgcf_density(ecc, m),
            );
            watson.insert(
                format!("{m_name}_{ecc:.0}_nyq_sq"),
                mrgcf_nyquist_cpd(ecc, m, false),
            );
            watson.insert(
                format!("{m_name}_{ecc:.0}_nyq_hex"),
                mrgcf_nyquist_cpd(ecc, m, true),
            );
        }
    }

    let mut sens = BTreeMap::new();
    sens.insert(
        "human_day_broadband".into(),
        land_nilsson_sensitivity(2000.0, 16680.0, 2.5, 0.035, 30.0, true),
    );
    sens.insert(
        "human_day_mono".into(),
        land_nilsson_sensitivity(2000.0, 16680.0, 2.5, 0.035, 30.0, false),
    );
    sens.insert(
        "nocturnal_broadband".into(),
        land_nilsson_sensitivity(8000.0, 12500.0, 6.0, 0.035, 40.0, true),
    );

    let mut lb = BTreeMap::new();
    lb.insert(
        "paraxial_450".into(),
        trace_liou_brennan_ray(0.1, 0.0, 450.0, -5.0)?,
    );
    lb.insert(
        "paraxial_555".into(),
        trace_liou_brennan_ray(0.1, 0.0, 555.0, -5.0)?,
    );
    lb.insert(
        "paraxial_650".into(),
        trace_liou_brennan_ray(0.1, 0.0, 650.0, -5.0)?,
    );
    lb.insert(
        "oblique_555".into(),
        trace_liou_brennan_ray(1.5, 0.05, 555.0, -5.0)?,
    );

    let mut fish = BTreeMap::new();
    fish.insert(
        "paraxial_default".into(),
        trace_matthiessen_fish_lens(0.05, 1.0, 1.51, 1.38, 1.333, -0.13, 0.0)?,
    );
    fish.insert(
        "marginal_default".into(),
        trace_matthiessen_fish_lens(0.70, 1.0, 1.51, 1.38, 1.333, -0.13, 0.0)?,
    );
    fish.insert(
        "quartic_c4".into(),
        trace_matthiessen_fish_lens(0.50, 1.5, 1.52, 1.38, 1.333, -0.12, -0.02)?,
    );

    let mut pol = BTreeMap::new();
    let s_lin = StokesVec::new(1.0, 0.8, 0.2, 0.0);
    pol.insert(
        "lin_phi0_d6".into(),
        stokes_mueller_linear_analyzer(s_lin, 0.0, 6.0),
    );
    pol.insert(
        "lin_phi45_d6".into(),
        stokes_mueller_linear_analyzer(s_lin, FRAC_PI_4, 6.0),
    );
    pol.insert(
        "lin_phi90_dinf".into(),
        stokes_mueller_linear_analyzer(s_lin, FRAC_PI_2, f64::INFINITY),
    );
    let s_rcp = StokesVec::new(1.0, 0.0, 0.0, 1.0);
    let s_lcp = StokesVec::new(1.0, 0.0, 0.0, -1.0);
    let s_mix = StokesVec::new(1.0, 0.3, -0.4, 0.5);
    pol.insert(
        "mantis_rcp_inf".into(),
        mantis_shrimp_circular_analyzer(s_rcp, 0.0, FRAC_PI_4, FRAC_PI_2, f64::INFINITY),
    );
    pol.insert(
        "mantis_lcp_inf".into(),
        mantis_shrimp_circular_analyzer(s_lcp, 0.0, FRAC_PI_4, FRAC_PI_2, f64::INFINITY),
    );
    pol.insert(
        "mantis_mix_d10".into(),
        mantis_shrimp_circular_analyzer(s_mix, 0.2, 0.9, FRAC_PI_2, 10.0),
    );

    let mut rnl = BTreeMap::new();
    rnl.insert(
        "trichromat".into(),
        vorobyev_osorio_rnl_jnd(&[0.25, 0.50, 0.80], &[0.30, 0.45, 0.72], &[0.10, 0.05, 0.05])?,
    );
    rnl.insert(
        "tetrachromat".into(),
        vorobyev_osorio_rnl_jnd(
            &[0.15, 0.35, 0.60, 0.85],
            &[0.22, 0.33, 0.58, 0.79],
            &[0.10, 0.07, 0.06, 0.05],
        )?,
    );
    rnl.insert(
        "scale_invariant".into(),
        vorobyev_osorio_rnl_jnd(&[1.0, 2.0, 3.0], &[4.0, 8.0, 12.0], &[0.10, 0.05, 0.05])?,
    );

    let mut clark = BTreeMap::new();
    let mut st = ClarkPhotoreceptorState::default();
    for step in 1..=300 {
        let stim = if step <= 200 { 100.0 } else { 20.0 };
        st = clark_photoreceptor_step(st, stim, 0.001, 0.010, 0.060, 1.0, 1.0);
        if matches!(step, 10 | 50 | 200 | 300) {
            clark.insert(format!("step_{step}"), st);
        }
    }

    let out = BenchOutput {
        energy_to_photon_flux: e2p,
        govardovskii_a1: ga1,
        govardovskii_a2: ga2,
        absorptance_beer_lambert: bl,
        oil_droplet_transmittance: oil,
        van_de_kraats_media_od: media,
        macular_pigment_od: mpod,
        cie_disability_glare_psf: glare,
        watson_yellott_2012_pupil: pupil,
        stiles_crawford_efficiency: sce,
        watson_2014: watson,
        land_nilsson_sensitivity: sens,
        liou_brennan: lb,
        matthiessen_fish_lens: fish,
        stokes_mueller: pol,
        vorobyev_osorio_rnl_jnd: rnl,
        clark_photoreceptor: clark,
    };

    let json = serde_json::to_string_pretty(&out).map_err(|e| e.to_string())?;
    println!("{json}");
    Ok(())
}

#[derive(Serialize)]
struct SceneCheckReport {
    brewster_angle_deg: f64,
    brewster_water_glare_dolp: f64,
    snells_window_half_angle_deg: f64,
    tir_outside_snell_docp: f64,
    jerlov_oceanic_i_20m_transmittance_475nm: f64,
    jerlov_oceanic_i_20m_transmittance_650nm: f64,
    uv_flower_visible_555nm_contrast: f64,
    uv_flower_uva_350nm_contrast: f64,
    mantis_rcp_vs_lcp_catch_ratio: f64,
    macbeth_patch_count: usize,
    d65_roundtrip_luminance_cd_m2: f64,
}

fn cmd_scene_check() -> Result<(), String> {
    use bio_scene::{
        brewster_angle_rad, daylight_d65_photon_spectrum, human_photopic_luminance_from_photons,
        scenes, snells_window_critical_angle_rad, JerlovWaterType, Ray, RayleighSky, SpectralGrid,
        UnderwaterMedium, Vec3,
    };

    let brewster_deg = brewster_angle_rad(1.0, 1.333).to_degrees();
    let glare_scene = scenes::polarized_sky_water_glare_scene(40.0, true);
    let glare_ray = scenes::brewster_water_glare_ray(1.5, 1.333);
    let glare_dolp = glare_scene.evaluate_ray(&glare_ray, 555.0).stokes.dolp();

    let snell_deg = snells_window_critical_angle_rad(1.0, 1.333).to_degrees();
    let water = UnderwaterMedium::new(
        JerlovWaterType::OceanicI,
        20.0,
        RayleighSky::clear_day(60.0, 0.0, 0.75),
    );
    let dir_tir = Vec3::new(65.0_f64.to_radians().sin(), 65.0_f64.to_radians().cos(), 0.0);
    let (_, tir_sample) = water.evaluate_upward_water_surface(dir_tir, 475.0);
    let t475 = water.downwelling_transmittance(20.0, 475.0);
    let t650 = water.downwelling_transmittance(20.0, 650.0);

    let flower = scenes::uv_nectar_guide_flower_scene();
    let rc = Ray::new(Vec3::ZERO, Vec3::new(0.0, 0.0, -1.0));
    let ro = Ray::new(Vec3::ZERO, Vec3::new(0.14, 0.0, -1.0));
    let vis_c = flower.evaluate_ray(&rc, 555.0).stokes.s[0];
    let vis_o = flower.evaluate_ray(&ro, 555.0).stokes.s[0];
    let uv_c = flower.evaluate_ray(&rc, 350.0).stokes.s[0];
    let uv_o = flower.evaluate_ray(&ro, 350.0).stokes.s[0];

    let mantis = scenes::mantis_shrimp_circular_signal_scene(3.0);
    let s_rcp = mantis.evaluate_ray(&Ray::new(Vec3::ZERO, Vec3::new(-0.35, 0.0, -1.2)), 520.0);
    let s_lcp = mantis.evaluate_ray(&Ray::new(Vec3::ZERO, Vec3::new(0.0, 0.0, -1.2)), 520.0);
    let c_rcp = mantis_shrimp_circular_analyzer(s_rcp.stokes, 0.0, FRAC_PI_4, FRAC_PI_2, f64::INFINITY);
    let c_lcp = mantis_shrimp_circular_analyzer(s_lcp.stokes, 0.0, FRAC_PI_4, FRAC_PI_2, f64::INFINITY);

    let macbeth = scenes::macbeth_colorchecker_scene();
    let d65 = daylight_d65_photon_spectrum(&SpectralGrid::default_bio_5nm(), 1000.0);
    let lum_rt = human_photopic_luminance_from_photons(&d65);

    let report = SceneCheckReport {
        brewster_angle_deg: brewster_deg,
        brewster_water_glare_dolp: glare_dolp,
        snells_window_half_angle_deg: snell_deg,
        tir_outside_snell_docp: tir_sample.stokes.docp(),
        jerlov_oceanic_i_20m_transmittance_475nm: t475,
        jerlov_oceanic_i_20m_transmittance_650nm: t650,
        uv_flower_visible_555nm_contrast: (vis_o - vis_c).abs() / (vis_o + vis_c),
        uv_flower_uva_350nm_contrast: (uv_o - uv_c).abs() / (uv_o + uv_c),
        mantis_rcp_vs_lcp_catch_ratio: c_rcp / c_lcp.max(1e-15),
        macbeth_patch_count: macbeth.primitives.len(),
        d65_roundtrip_luminance_cd_m2: lum_rt,
    };

    let json = serde_json::to_string_pretty(&report).map_err(|e| e.to_string())?;
    println!("{json}");
    Ok(())
}

#[derive(Serialize)]
struct OpticsCheckReport {
    liou_brennan_3d_focus_555_mm: f64,
    thibos_lca_400_to_700_d: f64,
    navarro_focus_relaxed_mm: f64,
    navarro_focus_8d_age25_mm: f64,
    navarro_realized_acc_age65_d: f64,
    atchison_toric_focus_555_mm: f64,
    wavefront_3mm_cutoff_cpd: f64,
    wavefront_1d_defocus_strehl: f64,
    cat_slit_multifocal_zones: usize,
    cat_small_circular_multifocal_zones: usize,
    matthiessen_3d_ratio: f64,
    anableps_air_vs_water_focal_mm: [f64; 2],
    hawkmoth_vs_honeybee_sensitivity_ratio: f64,
    scallop_bragg_r_500nm: f64,
    scallop_bragg_r_700nm: f64,
    cie_glare_2d_age75_vs_age25_veil_ratio: f64,
}

fn cmd_optics_check() -> Result<(), String> {
    use bio_optics::{
        apply_cie_glare_2d, compute_wavefront_psf, incoherent_diffraction_cutoff_cpd,
        thibos_1992_lca_diopters, AnablepsDualZoneEye, AnablepsZone, ApertureMask, Atchison2006Eye,
        CieGlareConfig, CompoundEyeModel, LiouBrennan3DEye, Matthiessen3DEye, MultifocalLensModel,
        NavarroAccommodatingEye, OpticalRay3, ScallopBraggMirrorEye, ZernikeWavefront,
    };

    let lb3 = LiouBrennan3DEye::default()
        .trace_ray(OpticalRay3::new([0.0, 0.1, -5.0], [0.0, 0.0, 1.0]), 555.0)?;
    let thibos_lca = thibos_1992_lca_diopters(700.0) - thibos_1992_lca_diopters(400.0);

    let circ = ApertureMask::Circular {
        radius_mm: 2.0,
        nasal_decentration_mm: 0.0,
    };
    let nav_rel = NavarroAccommodatingEye::new(0.0, 25.0, circ)
        .trace_ray(OpticalRay3::new([0.0, 0.1, -5.0], [0.0, 0.0, 1.0]), 589.3)?;
    let nav_8d = NavarroAccommodatingEye::new(8.0, 25.0, circ)
        .trace_ray(OpticalRay3::new([0.0, 0.1, -5.0], [0.0, 0.0, 1.0]), 589.3)?;
    let nav_old = NavarroAccommodatingEye::new(8.0, 65.0, circ);

    let atch = Atchison2006Eye::default()
        .trace_ray(OpticalRay3::new([0.1, 0.1, -5.0], [0.0, 0.0, 1.0]), 555.0)?;

    let fc_3mm = incoherent_diffraction_cutoff_cpd(3.0, 555.0);
    let psf_1d = compute_wavefront_psf(
        ApertureMask::Circular {
            radius_mm: 1.5,
            nasal_decentration_mm: 0.0,
        },
        ZernikeWavefront::human_population_mean(1.5, 1.0),
        555.0,
        0.05,
        64,
        12.0,
    );

    let mf = MultifocalLensModel::feline_three_zone();
    let slit_z = mf.active_zones_through_aperture(ApertureMask::VerticalSlit {
        half_width_mm: 0.4,
        half_height_mm: 5.8,
    });
    let circ_z = mf.active_zones_through_aperture(ApertureMask::Circular {
        radius_mm: 2.0,
        nasal_decentration_mm: 0.0,
    });

    let fish3 = Matthiessen3DEye::default()
        .trace_ray(OpticalRay3::new([0.0, 0.05, -2.0], [0.0, 0.0, 1.0]))?;
    let anab = AnablepsDualZoneEye::default();
    let f_air = anab.zone_focal_length_mm(AnablepsZone::AerialToVentralRetina);
    let f_wat = anab.zone_focal_length_mm(AnablepsZone::AquaticToDorsalRetina);

    let bee_s = CompoundEyeModel::honeybee().effective_sensitivity_um2_sr();
    let moth_s = CompoundEyeModel::hawkmoth().effective_sensitivity_um2_sr();

    let scallop = ScallopBraggMirrorEye::default();
    let r500 = scallop.bragg_reflectance(500.0);
    let r700 = scallop.bragg_reflectance(700.0);

    let n = 32usize;
    let mut img = vec![0.0_f64; n * n];
    img[(n / 2) * n + (n / 2)] = 1000.0;
    let g25 = apply_cie_glare_2d(
        &img,
        n,
        CieGlareConfig {
            age_years: 25.0,
            ..CieGlareConfig::default()
        },
    );
    let g75 = apply_cie_glare_2d(
        &img,
        n,
        CieGlareConfig {
            age_years: 75.0,
            ..CieGlareConfig::default()
        },
    );
    let idx_far = (n / 2) * n + (n / 2 + 8);

    let report = OpticsCheckReport {
        liou_brennan_3d_focus_555_mm: lb3.z_focus_mm,
        thibos_lca_400_to_700_d: thibos_lca,
        navarro_focus_relaxed_mm: nav_rel.z_focus_mm,
        navarro_focus_8d_age25_mm: nav_8d.z_focus_mm,
        navarro_realized_acc_age65_d: nav_old.realized_accommodation_d,
        atchison_toric_focus_555_mm: atch.z_focus_mm,
        wavefront_3mm_cutoff_cpd: fc_3mm,
        wavefront_1d_defocus_strehl: psf_1d.strehl_ratio,
        cat_slit_multifocal_zones: slit_z,
        cat_small_circular_multifocal_zones: circ_z,
        matthiessen_3d_ratio: fish3.matthiessen_ratio,
        anableps_air_vs_water_focal_mm: [f_air, f_wat],
        hawkmoth_vs_honeybee_sensitivity_ratio: moth_s / bee_s,
        scallop_bragg_r_500nm: r500,
        scallop_bragg_r_700nm: r700,
        cie_glare_2d_age75_vs_age25_veil_ratio: g75[idx_far] / g25[idx_far],
    };

    let json = serde_json::to_string_pretty(&report).map_err(|e| e.to_string())?;
    println!("{json}");
    Ok(())
}

#[derive(Serialize)]
struct RetinaCheckReport {
    human_mosaic_site_count: usize,
    human_blind_spot_sites: usize,
    human_foveola_s_cones: usize,
    human_foveola_rods: usize,
    drosophila_bistable_f_m_at_480nm: f64,
    drosophila_bistable_f_m_at_580nm: f64,
    tapetum_double_pass_peak_gain_ratio: f64,
    pugh_lamb_bright_current_norm: f64,
    purkinje_photopic_peak_nm: f64,
    purkinje_scotopic_peak_nm: f64,
    purkinje_650nm_scotopic_to_photopic_ratio: f64,
    mantis_barcode_winner_idx: usize,
    glm_spiking_rate_increase_ratio: f64,
}

fn cmd_retina_check() -> Result<(), String> {
    use bio_retina::{
        bistable_metarhodopsin_fraction, mantis_shrimp_barcode_classify,
        mesopic_luminous_efficiency, pugh_lamb_step, Chromophore, LnpGlmNeuron, PreReceptorStack,
        PughLambState, RetinalMosaic, SplitMix64,
    };

    let mosaic = RetinalMosaic::human_foveated(30.0, 2000, 42);
    let blind_spot_sites = mosaic
        .sites
        .iter()
        .filter(|s| RetinalMosaic::in_human_blind_spot(s.x_deg, s.y_deg))
        .count();
    let foveola_s = mosaic
        .sites
        .iter()
        .filter(|s| s.x_deg.hypot(s.y_deg) < 0.165 && s.class_label == "S")
        .count();
    let foveola_rods = mosaic
        .sites
        .iter()
        .filter(|s| s.x_deg.hypot(s.y_deg) < 0.625 && s.class_label == "Rod")
        .count();

    let fm_480 = bistable_metarhodopsin_fraction(480.0, 486.0, 575.0, 1.0);
    let fm_580 = bistable_metarhodopsin_fraction(580.0, 486.0, 575.0, 1.0);

    let single = PreReceptorStack::human(25.0).effective_sensitivity(
        500.0,
        10.0,
        500.0,
        0.38,
        Chromophore::A1,
    );
    let mut tapetum_stack = PreReceptorStack::human(25.0);
    tapetum_stack.has_tapetum_double_pass = true;
    let double = tapetum_stack.effective_sensitivity(500.0, 10.0, 500.0, 0.38, Chromophore::A1);

    let mut pl = PughLambState::default();
    for _ in 0..200 {
        pl = pugh_lamb_step(pl, 500.0, 0.002, false);
    }

    // Purkinje shift peak sweep (400..700 nm in 1 nm steps)
    let mut best_photo = (400.0, 0.0_f64);
    let mut best_scoto = (400.0, 0.0_f64);
    for lam_i in 400..=700 {
        let lam = lam_i as f64;
        let vp = mesopic_luminous_efficiency(lam, 100.0);
        let vs = mesopic_luminous_efficiency(lam, 0.001);
        if vp > best_photo.1 {
            best_photo = (lam, vp);
        }
        if vs > best_scoto.1 {
            best_scoto = (lam, vs);
        }
    }
    let ratio_650 =
        mesopic_luminous_efficiency(650.0, 0.001) / mesopic_luminous_efficiency(650.0, 100.0);

    let catches_12 = [0.02, 0.03, 0.05, 0.08, 0.12, 0.25, 0.92, 0.31, 0.14, 0.06, 0.03, 0.01];
    let barcode = mantis_shrimp_barcode_classify(&catches_12)?;

    let mut rng = SplitMix64::new(7);
    let mut n_dark = LnpGlmNeuron::default();
    let mut n_stim = LnpGlmNeuron::default();
    let (mut sp_dark, mut sp_stim) = (0u64, 0u64);
    for _ in 0..1000 {
        sp_dark += n_dark.step(0.0, 0.001, &mut rng).1;
        sp_stim += n_stim.step(1.0, 0.001, &mut rng).1;
    }

    let report = RetinaCheckReport {
        human_mosaic_site_count: mosaic.sites.len(),
        human_blind_spot_sites: blind_spot_sites,
        human_foveola_s_cones: foveola_s,
        human_foveola_rods: foveola_rods,
        drosophila_bistable_f_m_at_480nm: fm_480,
        drosophila_bistable_f_m_at_580nm: fm_580,
        tapetum_double_pass_peak_gain_ratio: double / single,
        pugh_lamb_bright_current_norm: pl.current_norm,
        purkinje_photopic_peak_nm: best_photo.0,
        purkinje_scotopic_peak_nm: best_scoto.0,
        purkinje_650nm_scotopic_to_photopic_ratio: ratio_650,
        mantis_barcode_winner_idx: barcode.winner_channel_idx,
        glm_spiking_rate_increase_ratio: (sp_stim as f64) / (sp_dark.max(1) as f64),
    };

    let json = serde_json::to_string_pretty(&report).map_err(|e| e.to_string())?;
    println!("{json}");
    Ok(())
}

#[derive(Serialize)]
struct FlagshipEntry {
    label: String,
    species_id: String,
    scene: String,
    optical_family: String,
    channels: usize,
    mean_r_star_ch0: f64,
    mean_jnd_vs_center: f64,
    mean_dolp: f64,
    mean_docp: f64,
}

fn build_named_scene(name: &str) -> Result<bio_scene::Scene, String> {
    use bio_scene::{scenes, scenes_3d, JerlovWaterType};
    match name {
        "macbeth" => Ok(scenes::macbeth_colorchecker_scene()),
        "siemens" => Ok(scenes::siemens_star_scene(24)),
        "usaf" => Ok(scenes::usaf_1951_target_scene()),
        "glare" => Ok(scenes::polarized_sky_water_glare_scene(40.0, true)),
        "uv_flower" => Ok(scenes::uv_nectar_guide_flower_scene()),
        "mantis" => Ok(scenes::mantis_shrimp_circular_signal_scene(3.0)),
        "underwater" => Ok(scenes::underwater_snells_window_scene(3.0, JerlovWaterType::OceanicI)),
        "meadow_3d" => Ok(scenes_3d::meadow_3d_scene()),
        "night_road_3d" => Ok(scenes_3d::night_road_3d_scene()),
        "coral_reef_3d" => Ok(scenes_3d::coral_reef_3d_scene()),
        "lakeside_3d" => Ok(scenes_3d::lakeside_3d_scene()),
        _ => Err(format!(
            "Unknown scene '{name}'. Choose: macbeth, siemens, usaf, glare, uv_flower, mantis, underwater, meadow_3d, night_road_3d, coral_reef_3d, lakeside_3d"
        )),
    }
}

fn cmd_render_flagship(data_dir: PathBuf) -> Result<(), String> {
    use bio_render::{render_stage1_frame, EyeRigOverrides, RenderConfig, SpeciesEyeRig};

    let catalog = load_species_catalog(data_dir.join("species_visual_catalog.json"))
        .map_err(|e| e.to_string())?;
    let specs: [(&str, &str, &str, f64, f64); 7] = [
        ("human_age25", "homo_sapiens", "macbeth", 25.0, 100.0),
        ("human_age75", "homo_sapiens", "macbeth", 75.0, 100.0),
        ("cat_nocturnal", "felis_catus", "siemens", 5.0, 0.05),
        ("honeybee_uv", "apis_mellifera", "uv_flower", 1.0, 1000.0),
        ("zebra_finch_tetra", "taeniopygia_guttata", "macbeth", 2.0, 500.0),
        ("goldfish_underwater", "carassius_auratus", "underwater", 2.0, 200.0),
        ("mantis_shrimp_pol", "odontodactylus_scyllarus", "mantis", 2.0, 300.0),
    ];

    let mut entries = Vec::with_capacity(specs.len());
    for (idx, &(label, sp_id, scene_name, age, lum)) in specs.iter().enumerate() {
        let profile = catalog
            .find(sp_id)
            .ok_or_else(|| format!("Missing species {sp_id}"))?;
        let rig = SpeciesEyeRig::from_profile(
            profile,
            EyeRigOverrides {
                age_years: age,
                adapting_luminance_cd_m2: lum,
                ..EyeRigOverrides::default()
            },
        );
        let scene = build_named_scene(scene_name)?;
        let frame = render_stage1_frame(
            &scene,
            &rig,
            RenderConfig {
                width: 16,
                height: 16,
                samples_per_pixel: 4,
                seed: 2026 + idx as u64,
                ..RenderConfig::default()
            },
        )?;
        entries.push(FlagshipEntry {
            label: label.into(),
            species_id: frame.metadata.species_id,
            scene: frame.metadata.scene_name,
            optical_family: frame.metadata.optical_family,
            channels: frame.metadata.num_channels,
            mean_r_star_ch0: frame.metadata.channel_stats[0].mean_r_star,
            mean_jnd_vs_center: frame.metadata.mean_jnd_vs_center,
            mean_dolp: frame.metadata.mean_dolp,
            mean_docp: frame.metadata.mean_docp,
        });
    }

    let json = serde_json::to_string_pretty(&entries).map_err(|e| e.to_string())?;
    println!("{json}");
    Ok(())
}

fn cmd_render(species_id: &str, scene_name: &str, out_dir: PathBuf, data_dir: PathBuf) -> Result<(), String> {
    use bio_render::{render_stage1_frame, EyeRigOverrides, RenderConfig, SpeciesEyeRig};

    let catalog = load_species_catalog(data_dir.join("species_visual_catalog.json"))
        .map_err(|e| e.to_string())?;
    let profile = catalog
        .find(species_id)
        .ok_or_else(|| format!("Species '{species_id}' not found"))?;
    let rig = SpeciesEyeRig::from_profile(profile, EyeRigOverrides::default());
    let scene = build_named_scene(scene_name)?;
    let frame = render_stage1_frame(&scene, &rig, RenderConfig::default())?;
    let stem = format!("{species_id}_{scene_name}");
    frame.save_bioframe(&out_dir, &stem)?;
    println!(
        "Saved Stage 1 BioFrame ({}x{}x{}) to {}/{}.bioframe.json + .npy",
        frame.metadata.width,
        frame.metadata.height,
        frame.metadata.num_channels,
        out_dir.display(),
        stem
    );
    Ok(())
}

#[derive(Serialize)]
struct GpuCheckReport {
    validated_shaders: Vec<bio_gpu::ValidatedShaderInfo>,
    parity_human_flower: bio_gpu::Tier1VsTier2ParityReport,
    parity_honeybee_flower: bio_gpu::Tier1VsTier2ParityReport,
    throughput_720p_human: bio_gpu::Tier1ThroughputReport,
}

fn cmd_gpu_check(data_dir: PathBuf) -> Result<(), String> {
    use bio_gpu::{
        benchmark_tier1_720p_throughput, benchmark_tier1_vs_tier2_parity,
        validate_all_tier1_shaders,
    };
    use bio_render::{EyeRigOverrides, SpeciesEyeRig};
    use bio_scene::scenes;

    let validated_shaders = validate_all_tier1_shaders()?;
    let catalog = load_species_catalog(data_dir.join("species_visual_catalog.json"))
        .map_err(|e| e.to_string())?;
    let human = catalog.find("homo_sapiens").ok_or("Missing homo_sapiens")?;
    let bee = catalog.find("apis_mellifera").ok_or("Missing apis_mellifera")?;

    let human_rig = SpeciesEyeRig::from_profile(human, EyeRigOverrides::default());
    let bee_rig = SpeciesEyeRig::from_profile(bee, EyeRigOverrides::default());
    let flower = scenes::uv_nectar_guide_flower_scene();

    let parity_human_flower =
        benchmark_tier1_vs_tier2_parity(&flower, &human_rig, 16, 16, 16.0, 24)?;
    // Evaluate honeybee strictly inside the smooth ±2.52 deg UV bullseye (3.2 deg FOV => corner 2.26 deg)
    let parity_honeybee_flower =
        benchmark_tier1_vs_tier2_parity(&flower, &bee_rig, 16, 16, 3.2, 24)?;
    let throughput_720p_human = benchmark_tier1_720p_throughput(&human_rig);

    let report = GpuCheckReport {
        validated_shaders,
        parity_human_flower,
        parity_honeybee_flower,
        throughput_720p_human,
    };
    let json = serde_json::to_string_pretty(&report).map_err(|e| e.to_string())?;
    println!("{json}");
    Ok(())
}

fn cmd_viz_workbench(out_html: PathBuf, data_dir: PathBuf) -> Result<(), String> {
    let catalog = load_species_catalog(data_dir.join("species_visual_catalog.json"))
        .map_err(|e| e.to_string())?;
    bio_viz::write_workbench_html(&out_html, &catalog)?;
    println!(
        "Generated 24-species Interactive Biological Vision Workbench at {}",
        out_html.display()
    );
    Ok(())
}

fn cmd_viz_compare(
    species_id: &str,
    scene_name: &str,
    out_dir: PathBuf,
    data_dir: PathBuf,
) -> Result<(), String> {
    use bio_render::{render_stage1_frame, EyeRigOverrides, RenderConfig, SpeciesEyeRig};
    use bio_viz::{
        compose_side_by_side, project_stage1_to_stage2, save_stage2_with_legend, HumanCvdMode,
        ProjectionMode,
    };

    let catalog = load_species_catalog(data_dir.join("species_visual_catalog.json"))
        .map_err(|e| e.to_string())?;
    let human = catalog.find("homo_sapiens").ok_or("Missing homo_sapiens")?;
    let target = catalog
        .find(species_id)
        .ok_or_else(|| format!("Species '{species_id}' not found"))?;
    let scene = build_named_scene(scene_name)?;
    let cfg = RenderConfig {
        width: 48,
        height: 48,
        samples_per_pixel: 4,
        seed: 2026,
        ..RenderConfig::default()
    };

    let f_hum = render_stage1_frame(
        &scene,
        &SpeciesEyeRig::from_profile(human, EyeRigOverrides::default()),
        cfg,
    )?;
    let f_tgt = render_stage1_frame(
        &scene,
        &SpeciesEyeRig::from_profile(target, EyeRigOverrides::default()),
        cfg,
    )?;

    let img_hum = project_stage1_to_stage2(
        &f_hum,
        ProjectionMode::HumanTrichromatSrgb(HumanCvdMode::NormalTrichromat),
    );
    let tgt_mode = if species_id == "homo_sapiens" {
        ProjectionMode::HumanTrichromatSrgb(HumanCvdMode::NormalTrichromat)
    } else {
        ProjectionMode::UvFalseColor
    };
    let img_tgt = project_stage1_to_stage2(&f_tgt, tgt_mode);
    let img_jnd = project_stage1_to_stage2(&f_tgt, ProjectionMode::RnlJndHeatmap { max_jnd: 20.0 });
    let split = compose_side_by_side(&img_hum, &img_tgt, 4)?;

    save_stage2_with_legend(&out_dir, &format!("human_{scene_name}"), &img_hum)?;
    save_stage2_with_legend(&out_dir, &format!("{species_id}_{scene_name}"), &img_tgt)?;
    save_stage2_with_legend(&out_dir, &format!("{species_id}_{scene_name}_jnd"), &img_jnd)?;
    save_stage2_with_legend(
        &out_dir,
        &format!("compare_human_vs_{species_id}_{scene_name}"),
        &split,
    )?;
    println!(
        "Saved Stage 2 PNGs + .stage2.json legends for human vs {species_id} ({scene_name}) to {}",
        out_dir.display()
    );
    Ok(())
}

#[derive(Serialize)]
struct ProfileMetric {
    name: String,
    iterations: usize,
    total_ms: f64,
    per_op_us: f64,
    throughput_label: String,
}

#[derive(Serialize)]
struct ProfileReport {
    build_profile: String,
    metrics: Vec<ProfileMetric>,
    tier1_720p_human: bio_gpu::Tier1ThroughputReport,
}

fn cmd_profile(data_dir: PathBuf) -> Result<(), String> {
    use bio_gpu::benchmark_tier1_720p_throughput;
    use bio_optics::{compute_wavefront_psf, ApertureMask, ZernikeWavefront};
    use bio_render::{render_stage1_frame, EyeRigOverrides, RenderConfig, SpeciesEyeRig};
    use bio_retina::RetinalMosaic;
    use bio_scene::scenes;
    use std::hint::black_box;
    use std::time::Instant;

    let catalog = load_species_catalog(data_dir.join("species_visual_catalog.json"))
        .map_err(|e| e.to_string())?;
    let mut metrics = Vec::new();

    // 1. Govardovskii A1 opsin evaluations
    let n_gov = 200_000usize;
    let t0 = Instant::now();
    let mut acc = 0.0_f64;
    for i in 0..n_gov {
        let lam = 350.0 + ((i % 350) as f64);
        acc += govardovskii_a1(black_box(lam), black_box(558.9), true);
    }
    black_box(acc);
    let ms = t0.elapsed().as_secs_f64() * 1e3;
    metrics.push(ProfileMetric {
        name: "govardovskii_a1_eval".into(),
        iterations: n_gov,
        total_ms: ms,
        per_op_us: (ms * 1e3) / (n_gov as f64),
        throughput_label: format!("{:.2} M evals/s", (n_gov as f64) / (ms * 1e3)),
    });

    // 2. Liou-Brennan RK4 GRIN raytracing
    let n_lb = 500usize;
    let t0 = Instant::now();
    let mut acc_lb = 0.0_f64;
    for i in 0..n_lb {
        let y0 = 0.05 + 1.5 * ((i as f64) / (n_lb as f64));
        if let Ok(r) = trace_liou_brennan_ray(black_box(y0), 0.0, 555.0, -2.0) {
            acc_lb += r.z_focus_mm;
        }
    }
    black_box(acc_lb);
    let ms = t0.elapsed().as_secs_f64() * 1e3;
    metrics.push(ProfileMetric {
        name: "liou_brennan_rk4_grin_ray".into(),
        iterations: n_lb,
        total_ms: ms,
        per_op_us: (ms * 1e3) / (n_lb as f64),
        throughput_label: format!("{:.0} rays/s", (n_lb as f64) / (ms * 1e-3)),
    });

    // 3. Matthiessen spherical aquatic GRIN raytracing
    let n_fish = 500usize;
    let t0 = Instant::now();
    let mut acc_fish = 0.0_f64;
    for i in 0..n_fish {
        let y0 = 0.05 + 0.70 * ((i as f64) / (n_fish as f64));
        if let Ok(r) =
            trace_matthiessen_fish_lens(black_box(y0), 1.0, 1.51, 1.38, 1.333, -0.13, 0.0)
        {
            acc_fish += r.matthiessen_ratio;
        }
    }
    black_box(acc_fish);
    let ms = t0.elapsed().as_secs_f64() * 1e3;
    metrics.push(ProfileMetric {
        name: "matthiessen_aquatic_grin_ray".into(),
        iterations: n_fish,
        total_ms: ms,
        per_op_us: (ms * 1e3) / (n_fish as f64),
        throughput_label: format!("{:.0} rays/s", (n_fish as f64) / (ms * 1e-3)),
    });

    // 4. Wavefront 2D FFT PSF (64x64 and 128x128)
    for grid_n in [64usize, 128usize] {
        let iters = if grid_n == 64 { 20 } else { 5 };
        let t0 = Instant::now();
        let mut strehl_acc = 0.0_f64;
        for _ in 0..iters {
            let psf = compute_wavefront_psf(
                ApertureMask::Circular {
                    radius_mm: 2.0,
                    nasal_decentration_mm: 0.0,
                },
                ZernikeWavefront::human_population_mean(2.0, 0.25),
                555.0,
                0.05,
                grid_n,
                8.0,
            );
            strehl_acc += psf.strehl_ratio;
        }
        black_box(strehl_acc);
        let ms = t0.elapsed().as_secs_f64() * 1e3;
        metrics.push(ProfileMetric {
            name: format!("wavefront_fft_psf_{grid_n}x{grid_n}"),
            iterations: iters,
            total_ms: ms,
            per_op_us: (ms * 1e3) / (iters as f64),
            throughput_label: format!("{:.1} PSFs/s", (iters as f64) / (ms * 1e-3)),
        });
    }

    // 5. Human foveated Curcio/Watson retinal mosaic generation (4000 receptors)
    let t0 = Instant::now();
    let mosaic = RetinalMosaic::human_foveated(20.0, 4000, 42);
    black_box(mosaic.sites.len());
    let ms = t0.elapsed().as_secs_f64() * 1e3;
    metrics.push(ProfileMetric {
        name: "retinal_mosaic_human_4000_sites".into(),
        iterations: 1,
        total_ms: ms,
        per_op_us: ms * 1e3,
        throughput_label: format!("{:.1} k sites/s", 4.0 / (ms * 1e-3)),
    });

    // 6. Tier 2 multi-threaded offline MC renders (48x48 x 4 spp across 4 archetypes)
    let flower = scenes::uv_nectar_guide_flower_scene();
    let macbeth = scenes::macbeth_colorchecker_scene();
    let mantis_scene = scenes::mantis_shrimp_circular_signal_scene(3.0);
    let archetypes: [(&str, &str, &bio_scene::Scene); 4] = [
        ("tier2_mc_human_48x48_4spp", "homo_sapiens", &macbeth),
        ("tier2_mc_honeybee_48x48_4spp", "apis_mellifera", &flower),
        ("tier2_mc_zebra_finch_48x48_4spp", "taeniopygia_guttata", &macbeth),
        (
            "tier2_mc_mantis_16ch_48x48_4spp",
            "odontodactylus_scyllarus",
            &mantis_scene,
        ),
    ];
    for (label, sid, scene) in archetypes {
        let sp = catalog
            .find(sid)
            .ok_or_else(|| format!("Missing species {sid}"))?;
        let rig = SpeciesEyeRig::from_profile(sp, EyeRigOverrides::default());
        let t0 = Instant::now();
        let frame = render_stage1_frame(
            scene,
            &rig,
            RenderConfig {
                width: 48,
                height: 48,
                samples_per_pixel: 4,
                seed: 2026,
                ..RenderConfig::default()
            },
        )?;
        black_box(frame.expected_r_star.len());
        let ms = t0.elapsed().as_secs_f64() * 1e3;
        metrics.push(ProfileMetric {
            name: label.into(),
            iterations: 48 * 48 * 4,
            total_ms: ms,
            per_op_us: (ms * 1e3) / (48.0 * 48.0 * 4.0),
            throughput_label: format!("{:.2} k hero-rays/s", (48.0 * 48.0 * 4.0) / ms),
        });
    }

    // 7. Tier 1 real-time 720p throughput benchmark (CPU f32 compute mirror)
    let human = catalog.find("homo_sapiens").ok_or("Missing homo_sapiens")?;
    let human_rig = SpeciesEyeRig::from_profile(human, EyeRigOverrides::default());
    let tier1_720p_human = benchmark_tier1_720p_throughput(&human_rig);

    let build_profile = if cfg!(debug_assertions) {
        "debug"
    } else {
        "release"
    }
    .to_string();

    let report = ProfileReport {
        build_profile,
        metrics,
        tier1_720p_human,
    };
    let json = serde_json::to_string_pretty(&report).map_err(|e| e.to_string())?;
    println!("{json}");
    Ok(())
}

fn cmd_viz_samples(out_dir: PathBuf, data_dir: PathBuf) -> Result<(), String> {
    let catalog = load_species_catalog(data_dir.join("species_visual_catalog.json"))
        .map_err(|e| e.to_string())?;
    let files = bio_viz::generate_flagship_comparison_gallery(&out_dir, &catalog)?;
    println!(
        "Generated {} side-by-side comparison plates in {}:",
        files.len(),
        out_dir.display()
    );
    for f in files {
        println!("  - {f}");
    }
    Ok(())
}

fn cmd_viz_3d(out_dir: PathBuf, data_dir: PathBuf) -> Result<(), String> {
    let catalog = load_species_catalog(data_dir.join("species_visual_catalog.json"))
        .map_err(|e| e.to_string())?;
    let files = bio_viz::generate_lifelike_3d_comparison_gallery(&out_dir, &catalog)?;
    println!(
        "Generated {} lifelike 3D comparison plates in {}:",
        files.len(),
        out_dir.display()
    );
    for f in files {
        println!("  - {f}");
    }
    Ok(())
}

fn print_usage() {
    eprintln!("Usage:");
    eprintln!("  bio-eye list-species [data_dir]");
    eprintln!("  bio-eye inspect <species_id> [data_dir]");
    eprintln!("  bio-eye bench-json");
    eprintln!("  bio-eye scene-check");
    eprintln!("  bio-eye optics-check");
    eprintln!("  bio-eye retina-check");
    eprintln!("  bio-eye render-flagship [data_dir]");
    eprintln!("  bio-eye render <species_id> <scene> <out_dir> [data_dir]");
    eprintln!("  bio-eye gpu-check [data_dir]");
    eprintln!("  bio-eye viz-workbench [out_html] [data_dir]");
    eprintln!("  bio-eye viz-compare <species_id> <scene> <out_dir> [data_dir]");
    eprintln!("  bio-eye viz-samples [out_dir] [data_dir]");
    eprintln!("  bio-eye viz-3d [out_dir] [data_dir]");
    eprintln!("  bio-eye profile [data_dir]");
}

fn main() {
    let args: Vec<String> = env::args().skip(1).collect();
    let res = match args.first().map(|s| s.as_str()) {
        Some("list-species") => {
            let dir = args.get(1).map(PathBuf::from).unwrap_or_else(default_data_dir);
            cmd_list_species(dir)
        }
        Some("inspect") => {
            if let Some(id) = args.get(1) {
                let dir = args.get(2).map(PathBuf::from).unwrap_or_else(default_data_dir);
                cmd_inspect(id, dir)
            } else {
                print_usage();
                process::exit(2);
            }
        }
        Some("bench-json") => cmd_bench_json(),
        Some("scene-check") => cmd_scene_check(),
        Some("optics-check") => cmd_optics_check(),
        Some("retina-check") => cmd_retina_check(),
        Some("render-flagship") => {
            let dir = args.get(1).map(PathBuf::from).unwrap_or_else(default_data_dir);
            cmd_render_flagship(dir)
        }
        Some("render") if args.len() >= 4 => {
            let dir = args.get(4).map(PathBuf::from).unwrap_or_else(default_data_dir);
            cmd_render(&args[1], &args[2], PathBuf::from(&args[3]), dir)
        }
        Some("gpu-check") => {
            let dir = args.get(1).map(PathBuf::from).unwrap_or_else(default_data_dir);
            cmd_gpu_check(dir)
        }
        Some("viz-workbench") => {
            let out_html = args
                .get(1)
                .map(PathBuf::from)
                .unwrap_or_else(|| PathBuf::from("crates/bio-viz/workbench/bio_vision_workbench.html"));
            let dir = args.get(2).map(PathBuf::from).unwrap_or_else(default_data_dir);
            cmd_viz_workbench(out_html, dir)
        }
        Some("viz-compare") if args.len() >= 4 => {
            let dir = args.get(4).map(PathBuf::from).unwrap_or_else(default_data_dir);
            cmd_viz_compare(&args[1], &args[2], PathBuf::from(&args[3]), dir)
        }
        Some("viz-samples") => {
            let out_dir = args
                .get(1)
                .map(PathBuf::from)
                .unwrap_or_else(|| PathBuf::from("samples"));
            let dir = args.get(2).map(PathBuf::from).unwrap_or_else(default_data_dir);
            cmd_viz_samples(out_dir, dir)
        }
        Some("viz-3d") => {
            let out_dir = args
                .get(1)
                .map(PathBuf::from)
                .unwrap_or_else(|| PathBuf::from("samples"));
            let dir = args.get(2).map(PathBuf::from).unwrap_or_else(default_data_dir);
            cmd_viz_3d(out_dir, dir)
        }
        Some("profile") => {
            let dir = args.get(1).map(PathBuf::from).unwrap_or_else(default_data_dir);
            cmd_profile(dir)
        }
        _ => {
            print_usage();
            process::exit(2);
        }
    };

    if let Err(err) = res {
        eprintln!("Error: {err}");
        process::exit(1);
    }
}

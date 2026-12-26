//! Comprehensive Phase 7 Automated Validation Suite:
//! - All 10 Quantitative Acceptance Benchmarks (B1–B10) from `docs/06_validation_benchmarks_and_pitfalls.md`
//! - All 15 Scientific Pitfall Regression Guards (P1–P15) from `docs/06_validation_benchmarks_and_pitfalls.md`
//! - Cross-crate Stage 1 / Stage 2 architectural boundary enforcement.

use bio_optics::{
    apply_cie_glare_2d, cie_disability_glare_psf, compute_wavefront_psf, energy_to_photon_flux,
    incoherent_diffraction_cutoff_cpd, liou_brennan_dispersion_shift,
    mantis_shrimp_circular_analyzer, trace_liou_brennan_ray, trace_matthiessen_fish_lens,
    watson_yellott_2012_pupil_diameter, ApertureMask, CieGlareConfig, DispersionModel,
    LiouBrennan3DEye, OpticalRay3, StokesVec, ZernikeWavefront,
};
use bio_render::{
    render_stage1_frame, render_temporal_sequence, EyeRigOverrides, OculomotorConfig, RenderConfig,
    SpeciesEyeRig,
};
use bio_retina::{
    absorptance_beer_lambert, clark_photoreceptor_step, govardovskii_a1, govardovskii_a2,
    mantis_shrimp_barcode_classify, mrgcf_nyquist_cpd, vorobyev_osorio_rnl_jnd,
    watson_2014_rgcf_density, ClarkPhotoreceptorState, DogReceptiveField, Meridian, RetinalMosaic,
    WATSON_DGF0_DEG2,
};
use bio_scene::{
    human_cie_v_lambda, human_cie_v_prime_lambda, scenes, EnergySpectrum, Ray, SpectralGrid, Vec3,
};
use bio_schema::{load_species_catalog, SpeciesCatalog};
use bio_viz::{project_stage1_to_stage2, HumanCvdMode, ProjectionMode};
use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI};
use std::path::PathBuf;

fn repo_root() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("..")
        .join("..")
}

fn load_catalog() -> SpeciesCatalog {
    load_species_catalog(repo_root().join("data").join("species_visual_catalog.json"))
        .expect("Failed to load 24-species catalog")
}

// ============================================================================
// 10 QUANTITATIVE ACCEPTANCE BENCHMARKS (B1–B10)
// ============================================================================

#[test]
fn b01_govardovskii_a1_and_a2_peaks() {
    for &lmax in &[420.0_f64, 498.0, 530.0, 559.0, 620.0] {
        let mut best_a1_lam = 300.0;
        let mut best_a1_val = -1.0;
        let mut best_a2_lam = 300.0;
        let mut best_a2_val = -1.0;
        for lam_i in 300..=750 {
            let lam = lam_i as f64;
            let s1 = govardovskii_a1(lam, lmax, false);
            let s2 = govardovskii_a2(lam, lmax, false);
            assert!(s1 >= 0.0, "A1 negative at {lam} nm");
            assert!(s2 >= 0.0, "A2 negative at {lam} nm");
            assert!(govardovskii_a1(lam, lmax, true) >= 0.0);
            assert!(govardovskii_a2(lam, lmax, true) >= 0.0);
            if s1 > best_a1_val {
                best_a1_val = s1;
                best_a1_lam = lam;
            }
            if s2 > best_a2_val {
                best_a2_val = s2;
                best_a2_lam = lam;
            }
        }
        assert!(
            (best_a1_lam - lmax).abs() <= 1.0,
            "B1 A1 peak mismatch for lmax={lmax}: got {best_a1_lam}"
        );
        assert!(
            (best_a2_lam - lmax).abs() <= 1.0,
            "B1 A2 peak mismatch for lmax={lmax}: got {best_a2_lam}"
        );
    }
}

#[test]
fn b02_liou_brennan_grin_continuity() {
    // Grad A at z_A = 1.59, r = 0 vs Grad P at z_P = 0, r = 0
    let z_a = 1.59_f64;
    let n_a = 1.368 + 0.049057 * z_a - 0.015427 * z_a * z_a;
    let dn_dz_a = 0.049057 - 2.0 * 0.015427 * z_a;

    let z_p = 0.0_f64;
    let n_p = 1.407 - 0.006605 * z_p * z_p;
    let dn_dz_p = -2.0 * 0.006605 * z_p;

    assert!((n_a - 1.40700).abs() < 1e-4, "Grad A n={n_a}");
    assert!((n_a - n_p).abs() < 1e-4, "GRIN n jump={}", (n_a - n_p).abs());
    assert!(
        (dn_dz_a - dn_dz_p).abs() < 1e-4,
        "GRIN dn/dz jump={}",
        (dn_dz_a - dn_dz_p).abs()
    );
}

#[test]
fn b03_liou_brennan_paraxial_focus_and_lca() {
    let r555 = trace_liou_brennan_ray(0.1, 0.0, 555.0, -2.0).unwrap();
    let r450 = trace_liou_brennan_ray(0.1, 0.0, 450.0, -2.0).unwrap();
    let r650 = trace_liou_brennan_ray(0.1, 0.0, 650.0, -2.0).unwrap();

    assert!(
        (23.3..=24.6).contains(&r555.z_focus_mm),
        "B3 z_f(555)={} out of [23.3, 24.6]",
        r555.z_focus_mm
    );
    assert!(
        r450.z_focus_mm < r555.z_focus_mm && r555.z_focus_mm < r650.z_focus_mm,
        "B3 expected positive LCA (blue shorter than red): 450={}, 555={}, 650={}",
        r450.z_focus_mm,
        r555.z_focus_mm,
        r650.z_focus_mm
    );
    // Vitreous chromatic dioptric shift referenced to posterior lens vertex z_l2 = 7.68 mm
    let lca_d = 1336.0 * (1.0 / (r450.z_focus_mm - 7.68) - 1.0 / (r650.z_focus_mm - 7.68));
    assert!(
        (0.8..=3.0).contains(&lca_d),
        "B3 LCA={lca_d} D out of [0.8, 3.0] D"
    );
}

#[test]
fn b04_matthiessen_aquatic_grin_lens() {
    let r_par = trace_matthiessen_fish_lens(0.1, 1.0, 1.51, 1.38, 1.333, -0.09, -0.04).unwrap();
    let r_mar = trace_matthiessen_fish_lens(0.6, 1.0, 1.51, 1.38, 1.333, -0.09, -0.04).unwrap();
    assert!(
        (2.30..=2.80).contains(&r_par.matthiessen_ratio),
        "B4 Matthiessen f/R={} out of [2.30, 2.80]",
        r_par.matthiessen_ratio
    );
    let sa_grin = (r_par.z_focus_from_center_mm - r_mar.z_focus_from_center_mm).abs();

    // Homogeneous sphere (c2=0, c4=0) with n_center = 1.51 has much stronger spherical aberration
    let h_par = trace_matthiessen_fish_lens(0.1, 1.0, 1.51, 1.51, 1.333, 0.0, 0.0).unwrap();
    let h_mar = trace_matthiessen_fish_lens(0.6, 1.0, 1.51, 1.51, 1.333, 0.0, 0.0).unwrap();
    let sa_homo = (h_par.z_focus_from_center_mm - h_mar.z_focus_from_center_mm).abs();

    assert!(
        sa_grin < sa_homo,
        "B4 GRIN spherical aberration ({sa_grin}) must be lower than homogeneous sphere ({sa_homo})"
    );
}

#[test]
fn b05_watson_2014_rgcf_topography() {
    let d0 = watson_2014_rgcf_density(0.0, Meridian::Temporal);
    assert!((d0 - WATSON_DGF0_DEG2).abs() < 1e-9);

    let nyq_fovea_sq = mrgcf_nyquist_cpd(0.0, Meridian::Temporal, false);
    let nyq_fovea_hex = mrgcf_nyquist_cpd(0.0, Meridian::Temporal, true);
    let nyq_nasal30_hex = mrgcf_nyquist_cpd(30.0, Meridian::Nasal, true);

    assert!(
        (nyq_fovea_sq - 60.8).abs() <= 1.0,
        "B5 foveal sq Nyquist={nyq_fovea_sq}"
    );
    assert!(
        (nyq_fovea_hex - 65.4).abs() <= 1.0,
        "B5 foveal hex Nyquist={nyq_fovea_hex}"
    );
    assert!(
        (nyq_nasal30_hex - 2.06).abs() <= 0.15,
        "B5 30 deg nasal hex Nyquist={nyq_nasal30_hex}"
    );
}

#[test]
fn b06_watson_yellott_2012_pupil() {
    let area = PI * 30.0 * 30.0; // 60 deg diameter circular field
    let cases = [
        (25.0, 0.001, 7.67),
        (25.0, 10.0, 3.91),
        (25.0, 10000.0, 2.15),
        (70.0, 0.001, 5.40),
        (70.0, 10.0, 3.21),
        (70.0, 10000.0, 2.19),
    ];
    for (age, lum, target) in cases {
        let d = watson_yellott_2012_pupil_diameter(lum, area, age, true);
        assert!(
            (d - target).abs() <= 0.15,
            "B6 pupil(age={age}, L={lum})={d:.3} mm vs target {target} mm"
        );
    }
}

#[test]
fn b07_cie_146_disability_glare() {
    let cases = [
        (25.0, 0.068),
        (45.0, 0.081),
        (65.0, 0.131),
        (75.0, 0.180),
    ];
    let mut vals = Vec::new();
    for (age, target) in cases {
        let g = cie_disability_glare_psf(10.0, age, 0.5);
        assert!(
            (g - target).abs() <= 0.005,
            "B7 glare(age={age})={g:.4} vs target {target}"
        );
        vals.push(g);
    }
    let ratio = vals[3] / vals[0];
    assert!(
        (2.4..=3.0).contains(&ratio),
        "B7 age 75/25 glare ratio={ratio:.2} expected ~2.7x"
    );
}

#[test]
fn b08_purkinje_luminous_shift() {
    let mut peak_phot_lam = 400.0;
    let mut peak_phot_val = -1.0;
    let mut peak_scot_lam = 400.0;
    let mut peak_scot_val = -1.0;
    for lam_i in 380..=720 {
        let lam = lam_i as f64;
        let v = human_cie_v_lambda(lam);
        let vp = human_cie_v_prime_lambda(lam);
        if v > peak_phot_val {
            peak_phot_val = v;
            peak_phot_lam = lam;
        }
        if vp > peak_scot_val {
            peak_scot_val = vp;
            peak_scot_lam = lam;
        }
    }
    assert!(
        (peak_phot_lam - 555.0).abs() <= 2.0,
        "B8 photopic peak={peak_phot_lam}"
    );
    assert!(
        (peak_scot_lam - 507.0).abs() <= 2.0,
        "B8 scotopic peak={peak_scot_lam}"
    );
    // Per-lumen 650 nm rod/cone luminous efficacy ratio: (1700 * V'(650)) / (683 * V(650)) ~ 0.016x
    let per_lumen_ratio =
        (1700.0 * human_cie_v_prime_lambda(650.0)) / (683.0 * human_cie_v_lambda(650.0));
    assert!(
        (per_lumen_ratio - 0.016).abs() < 0.004,
        "B8 650 nm scotopic/photopic per-lumen ratio={per_lumen_ratio:.4} expected ~0.016"
    );
}

#[test]
fn b09_stokes_mueller_circular_analyzer() {
    let i_rcp = mantis_shrimp_circular_analyzer(
        StokesVec::new(1.0, 0.0, 0.0, 1.0),
        0.0,
        FRAC_PI_4,
        FRAC_PI_2,
        1e9,
    );
    let i_lcp = mantis_shrimp_circular_analyzer(
        StokesVec::new(1.0, 0.0, 0.0, -1.0),
        0.0,
        FRAC_PI_4,
        FRAC_PI_2,
        1e9,
    );
    let michelson = (i_rcp - i_lcp).abs() / (i_rcp + i_lcp);
    assert!(
        michelson > 0.999,
        "B9 circular analyzer Michelson contrast={michelson}"
    );
}

#[test]
fn b10_vorobyev_osorio_rnl_and_weber_adaptation() {
    let q1 = [0.25, 0.45, 0.60];
    let q2 = [0.30, 0.40, 0.65];
    let e = [0.05, 0.05, 0.05];

    let ds_zero = vorobyev_osorio_rnl_jnd(&q1, &q1, &e).unwrap();
    assert!(ds_zero < 1e-9, "B10 identical spectra JND={ds_zero}");

    let ds_base = vorobyev_osorio_rnl_jnd(&q1, &q2, &e).unwrap();
    let q1_10x = [q1[0] * 10.0, q1[1] * 10.0, q1[2] * 10.0];
    let q2_10x = [q2[0] * 10.0, q2[1] * 10.0, q2[2] * 10.0];
    let ds_scaled = vorobyev_osorio_rnl_jnd(&q1_10x, &q2_10x, &e).unwrap();
    assert!(
        (ds_base - ds_scaled).abs() < 1e-9,
        "B10 luminance-scale invariance broken: base={ds_base}, 10x={ds_scaled}"
    );

    // Weber adaptation in Clark (2013) ODE at 1x vs 100x background
    let measure_gain = |bg: f64| -> f64 {
        let mut st = ClarkPhotoreceptorState::default();
        for _ in 0..4000 {
            st = clark_photoreceptor_step(st, bg, 0.001, 0.015, 0.120, 1.0, 0.02);
        }
        let r_ss = st.response;
        let pulse = bg * 0.01;
        let st_p = clark_photoreceptor_step(st, bg + pulse, 0.001, 0.015, 0.120, 1.0, 0.02);
        (st_p.response - r_ss) / pulse
    };
    let g_1 = measure_gain(1.0);
    let g_100 = measure_gain(100.0);
    let g_high_1 = measure_gain(1000.0);
    let g_high_100 = measure_gain(100_000.0);
    let ratio = g_high_1 / g_high_100;
    assert!(g_1 > g_100, "Gain must drop at higher background");
    assert!(
        (ratio - 100.0).abs() / 100.0 <= 0.10,
        "B10 Weber adaptation gain ratio at 100x bg={ratio:.2} (expected 100 +/- 10%)"
    );
}

// ============================================================================
// 15 SCIENTIFIC PITFALL REGRESSION GUARDS (P1–P15)
// ============================================================================

#[test]
fn p01_photon_flux_not_energy_radiance() {
    // At equal energy radiance, 700 nm carries 2.0x as many photons as 350 nm.
    let q350 = energy_to_photon_flux(1.0, 350.0);
    let q700 = energy_to_photon_flux(1.0, 700.0);
    assert!(((q350 / q700) - 0.5).abs() < 1e-12);

    // Typed EnergySpectrum -> PhotonSpectrum conversion preserves this exact ratio
    let grid = SpectralGrid::uniform(350.0, 700.0, 5.0);
    let n = grid.len();
    let flat_e = EnergySpectrum::new(grid, vec![1.0; n]);
    let q = flat_e.to_photon_spectrum();
    let ratio = q.values[0] / q.values[q.values.len() - 1];
    assert!((ratio - 0.5).abs() < 1e-12);
}

#[test]
fn p02_and_p03_spectral_uv_nectar_guide_not_rgb_shortcut() {
    let scene = scenes::uv_nectar_guide_flower_scene();
    let ray_center = Ray::new(Vec3::ZERO, Vec3::new(0.0, 0.0, -1.0));
    let ray_petal = Ray::new(Vec3::ZERO, Vec3::new(0.11, 0.0, -1.0).normalized());

    // At 555 nm (human visible yellow-green), bullseye and outer petal are metameric (zero contrast)
    let c555 = scene.evaluate_ray(&ray_center, 555.0).stokes.s[0];
    let p555 = scene.evaluate_ray(&ray_petal, 555.0).stokes.s[0];
    let contrast_vis = (p555 - c555).abs() / (p555 + c555);
    assert!(
        contrast_vis < 1e-9,
        "Visible contrast should be ~0, got {contrast_vis}"
    );

    // At 350 nm (UV), true spectral reflectance reveals a strong bullseye nectar guide
    let c350 = scene.evaluate_ray(&ray_center, 350.0).stokes.s[0];
    let p350 = scene.evaluate_ray(&ray_petal, 350.0).stokes.s[0];
    let contrast_uv = (p350 - c350).abs() / (p350 + c350);
    assert!(
        contrast_uv > 0.85,
        "UV contrast should exceed 0.85, got {contrast_uv}"
    );
}

#[test]
fn p04_nonhuman_catch_driven_by_own_receptors_not_human_v_lambda() {
    // At 350 nm, human V(350) is effectively 0, while honeybee UV receptor (lambda_max=344 nm) is near peak
    let v_human_350 = human_cie_v_lambda(350.0);
    let s_bee_uv_350 = govardovskii_a1(350.0, 344.0, true);
    assert!(v_human_350 < 1e-3, "Human V(350) should be near zero");
    assert!(
        s_bee_uv_350 > 0.90,
        "Honeybee UV opsin at 350 nm should be near peak"
    );
}

#[test]
fn p05_dual_grin_local_z_reset_at_equator() {
    // Verify 3D Liou-Brennan eye traces cleanly through Grad A -> equator -> Grad P without explosion
    let eye = LiouBrennan3DEye::default();
    let ray = OpticalRay3::new([0.0, 0.5, -2.0], [0.0, 0.0, 1.0]);
    let res = eye
        .trace_ray(ray, 555.0)
        .expect("Liou-Brennan 3D trace failed");
    assert!(res.passed_pupil);
    assert!((23.3..=24.6).contains(&res.z_focus_mm));
    assert!(res.retinal_pos_mm[1].abs() < 0.25);
}

#[test]
fn p06_dispersion_guard_past_700nm() {
    // Raw Liou-Brennan polynomial turns unphysically upward past ~757 nm,
    // whereas DispersionModel::LiouBrennan clamps cleanly and AtchisonSmithCauchy decreases monotonically to 900 nm.
    let raw_750 = liou_brennan_dispersion_shift(750.0);
    let raw_850 = liou_brennan_dispersion_shift(850.0);
    assert!(
        raw_850 > raw_750,
        "Raw Liou-Brennan formula exhibits documented >757 nm upturn"
    );

    let clamped_700 = DispersionModel::LiouBrennan.index_at(1.336, 700.0);
    let clamped_850 = DispersionModel::LiouBrennan.index_at(1.336, 850.0);
    assert!(
        (clamped_850 - clamped_700).abs() < 1e-12,
        "DispersionModel::LiouBrennan must clamp >700 nm"
    );

    let cauchy_600 = DispersionModel::AtchisonSmithCauchy.index_at(1.336, 600.0);
    let cauchy_750 = DispersionModel::AtchisonSmithCauchy.index_at(1.336, 750.0);
    let cauchy_900 = DispersionModel::AtchisonSmithCauchy.index_at(1.336, 900.0);
    assert!(
        cauchy_600 > cauchy_750 && cauchy_750 > cauchy_900,
        "Cauchy dispersion must be monotonically decreasing in NIR"
    );
}

#[test]
fn p07_beer_lambert_self_screening_and_tapetum_broadening() {
    let lmax = 530.0;
    let half_width = |double_pass: bool, od: f64| -> f64 {
        let peak = if od == 0.0 {
            1.0
        } else {
            absorptance_beer_lambert(1.0, od, double_pass)
        };
        let mut count = 0.0;
        for lam_i in 350..=700 {
            let s = govardovskii_a1(lam_i as f64, lmax, false);
            let val = if od == 0.0 {
                s
            } else {
                absorptance_beer_lambert(s, od, double_pass)
            };
            if val >= 0.5 * peak {
                count += 1.0;
            }
        }
        count
    };
    let fwhm_raw = half_width(false, 0.0);
    let fwhm_single = half_width(false, 0.5);
    let fwhm_tapetum = half_width(true, 0.5);
    assert!(
        fwhm_single > fwhm_raw && fwhm_tapetum > fwhm_single,
        "P7 FWHM must broaden: raw={fwhm_raw}, single={fwhm_single}, tapetum={fwhm_tapetum}"
    );
}

#[test]
fn p08_and_p09_nonuniform_foveated_mosaic_and_rgcf_peak_at_foveola() {
    let mosaic = RetinalMosaic::human_foveated(20.0, 2000, 42);
    let foveal_count = mosaic
        .sites
        .iter()
        .filter(|s| s.x_deg.hypot(s.y_deg) <= 2.0)
        .count();
    let outer_count = mosaic
        .sites
        .iter()
        .filter(|s| {
            let r = s.x_deg.hypot(s.y_deg);
            (10.0..=12.0).contains(&r)
        })
        .count();
    let foveal_density = foveal_count as f64 / (PI * 4.0);
    let outer_density = outer_count as f64 / (PI * (144.0 - 100.0));
    assert!(
        foveal_density > outer_density * 10.0,
        "P8 foveated mosaic density must vastly exceed peripheral density: {foveal_density} vs {outer_density}"
    );

    // P9: Watson RGCf density peaks at 0 deg (not 0 like displaced somas)
    let d0 = watson_2014_rgcf_density(0.0, Meridian::Temporal);
    let d5 = watson_2014_rgcf_density(5.0, Meridian::Temporal);
    assert!(d0 > d5 * 10.0 && (d0 - 33_163.2).abs() < 1e-6);
}

#[test]
fn p10_wavefront_psf_diffraction_and_dog_not_naive_gaussian() {
    let cutoff = incoherent_diffraction_cutoff_cpd(4.0, 555.0);
    assert!(
        cutoff > 120.0 && cutoff < 130.0,
        "4mm @ 555nm diffraction cutoff={cutoff} cpd"
    );

    let psf = compute_wavefront_psf(
        ApertureMask::Circular {
            radius_mm: 2.0,
            nasal_decentration_mm: 0.0,
        },
        ZernikeWavefront::diffraction_limited(),
        555.0,
        0.0,
        32,
        8.0,
    );
    assert!(psf.strehl_ratio > 0.99);

    // DoG center-surround filter suppresses uniform DC fields (unlike a pure Gaussian blur)
    let dog = DogReceptiveField::midget_p();
    let uniform = vec![1.0_f64; 16 * 16];
    let resp = dog.convolve_2d(&uniform, 16, 16);
    assert!(
        resp[8 * 16 + 8] < 0.2,
        "DoG filter must laterally inhibit uniform DC input, got {}",
        resp[8 * 16 + 8]
    );
}

#[test]
fn p11_mantis_shrimp_barcode_classifier_not_12d_super_rainbow() {
    let mut catches = [10.0_f64; 12];
    catches[7] = 180.0;
    let out = mantis_shrimp_barcode_classify(&catches).expect("barcode classify failed");
    assert_eq!(out.winner_channel_idx, 7);
    assert!(out.winner_confidence > 0.5);
    assert_eq!(out.normalized_barcode.len(), 12);
}

#[test]
fn p12_cephalopod_defaults_to_monochromatic_plus_linear_polarization() {
    let cat = load_catalog();
    let octo = cat
        .find("octopus_vulgaris")
        .expect("octopus_vulgaris missing from catalog");
    assert_eq!(octo.photoreceptors.color_channels, 1);
    assert_eq!(
        octo.photoreceptors.polarization_vision,
        bio_schema::PolarizationVision::LinearOrthogonal
    );
    let rig = SpeciesEyeRig::from_profile(octo, EyeRigOverrides::default());
    // All non-polarization photoreceptor classes share a single monochromatic opsin wavelength (475 nm)
    let distinct_lmax: std::collections::BTreeSet<i64> = octo
        .photoreceptors
        .classes
        .iter()
        .map(|c| c.lambda_max_nm.round() as i64)
        .collect();
    assert_eq!(distinct_lmax.len(), 1);
    let pol_count = rig
        .channels
        .iter()
        .filter(|c| c.is_polarization_channel)
        .count();
    assert_eq!(pol_count, 2);
}

#[test]
fn p13_poisson_dark_noise_and_oculomotor_drift_active() {
    let cat = load_catalog();
    let human = cat.find("homo_sapiens").unwrap();
    let rig = SpeciesEyeRig::from_profile(human, EyeRigOverrides::default());
    let scene = scenes::siemens_star_scene(16);
    let cfg = RenderConfig {
        width: 12,
        height: 12,
        samples_per_pixel: 2,
        seed: 7,
        enable_poisson_noise: true,
        ..RenderConfig::default()
    };
    let frame = render_stage1_frame(&scene, &rig, cfg).unwrap();
    let diff: f64 = frame
        .expected_r_star
        .iter()
        .zip(&frame.noisy_r_star)
        .map(|(a, b)| (a - b).abs())
        .sum();
    assert!(diff > 0.0, "P13 Poisson/dark noise must perturb noisy_r_star");

    // Temporal sequence must include fixational ocular drift / microsaccades
    let summary =
        render_temporal_sequence(&scene, &rig, cfg, OculomotorConfig::default(), 4, 20.0).unwrap();
    assert_eq!(summary.num_frames, 4);
    let max_offset = summary
        .poses
        .iter()
        .map(|p| p.yaw_deg.hypot(p.pitch_deg))
        .fold(0.0_f64, f64::max);
    assert!(
        max_offset > 0.0,
        "P13 oculomotor drift must move gaze across frames"
    );
}

#[test]
fn p14_linear_hdr_glare_before_display_tonemapping() {
    // 100x brighter point source in linear space must yield exactly 100x brighter glare skirt
    let n = 32;
    let mut img1 = vec![0.0_f64; n * n];
    let mut img100 = vec![0.0_f64; n * n];
    img1[(n / 2) * n + (n / 2)] = 10.0;
    img100[(n / 2) * n + (n / 2)] = 1000.0;

    let cfg = CieGlareConfig {
        age_years: 65.0,
        pigment_factor: 0.5,
        pixel_deg: 0.5,
        ..CieGlareConfig::default()
    };
    let g1 = apply_cie_glare_2d(&img1, n, cfg);
    let g100 = apply_cie_glare_2d(&img100, n, cfg);
    let skirt_idx = (n / 2) * n + (n / 2 + 4);
    assert!(g1[skirt_idx] > 0.0);
    let ratio = g100[skirt_idx] / g1[skirt_idx];
    assert!(
        (ratio - 100.0).abs() < 1e-6,
        "P14 linear CIE glare must preserve HDR linearity (ratio={ratio})"
    );
}

#[test]
fn p15_strict_stage1_vs_stage2_separation_and_mandatory_legends() {
    let cat = load_catalog();
    let bee = cat.find("apis_mellifera").unwrap();
    let rig = SpeciesEyeRig::from_profile(bee, EyeRigOverrides::default());
    let scene = scenes::uv_nectar_guide_flower_scene();
    let stage1 = render_stage1_frame(
        &scene,
        &rig,
        RenderConfig {
            width: 12,
            height: 12,
            samples_per_pixel: 2,
            seed: 99,
            ..RenderConfig::default()
        },
    )
    .unwrap();

    // Stage 2 projection carries explicit stage tag, disclaimer, and channel mapping metadata
    let stage2_uv = project_stage1_to_stage2(&stage1, ProjectionMode::UvFalseColor);
    assert_eq!(stage2_uv.legend.stage, "stage2_human_viewable_projection");
    assert!(!stage2_uv.legend.scientific_disclaimer.is_empty());
    assert!(!stage2_uv.legend.channel_mapping.is_empty());

    let stage2_jnd =
        project_stage1_to_stage2(&stage1, ProjectionMode::RnlJndHeatmap { max_jnd: 20.0 });
    assert_eq!(stage2_jnd.legend.stage, "stage2_human_viewable_projection");
    assert!(!stage2_jnd.legend.scientific_disclaimer.is_empty());

    let human = cat.find("homo_sapiens").unwrap();
    let h_rig = SpeciesEyeRig::from_profile(human, EyeRigOverrides::default());
    let h_stage1 = render_stage1_frame(
        &scene,
        &h_rig,
        RenderConfig {
            width: 12,
            height: 12,
            samples_per_pixel: 2,
            seed: 99,
            ..RenderConfig::default()
        },
    )
    .unwrap();
    let h_srgb = project_stage1_to_stage2(
        &h_stage1,
        ProjectionMode::HumanTrichromatSrgb(HumanCvdMode::NormalTrichromat),
    );
    assert!(h_srgb.legend.display_gamut.contains("sRGB"));
    assert!(!h_srgb.legend.scientific_disclaimer.is_empty());
}

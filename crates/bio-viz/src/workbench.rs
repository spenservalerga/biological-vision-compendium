//! Self-contained Interactive Biological Vision Workbench HTML5 generator embedding
//! all 24 validated species profiles from `data/species_visual_catalog.json` and exact
//! client-side physics/biology kernels for split-screen "Human vs. Target Species" inspection.

use bio_schema::SpeciesCatalog;
use std::fs;
use std::path::Path;

fn strip_nulls(val: &mut serde_json::Value) {
    match val {
        serde_json::Value::Object(map) => {
            map.retain(|_, v| !v.is_null());
            for v in map.values_mut() {
                strip_nulls(v);
            }
        }
        serde_json::Value::Array(arr) => {
            for v in arr.iter_mut() {
                strip_nulls(v);
            }
        }
        _ => {}
    }
}

/// Generate the complete, self-contained HTML5 Interactive Biological Vision Workbench
/// embedding all species from `catalog` in compact form.
pub fn generate_workbench_html(catalog: &SpeciesCatalog) -> Result<String, String> {
    let compact: Vec<serde_json::Value> = catalog
        .species
        .iter()
        .map(|sp| {
            let classes: Vec<serde_json::Value> = sp
                .photoreceptors
                .classes
                .iter()
                .map(|c| {
                    serde_json::json!({
                        "name": c.name,
                        "type": c.receptor_type,
                        "lambda_max_nm": c.lambda_max_nm,
                        "axial_od": c.axial_od,
                    })
                })
                .collect();
            serde_json::json!({
                "species_id": sp.species_id,
                "common_name": sp.common_name,
                "scientific_name": sp.scientific_name,
                "taxonomic_group": sp.taxonomic_group,
                "optical_system": {
                    "land_nilsson_type": sp.optical_system.land_nilsson_type,
                    "architecture": sp.optical_system.architecture,
                    "peak_acuity_cpd": sp.optical_system.peak_acuity_cpd,
                    "spectral_range_nm": sp.optical_system.spectral_range_nm,
                    "notes": sp.optical_system.notes,
                },
                "pupil": { "shape": sp.pupil.shape },
                "pre_receptor_filters": {
                    "media_uv_transmitting": sp.pre_receptor_filters.media_uv_transmitting,
                    "media_cutoff_50_nm": sp.pre_receptor_filters.media_cutoff_50_nm,
                    "has_macular_pigment": sp.pre_receptor_filters.has_macular_pigment,
                    "mpod_peak_460": sp.pre_receptor_filters.mpod_peak_460,
                    "has_oil_droplets": sp.pre_receptor_filters.has_oil_droplets,
                    "has_tapetum_lucidum": sp.pre_receptor_filters.has_tapetum_lucidum,
                    "has_intrarhabdomal_filters": sp.pre_receptor_filters.has_intrarhabdomal_filters,
                },
                "photoreceptors": {
                    "color_channels": sp.photoreceptors.color_channels,
                    "chromophore": sp.photoreceptors.chromophore,
                    "polarization_vision": sp.photoreceptors.polarization_vision,
                    "classes": classes,
                },
                "retinal_topography": { "notes": sp.retinal_topography.notes },
                "temporal_and_adaptation": {
                    "cff_photopic_hz": sp.temporal_and_adaptation.cff_photopic_hz,
                },
                "references": sp.references,
            })
        })
        .collect();
    let mut val = serde_json::Value::Array(compact);
    strip_nulls(&mut val);
    let species_json = serde_json::to_string(&val).map_err(|e| e.to_string())?;
    let html = WORKBENCH_TEMPLATE.replace("__SPECIES_CATALOG_JSON__", &species_json);
    Ok(html)
}

/// Write the generated workbench HTML file to `path`.
pub fn write_workbench_html<P: AsRef<Path>>(path: P, catalog: &SpeciesCatalog) -> Result<(), String> {
    let html = generate_workbench_html(catalog)?;
    if let Some(parent) = path.as_ref().parent() {
        fs::create_dir_all(parent).map_err(|e| e.to_string())?;
    }
    fs::write(path.as_ref(), html).map_err(|e| e.to_string())
}

const WORKBENCH_TEMPLATE: &str = r##"<!DOCTYPE html>
<html lang="en">
<head>
  <meta charset="UTF-8" />
  <meta name="viewport" content="width=device-width, initial-scale=1.0" />
  <title>Biological Vision Workbench — 24-Species Spectral &amp; Polarimetric Simulator</title>
  <script src="https://www.gstatic.com/antigravity/web/dev/tailwindcss.min.js"></script>
</head>
<body class="bg-[var(--background)] text-[var(--foreground)] antialiased m-0 p-0">
  <div class="max-w-7xl mx-auto px-4 py-5 space-y-4">
    <!-- Header -->
    <header class="bg-[var(--card)] border border-[var(--border)] rounded-xl p-4 flex flex-wrap items-center justify-between gap-3">
      <div class="space-y-1 min-w-0">
        <div class="flex flex-wrap items-center gap-2">
          <h1 class="text-lg font-semibold tracking-tight">Biological Vision Workbench</h1>
          <span class="text-xs px-2 py-0.5 rounded-full bg-[var(--secondary)] text-[var(--secondary-foreground)] border border-[var(--border)]">24 Validated Species</span>
          <span class="text-xs px-2 py-0.5 rounded-full bg-[var(--secondary)] text-[var(--secondary-foreground)] border border-[var(--border)]">300–750 nm Photon Flux + Stokes</span>
        </div>
        <p class="text-xs text-[var(--muted-foreground)]">
          Side-by-side physiological optics, Govardovskii A1/A2 photopigments, avian oil droplets, tapetum double-pass, CIE 146 glare, Stokes polarization &amp; Vorobyev–Osorio RNL JND.
        </p>
      </div>
      <div class="flex items-center gap-2">
        <button id="exportStage1Btn" type="button" class="text-xs font-medium px-3 py-1.5 rounded-lg bg-[var(--primary)] text-[var(--primary-foreground)] hover:opacity-90 transition cursor-pointer">
          Export Stage 1 JSON
        </button>
      </div>
    </header>

    <!-- Controls Grid -->
    <section class="bg-[var(--card)] border border-[var(--border)] rounded-xl p-4 space-y-4">
      <div class="grid grid-cols-1 sm:grid-cols-2 lg:grid-cols-4 gap-3">
        <label class="flex flex-col gap-1 text-xs">
          <span class="text-[var(--muted-foreground)] font-medium">Target Species (Right Pane)</span>
          <select id="speciesSelect" class="text-xs rounded-lg px-2.5 py-1.5 bg-[var(--background)] text-[var(--foreground)] border border-[var(--border)]"></select>
        </label>

        <label class="flex flex-col gap-1 text-xs">
          <span class="text-[var(--muted-foreground)] font-medium">Spectral / Polarimetric Scene</span>
          <select id="sceneSelect" class="text-xs rounded-lg px-2.5 py-1.5 bg-[var(--background)] text-[var(--foreground)] border border-[var(--border)]">
            <option value="uv_flower">UV Nectar-Guide Flower (350 nm bullseye)</option>
            <option value="macbeth">Macbeth 24-Patch Spectral Chart</option>
            <option value="glare">Rayleigh Sky &amp; Brewster Water Glare</option>
            <option value="mantis">Mantis Shrimp Circular Reef Signal (RCP/LCP)</option>
            <option value="siemens">Siemens Star Acuity Target</option>
          </select>
        </label>

        <label class="flex flex-col gap-1 text-xs">
          <span class="text-[var(--muted-foreground)] font-medium">Stage 2 Projection Mode</span>
          <select id="viewModeSelect" class="text-xs rounded-lg px-2.5 py-1.5 bg-[var(--background)] text-[var(--foreground)] border border-[var(--border)]">
            <option value="perceptual">Perceptual / UV False-Color</option>
            <option value="jnd">Vorobyev–Osorio RNL JND Heatmap</option>
            <option value="polarization">Stokes Polarization (DoLP / Signed DoCP)</option>
          </select>
        </label>

        <label class="flex flex-col gap-1 text-xs">
          <span class="text-[var(--muted-foreground)] font-medium">Human Reference CVD (Left Pane)</span>
          <select id="cvdSelect" class="text-xs rounded-lg px-2.5 py-1.5 bg-[var(--background)] text-[var(--foreground)] border border-[var(--border)]">
            <option value="normal">Normal Trichromat</option>
            <option value="protanopia">Protanopia (Brettel 1997)</option>
            <option value="deuteranopia">Deuteranopia (Brettel 1997)</option>
            <option value="tritanopia">Tritanopia (Brettel 1997)</option>
            <option value="deuteranomaly">Deuteranomaly 50% (Machado 2009)</option>
          </select>
        </label>
      </div>

      <div class="grid grid-cols-1 sm:grid-cols-3 gap-4 pt-2 border-t border-[var(--border)]">
        <label class="flex flex-col gap-1 text-xs">
          <div class="flex justify-between">
            <span class="text-[var(--muted-foreground)]">Human Age (Media Yellowing + Glare + Miosis)</span>
            <span id="ageReadout" class="font-mono tabular-nums font-medium">25 yr</span>
          </div>
          <input id="ageSlider" type="range" min="15" max="85" step="1" value="25" class="accent-[var(--primary)] w-full" />
        </label>

        <label class="flex flex-col gap-1 text-xs">
          <div class="flex justify-between">
            <span class="text-[var(--muted-foreground)]">Scene Luminance (Pupil &amp; Purkinje Shift)</span>
            <span id="lumReadout" class="font-mono tabular-nums font-medium">100 cd/m²</span>
          </div>
          <input id="lumSlider" type="range" min="-3" max="4" step="0.1" value="2" class="accent-[var(--primary)] w-full" />
        </label>

        <label class="flex flex-col gap-1 text-xs">
          <div class="flex justify-between">
            <span class="text-[var(--muted-foreground)]">Cataract Straylight Multiplier (CIE 146)</span>
            <span id="catReadout" class="font-mono tabular-nums font-medium">1.0×</span>
          </div>
          <input id="catSlider" type="range" min="1" max="15" step="0.5" value="1" class="accent-[var(--primary)] w-full" />
        </label>
      </div>
    </section>

    <!-- Side-by-Side Render Canvases -->
    <section class="grid grid-cols-1 md:grid-cols-2 gap-4">
      <div class="bg-[var(--card)] border border-[var(--border)] rounded-xl p-4 space-y-2">
        <div class="flex items-center justify-between gap-2">
          <div>
            <h2 class="text-sm font-semibold">Human Reference (<span id="humanLabel">Age 25, Normal</span>)</h2>
            <p id="humanSub" class="text-xs text-[var(--muted-foreground)]">Corneal Camera · 60 cpd · Trichromat A1</p>
          </div>
          <span id="humanPupilBadge" class="text-xs font-mono px-2 py-0.5 rounded bg-[var(--secondary)] text-[var(--secondary-foreground)]">D = 3.2 mm</span>
        </div>
        <div class="rounded-lg overflow-hidden border border-[var(--border)] bg-[var(--background)]">
          <canvas id="humanCanvas" width="160" height="160" class="w-full h-auto block" style="image-rendering: auto;"></canvas>
        </div>
        <p id="humanLegend" class="text-xs text-[var(--muted-foreground)]"></p>
      </div>

      <div class="bg-[var(--card)] border border-[var(--border)] rounded-xl p-4 space-y-2">
        <div class="flex items-center justify-between gap-2">
          <div>
            <h2 id="targetTitle" class="text-sm font-semibold">Target Species</h2>
            <p id="targetSub" class="text-xs text-[var(--muted-foreground)]"></p>
          </div>
          <span id="targetJndBadge" class="text-xs font-mono px-2 py-0.5 rounded bg-[var(--secondary)] text-[var(--secondary-foreground)]">JND</span>
        </div>
        <div class="rounded-lg overflow-hidden border border-[var(--border)] bg-[var(--background)]">
          <canvas id="targetCanvas" width="160" height="160" class="w-full h-auto block" style="image-rendering: auto;"></canvas>
        </div>
        <p id="targetLegend" class="text-xs text-[var(--muted-foreground)]"></p>
      </div>
    </section>

    <!-- Spectral Sensitivity Plot + Species Telemetry -->
    <section class="grid grid-cols-1 lg:grid-cols-3 gap-4">
      <div class="lg:col-span-2 bg-[var(--card)] border border-[var(--border)] rounded-xl p-4 space-y-2">
        <div class="flex items-center justify-between">
          <h3 class="text-sm font-semibold">Effective Corneal-to-Absorption Spectral Sensitivity (300–750 nm)</h3>
          <span class="text-xs text-[var(--muted-foreground)]">Includes Media, MPOD, Oil Droplets &amp; Tapetum</span>
        </div>
        <div class="w-full overflow-x-auto">
          <canvas id="spectraCanvas" width="640" height="220" class="w-full h-auto block"></canvas>
        </div>
      </div>

      <div class="bg-[var(--card)] border border-[var(--border)] rounded-xl p-4 space-y-2.5 text-xs">
        <h3 class="text-sm font-semibold">Species Optical &amp; Retinal Telemetry</h3>
        <dl id="telemetryList" class="grid grid-cols-2 gap-x-3 gap-y-2"></dl>
        <div id="speciesNotes" class="pt-2 border-t border-[var(--border)] text-[var(--muted-foreground)] leading-relaxed"></div>
      </div>
    </section>
  </div>

  <script>
    const SPECIES_CATALOG = __SPECIES_CATALOG_JSON__;

    // --- Core Compendium Physics & Biology Kernels (exact match to Rust/Python) ---
    const HC_J_NM = 6.62607015e-34 * 2.99792458e8 * 1e9;
    const BANDS = [];
    for (let i = 0; i < 24; i++) BANDS.push(300 + (i + 0.5) * (450 / 24));
    const DLAM = 450 / 24;

    function govardovskiiA1(lam, lmax) {
      const x = lmax / lam;
      const a = 0.8795 + 0.0459 * Math.exp(-Math.pow(lmax - 300, 2) / 11940);
      const denom = Math.exp(Math.min(700, 69.7 * (a - x)))
        + Math.exp(Math.min(700, 28.0 * (0.922 - x)))
        + Math.exp(Math.max(-700, Math.min(700, -14.9 * (1.104 - x)))) + 0.674;
      const sAlpha = 1 / denom;
      const lBeta = 189 + 0.315 * lmax;
      const dBeta = -40.5 + 0.195 * lmax;
      return sAlpha + 0.26 * Math.exp(-Math.pow((lam - lBeta) / dBeta, 2));
    }

    function govardovskiiA2(lam, lmax) {
      const x = lmax / lam;
      const A = 62.7 + 1.834 * Math.exp((lmax - 625) / 54.2);
      const a = 0.875 + 0.0268 * Math.exp((lmax - 665) / 40.7);
      const denom = Math.exp(Math.min(700, A * (a - x)))
        + Math.exp(Math.min(700, 20.85 * (0.9101 - x)))
        + Math.exp(Math.max(-700, Math.min(700, -10.37 * (1.1123 - x)))) + 0.5343;
      const sAlpha = 1 / denom;
      const lBeta = 216.7 + 0.287 * lmax;
      const dBeta = 317 - 1.149 * lmax + 0.00124 * lmax * lmax;
      return sAlpha + 0.37 * Math.exp(-Math.pow((lam - lBeta) / dBeta, 2));
    }

    function vanDeKraatsMediaOD(lam, age) {
      const m_rl = Math.pow(400 / lam, 4);
      const m_tp = 10.68 * Math.exp(-Math.pow(0.057 * (lam - 273), 2));
      const m_ly = 2.13 * Math.exp(-Math.pow(0.029 * (lam - 370), 2));
      const m_louv = 11.95 * Math.exp(-Math.pow(0.021 * (lam - 325), 2));
      const m_lo = 1.43 * Math.exp(-Math.pow(0.008 * (lam - 325), 2));
      const a2 = age * age;
      return (0.08 + 5.5e-5 * a2) * m_rl
        + (0.25 + 1.0e-5 * a2) * m_tp
        + Math.max(0.15, 0.90 - 1.2e-4 * a2) * m_ly
        + (0.10 + 1.8e-4 * a2) * m_louv
        + (0.04 + 1.5e-4 * a2) * m_lo;
    }

    function watsonYellottPupil(lum, age) {
      const area = Math.PI * 30 * 30;
      const f = Math.max(1e-12, lum * area);
      const term = Math.pow(f / 846, 0.41);
      const dsd = 7.75 - 5.75 * term / (term + 2);
      return Math.max(1.5, Math.min(9.0, dsd + (age - 28.58) * (0.02132 - 0.009562 * dsd)));
    }

    function oilDropletT(lam, l0, bMid) {
      return Math.exp(-Math.exp(Math.max(-700, Math.min(700, -bMid * (lam - l0)))));
    }

    function mpodSpec(lam) {
      if (lam < 380 || lam > 560) return 0;
      return (Math.exp(-0.5 * Math.pow((lam - 458) / 22, 2))
        + 0.55 * Math.exp(-0.5 * Math.pow((lam - 488) / 14, 2))
        + 0.30 * Math.exp(-0.5 * Math.pow((lam - 432) / 16, 2))) / 1.15;
    }

    function mesopicWeight(lum) {
      if (lum <= 0.005) return 0;
      if (lum >= 5.0) return 1;
      return (Math.log10(lum) - Math.log10(0.005)) / (Math.log10(5.0) - Math.log10(0.005));
    }

    function vorobyevOsorioJND(q1, q2, noiseE) {
      const n = q1.length;
      if (n < 2) return 0;
      let pNum = 0, pDen = 0;
      const df = new Float64Array(n);
      const w = new Float64Array(n);
      for (let i = 0; i < n; i++) {
        df[i] = Math.log(Math.max(q1[i], 1e-6) / Math.max(q2[i], 1e-6));
        w[i] = 1 / (noiseE[i] * noiseE[i]);
        pNum += w[i] * df[i];
        pDen += w[i];
      }
      const mean = pNum / pDen;
      let ds2 = 0;
      for (let i = 0; i < n; i++) {
        const c = df[i] - mean;
        ds2 += w[i] * c * c;
      }
      return Math.sqrt(Math.max(0, ds2));
    }

    function applyCvdLms(l, m, s, mode) {
      const protan = () => [s / (m + 1e-9) < 1 ? 1.05118 * m - 0.05116 * s : 0.95131 * m + 0.04867 * s, m, s];
      const deutan = () => [l, s / (l + 1e-9) < 1 ? 0.95131 * l + 0.04867 * s : 1.05118 * l - 0.05116 * s, s];
      const tritan = () => [l, m, m / (l + 1e-9) < 1 ? -0.86745 * l + 1.86727 * m : -0.39591 * l + 0.80111 * m];
      if (mode === "protanopia") return protan();
      if (mode === "deuteranopia") return deutan();
      if (mode === "tritanopia") return tritan();
      if (mode === "deuteranomaly") {
        const d = deutan();
        return [0.5 * (l + d[0]), 0.5 * (m + d[1]), 0.5 * (s + d[2])];
      }
      return [l, m, s];
    }

    function lmsToSrgb(l, m, s) {
      const r = Math.max(0, Math.min(1, 3.0632 * l - 2.3933 * m + 0.3301 * s));
      const g = Math.max(0, Math.min(1, -0.9692 * l + 1.8760 * m + 0.0932 * s));
      const b = Math.max(0, Math.min(1, 0.0556 * l - 0.2040 * m + 1.1484 * s));
      const enc = (c) => Math.round(255 * (c <= 0.0031308 ? 12.92 * c : 1.055 * Math.pow(c, 1 / 2.4) - 0.055));
      return [enc(r), enc(g), enc(b)];
    }

    function infernoRgb(t) {
      const x = Math.max(0, Math.min(1, t));
      const stops = [[0, 5, 5, 20], [0.25, 87, 15, 110], [0.5, 187, 55, 84], [0.75, 249, 142, 9], [1, 252, 255, 164]];
      for (let i = 0; i < 4; i++) {
        if (x >= stops[i][0] && x <= stops[i + 1][0]) {
          const u = (x - stops[i][0]) / (stops[i + 1][0] - stops[i][0]);
          return [
            Math.round(stops[i][1] + u * (stops[i + 1][1] - stops[i][1])),
            Math.round(stops[i][2] + u * (stops[i + 1][2] - stops[i][2])),
            Math.round(stops[i][3] + u * (stops[i + 1][3] - stops[i][3]))
          ];
        }
      }
      return [252, 255, 164];
    }

    // Build effective sensitivity matrix [channels][24 bands] for a species
    function buildSpeciesCurves(sp, ageYears) {
      const isHuman = sp.species_id === "homo_sapiens";
      const isA2 = sp.photoreceptors.chromophore === "A2" || sp.photoreceptors.chromophore === "A1_A2_mix";
      const hasTapetum = sp.pre_receptor_filters.has_tapetum_lucidum;
      const hasOil = sp.pre_receptor_filters.has_oil_droplets;
      const hasIntra = sp.pre_receptor_filters.has_intrarhabdomal_filters;
      const uvTx = sp.pre_receptor_filters.media_uv_transmitting;
      const cut50 = sp.pre_receptor_filters.media_cutoff_50_nm || (uvTx ? 315 : 405);
      const mpod0 = sp.pre_receptor_filters.has_macular_pigment ? (sp.pre_receptor_filters.mpod_peak_460 || 0.35) : 0;

      return sp.photoreceptors.classes.map((cls) => {
        const isRod = cls.type.toLowerCase().includes("rod");
        const od = cls.axial_od || 0.35;
        const lmax = cls.lambda_max_nm;
        const weights = new Float64Array(BANDS.length);
        for (let b = 0; b < BANDS.length; b++) {
          const lam = BANDS[b];
          const tMedia = isHuman
            ? Math.pow(10, -vanDeKraatsMediaOD(lam, ageYears))
            : 1 / (1 + Math.exp(-(lam - cut50) / 9));
          const tMpod = mpod0 > 0 ? Math.pow(10, -mpod0 * 0.65 * mpodSpec(lam)) : 1;
          let tOil = 1;
          if (hasOil && !isRod) {
            if (lmax >= 550) tOil = oilDropletT(lam, 580, 0.08);
            else if (lmax >= 490) tOil = oilDropletT(lam, 515, 0.08);
            else if (lmax >= 430) tOil = oilDropletT(lam, 435, 0.08);
          }
          let tIntra = 1;
          if (hasIntra) {
            const sig = 26 / 2.355;
            tIntra = Math.exp(-0.5 * Math.pow((lam - lmax) / sig, 2));
          }
          const s = isA2 ? govardovskiiA2(lam, lmax) : govardovskiiA1(lam, lmax);
          const passes = hasTapetum ? 2 : 1;
          const abs = 1 - Math.pow(10, -passes * od * s);
          weights[b] = tMedia * tMpod * tOil * tIntra * abs * DLAM;
        }
        return { name: cls.name, isRod, lmax, weights };
      });
    }

    // D65 relative photon radiance per band
    const D65_PHOTONS = BANDS.map((lam) => {
      const lm = lam * 1e-9;
      const bb = (1 / Math.pow(lm, 5)) / (Math.exp(1.4388e-2 / (lm * 6500)) - 1);
      const ozone = 1 / (1 + Math.exp(-(lam - 305) / 6));
      return bb * ozone * lam;
    });
    const d65Max = Math.max(...D65_PHOTONS);
    for (let i = 0; i < D65_PHOTONS.length; i++) D65_PHOTONS[i] /= d65Max;

    const sigm = (l, c, w) => 1 / (1 + Math.exp(-(l - c) / w));
    const gauss = (l, m, s) => Math.exp(-0.5 * Math.pow((l - m) / s, 2));

    // Evaluate analytical 24-band scene [photon_bands, dolp, aop_rad, docp] at normalized (u, v) in [-1, 1]
    function sampleScene(sceneId, u, v) {
      const bands = new Float64Array(BANDS.length);
      let dolp = 0, aop = 0, docp = 0;
      const r = Math.hypot(u, v);

      if (sceneId === "uv_flower") {
        const ang = Math.atan2(v, u);
        const petalR = 0.72 + 0.14 * Math.cos(8 * ang);
        for (let b = 0; b < BANDS.length; b++) {
          const l = BANDS[b];
          let refl = 0.06 + 0.08 * gauss(l, 545, 32); // foliage background
          if (r < petalR) {
            const yellow = 0.04 + 0.74 * sigm(l, 505, 12);
            const uvOuter = r > 0.34 ? 0.65 * gauss(l, 350, 26) : 0.0;
            refl = Math.min(0.95, yellow + uvOuter);
          }
          bands[b] = D65_PHOTONS[b] * refl;
        }
      } else if (sceneId === "macbeth") {
        const col = Math.floor((u + 1) * 3);
        const row = Math.floor((v + 1) * 2);
        const inGap = Math.abs(((u + 1) * 3) % 1 - 0.5) > 0.43 || Math.abs(((v + 1) * 2) % 1 - 0.5) > 0.43;
        const idx = Math.max(0, Math.min(23, row * 6 + col));
        for (let b = 0; b < BANDS.length; b++) {
          const l = BANDS[b];
          let refl = 0.04;
          if (!inGap) {
            if (idx >= 18) refl = [0.90, 0.59, 0.36, 0.19, 0.09, 0.03][idx - 18];
            else {
              const peak = 370 + (idx % 6) * 52;
              const width = 34 + (row * 10);
              refl = 0.05 + 0.72 * gauss(l, peak, width) + (idx % 3 === 0 ? 0.25 * sigm(l, 620, 22) : 0);
            }
          }
          bands[b] = D65_PHOTONS[b] * Math.min(0.95, refl);
        }
      } else if (sceneId === "glare") {
        if (v < 0) {
          // Rayleigh sky above horizon (v < 0 is top of canvas)
          const sunU = -0.45, sunV = -0.62;
          const distSun = Math.hypot(u - sunU, v - sunV);
          const gamma = Math.min(Math.PI, distSun * 1.4);
          dolp = 0.80 * Math.pow(Math.sin(gamma), 2) / (1 + Math.pow(Math.cos(gamma), 2));
          aop = Math.atan2(v - sunV, u - sunU) + Math.PI / 2;
          const sunCore = Math.exp(-distSun * distSun * 55) * 4.5;
          for (let b = 0; b < BANDS.length; b++) {
            const l = BANDS[b];
            const skyBlue = 0.30 * Math.pow(520 / l, 2.2);
            bands[b] = D65_PHOTONS[b] * (skyBlue + sunCore);
          }
        } else {
          // Water plane below horizon with Brewster glare band around v ~ 0.45
          const brew = Math.exp(-Math.pow((v - 0.45) / 0.28, 2));
          dolp = 0.25 + 0.75 * brew;
          aop = 0.0; // horizontal glare
          for (let b = 0; b < BANDS.length; b++) {
            const l = BANDS[b];
            const waterBody = 0.06 * gauss(l, 485, 65);
            const glareSpec = 0.55 * brew * (0.6 + 0.4 * Math.exp(-Math.pow(u + 0.45, 2) * 3));
            bands[b] = D65_PHOTONS[b] * (waterBody + glareSpec);
          }
        }
      } else if (sceneId === "mantis") {
        // Underwater Jerlov Oceanic I filtering at 4 m depth + 3 cuticle patches (RCP, LCP, Unpolarized)
        const dLeft = Math.hypot(u + 0.52, v);
        const dMid = Math.hypot(u, v);
        const dRight = Math.hypot(u - 0.52, v);
        let patch = 0;
        if (dLeft < 0.26) { patch = 1; docp = +0.92; }
        else if (dMid < 0.26) { patch = 2; docp = -0.92; }
        else if (dRight < 0.26) { patch = 3; docp = 0.0; }
        else { dolp = 0.35; aop = 0.0; }
        for (let b = 0; b < BANDS.length; b++) {
          const l = BANDS[b];
          const kd = l < 520 ? 0.03 : 0.04 + 0.45 * Math.pow((l - 520) / 180, 2);
          const waterT = Math.exp(-kd * 4.0);
          const refl = patch > 0 ? (0.08 + 0.65 * gauss(l, 515, 60)) : (0.14 * gauss(l, 480, 70));
          bands[b] = D65_PHOTONS[b] * waterT * refl;
        }
      } else {
        // Siemens star acuity calibration target
        const ang = Math.atan2(v, u);
        const spoke = Math.cos(18 * ang) >= 0 ? 0.92 : 0.04;
        const refl = r < 0.88 ? spoke : 0.12;
        for (let b = 0; b < BANDS.length; b++) bands[b] = D65_PHOTONS[b] * refl;
      }
      return { bands, dolp, aop, docp };
    }

    // Separable Gaussian-ish blur for acuity & CIE glare
    function blurRgbBuffer(buf, w, h, radius) {
      const r = Math.min(18, Math.max(0, Math.round(radius)));
      if (r === 0) return buf;
      const tmp = new Float32Array(buf.length);
      const out = new Float32Array(buf.length);
      const inv = 1 / (2 * r + 1);
      for (let y = 0; y < h; y++) {
        for (let x = 0; x < w; x++) {
          let c0 = 0, c1 = 0, c2 = 0;
          for (let d = -r; d <= r; d++) {
            const xx = Math.max(0, Math.min(w - 1, x + d));
            const i = (y * w + xx) * 3;
            c0 += buf[i]; c1 += buf[i + 1]; c2 += buf[i + 2];
          }
          const o = (y * w + x) * 3;
          tmp[o] = c0 * inv; tmp[o + 1] = c1 * inv; tmp[o + 2] = c2 * inv;
        }
      }
      for (let y = 0; y < h; y++) {
        for (let x = 0; x < w; x++) {
          let c0 = 0, c1 = 0, c2 = 0;
          for (let d = -r; d <= r; d++) {
            const yy = Math.max(0, Math.min(h - 1, y + d));
            const i = (yy * w + x) * 3;
            c0 += tmp[i]; c1 += tmp[i + 1]; c2 += tmp[i + 2];
          }
          const o = (y * w + x) * 3;
          out[o] = c0 * inv; out[o + 1] = c1 * inv; out[o + 2] = c2 * inv;
        }
      }
      return out;
    }

    let lastStage1Export = null;

    function renderPane(canvas, sp, sceneId, viewMode, opts) {
      const ctx = canvas.getContext("2d");
      const W = canvas.width, H = canvas.height;
      const curves = buildSpeciesCurves(sp, opts.age);
      const isHuman = sp.species_id === "homo_sapiens";
      const colorCurves = curves.filter((c) => !c.isRod);
      const activeCurves = colorCurves.length > 0 ? colorCurves : curves;
      const rodCurve = curves.find((c) => c.isRod);

      // Compute white-balance D65 reference catch per channel (von Kries adaptation)
      const wbRef = activeCurves.map((c) => {
        let sum = 0;
        for (let b = 0; b < BANDS.length; b++) sum += D65_PHOTONS[b] * c.weights[b];
        return Math.max(sum, 1e-6);
      });
      // For human age comparison, anchor white balance to young age-25 reference so aged yellowing is visible!
      const humanYoungCurves = isHuman ? buildSpeciesCurves(sp, 25) : null;
      const humanYoungWb = isHuman
        ? humanYoungCurves.filter((c) => !c.isRod).map((c) => {
            let s = 0; for (let b = 0; b < BANDS.length; b++) s += D65_PHOTONS[b] * c.weights[b];
            return Math.max(s, 1e-6);
          })
        : null;

      // Center reference catches for Vorobyev-Osorio RNL JND
      const centerSample = sampleScene(sceneId, 0, 0);
      const qCenter = activeCurves.map((c) => {
        let s = 0; for (let b = 0; b < BANDS.length; b++) s += centerSample.bands[b] * c.weights[b];
        return Math.max(s, 1e-6);
      });
      const noiseE = activeCurves.map((_, i) => i === 0 ? 0.08 : 0.05);

      const linRgb = new Float32Array(W * H * 3);
      const mesM = mesopicWeight(opts.lum);
      const polVision = sp.photoreceptors.polarization_vision;
      let jndSum = 0;
      const sampleExport = [];

      for (let py = 0; py < H; py++) {
        const v = (py + 0.5) / H * 2 - 1;
        for (let px = 0; px < W; px++) {
          const u = (px + 0.5) / W * 2 - 1;
          const sc = sampleScene(sceneId, u, v);
          const catches = activeCurves.map((c) => {
            let s = 0;
            for (let b = 0; b < BANDS.length; b++) s += sc.bands[b] * c.weights[b];
            return s;
          });
          const jnd = vorobyevOsorioJND(catches, qCenter, noiseE);
          jndSum += jnd;

          if (py % 20 === 10 && px % 20 === 10) {
            sampleExport.push({ px, py, catches: catches.map((x) => +x.toPrecision(5)), jnd: +jnd.toFixed(3), dolp: +sc.dolp.toFixed(3), docp: +sc.docp.toFixed(3) });
          }

          let r = 0, g = 0, b = 0;
          if (viewMode === "jnd") {
            const rgb = infernoRgb(jnd / 18.0);
            r = rgb[0] / 255; g = rgb[1] / 255; b = rgb[2] / 255;
          } else if (viewMode === "polarization") {
            if (polVision === "linear_and_circular" && Math.abs(sc.docp) > 0.05) {
              if (sc.docp > 0) { r = 0.08; g = 0.65 + 0.3 * sc.docp; b = 0.95; }
              else { r = 0.95; g = 0.35 + 0.2 * (-sc.docp); b = 0.08; }
            } else if (polVision !== "none" || isHuman) {
              const d = sc.dolp;
              const h = ((sc.aop / Math.PI) + 1) % 1;
              r = d * (0.5 + 0.5 * Math.cos(6.283 * h));
              g = d * (0.5 + 0.5 * Math.cos(6.283 * (h - 0.33)));
              b = d * (0.5 + 0.5 * Math.cos(6.283 * (h - 0.66)));
              if (polVision === "none") { r *= 0.25; g *= 0.25; b *= 0.25; }
            }
          } else if (isHuman) {
            // Human LMS (S=0, M=1, L=2) -> CVD -> HPE^-1 sRGB + Purkinje rod blend
            const sN = catches[0] / humanYoungWb[0];
            const mN = catches[1] / humanYoungWb[1];
            const lN = catches[2] / humanYoungWb[2];
            const [lc, mc, scC] = applyCvdLms(lN, mN, sN, opts.cvd);
            let rodVal = 0;
            if (rodCurve) {
              let rCatch = 0, rWb = 0;
              for (let k = 0; k < BANDS.length; k++) {
                rCatch += sc.bands[k] * rodCurve.weights[k];
                rWb += D65_PHOTONS[k] * rodCurve.weights[k];
              }
              rodVal = rCatch / Math.max(rWb, 1e-6);
            }
            const lMix = mesM * lc + (1 - mesM) * rodVal * 0.85;
            const mMix = mesM * mc + (1 - mesM) * rodVal * 0.95;
            const sMix = mesM * scC + (1 - mesM) * rodVal * 1.15;
            const [sr, sg, sb] = lmsToSrgb(lMix, mMix, sMix);
            r = sr / 255; g = sg / 255; b = sb / 255;
          } else {
            // Comparative species Stage 2 UV-false-color / dichromat / polarization-boosted projection
            const norm = catches.map((c, i) => Math.min(1.4, c / wbRef[i]));
            let rA = 0, gA = 0, bA = 0, rW = 0, gW = 0, bW = 0;
            for (let i = 0; i < activeCurves.length; i++) {
              const lam = activeCurves[i].lmax;
              let wr, wg, wb;
              if (lam < 405) { wr = 0.85; wg = 0.05; wb = 1.00; }
              else if (lam < 490) { wr = 0.05; wg = 0.35; wb = 1.00; }
              else if (lam < 555) { wr = 0.12; wg = 1.00; wb = 0.22; }
              else { wr = 1.00; wg = 0.35; wb = 0.05; }
              rA += norm[i] * wr; gA += norm[i] * wg; bA += norm[i] * wb;
              rW += wr; gW += wg; bW += wb;
            }
            r = rW > 0 ? rA / rW : 0;
            g = gW > 0 ? gA / gW : 0;
            b = bW > 0 ? bA / bW : 0;
            if (activeCurves.length === 1) {
              const mono = norm[0];
              r = mono; g = mono; b = mono;
            }
            // Subtle circular polarization edge highlight for mantis shrimp in perceptual mode
            if (polVision === "linear_and_circular" && Math.abs(sc.docp) > 0.2) {
              if (sc.docp > 0) { b = Math.min(1, b + 0.45); g = Math.min(1, g + 0.25); }
              else { r = Math.min(1, r + 0.45); }
            }
          }
          const idx = (py * W + px) * 3;
          linRgb[idx] = Math.max(0, Math.min(1, r));
          linRgb[idx + 1] = Math.max(0, Math.min(1, g));
          linRgb[idx + 2] = Math.max(0, Math.min(1, b));
        }
      }

      // Apply species acuity blur (AcuityView-style spatial cutoff proportional to 1 / peak_acuity_cpd)
      const acuity = Math.max(0.05, sp.optical_system.peak_acuity_cpd);
      const blurRadius = acuity >= 50 ? 0 : Math.min(14, Math.round(14 / Math.sqrt(acuity)));
      let processed = blurRgbBuffer(linRgb, W, H, blurRadius);

      // Apply CIE 146:2002 wide-angle disability glare for human reference
      if (isHuman && viewMode === "perceptual") {
        const glareScale = 0.03 * ((1 + Math.pow(opts.age / 62.5, 4)) / (1 + Math.pow(25 / 62.5, 4))) * opts.cataract;
        const gFrac = Math.min(0.68, glareScale);
        const wide = blurRgbBuffer(processed, W, H, 12);
        for (let i = 0; i < processed.length; i++) {
          processed[i] = (1 - gFrac) * processed[i] + gFrac * wide[i];
        }
      }

      const imgData = ctx.createImageData(W, H);
      for (let i = 0; i < W * H; i++) {
        imgData.data[i * 4] = Math.round(Math.max(0, Math.min(1, processed[i * 3])) * 255);
        imgData.data[i * 4 + 1] = Math.round(Math.max(0, Math.min(1, processed[i * 3 + 1])) * 255);
        imgData.data[i * 4 + 2] = Math.round(Math.max(0, Math.min(1, processed[i * 3 + 2])) * 255);
        imgData.data[i * 4 + 3] = 255;
      }
      ctx.putImageData(imgData, 0, 0);

      return { meanJnd: jndSum / (W * H), curves, sampleExport };
    }

    function drawSpectraChart(sp, ageYears) {
      const canvas = document.getElementById("spectraCanvas");
      const ctx = canvas.getContext("2d");
      const W = canvas.width, H = canvas.height;
      const styles = getComputedStyle(document.documentElement);
      const fg = styles.getPropertyValue("--foreground").trim() || "#111827";
      const muted = styles.getPropertyValue("--muted-foreground").trim() || "#6b7280";
      const border = styles.getPropertyValue("--border").trim() || "#d1d5db";
      const card = styles.getPropertyValue("--card").trim() || "#ffffff";

      ctx.fillStyle = card;
      ctx.fillRect(0, 0, W, H);

      const padL = 44, padR = 16, padT = 18, padB = 30;
      const plotW = W - padL - padR;
      const plotH = H - padT - padB;

      // Shaded UV-A region (300-400 nm)
      const x400 = padL + ((400 - 300) / 450) * plotW;
      ctx.fillStyle = "rgba(139, 92, 246, 0.12)";
      ctx.fillRect(padL, padT, x400 - padL, plotH);
      ctx.fillStyle = muted;
      ctx.font = "12px monospace";
      ctx.fillText("UV-A", padL + 6, padT + 14);

      // Axes & grid
      ctx.strokeStyle = border;
      ctx.lineWidth = 1;
      ctx.strokeRect(padL, padT, plotW, plotH);
      for (let lam = 300; lam <= 750; lam += 50) {
        const x = padL + ((lam - 300) / 450) * plotW;
        ctx.beginPath(); ctx.moveTo(x, padT); ctx.lineTo(x, padT + plotH); ctx.stroke();
        ctx.fillStyle = muted;
        ctx.fillText(String(lam), x - 11, H - 10);
      }

      const curves = buildSpeciesCurves(sp, ageYears);
      let globalMax = 1e-6;
      for (const c of curves) for (const w of c.weights) globalMax = Math.max(globalMax, w);

      const palette = ["#8b5cf6", "#3b82f6", "#10b981", "#f59e0b", "#ef4444", "#ec4899", "#06b6d4", "#84cc16"];
      curves.forEach((c, idx) => {
        ctx.strokeStyle = c.isRod ? muted : palette[idx % palette.length];
        ctx.lineWidth = c.isRod ? 1.5 : 2.2;
        ctx.setLineDash(c.isRod ? [4, 4] : []);
        ctx.beginPath();
        for (let b = 0; b < BANDS.length; b++) {
          const x = padL + ((BANDS[b] - 300) / 450) * plotW;
          const y = padT + plotH - (c.weights[b] / globalMax) * (plotH - 8);
          if (b === 0) ctx.moveTo(x, y); else ctx.lineTo(x, y);
        }
        ctx.stroke();
      });
      ctx.setLineDash([]);
      ctx.fillStyle = fg;
      ctx.font = "12px sans-serif";
      ctx.fillText("Wavelength (nm)", padL + plotW / 2 - 45, H - 2);
    }

    function updateAll() {
      const spId = document.getElementById("speciesSelect").value;
      const sceneId = document.getElementById("sceneSelect").value;
      const viewMode = document.getElementById("viewModeSelect").value;
      const cvd = document.getElementById("cvdSelect").value;
      const age = parseFloat(document.getElementById("ageSlider").value);
      const logLum = parseFloat(document.getElementById("lumSlider").value);
      const lum = Math.pow(10, logLum);
      const cataract = parseFloat(document.getElementById("catSlider").value);

      document.getElementById("ageReadout").textContent = `${age} yr`;
      document.getElementById("lumReadout").textContent = lum < 1 ? `${lum.toFixed(3)} cd/m²` : `${Math.round(lum)} cd/m²`;
      document.getElementById("catReadout").textContent = `${cataract.toFixed(1)}×`;

      const human = SPECIES_CATALOG.find((s) => s.species_id === "homo_sapiens");
      const target = SPECIES_CATALOG.find((s) => s.species_id === spId) || human;
      const pupilD = watsonYellottPupil(lum, age);

      document.getElementById("humanLabel").textContent = `Age ${age}, ${cvd}`;
      document.getElementById("humanPupilBadge").textContent = `D = ${pupilD.toFixed(2)} mm`;
      document.getElementById("targetTitle").textContent = `${target.common_name} (${target.scientific_name})`;
      document.getElementById("targetSub").textContent =
        `${target.optical_system.architecture.replace(/_/g, " ")} · ${target.optical_system.peak_acuity_cpd} cpd · ${target.photoreceptors.color_channels} ch (${target.photoreceptors.chromophore})`;

      const hRes = renderPane(document.getElementById("humanCanvas"), human, sceneId, viewMode, { age, lum, cataract, cvd });
      const tRes = renderPane(document.getElementById("targetCanvas"), target, sceneId, viewMode, { age, lum, cataract: 1, cvd: "normal" });

      document.getElementById("targetJndBadge").textContent = `Mean ${tRes.meanJnd.toFixed(1)} JND`;
      document.getElementById("humanLegend").textContent = viewMode === "perceptual"
        ? `Stage 2 sRGB (LMS -> ${cvd} -> HPE^-1) · Mesopic m = ${mesopicWeight(lum).toFixed(2)}`
        : viewMode === "jnd"
          ? `Stage 2 Vorobyev–Osorio RNL JND heatmap (mean ${hRes.meanJnd.toFixed(1)} JND vs center)`
          : `Stage 2 Polarization overlay (humans have no rhabdomeric polarization vision)`;

      document.getElementById("targetLegend").textContent = viewMode === "perceptual"
        ? `Stage 2 Pedagogical Projection: UV(<405nm)->Magenta, Short->Blue, Mid->Green, Long->Red · Not literal qualia`
        : viewMode === "jnd"
          ? `Stage 2 Vorobyev–Osorio RNL JND heatmap across ${target.photoreceptors.color_channels} color channels`
          : `Stage 2 Stokes Polarization (${target.photoreceptors.polarization_vision.replace(/_/g, " ")})`;

      const tel = [
        ["Taxonomic Group", target.taxonomic_group],
        ["Land & Nilsson Type", `Type ${target.optical_system.land_nilsson_type}`],
        ["Spectral Range", `${target.optical_system.spectral_range_nm[0]}–${target.optical_system.spectral_range_nm[1]} nm`],
        ["Pupil Shape", target.pupil.shape.replace(/_/g, " ")],
        ["Polarization", target.photoreceptors.polarization_vision.replace(/_/g, " ")],
        ["CFF (Photopic)", `${target.temporal_and_adaptation.cff_photopic_hz} Hz`],
        ["Oil Droplets", target.pre_receptor_filters.has_oil_droplets ? "Yes (Carotenoid)" : "No"],
        ["Tapetum Lucidum", target.pre_receptor_filters.has_tapetum_lucidum ? "Yes (2-pass)" : "No"]
      ];
      document.getElementById("telemetryList").innerHTML = tel
        .map(([k, v]) => `<div><dt class="text-[var(--muted-foreground)]">${k}</dt><dd class="font-medium capitalize">${v}</dd></div>`)
        .join("");
      document.getElementById("speciesNotes").textContent =
        target.optical_system.notes || target.retinal_topography.notes || `References: ${target.references.join(", ")}`;

      drawSpectraChart(target, age);
      lastStage1Export = {
        stage: "stage1_raw_biological_tensor_sample",
        species_id: target.species_id,
        scene: sceneId,
        age_years: age,
        adapting_luminance_cd_m2: lum,
        mean_jnd_vs_center: +tRes.meanJnd.toFixed(4),
        channels: target.photoreceptors.classes.map((c) => ({ name: c.name, lambda_max_nm: c.lambda_max_nm })),
        sampled_pixels: tRes.sampleExport
      };
    }

    // Populate 24-species selector
    const sel = document.getElementById("speciesSelect");
    SPECIES_CATALOG.forEach((sp) => {
      const opt = document.createElement("option");
      opt.value = sp.species_id;
      opt.textContent = `${sp.common_name} — ${sp.photoreceptors.color_channels} ch, ${sp.optical_system.peak_acuity_cpd} cpd`;
      if (sp.species_id === "apis_mellifera") opt.selected = true;
      sel.appendChild(opt);
    });

    ["speciesSelect", "sceneSelect", "viewModeSelect", "cvdSelect", "ageSlider", "lumSlider", "catSlider"]
      .forEach((id) => document.getElementById(id).addEventListener("input", updateAll));

    document.getElementById("exportStage1Btn").addEventListener("click", () => {
      if (!lastStage1Export) return;
      const blob = new Blob([JSON.stringify(lastStage1Export, null, 2)], { type: "application/json" });
      const url = URL.createObjectURL(blob);
      const a = document.createElement("a");
      a.href = url;
      a.download = `${lastStage1Export.species_id}_${lastStage1Export.scene}_stage1.json`;
      a.click();
      URL.revokeObjectURL(url);
    });

    window.addEventListener("themechange", updateAll);
    updateAll();
  </script>
</body>
</html>
"##;

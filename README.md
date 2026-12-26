# Biological Vision Compendium & Rendering System

A scientifically legitimate, species-agnostic **Biological Vision Rendering Engine** (9-crate Rust workspace + WGSL compute shaders + Python 3.12 bindings + 24-species interactive HTML5 workbench) paired with its complete citation-backed **Biological Vision Compendium** documenting how **human eyes** and **diverse animal eyes** function optically, biochemically, neurally, and oculomotorly.

Instead of RGB pinhole cameras with artistic post-processing, every render traces **spectral photon flux** (`300–750 nm`) and **4-component Stokes–Mueller polarization vectors** through real biological optics onto non-uniform photoreceptor mosaics and dynamical retinal encoders — strictly separating **Stage 1 raw scientific tensors** (`.npy`/`.bioframe.json`) from **Stage 2 labeled human-viewable projections**.

---

## Visual Comparison: Standard RGB Pinhole vs. Biological Vision Engine

Every comparison strip below is rendered directly by our Rust engine (`bio-eye viz-3d` & `bio-eye viz-samples`) on identical 3D physical scenes, contrasting a **conventional 3-wavelength RGB pinhole camera** (`R=610 nm, G=540 nm, B=460 nm`, zero UV, zero Stokes polarization, zero ocular media/glare/tapetum) against our **Biological Vision Engine**.

> **Stage 2 Projection Note:** Because humans cannot directly experience UV, circular polarization, or tetrachromacy, non-human and polarization panels are explicitly labeled **Stage 2 pedagogical projections** (paired with `.stage2.json` provenance legends). Quantitative analysis always uses Stage 1 `.npy` photoreceptor/JND tensors.

### Lifelike 3D Scenes (Full Biological Eye Optics: Finite Pupil DoF, Thibos LCA, Watson Foveation, Hexagonal Ommatidia, CIE 146 Glare & Mesopic Purkinje)

#### 3D Scene 1: Sunlit Wildflower Meadow — Standard RGB vs. Foveated Human Eye vs. Hexagonal Honeybee (*Apis mellifera*)
Sculpted 3D wildflower blooms with cast sun shadows, river pebbles, pine treeline, and distant hills. Standard RGB Pinhole renders everything uniformly sharp with flat yellow petals, whereas **Human 25 Foveated** focuses through a finite biological pupil on the central flower (`1.72 m`) with razor-sharp central foveal acuity, real **Watson (2014) peripheral mRGCf resolution rolloff**, Thibos chromatic LCA, and macular pigment. **Honeybee (*Apis mellifera*)** samples the world through a true **discrete hexagonal ommatidial facet lattice** (`Δφ ≈ 1.4°`) revealing glowing UV-bright outer petal halos framing dark UV-absorbing bullseye centers and high-contrast Vorobyev–Osorio RNL JND hexagonal targets.

![3D Wildflower Meadow: Standard RGB vs Human vs Honeybee](samples/3d_01_meadow_rgb_vs_human_vs_honeybee.png)

#### 3D Scene 2: Nighttime Wet Highway & HDR Headlights — Standard RGB vs. Mesopic+Glare vs. Age 75 Cataract vs. Domestic Cat
3D oncoming sedan with Planckian `3600K` HDR headlights, real 3D point-light road illumination, and a rippled rainwater puddle reflecting the car via Fresnel–Mueller optics. Compared against noiseless, glare-free Standard RGB Pinhole, **Human 25 Night+Glare** renders real **CIE 146:2002 headlight glare halos**, **CIE 191:2010 mesopic Purkinje blending** (warm photopic lit asphalt vs. cool blue-silver `498 nm` rod shadows with Warrant spatial summation and Poisson shot noise), dilated Watson–Yellott pupil + Stiles–Crawford I, and peripheral foveation. **Age 75 Cataract** exhibits a blinding amber disability glare bloom + van de Kraats lens yellowing, while **Domestic Cat (*Felis catus*)** renders nocturnal vertical-slit pupil optics, `2×` tapetum brightness lift, and blue-green dichromacy (`450 / 555 nm`).

![3D Night Highway: Standard RGB vs Human Glare vs Cataract vs Cat](samples/3d_02_night_road_rgb_vs_glare_vs_cat.png)

#### 3D Scene 3: Underwater Tropical Coral Reef (`4 m` Jerlov Oceanic I) — Standard RGB vs. Human Diver vs. Peacock Mantis Shrimp
Caustic-rippled sandy seabed, branching 3D staghorn corals, reef boulders fading with Duntley depth attenuation, and a sculpted 3D Peacock Mantis Shrimp displaying chiral circularly polarized antennal scales (`+RCP` left, `-LCP` right). **Human Diver Eye** models underwater Jerlov Oceanic I attenuation, Watson foveation, and finite-pupil DoF focused on the shrimp (`2.25 m`) while remaining blind to circular polarization; the **Mantis Shrimp hexagonal compound eye** (`Δφ ≈ 0.72°` facets + R8 quarter-wave retarder) cleanly isolates `+RCP` (cyan) and `-LCP` (amber).

![3D Underwater Coral Reef: Standard RGB vs Human Diver vs Mantis Shrimp](samples/3d_03_coral_reef_rgb_vs_diver_vs_mantis.png)

#### 3D Scene 4: Alpine Lake & Snow-Capped Mountains — Standard RGB vs. Foveated Human vs. Octopus W-Pupil Polarization (`AoLP`/`DoLP`)
Calm rippled dielectric alpine lake tracing **1-bounce 3D Fresnel–Mueller reflections** of snow-capped peaks, shoreline pines, wooden dock, and polarized Rayleigh sky. **Human 25 Foveated** focuses on the distant alpine range (`28 m`) with Watson peripheral rolloff, finite-pupil DoF, and central macular pigment, while **Octopus (*Octopus vulgaris*)** traces through its off-axis **W-shaped pupil** and orthogonal microvillar polarization analyzers to separate unpolarized dock/boulders from strongly polarized alpine skylight and lake reflections.

![3D Alpine Lake: Standard RGB vs Human vs Linear Polarization](samples/3d_04_alpine_lake_rgb_vs_human_vs_polarization.png)

---

### Optical & Spectral Calibration Plates

#### 1. UV Nectar-Guide Flower — Standard RGB vs. Human vs. Honeybee (*Apis mellifera*)
Standard RGB and human vision see a plain uniform yellow disk (human cornea/lens blocks UV `< 400 nm`), while honeybees (`344 / 436 / 544 nm` UV-Blue-Green opsins) resolve a dramatic UV-absorbing bullseye nectar guide (`> 0.85` UV contrast, high Vorobyev–Osorio RNL JND) alongside compound-eye ommatidial acceptance softness and the human physiological blind spot (`+15°` temporal VF).

![UV Flower: Standard RGB vs Human vs Honeybee](samples/01_uv_flower_rgb_vs_human_vs_honeybee.png)

#### 2. Ocular Media Aging & CIE 146:2002 Disability Glare — Standard RGB vs. Age 25 vs. Age 75 + Cataract
Anchored to the Age-25 daylight white balance on the 24-patch spectral Macbeth ColorChecker, the biological renderer captures real **van de Kraats & van Norren (2007) lens yellowing** (severe short-wavelength S-cone attenuation shifting blues/whites warm amber), macular pigment, anatomical optic-disc blind spot, and **CIE 146:2002 intraocular disability glare** (`~2.7×` age rise + cataract scatter) completely absent from standard RGB rendering.

![Ocular Aging and Glare: Standard RGB vs Age 25 vs Age 75](samples/02_aging_and_glare_rgb_vs_age25_vs_age75.png)

#### 3. Human Color Vision Deficiency (Brettel/Viénot 1997) & Avian Tetrachromacy (Zebra Finch)
Side-by-side cone-mosaic projections of normal trichromacy, Protanopia (missing L-cone), Deuteranopia (missing M-cone), and Zebra Finch (*Taeniopygia guttata*) 4-channel UV/S/M/L vision with Hart & Vorobyev (2005) carotenoid oil-droplet spectral sharpening.

![Human CVD and Zebra Finch Tetrachromacy](samples/03_human_cvd_and_avian_tetrachromat_macbeth.png)

#### 4. Polarized Rayleigh Skylight & Brewster Water Glare — Standard RGB vs. Linear Polarization
Standard RGB rendering discards polarization and sees only a flat gray-blue reflection. Full Stokes–Mueller Fresnel reflection reproduces `DoLP = 1.000` purely horizontal water glare at Brewster's angle (`53.1°`) and the orthogonal Rayleigh skylight compass (`AoLP` mapped to Hue, `DoLP` to Saturation/Value).

![Brewster Water Glare: Standard RGB vs Linear Polarization](samples/04_water_glare_rgb_vs_linear_polarization.png)

#### 5. Peacock Mantis Shrimp (*Odontodactylus scyllarus*) — Circular Polarization & 12-Bin Barcode
Three marine cuticle patches with identical visible reflectance (`RCP` left, `LCP` center, unpolarized control right) appear **completely identical** to a standard RGB pinhole camera. The mantis shrimp's R8 quarter-wave retarder + R1–7 analyzer cleanly separates `+RCP` (cyan) vs. `-LCP` (amber) (`16.2×` catch ratio), while its 12 narrow midband channels decode color via a Thoen et al. (2014) fast winner-take-all spectral barcode.

![Mantis Shrimp Circular Polarization and 12-Bin Barcode](samples/05_mantis_shrimp_rgb_vs_circular_pol_vs_barcode.png)

#### 6. Underwater Snell's Window & Total Internal Reflection Circular Polarization (Goldfish)
Looking upward through Jerlov Oceanic I marine water (`3 m` depth), the aquatic renderer captures the `48.6°` Snell's window refraction cone, depth-dependent red attenuation, Matthiessen spherical GRIN optics, and Total Internal Reflection (TIR) outside Snell's window generating nonzero circular polarization (`S3 ≠ 0`, golden outer ring).

![Underwater Snell Window and TIR Circular Polarization](samples/06_underwater_snells_window_rgb_vs_goldfish_tir.png)

---

## Quick Start (Rust Engine, CLI, Python Bindings & Workbench)

```bash
# 1. Run full scientific audit (154 Rust-vs-Python parity checks, 10 benchmarks, 15 pitfalls, WGSL/GPU parity, Python bindings)
python3 scripts/audit_benchmarks_and_pitfalls.py --release

# 2. Run Rust test suite, strict Clippy lint, and zero-warning API docs
cargo test --workspace
cargo clippy --workspace --all-targets -- -D warnings
RUSTDOCFLAGS="-D warnings" cargo doc --workspace --no-deps

# 3. Render lifelike 3D comparisons, calibration plates & the 24-species interactive HTML5 workbench
cargo run --release -p bio-cli -- viz-3d samples
cargo run --release -p bio-cli -- viz-samples samples
cargo run --release -p bio-cli -- viz-workbench

# 4. Inspect any of the 24 species or profile release throughput
cargo run --quiet -p bio-cli -- list-species
cargo run --quiet -p bio-cli -- inspect odontodactylus_scyllarus
cargo run --release --quiet -p bio-cli -- profile

# 5. Use native Rust engine from Python 3.12 (`bio_vision_rs` — zero third-party deps)
cargo build --release -p bio-py
python3 -m unittest discover -s python/tests -v
```

See [`BENCHMARK_REPORT.md`](BENCHMARK_REPORT.md) for measured release performance and validation metrics, [`DEVELOPMENT_PLAN.md`](DEVELOPMENT_PLAN.md) for the complete 8-milestone architecture, and [`crates/bio-viz/workbench/bio_vision_workbench.html`](crates/bio-viz/workbench/bio_vision_workbench.html) for the standalone 24-species interactive workbench.

---

## 1. Repository Map & How an Agent Should Consume This Compendium

| Path | Role | Primary Consumer |
| :--- | :--- | :--- |
| [`crates/bio-schema`](crates/bio-schema) | Strongly typed loaders & validators for all 24 species, 4 human schematic eyes, and retinal topography CSV | All engine crates |
| [`crates/bio-optics`](crates/bio-optics) | Photon-flux radiometry, Stokes–Mueller calculus, 4 pluggable optical front-ends (A–D), Zernike FFT PSF, CIE 146 2D glare | Optical raytracer & PSF/glare pipeline |
| [`crates/bio-retina`](crates/bio-retina) | Govardovskii A1/A2, oil droplets, non-uniform Curcio/Watson/mantis/spider mosaics, Pugh–Lamb & Clark ODEs, RGC pathways, RNL JND | Retinal sampling & neural encoding |
| [`crates/bio-scene`](crates/bio-scene) | `300–750 nm` photon radiance, Fresnel/chiral Mueller BRDFs, Rayleigh sky, 10 Jerlov water types, BVH & 7 calibration scenes | Tier 1 & Tier 2 renderers |
| [`crates/bio-render`](crates/bio-render) | Tier 2 multi-threaded (`rayon`) spectral/polarimetric MC renderer, Stage 1 `.bioframe.json`/`.npy` export, oculomotor drift/saccades | Offline scientific ground-truth rendering |
| [`crates/bio-gpu`](crates/bio-gpu) | Tier 1 real-time Naga-validated WGSL compute shaders (`4` passes) + `f32` parity & `720p` throughput engine | Real-time interactive GPU rendering |
| [`crates/bio-viz`](crates/bio-viz) | Stage 2 sRGB, Brettel/Machado CVD, UV/JND/polarization projections, zero-dep PNG export, RGB-vs-Bio comparison strips & HTML5 workbench | Visualization & comparative inspection |
| [`crates/bio-py`](crates/bio-py) & [`python/bio_vision_rs`](python/bio_vision_rs) | Panic-safe C-ABI shared library (`libbio_py`) + zero-dep Python 3.12 wrapper & `.npy` loader | Vision science / Jupyter / ML workflows |
| [`crates/bio-cli`](crates/bio-cli) | `bio-eye` CLI + automated 10-benchmark & 15-pitfall integration test suite | CLI workflows & CI verification |
| [`docs/01_physics_of_light_and_radiometry.md`](docs/01_physics_of_light_and_radiometry.md) | Spectral photon-flux radiometry, photometry pitfalls, Stokes–Mueller polarization, atmospheric & underwater radiative transfer | Scene engine, spectral path tracer, environment shaders |
| [`docs/02_human_eye_optics_and_anatomy.md`](docs/02_human_eye_optics_and_anatomy.md) | Gullstrand, Navarro, Liou–Brennan (1997), and Atchison (2006) schematic eyes, GRIN raytracing (Sharma RK4), dispersion & LCA/TCA, Zernike wavefront PSF/MTF, accommodation, Watson–Yellott pupil dynamics, van de Kraats–van Norren media aging, MPOD, CIE 146 disability glare, Stiles–Crawford effect | Optical front-end raytracer & PSF/glare shader |
| [`docs/03_photoreceptors_phototransduction_and_retina.md`](docs/03_photoreceptors_phototransduction_and_retina.md) | Govardovskii A1/A2 templates, invertebrate photoequilibrium, Beer–Lambert self-screening, Curcio (1990) & Watson (2014) topography, Poisson/dark noise, Pugh–Lamb & Clark adaptation ODEs, M/P/K/ipRGC pathways, LNP/GLM, Vorobyev–Osorio RNL JND model, eye movements | Retinal sampling mosaic, phototransduction, neural encoder |
| [`docs/04_comparative_animal_eye_architectures.md`](docs/04_comparative_animal_eye_architectures.md) | Land & Nilsson 10 eye types, universal sensitivity & resolution equations, aquatic GRIN/Matthiessen lenses, multifocal lenses & pupil ecology, tapetum, avian oil droplets, polarization vision, and extreme case studies (mantis shrimp, jumping spider, scallop, spookfish, chameleon, four-eyed fish, box jellyfish, pit viper note) | Non-human eye plugins & comparative vision simulators |
| [`docs/05_rendering_system_architecture.md`](docs/05_rendering_system_architecture.md) | End-to-end pluggable renderer blueprint: Tier 1 (real-time GPU) & Tier 2 (offline spectral/polarimetric Monte Carlo), 4 optical front-ends, retinal back-end, and strict separation of **raw neural output** vs **human-viewable reconstruction/visualization** | System architect & graphics/shader agent |
| [`docs/06_validation_benchmarks_and_pitfalls.md`](docs/06_validation_benchmarks_and_pitfalls.md) | 10 quantitative numerical acceptance tests with tolerances + Top 15 scientific pitfalls and fixes | QA, verification, and test-driven implementation |
| [`docs/07_bibliography_and_datasets.md`](docs/07_bibliography_and_datasets.md) | Categorized primary literature (~85+ peer-reviewed studies, textbooks, CIE standards, and open-source tools/datasets) | Literature grounding & further calibration |
| [`data/schemas/eye_model_schema.json`](data/schemas/eye_model_schema.json) | JSON Schema (Draft 2020-12) for declarative universal biological eye configurations | Config loader & validation layer |
| [`data/human_schematic_eyes.json`](data/human_schematic_eyes.json) | Machine-readable optical surfaces, GRIN polynomials, dispersion curves, ocular media templates, Watson (2014) constants, and pigment peaks | Human optical raytracer |
| [`data/species_visual_catalog.json`](data/species_visual_catalog.json) | Schema-compliant quantitative visual configurations for **24 diverse species** spanning all major eye types | Comparative eye renderer presets |
| [`data/human_retinal_topography.csv`](data/human_retinal_topography.csv) | Eccentricity-indexed (`0°–80°`) cone, rod, RGCf, mRGCf density, Nyquist cpd, and MPOD across all 4 principal meridians | Foveated renderer & mosaic generator |
| [`reference_models/bio_vision_kernels.py`](reference_models/bio_vision_kernels.py) | Zero-dependency Python 3.12 stdlib implementations of core optical, spectral, polarimetric, retinal, and adaptation physics | Reference math oracle / direct prototyping |
| [`reference_models/verify_compendium.py`](reference_models/verify_compendium.py) | Automated validation suite verifying JSON/CSV schemas, invariants, and published scientific benchmarks | CI / self-verification (`python3 reference_models/verify_compendium.py`) |

---

## 2. End-to-End Biological Vision Pipeline

A scientifically legitimate biological-eye rendering system maps a physical scene into photoreceptor excitations and neural outputs via nine explicit stages. Never collapse these stages into an RGB post-process unless explicitly building a calibrated **Tier 1 real-time approximation** validated against Tier 2.

```mermaid
flowchart LR
    S["1. Scene Radiance\nL_q(x, ω, λ, S)"] --> M["2. External Medium\nAir / Sky / Water\nRayleigh + Jerlov"]
    M --> P["3. Pupil & Aperture\nShape, Area, Dynamics\n(Circular / Slit / W / Ring)"]
    P --> O["4. Optical Transport\nRefractive / GRIN / Mirror\nCompound + PSF + Glare"]
    O --> F["5. Pre-Receptor Filters\nLens Aging / MPOD\nOil Droplets / Retarder"]
    F --> R["6. Photoreceptor Mosaic\nTopography, Waveguide\nStiles-Crawford, Tapetum"]
    R --> Q["7. Quantum Catch &\nPhototransduction ODEs\nPoisson + Dark Noise"]
    Q --> N["8. Retinal Circuitry\nOpponency, DoG, RNL\nLNP / GLM Spiking"]
    N --> E["9. Oculomotor & Output\nDrift/Saccades/Scan\nNeural vs Visualization"]
```

### Critical Architectural Separation
Always distinguish two distinct outputs:
1. **Stage 1 — Physically & Biologically Legitimate Sensor/Neural Output:** Spectral retinal irradiance $E_q(x, y, \lambda)$, photoreceptor isomerization counts $R^*_i(t)$, outer-segment membrane current/voltage, receptor noise-limited contrasts, and retinal ganglion cell (RGC) spike trains.
2. **Stage 2 — Human-Viewable Perceptual Visualization:** Because humans cannot directly experience UV, circular polarization, tetrachromacy, or mantis-shrimp binning, any image displayed on an RGB monitor is a **pedagogical projection** (e.g., Brettel/Machado projection for dichromats, Bayesian natural-image reconstruction from cone mosaics, JND discriminability heatmaps, or labeled false-color polarization/UV channels). **Never present false-color RGB renders as literally "what the animal subjectively sees."**

---

## 3. Mandatory Unit & Coordinate Conventions

Violating unit or coordinate conventions is the #1 source of silent scientific errors in biological rendering engines.

### 3.1 Physical Constants (SI 2019 Exact Definitions)
- Planck constant: $h = 6.62607015 \times 10^{-34}\ \text{J}\cdot\text{s}$
- Speed of light in vacuum: $c = 2.99792458 \times 10^{8}\ \text{m}\cdot\text{s}^{-1}$
- Product $hc = 1.98644586 \times 10^{-25}\ \text{J}\cdot\text{m} = 1.98644586 \times 10^{-16}\ \text{J}\cdot\text{nm}$
- Boltzmann constant: $k_B = 1.380649 \times 10^{-23}\ \text{J}\cdot\text{K}^{-1}$

### 3.2 Energy Radiance vs. Photon (Quantal) Radiance
Photoreceptors are **photon counters** (Principle of Univariance, Rushton 1972): a single absorbed photon of 450 nm and a single absorbed photon of 650 nm trigger the exact same isomerization cascade once absorbed.

$$L_q(\lambda) = L_e(\lambda) \cdot \frac{\lambda}{h c}$$

- $L_e(\lambda)$: spectral **energy** radiance $[\text{W}\cdot\text{m}^{-2}\cdot\text{sr}^{-1}\cdot\text{nm}^{-1}]$
- $L_q(\lambda)$: spectral **photon (quantal)** radiance $[\text{photons}\cdot\text{s}^{-1}\cdot\text{m}^{-2}\cdot\text{sr}^{-1}\cdot\text{nm}^{-1}]$
- $\lambda$: wavelength in **meters** (`wavelength_nm * 1e-9`)

> **Warning:** Integrating energy radiance $L_e(\lambda)$ directly against a normalized opsin absorptance template $A(\lambda)$ introduces a spurious $\lambda^{-1}$ tilt (weighting blue ~1.7× too low relative to red across 400–700 nm). Always convert radiance to **photon flux** before computing isomerizations, or multiply the energy-basis receptor sensitivity by $\lambda / \lambda_{\max}$.

### 3.3 Optical Eye Coordinate Frame
Unless noted otherwise (e.g., Watson 2014 visual-field coordinates):
- **Origin $(0, 0, 0)$:** Anterior corneal vertex.
- **`+z` axis:** Optical axis pointing posteriorly from cornea toward the retina (in millimeters for schematic eye geometry, meters for SI radiometry).
- **`+x`, `+y` axes:** Right-handed transverse plane (`y` superior, `x` right/temporal-or-nasal explicitly declared per eye).
- **Surface radius sign convention ($R$):** Matches standard optical design (Zemax / Liou & Brennan 1997 / Atchison 2006):
  - $R > 0$ when the center of curvature lies to the **right** (`+z`, toward the retina), e.g., anterior cornea $R = +7.77\ \text{mm}$, anterior lens $R = +12.40\ \text{mm}$.
  - $R < 0$ when the center of curvature lies to the **left** (`-z`, toward the cornea/object space), e.g., posterior lens $R = -8.10\ \text{mm}$, curved retina $R = -12.0\ \text{mm}$.
- **GRIN local $z$ coordinates:** In dual-gradient lens models (Liou–Brennan `Grad A`/`Grad P`, Atchison `Grad A`/`Grad B`), local $z$ resets to `0` at the anterior vertex of each gradient segment (anterior vertex for `Grad A`, internal equator plane for `Grad P`).
- **Visual field vs. Retinal eccentricity:** Because a camera-eye optical system inverts the image, the **temporal visual field** projects onto the **nasal retina**, and the **superior visual field** projects onto the **inferior retina**. All Watson (2014) density formulas are parameterized in **visual-field** coordinates (`k = 1: temporal VF`, `2: superior VF`, `3: nasal VF`, `4: inferior VF`).

### 3.4 Recommended Spectral Grid
- **Universal biological range:** `300 nm` to `750 nm`, step `Δλ = 5 nm` (91 bins) or `1 nm` (451 bins) for narrowband oil-droplet/mantis-shrimp filters.
- **Extended NIR (ocular media & water absorption):** `750 nm` to `1000 nm`.
- **Non-ocular thermal IR (separate modality, pit vipers):** `8–14 μm` bolometric organ (not focused by lens/retinal opsins).

---

## 4. Quick-Start Verification

The reference implementation and validation suite use **Python 3.12 standard library only** (zero external dependencies):

```bash
python3 /home/antigravity/biological-vision-compendium/reference_models/verify_compendium.py
```

Running this script validates:
- JSON/CSV syntax and schema conformance of all 24 species in `species_visual_catalog.json`.
- Govardovskii A1/A2 template peaks (`<= 1.0 nm` error) and Beer–Lambert self-screening.
- Liou–Brennan (1997) GRIN continuity, paraxial focus near retinal plane, and chromatic focal shift.
- Matthiessen aquatic spherical GRIN lens (`f / R ≈ 2.55`).
- Watson (2014) human RGCf density, foveal Nyquist (~60–65 cpd), and 30° nasal VF limit (~2.06 cpd).
- Watson & Yellott (2012) unified pupil diameter against published benchmarks.
- CIE 146:2002 general disability glare PSF across age and iris pigmentation.
- Stokes–Mueller mantis shrimp R8 quarter-wave retarder circular polarization discrimination.
- Vorobyev–Osorio (1998) RNL color discrimination JND invariants.
- Clark (2013) dynamical photoreceptor Weber–Fechner adaptation.

---

## 5. Companion Reference Summary

For an agent choosing *which* model tier to build:
- **Fast interactive prototype (human or animal):** Tier 1 WebGPU/GLSL pipeline — spectral texture bands (or 4–12 binned channels), precomputed per-eccentricity PSF mip/FFT kernels, CIE glare bloom, procedural foveated mosaic mask, and Naka–Rushton / Clark temporal gain control.
- **Publication-grade scientific simulator:** Tier 2 spectral + Stokes–Mueller Monte Carlo path tracer (e.g., Mitsuba 3 / PBRT-v4) feeding directly into an optical raytracer/GRIN solver or compound-eye integrator, followed by the exact biophysical pipeline documented in `03_photoreceptors_phototransduction_and_retina.md` and `05_rendering_system_architecture.md`.

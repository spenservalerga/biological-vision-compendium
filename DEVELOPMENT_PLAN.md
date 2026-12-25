# Biological Vision Rendering System — Gemini Neon Development Plan

> **Target Model & Workflow:** Google Antigravity with **Gemini Neon** (flagship reasoning model) for architecture, physics/math kernel authoring, numerical verification, and shader optimization, paired with **Gemini Helium** / **Orchestrator** for high-throughput parallel tasks (schema bindings, CLI scaffolding, batch test fixtures, UI controls).

---

## 1. System Vision & Architecture

This project implements a scientifically legitimate, species-agnostic **Biological Vision Rendering System** grounded directly in the [Biological Vision Compendium](README.md). Instead of RGB pinhole cameras with artistic post-processing, every image is produced by physically tracing **spectral photon flux** ($300\text{–}750\text{ nm}$) and **Stokes–Mueller polarization vectors** through real biological optics onto a non-uniform photoreceptor mosaic and dynamical retinal encoder.

### Dual-Tier Core Architecture

```mermaid
flowchart LR
    Scene["Spectral & Polarimetric Scene\n(300–750 nm, Stokes S0..S3)"] --> Opt["Pluggable Optical Front-End\n(bio-optics)"]
    Opt --> Filter["Pre-Retinal Filters\n(Media, MPOD, Oil Droplets, Tapetum)"]
    Filter --> Mosaic["Photoreceptor Mosaic\n(Govardovskii A1/A2, Beer–Lambert, Microvilli)"]
    Mosaic --> Adapt["Dynamical Phototransduction\n(Poisson Noise, Clark 2013 ODE)"]
    Adapt --> Retina["Retinal Pathways & Encoding\n(M/P/K/ipRGC, LNP/GLM, RNL JND)"]
    Retina --> S1["Stage 1 Output\n(Raw Neural / Quantal Tensors)"]
    Retina --> S2["Stage 2 Output\n(Human-Viewable Projections & False-Color)"]
```

| Layer | Technology Stack | Rationale |
| :--- | :--- | :--- |
| **Core Physics & Biology Engine** | Rust (`bio-schema`, `bio-optics`, `bio-retina`, `bio-scene`, `bio-render`, `bio-viz`, `bio-cli`) | Memory safety, zero-cost abstractions, deterministic `f64` reference parity, seamless compilation to native, GPU host, Python (`PyO3`), and WebAssembly (`wasm32`). |
| **Tier 1 Real-Time GPU Backend** | `wgpu` + WGSL compute & render shaders | Cross-platform Vulkan/Metal/DX12/WebGPU support; executes real-time foveated rendering, CIE glare FFT/downsample bloom, Clark adaptation, and Stokes polarization overlays at ≥60 FPS. |
| **Tier 2 Offline Spectral/Polarimetric MC** | Rust CPU (`rayon`) + optional `wgpu` path tracing | Full 4-vector Stokes–Mueller hero-wavelength Monte Carlo path tracing, Sharma RK4 GRIN raytracing (human Liou–Brennan, aquatic Matthiessen spherical lenses), Bragg mirror/compound ommatidia optics, and wave-optics Zernike FFT PSF. |
| **Research & Verification Harness** | Python 3.12 (`reference_models/`, `scripts/differential_verify.py`, future `PyO3` bindings) | Differential golden oracle guaranteeing `< 1e-6` numerical parity across every kernel and benchmark in [`docs/06_validation_benchmarks_and_pitfalls.md`](docs/06_validation_benchmarks_and_pitfalls.md). |
| **Interactive Viewer** | WebGPU / HTML5 + WASM or native `wgpu` app | Side-by-side species comparison, interactive age/accommodation/pupil/luminance controls, JND discriminability maps, and raw Stage 1 tensor export. |

---

## 2. Gemini Neon Execution Strategy

### Thinking-Level Allocation
- **Neon (`Extra` thinking):** Mathematical derivations, Sharma RK4 GRIN surface intersections, wave-optics Zernike/FFT PSF & diffraction, Stokes–Mueller Fresnel/birefringence transport, neural/phototransduction ODE stability, and numerical divergence debugging.
- **Neon (`High` thinking — default):** Core Rust crate design, WGSL shader architecture, 4 optical front-end implementations, retinal mosaics & ganglion cell pathways, and benchmark validation.
- **Neon (`Medium` / `Low`) or Orchestrator + Helium:** Schema structs, CLI subcommands, test fixture generation, species preset wiring, documentation updates, and UI boilerplate.

### Antigravity Workspace Customizations
- **Always-on Invariants Rule:** [`.agents/rules/bio-vision-invariants.md`](.agents/rules/bio-vision-invariants.md) enforces SI photon-flux units, non-RGB spectral transport, Stage 1 vs. Stage 2 output separation, and differential testing.
- **Compendium Reference Skill:** [`.agents/skills/bio-vision-reference/SKILL.md`](.agents/skills/bio-vision-reference/SKILL.md) indexes all 7 docs, 3 datasets, 24 species profiles, and exact verification commands.
- **Agent Entrypoint:** [`AGENTS.md`](AGENTS.md) documents crate boundaries, build/test commands, and parity gates.

---

## 3. Eight-Milestone Roadmap (Phases 0–7)

### Phase 0 — Foundation, Workspace & Differential Oracle *(Current Milestone)*
- **Deliverables:**
  - Git repository initialized with Antigravity customizations (`.agents/rules/`, `.agents/skills/`, `AGENTS.md`) and `DEVELOPMENT_PLAN.md`.
  - Cargo workspace with 4 starter crates:
    - `crates/bio-schema`: Strongly typed `serde` + `csv` loaders and semantic validators for all 24 species in `data/species_visual_catalog.json`, 4 schematic eyes in `data/human_schematic_eyes.json`, and 52 rows in `data/human_retinal_topography.csv`.
    - `crates/bio-optics`: Exact `f64` implementations of radiometry/photon flux, Stokes–Mueller algebra & circular analyzers, van de Kraats–van Norren (2007) media OD, macular pigment OD, CIE 146:2002 disability glare, Watson–Yellott (2012) pupil model, Stiles–Crawford I, Land & Nilsson sensitivity, Liou–Brennan (1997) conicoid + RK4 GRIN raytracer, and Matthiessen spherical aquatic GRIN raytracer.
    - `crates/bio-retina`: Exact `f64` implementations of Govardovskii (2000) A1/A2 opsin templates, Beer–Lambert self-screening, Hart & Vorobyev (2005) avian oil droplets, Watson (2014) RGCf/mRGCf density & Nyquist limits, Vorobyev–Osorio (1998) $n$-receptor RNL JND model, and Clark et al. (2013) dynamical photoreceptor adaptation ODE.
    - `crates/bio-cli`: `bio-eye` CLI (`list-species`, `inspect <species_id>`, `bench-json`).
  - `scripts/differential_verify.py`: Cross-language differential verification harness running `verify_compendium.py`, `cargo test --workspace`, and comparing Rust `bench-json` outputs against `reference_models/bio_vision_kernels.py`.
- **Exit Gate:** `cargo test --workspace` passes with 0 warnings; `python3 scripts/differential_verify.py` exits `0` with `< 1e-6` parity across all kernels.

### Phase 1 — Spectral & Polarimetric Scene Transport (`bio-scene`)
- **Deliverables:**
  - Dense spectral representation (`300–750 nm`, configurable `5 nm` or `10 nm` bins, plus hero-wavelength continuous sampling) in **photon radiance** ($\text{photons}\cdot\text{s}^{-1}\cdot\text{m}^{-2}\cdot\text{sr}^{-1}\cdot\text{nm}^{-1}$).
  - Full 4-component Stokes vector transport with Mueller BRDFs (Fresnel dielectric reflection, polarized skylight Rayleigh model, birefringent/iridescent surfaces, circularly polarized mantis shrimp cuticle).
  - Participating media: atmospheric Rayleigh scattering + underwater Jerlov water types (I–III, 1C–9C), Snell's window refraction, and Duntley contrast attenuation.
  - Analytical & BVH-accelerated test scenes: Macbeth ColorChecker (spectral reflectance), Siemens star, USAF-1951 resolution target, Ishihara/metamerism plates, polarized skylight + water glare scene, and UV nectar-guide flower scene.
- **Exit Gate:** Energy conservation within `< 0.1%`, Fresnel Brewster angle yields $\text{DoLP} = 1.000 \pm 10^{-4}$, Snell's window half-angle matches $48.6^\circ \pm 0.1^\circ$, and CIE luminous efficiency check passes without ever storing scene radiance in RGB.

### Phase 2 — Pluggable Optical Front-Ends (`bio-optics` v2)
- **Deliverables:**
  - **Front-End A (Vertebrate Camera / GRIN):** Full 3D raytracing through Gullstrand, Navarro (1985 accommodating with Hofstetter presbyopia), Liou–Brennan (1997), and Atchison (2006 toric retina) eyes; polychromatic LCA/TCA; customizable aperture shapes (circular, vertical/horizontal slit, W-shaped, stenopeic, split air/water); Stiles–Crawford pupil apodization; wave-optics Zernike wavefront & FFT PSF.
  - **Front-End B (Aquatic & Dual-Zone GRIN):** 3D Matthiessen spherical GRIN lens (teleosts, cephalopods), multifocal chromatic zones (cat/gecko/fish), and *Anableps* dual-zone aerial/aquatic optics.
  - **Front-End C (Compound Eye Array):** Apposition, neural superposition, refracting superposition, and reflecting superposition (lobster square-prism corner reflectors) via per-ommatidium directional acceptance functions ($\Delta\rho$, $\Delta\phi$, eye parameter $p$).
  - **Front-End D (Catadioptric / Exotic Optics):** Concave Bragg mirror (bay scallop *Argopecten*), hybrid tubular-mirror (brownsnout spookfish *Dolichopteryx*), and Galilean telephoto cornea + tiered retina (jumping spider *Portia*/*Hasarius*).
  - Full CIE 146:2002 wide-angle disability glare convolution kernel (age & eye pigmentation parameterized).
- **Exit Gate:** Benchmarks B1–B5 from [`docs/06_validation_benchmarks_and_pitfalls.md`](docs/06_validation_benchmarks_and_pitfalls.md) pass (Liou–Brennan `z_focus` & LCA `1.27 D`, Matthiessen `f/R ≈ 2.55`, Watson–Yellott pupil curve, CIE glare aging ratio, diffraction Airy cutoff).

### Phase 3 — Retinal Mosaic, Phototransduction & Neural Encoding (`bio-retina` v2)
- **Deliverables:**
  - Spatially non-uniform foveated/specialized photoreceptor mosaic generator:
    - Human Curcio (1990) + Watson (2014) eccentricity & meridian-accurate cone/rod/mRGCf placement (including blind spot & tritanopic foveola).
    - Comparative specializations: avian bifoveate & oil-droplet filtering, visual streak (horse/prey), midband + hemispheres (mantis shrimp 12 spectral + 4 linear/circular polarization channels), tiered depth-from-defocus retina (jumping spider).
  - Pre-receptor filtering stack: van de Kraats–van Norren (2007) aged ocular media, radial MPOD, avian oil droplets (Hart & Vorobyev 2005), intrarhabdomal filters, and tapetum lucidum double-pass backscatter.
  - Phototransduction: Poisson photon shot noise + thermal dark noise, invertebrate bistable rhodopsin/metarhodopsin photoequilibrium, Pugh–Lamb & Clark (2013) dynamical adaptation ODEs, and nocturnal spatial/temporal summation.
  - Retinal ganglion cell (RGC) pathways: M (magnocellular), P (parvocellular), K (koniocellular), ipRGC (melanopsin pupil/circadian drive), LNP/GLM spike train output, and Vorobyev–Osorio RNL JND discriminability maps.
- **Exit Gate:** Benchmarks B6–B10 pass (Govardovskii A1/A2 peaks, Watson 2014 foveal `65.4 cpd` & `30°` nasal `2.06 cpd`, Weber–Fechner adaptation slope, RNL JND chromatic threshold invariance to intensity, Purkinje shift under scotopic transition).

### Phase 4 — Tier 2 Offline Reference Path Tracer (`bio-render`)
- **Deliverables:**
  - Multi-threaded (`rayon`) spectral + polarimetric Monte Carlo renderer driven directly by any `SpeciesProfile` from `data/species_visual_catalog.json`.
  - Bidirectional optical coupling: camera rays traced backward through the selected optical front-end into `bio-scene`, accumulating per-photoreceptor quantal catches into **Stage 1 raw neural tensors** (`.npy`/`.npz`-compatible or `.bioframe` binary format with full metadata).
  - Oculomotor & temporal sequence renderer: microsaccades, ocular drift, saccadic suppression, and temporal CFF integration windows.
- **Exit Gate:** Renders physically validated reference frames for 6 flagship archetypes (Human age 25 vs 75, Domestic Cat nocturnal slit + tapetum, Honeybee UV + linear polarization, Zebra Finch tetrachromat + oil droplets, Goldfish Matthiessen underwater, Peacock Mantis Shrimp 16-channel + circular polarization) with reproducible seeds.

### Phase 5 — Tier 1 Real-Time GPU Pipeline (`wgpu` / WGSL)
- **Deliverables:**
  - WGSL compute/fragment pipeline running real-time biological vision at ≥60 FPS:
    - Multi-band spectral + Stokes G-buffer (8–16 spectral channels + `S1/S2/S3` polarization channels).
    - Eccentricity-dependent PSF / mipmap-pyramid foveation + chromatic aberration + real-time CIE 146:2002 glare bloom.
    - Per-pixel Clark (2013) temporal adaptation state buffer + Poisson/dark shot-noise injection + mesopic rod-cone blending (Purkinje shift).
    - GPU Vorobyev–Osorio RNL JND contrast overlay and polarization false-color visualizer.
- **Exit Gate:** Tier 1 GPU frame matches Tier 2 offline reference within bounded perceptual/radiometric error (`< 2%` mean quantal catch on smooth regions, `< 0.5 JND` chromatic error) at ≥60 FPS (`1280×720`).

### Phase 6 — Stage 2 Human-Viewable Projections & Interactive Workbench (`bio-viz`)
- **Deliverables:**
  - Strict separation between **Stage 1** (scientifically exact raw quantal catches, cone/rhabdom activations, RGC firing rates, JND matrices) and **Stage 2** (clearly labeled human-viewable projections):
    - Metamer-preserving sRGB/Display-P3 projection for trichromats.
    - Dichromat (Brettel/Viénot) & anomalous trichromat (Machado) projections.
    - Non-human / >3-channel projections: UV-shifted false color, RNL JND discriminability heatmaps, HSV AoP/DoLP/DoCP polarization overlays, and split-screen "Human vs. Target Species" inspection.
  - Interactive inspector UI (WebGPU/WASM or native `wgpu`) exposing all 24 species presets plus continuous sliders for age, luminance, accommodation, pupil override, optical pathology (cataract, myopia/hyperopia, keratoconus, AMD), and Stage 1 export.
- **Exit Gate:** Interactive switching across all 24 species without crash; every Stage 2 view carries explicit gamut/channel-mapping metadata so false-color is never mistaken for ground-truth qualia.

### Phase 7 — Scientific Benchmarking, Python Bindings & Release Packaging
- **Deliverables:**
  - `PyO3` Python module (`bio_vision_rs`) enabling vision scientists to call the Rust engine directly from Jupyter/NumPy/PyTorch workflows.
  - Comprehensive automated validation suite verifying all 10 benchmarks and regression-testing all 15 pitfalls from [`docs/06_validation_benchmarks_and_pitfalls.md`](docs/06_validation_benchmarks_and_pitfalls.md).
  - Performance profiling report, reproducible benchmark scenes, and API documentation.
- **Exit Gate:** 100% pass across all 10 scientific benchmarks, full Rust–Python–GPU differential suite green, and clean `cargo clippy --workspace -- -D warnings` + `cargo test --workspace`.

---

## 4. Key Technical Risks & Mitigations

| Risk | Mitigation |
| :--- | :--- |
| **Silent RGB / photometric leakage** | Enforce compile-time newtypes (`PhotonRadiance`, `WavelengthNm`, `StokesVec`) and always-on Antigravity rule; forbid `sRGB` types inside `bio-optics` and `bio-retina`. |
| **Liou–Brennan dispersion extrapolation >700 nm** | Clamp or switch to Cauchy/Thibos dispersion beyond `700 nm` and emit validation warnings (spurious minimum at `757 nm`). |
| **RK4 GRIN boundary overshoot & step drift** | Use bisection root-finding (`28` iterations, `< 1e-10 mm`) at posterior lens / sphere exit interfaces, verified against Python oracle to `< 1e-6`. |
| **Shader `f32` precision loss vs `f64` reference** | Keep offline reference and optical geometry in `f64`; normalize wavelengths and log-domain adaptation in WGSL `f32` and validate via GPU-vs-CPU differential tests. |
| **Misinterpreting false-color Stage 2 outputs as literal animal perception** | Hard-separate Stage 1 raw biological tensors from Stage 2 visualization projections at the crate and file-format boundary. |

# Biological Vision Compendium: Scientific Foundations for Physically & Biologically Accurate Eye Rendering

An agent-ready, citation-backed technical reference, machine-readable dataset suite, and zero-dependency Python verification toolkit documenting how **human eyes** and **diverse animal eyes** function optically, biochemically, neurally, and oculomotorly.

Every formula, anatomical table, unit convention, and edge case is structured so a downstream engineering agent can build **scientifically legitimate rendering and simulation systems**—rather than superficial camera-plus-color-filter approximations.

---

## 1. Repository Map & How an Agent Should Consume This Compendium

| Path | Role | Primary Consumer |
| :--- | :--- | :--- |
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

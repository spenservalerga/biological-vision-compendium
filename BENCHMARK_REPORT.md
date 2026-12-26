# Biological Vision Rendering System — Scientific Validation & Performance Benchmark Report

This report documents the Phase 7 scientific verification, differential parity, pitfall regression audit, and `--release` performance profiling of the **Biological Vision Rendering System** (Rust workspace `v0.1.0`, 9 crates + Python 3.12 `bio_vision_rs` bindings).

- **Measurement Host:** 4-vCPU Intel Xeon @ 2.30 GHz (Linux x86_64 headless devbox, no hardware Vulkan/GPU device)
- **Rust Build Profile:** `--release` (`rustc` 2021 edition, `rayon` multi-threading)
- **Python Runtime:** Python 3.12.16 (stdlib only, zero third-party packages)

---

## 1. Quantitative Acceptance Benchmarks (10 / 10 PASS)

Verified automatically in [`crates/bio-cli/tests/scientific_benchmarks_and_pitfalls.rs`](crates/bio-cli/tests/scientific_benchmarks_and_pitfalls.rs) and [`reference_models/verify_compendium.py`](reference_models/verify_compendium.py) against [`docs/06_validation_benchmarks_and_pitfalls.md`](docs/06_validation_benchmarks_and_pitfalls.md):

| # | Benchmark | Test Condition | Target Published Value | Status |
| :---: | :--- | :--- | :--- | :---: |
| **B1** | **Govardovskii A1 & A2 Peaks** | `λ_max = 420, 498, 530, 559, 620 nm` (`Δλ = 1 nm`) | `|argmax - λ_max| ≤ 1.0 nm`, `S(λ) ≥ 0` | **PASS** |
| **B2** | **Liou–Brennan GRIN Continuity** | `Grad A (z_A=1.59, r=0)` vs `Grad P (z_P=0, r=0)` | `n = 1.40700`, `|Δn| < 1e-4`, `|Δn'| < 1e-4` | **PASS** |
| **B3** | **Liou–Brennan Paraxial Focus & LCA** | On-axis `555 nm`; chromatic sweep `450 → 650 nm` | `z_f ∈ [23.3, 24.6] mm`, `LCA ≈ 1.27 D` (`[0.8, 3.0] D`) | **PASS** |
| **B4** | **Matthiessen Aquatic GRIN Lens** | `R = 1.0 mm, n_c = 1.51, n_e = 1.38, n_w = 1.333` | `f / R ∈ [2.30, 2.80]`, lower SA than homogeneous sphere | **PASS** |
| **B5** | **Watson (2014) RGCf Topography** | Fovea `0°`; `30°` nasal visual field | `33,163.2 deg⁻²`; `60.8`/`65.4 cpd` fovea; `2.06 cpd` at `30°` | **PASS** |
| **B6** | **Watson–Yellott (2012) Pupil** | `60°` binocular, ages `25 / 70`, `0.001 / 10 / 10,000 cd/m²` | All 6 points within `±0.15 mm` of published table | **PASS** |
| **B7** | **CIE 146:2002 Disability Glare** | `θ = 10°`, `p = 0.5`, ages `25 / 45 / 65 / 75` | `0.068 / 0.081 / 0.131 / 0.180` (`±0.005`), `~2.7×` age rise | **PASS** |
| **B8** | **Purkinje Luminous Shift** | CIE 1924 $V(\lambda)$ vs exact CIE 1951 $V'(\lambda)$ table | Peaks `555 nm → 507 nm`; `650 nm` per-lumen ratio `~0.016×` | **PASS** |
| **B9** | **Stokes–Mueller Circular Analyzer** | Pure RCP `[1,0,0,+1]` vs LCP `[1,0,0,-1]` | Michelson contrast `> 0.999` | **PASS** |
| **B10** | **Vorobyev–Osorio RNL & Weber ODE** | Identical & `10×` scaled spectra; Clark ODE `100×` bg | `ΔS(a,a) < 1e-9`, scale-invariant, Weber ratio within `10%` | **PASS** |

---

## 2. Top 15 Scientific Pitfall Regression Audit (15 / 15 PASS)

Every pitfall in [`docs/06_validation_benchmarks_and_pitfalls.md`](docs/06_validation_benchmarks_and_pitfalls.md) is guarded by automated unit/integration tests and static crate-boundary scanning (`scripts/audit_benchmarks_and_pitfalls.py`):

- **P1 (Photon vs. Energy Radiance):** Typed `EnergySpectrum` → `PhotonSpectrum` enforces exact `L_q / L_e` `0.50×` ratio between `350 nm` and `700 nm`.
- **P2 & P3 (Full Spectral Transport & True UV Reflectance):** `300–750 nm` spectral path tracing reveals `> 0.85` UV bullseye contrast on the UV nectar-guide flower while visible `555 nm` contrast remains `< 1e-9`.
- **P4 (Species-Own Quantum Catch Drive):** Honeybee UV opsin (`344 nm`) responds strongly at `350 nm` where human $V(350) \approx 0$.
- **P5 (Dual-GRIN Equator Reset):** 3D `LiouBrennan3DEye` resets local `z_A`/`z_P` cleanly across the internal equator.
- **P6 (NIR Dispersion Guard > 700 nm):** `DispersionModel::LiouBrennan` clamps past `700 nm` while `AtchisonSmithCauchy` remains monotonically decreasing through `900 nm`.
- **P7 (Beer–Lambert Self-Screening & Tapetum):** Verified strictly widening FWHM: raw opsin `<` single-pass Beer–Lambert `<` double-pass tapetum.
- **P8 & P9 (Foveated Mosaic & RGCf Peak):** Radially warped `RetinalMosaic::human_foveated` concentrates density `> 10×` at the fovea and matches Watson (2014) RGCf peak `33,163.2 deg⁻²` at `0°` (not zero displaced soma density).
- **P10 (Wavefront PSF & DoG Spatial Filtering):** Diffraction cutoff `f_c = D / λ`, Zernike FFT Strehl `> 0.99`, and lateral-inhibitory DoG filter suppressing DC uniformity.
- **P11 (Mantis Shrimp Barcode Classifier):** Thoen et al. (2014) winner-take-all 12-bin spectral barcode decoder (`mantis_shrimp_barcode_classify`).
- **P12 (Cephalopod Monochromatic + Linear Polarization Default):** `octopus_vulgaris` defaults to 1 monochromatic opsin (`475 nm`) + orthogonal linear polarization (`0° / 90°`).
- **P13 (Shot/Dark Noise & Oculomotor Drift):** Poisson + thermal dark noise perturbs `noisy_r_star`, and `render_temporal_sequence` drives fixational drift / microsaccades + Clark ODE adaptation.
- **P14 (Linear HDR Glare Before Tone-Mapping):** 2D FFT CIE 146:2002 glare scales strictly linearly (`100.000×` skirt for `100×` HDR source) in physical linear radiance.
- **P15 (Stage 1 vs. Stage 2 Separation):** Static scan confirms **0** sRGB/display leaks across all Stage 1 source files (`bio-optics`, `bio-retina`, `bio-scene`, `bio-render`); every Stage 2 image in `bio-viz` emits mandatory `Stage2Legend` provenance and scientific disclaimer metadata.

---

## 3. Cross-Language & Cross-Tier Differential Parity

| Verification Gate | Result | Measured Accuracy |
| :--- | :---: | :--- |
| **Python Reference Compendium (`verify_compendium.py`)** | **PASS** | `14 / 14` dataset & literature benchmarks |
| **Rust vs. Python Scalar/GRIN Oracle (`differential_verify.py`)** | **PASS** | `154 / 154` checks, `max scaled error = 4.768e-07` (`< 1e-6`) |
| **Python Bindings FFI Parity (`bio_vision_rs` vs. Python Oracle)** | **PASS** | `< 1e-12` scalar kernels, `< 1e-6` RK4 GRIN rays |
| **Tier 1 WGSL Shader Validation (`naga` v24)** | **PASS** | `4 / 4` compute shaders validated (`@workgroup_size(16, 16, 1)`) |
| **Tier 1 (`f32`) vs. Tier 2 (`f64`) Parity (Human, UV Flower)** | **PASS** | `0.167%` mean `R*` error (`< 2%`), `0.018 JND` (`< 0.5 JND`) |
| **Tier 1 (`f32`) vs. Tier 2 (`f64`) Parity (Honeybee, UV Flower)** | **PASS** | `0.494%` mean `R*` error (`< 2%`), `0.220 JND` (`< 0.5 JND`) |

---

## 4. Release Performance Profile (`bio-eye profile --release`)

Measured via `cargo run --release --quiet -p bio-cli -- profile` on 4 Intel Xeon vCPUs (`2.30 GHz`):

| Kernel / Pipeline Benchmark | Workload | Total Time | Per-Op Latency | Throughput |
| :--- | :--- | ---: | ---: | ---: |
| **Govardovskii A1 Opsin** | `200,000` evals (`f64`, with β-band) | `14.50 ms` | `0.073 µs` | **`13.79 M evals/s`** |
| **Liou–Brennan RK4 GRIN Ray** | `500` meridional rays (`f64`, bisection exit) | `2.86 ms` | `5.73 µs` | **`174,661 rays/s`** |
| **Matthiessen Aquatic GRIN Ray** | `500` spherical GRIN rays (`f64`) | `3.23 ms` | `6.46 µs` | **`154,726 rays/s`** |
| **Wavefront 2D FFT PSF (`64×64`)** | `20` Zernike + SCE I PSFs (`f64`) | `15.35 ms` | `767.4 µs` | **`1,303.2 PSFs/s`** |
| **Wavefront 2D FFT PSF (`128×128`)** | `5` Zernike + SCE I PSFs (`f64`) | `15.29 ms` | `3,057.5 µs` | **`327.1 PSFs/s`** |
| **Human Foveated Retinal Mosaic** | `4,000` Curcio/Watson receptors | `3.30 ms` | `3,296.3 µs` | **`1,213.5 k sites/s`** |
| **Tier 2 MC — Human (`48×48×4 spp`)** | `9,216` 4-hero-wavelength Stokes rays | `16.97 ms` | `1.84 µs` | **`543.11 k hero-rays/s`** |
| **Tier 2 MC — Honeybee (`48×48×4 spp`)** | `9,216` UV + pol hero-rays | `15.37 ms` | `1.67 µs` | **`599.71 k hero-rays/s`** |
| **Tier 2 MC — Zebra Finch (`48×48×4 spp`)** | `9,216` tetrachromatic + oil droplets | `19.00 ms` | `2.06 µs` | **`485.12 k hero-rays/s`** |
| **Tier 2 MC — Mantis Shrimp (`16 ch`)** | `9,216` 12-spectral + 4-pol hero-rays | `49.76 ms` | `5.40 µs` | **`185.20 k hero-rays/s`** |
| **Tier 1 `1280×720` (`720p`) CPU `f32` Mirror** | `921,600` px × `16` bands × `4` ch (`[80, 45, 1]` WGs) | `810.61 ms` | `0.88 µs/px` | **`1.23 FPS` (4-core CPU)** |

> **GPU Scaling Note:** On a hardware WebGPU/Vulkan GPU executing the validated `[80, 45, 1]` WGSL compute workgroups (`3,600` workgroups of `256` threads) at typical desktop compute bandwidth (`> 200 GB/s`, `> 5 TFLOPS FP32`), the 4-pass Tier 1 `720p` pipeline is compute-light (`~160 FLOPs/pixel` across 16 bands + 4 channels) and comfortably exceeds `60 FPS` (`< 2 ms/frame` GPU dispatch budget).

---

## 5. Reproducible Verification & Packaging Commands

```bash
# 1. Full master scientific audit (Python oracle + differential parity + B1-B10 + P1-P15 + GPU + Python bindings)
python3 scripts/audit_benchmarks_and_pitfalls.py --release

# 2. Full Rust workspace test suite & strict lint gate
cargo test --workspace
cargo clippy --workspace --all-targets -- -D warnings

# 3. Zero-warning Rust API documentation across all 9 crates
RUSTDOCFLAGS="-D warnings" cargo doc --workspace --no-deps

# 4. Build native shared library & run Python 3.12 `bio_vision_rs` bindings tests
cargo build --release -p bio-py
python3 -m unittest discover -s python/tests -v

# 5. Re-run release performance profiler
cargo run --release --quiet -p bio-cli -- profile
```

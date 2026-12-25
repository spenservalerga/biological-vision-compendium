---
trigger: always_on
---

# Biological Vision Rendering System — Non-Negotiable Scientific Invariants

All code, shaders, tests, and data loaders in this repository MUST obey the following physical and biological invariants:

1. **Spectral Photon-Flux Radiometry Only (`300–750 nm`):**
   - Never transport scene light in RGB, sRGB, or CIE $V(\lambda)$ photometric units inside `bio-scene`, `bio-optics`, or `bio-retina`.
   - Convert spectral energy radiance/irradiance to quantal (photon) flux using exact SI 2019 constants (`h = 6.62607015e-34 J·s`, `c = 2.99792458e8 m/s`, `hc = 1.98644586e-16 J·nm`) before integrating photoreceptor catches.
   - Human luminance ($\text{cd}/\text{m}^2$) may only be computed at explicit human-specific interfaces (e.g., Watson & Yellott 2012 human pupil model or CIE 146:2002 glare scaling).

2. **Optical Coordinate & Sign Conventions:**
   - Human schematic eye geometry is in `mm`; `+z` runs from anterior corneal vertex (`z = 0`) toward the retina.
   - Conicoid sag: $z(r) = \frac{r^2 / R}{1 + \sqrt{1 - (1 + Q)(r / R)^2}}$, with $R > 0$ when the center of curvature lies toward `+z` (retina).
   - Liou & Brennan (1997) GRIN dispersion polynomial is valid strictly on `400–700 nm`; never extrapolate above `700 nm`.
   - Watson (2014) meridian names (`temporal`, `superior`, `nasal`, `inferior`) are in **visual-field coordinates** (opposite retinal hemisphere).

3. **Full Stokes–Mueller Polarization Integrity:**
   - Never collapse polarization to scalar intensity before passing through polarization-sensitive optics or microvillar/circular analyzers (e.g., mantis shrimp R8 quarter-wave retarder + R1–7 analyzer).
   - Maintain physical realizability ($S_0 \ge \sqrt{S_1^2 + S_2^2 + S_3^2}$).

4. **Strict Separation of Stage 1 vs. Stage 2 Outputs:**
   - **Stage 1 (Scientific Output):** Raw per-receptor quantal catches, phototransduction currents, ganglion firing rates, and Vorobyev–Osorio RNL JND tensors. Never apply display tone-mapping or sRGB gamuts to Stage 1 data.
   - **Stage 2 (Visualization Output):** Human-viewable projections (sRGB, false-color UV/polarization overlays, JND heatmaps) live exclusively in presentation/visualization layers and must explicitly label their channel-mapping method.

5. **Differential Verification Gate:**
   - Any numerical kernel added or modified in Rust (`crates/bio-optics`, `crates/bio-retina`) or WGSL MUST maintain `< 1e-6` agreement against the Python reference oracle [`reference_models/bio_vision_kernels.py`](../../reference_models/bio_vision_kernels.py) via `python3 scripts/differential_verify.py` (or explicitly document intentional `f32` GPU tolerances).
   - Keep `scripts/` and `reference_models/` strictly Python 3.12 standard library (no third-party pip dependencies required).

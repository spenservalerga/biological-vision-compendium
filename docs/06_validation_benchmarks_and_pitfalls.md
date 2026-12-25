# 06 — Quantitative Validation Benchmarks & Top 15 Scientific Pitfalls

Before trusting any biological-eye renderer for science, robotics, or interactive visualization, run the **10 quantitative acceptance tests** below (implemented automatically for the reference kernels in [`reference_models/verify_compendium.py`](../reference_models/verify_compendium.py)) and audit your code against the **15 classic pitfalls**.

---

## 1. Quantitative Acceptance Benchmarks

| # | Test / Subsystem | Input Condition | Target Published Value | Acceptable Tolerance | Primary Reference |
| :---: | :--- | :--- | :--- | :--- | :--- |
| **1** | **Govardovskii A1 & A2 Peaks** | `λ_max` = 420, 498, 530, 559, 620 nm (`Δλ = 1 nm`) | Peak `argmax` equals `λ_max`; normalized `S(λ) ≥ 0` | `≤ ±1.0 nm` | Govardovskii et al. (2000) |
| **2** | **Liou–Brennan GRIN Continuity** | `Grad A` at `z_A = 1.59 mm, r = 0` vs `Grad P` at `z_P = 0, r = 0` | `n = 1.40700`, `dn/dz = 0` | `|Δn| < 1e-4`, `|Δn'| < 1e-4` | Liou & Brennan (1997) |
| **3** | **Liou–Brennan Paraxial Focus & LCA** | On-axis ray at `555 nm`; chromatic sweep `450→650 nm` | Focal plane `z_f ≈ 23.95 mm` (total power `~60 D`); positive LCA (`blue` focuses shorter than `red`, `~1.3–2.3 D`) | `z_f ∈ [23.3, 24.6] mm`; `LCA > 0.8 D` | Liou & Brennan (1997); Thibos et al. (1992) |
| **4** | **Matthiessen Aquatic GRIN Lens** | `R = 1.0 mm`, `n_c = 1.51`, `n_e = 1.38`, `n_w = 1.333` | Focal ratio `f / R ≈ 2.55`; lower spherical aberration than homogeneous sphere | `f / R ∈ [2.30, 2.80]` | Matthiessen (1882); Jagger (1992) |
| **5** | **Watson (2014) RGCf Topography** | `r = 0°` fovea; `r = 30°` nasal VF | `d_gf(0) = 33,163.2 deg⁻²`; foveal single-polarity mRGCf Nyquist `60.8 cpd` (sq) / `65.4 cpd` (hex); `30°` nasal VF `2.06 cpd` (hex) | Exact peak; `±1.0 cpd` fovea; `±0.15 cpd` at `30°` | Watson (2014) |
| **6** | **Watson–Yellott (2012) Pupil** | `60°` binocular field, ages `25 / 70`, `L = 0.001 / 10 / 10,000 cd/m²` | Age 25: `7.67 / 3.91 / 2.15 mm`; Age 70: `5.40 / 3.21 / 2.19 mm` | `±0.15 mm` | Watson & Yellott (2012) |
| **7** | **CIE 146:2002 Disability Glare** | `θ = 10°`, brown eyes (`p = 0.5`), ages `25 / 45 / 65 / 75` | `0.068 / 0.081 / 0.131 / 0.180` `(cd/m²)/lx` (`~2.7×` age rise) | `±0.005 (cd/m²)/lx` | Vos & van den Berg (1999); CIE 146:2002 |
| **8** | **Purkinje Luminous Shift** | CIE $V(\lambda)$ vs CIE $V'(\lambda)$ | Photopic peak `555 nm` → Scotopic peak `507 nm`; `650 nm` rod/cone efficiency per lumen drops to `0.016×` | `±2 nm` | CIE 1924 / 1951 |
| **9** | **Stokes–Mueller Circular Analyzer** | Pure RCP `[1,0,0,+1]` vs LCP `[1,0,0,-1]` through QWP + ideal polarizer | Michelson contrast `(I_RCP - I_LCP) / (I_RCP + I_LCP) = 1.0` | `> 0.999` | Chiou et al. (2008) |
| **10** | **Vorobyev–Osorio RNL & Weber Adaptation** | Identical spectra → `ΔS`; scaled luminance `10×` → `ΔS`; Clark ODE at `1×` vs `100×` background | `ΔS(a,a) = 0`; luminance-invariant `ΔS`; incremental gain drops `~1/I_bg` | `< 1e-9`; Weber ratio within `10%` | Vorobyev & Osorio (1998); Clark et al. (2013) |

---

## 2. Top 15 Scientific Pitfalls in Biological Eye Rendering (and Fixes)

1. **Integrating energy radiance $L_e(\lambda)$ against photon-based opsin templates.**
   - *Bug:* Drops short-wavelength (UV/blue) catch by up to `~2×` relative to red!
   - *Fix:* Always convert to photon radiance $L_q(\lambda) = L_e(\lambda)\cdot \lambda/(hc)$ before dot-producting with absorptance $A(\lambda)$.

2. **Treating animal color vision as RGB channel multipliers or matrix transforms.**
   - *Bug:* Cannot represent UV (`300–400 nm`), narrow avian oil droplets, spectral metamerism differences, or mantis-shrimp 12-band responses.
   - *Fix:* Render in spectral space (`300–750 nm`, `Δλ ≤ 5 nm`) and integrate with species-specific pre-receptor + Govardovskii A1/A2 filters.

3. **Upsampling sRGB textures into UV and claiming accurate UV animal vision.**
   - *Bug:* Real petals, plumage, spider silk, and marine cuticles have UV features uncorrelated with RGB.
   - *Fix:* Use measured reflectance spectra or explicitly tag synthetic UV textures as uncalibrated.

4. **Using human photopic luminance ($V(\lambda)$, cd/m², Trolands) to drive non-human pupil or brightness.**
   - *Bug:* Over-weights yellow-green and completely ignores UV/far-red/rod sensitivity.
   - *Fix:* Drive pupil/adaptation using the species' own photoreceptor quantum catches (and melanopsin for steady-state human pupil).

5. **Forgetting to reset local `z = 0` at the internal equator in dual-GRIN lens models.**
   - *Bug:* Feeding global eye `z` into Liou–Brennan `Grad A`/`Grad P` or Atchison `Grad A`/`Grad B` explodes $n(r,z)$ and sends rays sideways!
   - *Fix:* Track `z_A ∈ [0, 1.59]` and `z_P ∈ [0, 2.43]` locally per GRIN block.

6. **Extrapolating Liou–Brennan's quadratic dispersion formula past `700 nm`.**
   - *Bug:* Turns unphysically upward beyond `757 nm` and assigns identical $\Delta n(\lambda)$ to all media (Atchison & Smith, 2005).
   - *Fix:* Use Atchison & Smith (2005) Cauchy dispersion with linear GRIN scaling for wide-band / NIR work.

7. **Omitting Beer–Lambert self-screening (using raw $S(\lambda)$ instead of $1 - 10^{-D_{\max}S(\lambda)}$).**
   - *Bug:* Spectral curves stay artificially too narrow, over-predicting color saturation and missing tapetum double-pass broadening (`m = 2`).
   - *Fix:* Apply Beer–Lambert with realistic axial optical density ($D_{\max} \approx 0.25\text{–}0.50$ for human cones; `2×` path for tapetum).

8. **Representing retinal cones on a uniform Cartesian pixel grid.**
   - *Bug:* Generates artificial Moiré aliasing and fails to reproduce eccentricity-dependent foveation.
   - *Fix:* Use radially warped hexagonal/blue-noise Voronoi mosaics (ISETBio style) following Curcio (1990) & Watson (2014).

9. **Confusing RGC cell-body density with RGC receptive-field density inside `0°–15°`.**
   - *Bug:* Histological RGC soma counts *drop to zero* at the foveola because of centrifugal Henle fiber displacement!
   - *Fix:* Always use Watson (2014) **RGCf** (receptive field) density, which puts peak density at the foveola (`33,163 deg⁻²`).

10. **Applying a naive camera Gaussian blur for animal acuity instead of CSF / Nyquist optics.**
    - *Bug:* Over-attenuates low/mid-contrast edges inconsistently or omits peripheral eccentricity falloff and diffraction cutoff.
    - *Fix:* Use exact OTF/MTF (wavefront PSF) or species-calibrated angular acceptance $\Delta\rho$ / `AcuityView` frequency cutoff + RGC DoG filtering.

11. **Simulating mantis shrimp as "12-channel ultra-vivid super-human rainbow vision."**
    - *Bug:* Directly contradicts Thoen et al. (2014, *Science*)! Mantis shrimp have **poor** fine $\Delta\lambda$ discrimination (`12–25 nm` vs human `1–2 nm`).
    - *Fix:* Model their 12 narrow channels as a **fast, scanning, binned spectral barcode classifier**, NOT a 12D continuous opponent space.

12. **Treating cephalopod W-pupils as proven color vision without caveats.**
    - *Bug:* Overstates Stubbs & Stubbs (2016) despite Gagnon et al. (2016) showing natural spectra and short-range depth ambiguity undermine it.
    - *Fix:* Default cephalopods to monochromatic + orthogonal linear polarization (`0°/90°`), keeping chromatic-defocus color vision as an explicitly labeled experimental flag.

13. **Rendering static snapshots without Poisson/dark noise or fixational eye movements.**
    - *Bug:* Produces noiseless starlight images (violating Rose–de Vries limits) and misses temporal edge-whitening from ocular drift (Rucci & Victor, 2015).
    - *Fix:* Always inject Poisson shot noise + species dark-rate $R_{\text{dark}}$, and in dynamic runs include ocular drift / microsaccades / scanning.

14. **Using non-linear sRGB tone-mapping *before* optical PSF convolution or CIE glare.**
    - *Bug:* Destroys HDR point-source energy so stars/headlights produce drastically under-weighted glare/bloom.
    - *Fix:* Perform **all** optical PSF convolution, CIE 146 glare, and photoreceptor integration in **linear physical radiance** (`float32`), applying adaptation/display mapping strictly at the end.

15. **Confusing Stage 2 false-color visualizations with subjective animal qualia.**
    - *Bug:* Labeling a UV-to-pink RGB map "what a bee literally sees."
    - *Fix:* Always separate Stage 1 quantitative neural tensors from Stage 2 labeled perceptual projections / RNL JND maps.

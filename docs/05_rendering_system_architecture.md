# 05 — Universal Biological Eye Rendering System Architecture

This blueprint translates the physics and biology compiled in Documents `01–04` into an actionable software architecture for another agent building a **scientifically legitimate biological-eye rendering system**.

---

## 1. Two-Tier Compute Architecture

No single algorithm satisfies both 60+ fps VR/robotics and exact wave-optical/polarimetric research. Implement **one unified data model** ([`data/schemas/eye_model_schema.json`](../data/schemas/eye_model_schema.json)) feeding two interchangeable execution tiers:

| Capability | **Tier 1 — Real-Time GPU Pipeline** (WebGPU / GLSL / CUDA) | **Tier 2 — Offline Scientific Simulator** (Mitsuba 3 / PBRT-v4 / Python / C++) |
| :--- | :--- | :--- |
| **Target Frame Rate** | `30–120 fps` interactive | Seconds to minutes per frame |
| **Spectral Transport** | `4–12` pre-projected receptor bands or `16–32` compact spectral bins | Hero-wavelength spectral MC (`300–750 nm`, `Δλ = 1–5 nm`, Wilkie et al. 2014) |
| **Polarization** | Optional packed Stokes texture `(I, Q, U, V)` per view/band | Full `4×4` Mueller path tracing across Fresnel, Rayleigh sky & underwater scattering |
| **Optical Front-End** | Multi-layer screen-space / tiled PSF convolution + thin-lens/slit bokeh + CIE glare bloom | Exact conicoid + Sharma RK4 GRIN raytracer, wavefront FFT PSF, ommatidial/mirror integrator |
| **Mosaic & Neural** | Procedural blue-noise foveation warp + GPU Clark/Naka–Rushton temporal buffer + DoG shader | Explicit Voronoi photoreceptor mosaic + Poisson/dark noise + LNP/GLM spiking RGCs |
| **Best Use Cases** | Interactive simulators, games, VR, educational demos, RL vision agents | Vision science, visual ecology, ophthalmic lens design, Tier 1 ground-truth calibration |

---

## 2. End-to-End Modular Pipeline Specification

```mermaid
flowchart TD
    CFG["EyeConfig JSON\n(validated against eye_model_schema.json)"] --> OPT
    CFG --> PRE
    CFG --> RET
    CFG --> VIS

    SCN["3D Spectral + Polarimetric Scene\nL_e(x, ω, λ, S) + Environment"] --> MED["Medium Transport\nAtmosphere / Rayleigh Sky\nOR Jerlov Underwater Volume"]
    MED --> OPT["Pluggable Optical Front-End\nA: Conicoid + GRIN Raytracer\nB: Wavefront Zernike/FFT PSF + Glare\nC: Compound / Superposition Integrator\nD: Multilayer Bragg Mirror Raytracer"]
    OPT --> PRE["Pre-Receptor Filter Stack\nOcular Media / MPOD / Oil Droplets\nIntrarhabdomal Filters / R8 Retarder"]
    PRE --> RET["Biophysical Retina\nMosaic Sampling + Stiles-Crawford\nDouble-Pass Tapetum + Self-Screening\nPhoton Flux -> R* + Poisson/Dark Noise\nClark / van Hateren Adaptation ODE\nDoG + Opponency + LNP/GLM"]
    RET --> OUT1["STAGE 1 OUTPUT (Scientific)\nRetinal Irradiance, R*(t), Receptor Current\nRGC Spike Trains, RNL JND ΔS"]
    OUT1 --> VIS["STAGE 2 OUTPUT (Optional Display)\nDichromat Projection / False-Color UV-Pol\nBayesian Reconstruction / AcuityView"]
```

---

## 3. Scene & Radiative Transport Layer

1. **Spectral Materials & Lights:** Store reflectance $R(\lambda)$, transmittance $T(\lambda)$, emission $L_e(\lambda)$, and optional fluorescence Donaldson matrices $M(\lambda_{\text{in}}, \lambda_{\text{out}})$ over `[300, 750] nm`. Reject uncalibrated sRGB-only inputs for UV-capable species (or flag clearly as `rgb_synthetic_uv_zero`).
2. **Hero-Wavelength Sampling (Tier 2):** Pick one hero wavelength $\lambda_h$ uniformly per path plus $N-1$ stratified companion wavelengths rotated across `[300, 750] nm`. Trace geometry with $\lambda_h$ for dispersive media/GRIN refraction, carry Stokes vectors $\mathbf{S}(\lambda_k)$ at all $N$ wavelengths (Wilkie et al., 2014).
3. **Environment Plugins:**
   - *Terrestrial:* Hosek–Wilkie or Rayleigh–Mie spectral sky with analytic **Rayleigh polarization** ($\text{DoLP}(\gamma) = \text{DoLP}_{\max}\sin^2\gamma/(1+\cos^2\gamma)$).
   - *Underwater:* Jerlov `I–III` / `1C–9C` downwelling $K_d(\lambda)$, wavy air–water interface creating **Snell's window**, Henyey–Greenstein/Petzold participating medium for Duntley veiling haze, and horizontal background polarization.
4. **Output Units at Entrance Pupil:** Always emit **photon (quantal) radiance** $L_q = L_e \cdot \lambda/(hc)$ `[photons s^-1 m^-2 sr^-1 nm^-1]` with optional Stokes vector $\mathbf{S}$.

---

## 4. Four Pluggable Optical Front-End Modules

Select the module matching `optical_system.architecture` in `eye_model_schema.json`:

### Front-End A — Refractive Camera & GRIN Raytracer
- *Targets:* Human (Liou–Brennan / Atchison / Navarro), mammals, birds, reptiles, spiders (Galilean telephoto), fish & cephalopods (spherical GRIN Matthiessen lens), four-eyed fish (dual-zone).
- *Algorithm:*
  1. Sample pupil position $(u, v)$ uniformly inside arbitrary **pupil mask** (circular, vertical slit, horizontal slit, 4-pinhole stenopeic, U/W-shape). Apply Stiles–Crawford weight $\eta(u,v)$ for cone channels.
  2. Intersect conicoid cornea/lens surfaces analytically ($F = z - z(r) = 0$) and apply vector Snell (plus Fresnel Mueller matrix if polarization enabled).
  3. Inside GRIN regions, integrate $\frac{d\mathbf{r}}{dt}=\mathbf{T},\ \frac{d\mathbf{T}}{dt}=n\nabla n$ via RK4 (`Δt ≈ 0.05–0.15 mm/n`), resetting local `z = 0` at internal gradient boundaries (`Grad A → Grad P`).
  4. Refract out posterior lens surface into vitreous; intersect curved/ellipsoidal retina (or multi-tier retina layers for jumping spiders!).
- *Performance note:* Can trace backward from each photoreceptor location to scene using stratified pupil samples (standard camera lens shader in PBRT-v4 / Mitsuba 3).

### Front-End B — Wavefront Zernike / FFT Polychromatic PSF + Glare Convolution
- *Targets:* High-speed accurate human physiological optics, ophthalmology/IOLs, foveated displays, ISETBio-style simulation.
- *Algorithm:*
  1. Precompute spatially varying tile grid of monochromatic PSFs $\text{PSF}(x, y; \lambda, e)$ from OSA Zernike polynomials $W(\rho, \theta; e) + \text{LCA}(\lambda)$ + Stiles–Crawford apodization via 2D FFT.
  2. Apply **overlap-add / patchwise FFT convolution** of spectral retinal irradiance tiles with wavelength-specific PSFs (captures LCA, oblique peripheral astigmatism, coma, and arbitrary pupil shapes accurately!).
  3. Add wide-angle intraocular veiling glare by convolving luminance/spectral irradiance with the **CIE 146:2002** glare PSF ($0.1^\circ$–$100^\circ$, age & pigmentation parameters) in log-polar or multi-scale Gaussian pyramid space (`~6–8` octave pyramid fits `0.1°–100°` in `<1 ms` on GPU!).
  4. Optional coherent ciliary corona / Y-suture starburst from FFT of high-frequency pupil phase noise (Ritschel et al., 2009).

### Front-End C — Compound Eye & Superposition Integrator
- *Targets:* Bees, ants, dragonflies, *Drosophila*, hawkmoths, lobsters, mantis shrimp.
- *Algorithm:*
  1. Generate a 3D spherical (or regional acute-zone / midband-equipped) array of ommatidial unit vectors $\hat{\mathbf{d}}_m$, facet diameters $D_m$, and interommatidial angles $\Delta\phi_m$.
  2. For **apposition**: cast a bundle of rays over each ommatidium's Gaussian angular acceptance profile $A_m(\theta) = \exp\!\left(-4\ln 2\,\theta^2/\Delta\rho_m^2\right)$ where $\Delta\rho_m = \sqrt{(\lambda/D_m)^2 + (d_m/f_m)^2}$.
  3. For **neural superposition (Diptera)**: accumulate contributions from the 6–7 neighboring facets aligned with the same optical direction (`~6×` photon gain).
  4. For **refracting/reflecting superposition**: gather rays over the effective superposition aperture radius (often tens to hundreds of facets spanning `30°–50°` half-angle) using Land–Nilsson sensitivity scaling or explicit mirror-box geometry.
  5. For **mantis shrimp**: model dorsal/ventral hemispheres + 6 distinct midband rows separately with independent torsional eye-roll matrix $R_{\text{stalk}}(t)$.

### Front-End D — Catadioptric Multilayer Bragg Mirror Raytracer
- *Targets:* Scallop (*Pecten*), brownsnout spookfish (*Dolichopteryx*).
- *Algorithm:* Trace rays through weak anterior lens onto a curved back-surface tessellation of tilted guanine crystal plates; compute spectral/angle-dependent reflectance via **transfer-matrix method (TMM)** for quarter-wave multilayer stack ($n_{\text{hi}}=1.83, n_{\text{lo}}=1.33$), then intersect dual forward-facing retinas (proximal & distal).

---

## 5. Pre-Receptor Filter Stack & Biophysical Retinal Back-End

Execute strictly in this physical order for every photoreceptor cell/pixel $i$:
1. **Optical media transmittance:** $T_{\text{media}}(\lambda, \text{age})$ (van de Kraats & van Norren 2007 for human; clear UV-transmitting or yellow deep-sea filter for animals).
2. **Spatial pre-receptor filter:** MPOD$(e, \lambda)$ for human/primate fovea; avian carotenoid **oil droplet** $T_{\text{drop}}(\lambda)$ (Hart & Vorobyev 2005); mantis-shrimp **intrarhabdomal carotenoid filter**.
3. **Polarization analyzer (if rhabdomeric):** Multiply Stokes vector $\mathbf{S}(\lambda)$ by optional **R8 linear retarder** $M_{\text{ret}}(\delta, \theta)$ (mantis shrimp circular polarization) and **microvillar diattenuator** $M_{\text{pol}}(\phi, D)$.
4. **Effective absorptance (self-screening + tapetum):** Compute Govardovskii A1/A2 $S_i(\lambda)$ (or bistable R/M equilibrium $f_R$), apply Beer–Lambert $A_i(\lambda) = 1 - 10^{-m\,D_{\max}\,S_i(\lambda)}$ with `m = 2` if tapetum lucidum present (`m = 1` otherwise).
5. **Expected isomerizations & noise:**
   $$\bar{R}^*_i(t) = \Delta t \cdot A_{\text{collect}, i} \int E_q(\lambda, t)\,\gamma\,A_i(\lambda)\,d\lambda + \Delta t \cdot R_{\text{dark}, i}$$
   Sample stochastic shot noise $R^*_i(t) \sim \operatorname{Poisson}(\bar{R}^*_i(t))$ (Gaussian approximation valid only when $\bar{R}^*_i > 30$).
6. **Bleaching & Dynamical Adaptation:** Update pigment availability $p_i(t)$ (vertebrates only), then step **Clark et al. (2013) ODE** (or Naka–Rushton for static frames) independently per receptor class (respecting distinct rod vs. cone time constants).
7. **Retinal Circuitry & Neural Output:**
   - Spatial pooling / nocturnal summation (Warrant, 1999) when low SNR.
   - Center-surround DoG filtering + chromatic/polarization opponency channels (`L−M`, `S−(L+M)`, `L+M`, `P_0 − P_90`, or mantis-shrimp winner-take-all barcode!).
   - LNP / GLM spike-rate + optional Poisson spike train generation.
8. **Oculomotor State Machine (Video / Interactive):** Update eye pose every millisecond (`dt ≤ 1–5 ms`) with saccadic main sequence + suppression, smooth pursuit, VOR, horizontal cyclovergence (grazing prey), scanning oscillations (jumping spider AME / mantis shrimp stalk), and **fixational drift + microsaccades** (humans/primates) so dynamic adaptation naturally highlights edges instead of fading static scenes!

---

## 6. Stage 1 vs. Stage 2 Output Contract

| Output Type | Contents | Scientific Validity |
| :--- | :--- | :--- |
| **Stage 1: Raw Sensor & Neural Tensor** | Multi-channel float32 buffers: `E_q(x,y,λ)`, `R_star(i,t)`, `current(i,t)`, `rgc_rate(j,t)`, `rnl_jnd_map(x,y)` | **100% physically & biologically faithful**; suitable for ML/RL agents, psychophysics, ecology |
| **Stage 2A: Human Trichromat / CVD** | Display-referred linear → tone-mapped sRGB (or Brettel/Machado projection for CVD), optional acuity/eccentricity blur & glare | Good perceptual proxy for human viewers |
| **Stage 2B: Bayesian Natural-Image Reconstruction** | Estimate most probable stimulus $\hat{I} = \arg\max_I p(R^* \mid I)p(I)$ from noisy mosaic excitations (Zhang, Cottaris & Brainard, 2022) | Best scientifically principled visualization of information loss from optics + mosaic |
| **Stage 2C: Non-Human False-Color / JND Map** | Map UV/LCP/RCP/AoP channels explicitly with legend, or render `AcuityView` CSF-filtered sRGB + `RNL ΔS` heatmaps | **Pedagogical visualization only** — always attach explicit channel mapping legend |

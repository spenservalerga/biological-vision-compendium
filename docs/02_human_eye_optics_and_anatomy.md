# 02 — Human Eye Optics, Anatomy, Aberrations & Intraocular Media

This document compiles the exact anatomical geometries, refractive indices, gradient-index (GRIN) profiles, dispersion models, wavefront aberration statistics, pupil dynamics, intraocular aging/absorption templates, disability glare functions, and photoreceptor waveguide effects needed to construct a physically accurate human ocular optical front-end.

---

## 1. Gross Anatomy, Cardinal Axes & Sign Conventions

The human eye is a compound two-element terrestrial camera eye (total power $\approx 58.6\text{–}60.0\ \text{D}$, axial length $\approx 23.9\text{–}24.0\ \text{mm}$). Crucially, the **cornea–air interface** provides roughly **two-thirds (~43 D)** of total refractive power, while the **crystalline lens** provides the remaining **one-third (~19–20 D)** and enables variable **accommodation** (`+0 D` to `~+12 D` in youth).

### 1.1 Key Optical Axes (Decentered System)
A real human eye is **not** rotationally symmetric:
- **Optical axis:** Best-fit line passing through centers of curvature of cornea and lens.
- **Visual axis:** Broken line connecting the fixation target, the nodal points ($N, N'$), and the **foveola** (displaced ~`1.5 mm` temporal and slightly inferior to the optical pole).
- **Angle $\alpha$:** Angle between optical axis and visual axis — typically **`~5°`** horizontally (eye rotated temporally relative to fixation; visual field center shifted nasally relative to optical axis) and `~2°` vertically. Drives native **transverse chromatic aberration (TCA)** and slight off-axis coma.
- **Pupillary axis:** Normal to anterior corneal surface passing through the center of the entrance pupil.
- **Angle $\kappa$ (or $\lambda$):** Angle between pupillary axis and visual axis (~`3°–5°`), because the pupil center is typically displaced **~`0.5 mm` nasally** relative to the corneal apex (Liou & Brennan, 1997).
- **Optic disc (blind spot):** Located `~15°` **nasal** on the retina (**`~15°` temporal** in the visual field), `~1.5°` below the horizontal meridian; subtends roughly **`5°` horizontal × `7°` vertical** with zero photoreceptors.

### 1.2 Conicoid Surface Equation (Optical Sag)
All modern finite schematic eyes represent corneal, lenticular, and retinal surfaces as rotationally symmetric (or biconic/toric) conicoids centered on the local vertex:

$$z(r) = \frac{c\,r^2}{1 + \sqrt{1 - (1 + Q)\,c^2 r^2}}, \qquad c = \frac{1}{R}, \quad r^2 = x^2 + y^2$$

| Conic Constant $Q$ | Surface Geometry | Typical Human Ocular Surface |
| :--- | :--- | :--- |
| $Q < -1$ | Hyperboloid | High-asphericity lens fits (e.g., Atchison Lens A $Q=-5$) |
| $Q = -1$ | Paraboloid | — |
| $-1 < Q < 0$ | Prolate ellipsoid (flattens peripherally) | Anterior cornea ($Q \approx -0.18$), posterior cornea ($Q \approx -0.60$), anterior lens ($Q \approx -0.94$) |
| $Q = 0$ | Sphere | Gullstrand surfaces, simplified retina ($R = -12\ \text{mm}$) |
| $Q > 0$ | Oblate ellipsoid (steepens peripherally) | Posterior lens ($Q \approx +0.96$), human retina ($Q \approx +0.25$) |

**Surface Normal (for Snell's law):** Define the implicit surface $F(x,y,z) = z - z(r) = 0$. The exact gradient is:
$$\nabla F = \left( -\frac{c\,x}{\sqrt{1 - (1+Q)c^2 r^2}},\ -\frac{c\,y}{\sqrt{1 - (1+Q)c^2 r^2}},\ 1 \right)$$
Normalize and orient against the incoming ray direction $\hat{\mathbf{d}}$ before applying vector Snell refraction. Note: if $z(r)$ uses local $z$, this handles both $R>0$ and $R<0$ identically!

---

## 2. Canonical Finite Schematic Eye Models

### 2.1 Comparison of Models (Choose Based on Use Case)
| Model | Best Use Case | Cornea / Lens | GRIN Lens? | Wide-Field? | Accommodation? |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **Gullstrand No. 1 (Exact)** | Paraxial teaching & reference focal lengths | Spherical (6 surfaces) | Dual-shell homogeneous | Poor | Discrete (relaxed / 10.9 D) |
| **Navarro (1985) / Escudero-Sanz (1999)** | Wide-field (`±60°`) + continuous accommodation | Conicoid | Homogeneous effective $n(D)$ | Good | Continuous formula $D$ |
| **Liou & Brennan (1997)** | **Default anatomically accurate emmetropic eye (45 yr)** | Conicoid | Dual-GRIN (`Grad A` + `Grad P`) | Good with curved retina | Relaxed (extendable) |
| **Atchison (2006) Model 1/2** | Myopia/emmetropia & refractive-error scaling | Conicoid / biconic | Dual-GRIN | Excellent (ellipsoidal retina) | Relaxed (cohort extensions) |

*(Note: Full machine-readable surface tables are stored in [`data/human_schematic_eyes.json`](../data/human_schematic_eyes.json).)*

### 2.2 Liou & Brennan (1997) Finite Schematic Eye (`λ = 555 nm`, age 45 yr)
*Citation: Liou & Brennan (1997), J. Opt. Soc. Am. A 14(8):1684–1695.*

| Surface | Medium Following | Radius $R$ (mm) | Conic $Q$ | Thickness $t$ (mm) | $n$ at `555 nm` | Notes |
| :---: | :--- | ---: | ---: | ---: | :--- | :--- |
| 1 | Cornea | `+7.77` | `-0.18` | `0.50` | `1.376` | Anterior cornea |
| 2 | Aqueous humor | `+6.40` | `-0.60` | `3.16` | `1.336` | Posterior cornea |
| 3 | Iris / Pupil Stop | `∞` | `0.00` | `0.00` | `1.336` | Aperture stop; optional `0.50 mm` nasal decentration |
| 4 | Lens Cortex (`Grad A`) | `+12.40` | `-0.94` | `1.59` | `Grad A(r, z_A)` | Local $z_A \in [0, 1.59]$ mm |
| 5 | Lens Equator / Core (`Grad P`) | `∞` | `0.00` | `2.43` | `Grad P(r, z_P)` | Local $z_P \in [0, 2.43]$ mm |
| 6 | Vitreous humor | `-8.10` | `+0.96` | `16.27` | `1.336` | Posterior lens |
| 7 | Retina | `-12.00` | `0.00` | `0.00` | `1.336` | Curved extension (total axial length `23.95 mm`; flat in original on-axis paper) |

**Exact GRIN Distribution Equations** ($r^2 = x^2 + y^2$, all coordinates in **mm**):
$$\text{Grad A:}\quad n_A(r, z_A) = 1.368 + 0.049057\,z_A - 0.015427\,z_A^2 - 0.001978\,r^2 \qquad (0 \le z_A \le 1.59)$$
$$\text{Grad P:}\quad n_P(r, z_P) = 1.407 - 0.006605\,z_P^2 - 0.001978\,r^2 \qquad (0 \le z_P \le 2.43)$$
**Continuity check at internal equator ($z_A = 1.59\ \text{mm}, z_P = 0\ \text{mm}, r = 0$):**
$$n_A(0, 1.59) = 1.368 + 0.049057(1.59) - 0.015427(1.59)^2 = 1.40700 = n_P(0, 0)$$
**First-derivative axial continuity check:**
$$\frac{\partial n_A}{\partial z_A}\bigg|_{z_A=1.59} = 0.049057 - 2(0.015427)(1.59) = 0.000003 \approx 0 = \frac{\partial n_P}{\partial z_P}\bigg|_{z_P=0}$$
Both $n$ and $\partial n/\partial z$ are continuous across the equator plane, so **no surface refraction occurs at Surface 5** — only continuous GRIN bending!

### 2.3 Atchison (2006) Model 1 (Centered Emmetropic Baseline)
*Citation: Atchison (2006), J. Opt. Soc. Am. A 23(4):771–786.*

| Surface | Medium | Radius $R$ (mm) | Conic $Q$ | Thickness $t$ (mm) | $n_{555}$ |
| :---: | :--- | ---: | ---: | ---: | :--- |
| 1 | Cornea | `+7.77` | `-0.15` | `0.55` | `1.376` |
| 2 | Aqueous | `+6.40` | `-0.275` | `3.15` | `1.336` |
| 3 | Iris (Stop) | `∞` | `0.00` | `0.00` | `1.336` |
| 4 | Lens A (`Grad A`) | `+11.48` | `-5.00` | `1.44` | `1.371 + 0.0652778 z - 0.0226659 z^2 - 0.0020399 r^2` |
| 5 | Lens B (`Grad B`) | `∞` | `0.00` | `2.16` | `1.418 - 0.0100737 z^2 - 0.0020399 r^2` |
| 6 | Vitreous | `-5.90` | `-2.00` | `16.28` | `1.336` |
| 7 | Retina (toric) | `R_x = -12.91, R_y = -12.72` | `Q_x = +0.25, Q_y = +0.27` | `0.00` | `1.336` |

### 2.4 Navarro (1985) / Escudero-Sanz & Navarro (1999) Accommodating Eye
For continuous accommodation demand $D$ (in diopters, $D \ge 0$, where $D = 0$ is relaxed far focus):
- Anterior cornea: $R = +7.72\ \text{mm}, Q = -0.26, t = 0.55\ \text{mm}$
- Posterior cornea: $R = +6.50\ \text{mm}, Q = 0.00, t = 3.05 - 0.05\ln(D+1)\ \text{mm}$
- Anterior lens: $R_a(D) = 10.2 - 1.75\ln(D+1)\ \text{mm}$, $Q_a(D) = -3.1316 - 0.34\ln(D+1)$
- Lens thickness: $t_L(D) = 4.0 + 0.1\ln(D+1)\ \text{mm}$
- Posterior lens: $R_p(D) = -6.0 + 0.2294\ln(D+1)\ \text{mm}$, $Q_p(D) = -1.0 - 0.125\ln(D+1)$
- Homogeneous effective lens index: $n_L(D) = 1.42 + 9\times 10^{-5}(10 D + D^2)$
- Vitreous thickness: $t_v(D) = 16.3203 - 0.05\ln(D+1)\ \text{mm}$; retina sphere $R = -12.0\ \text{mm}$.

---

## 3. Gradient-Index (GRIN) Raytracing Mathematics

Within a continuous GRIN medium (human crystalline lens, fish spherical lens, cephalopod lens), light follows the **eikonal ray equation**:

$$\frac{d}{ds}\left(n(\mathbf{r})\,\frac{d\mathbf{r}}{ds}\right) = \nabla n(\mathbf{r})$$

where $s$ is geometric arc length. Introducing the **Sharma, Kumar & Ghatak (1982)** canonical parameter $dt = \frac{ds}{n(\mathbf{r})}$ and defining the optical ray momentum vector $\mathbf{T} = \frac{d\mathbf{r}}{dt} = n(\mathbf{r})\hat{\mathbf{d}}$ (so $\|\mathbf{T}\| = n(\mathbf{r})$!) collapses the equation to a Newton-like second-order ODE with no explicit $n$ derivatives in the velocity term:

$$\frac{d\mathbf{r}}{dt} = \mathbf{T}, \qquad \frac{d\mathbf{T}}{dt} = n(\mathbf{r})\,\nabla n(\mathbf{r})$$

**4th-Order Runge–Kutta (RK4) Integration:**
1. Initialize $\mathbf{r}_0$ on the anterior lens surface after Snell refraction from aqueous into $n(\mathbf{r}_0)$, and $\mathbf{T}_0 = n(\mathbf{r}_0)\hat{\mathbf{d}}_0$.
2. Step with $\Delta t$ (typical step `Δt ≈ 0.05–0.15 mm/n` gives sub-micron accuracy across a 4 mm lens).
3. At each sub-step, evaluate $n$ and analytical $\nabla n = (\partial n/\partial x, \partial n/\partial y, \partial n/\partial z)$.
4. Upon crossing the posterior conicoid surface (use bisection/secant root finding on the final step to hit the surface exactly), recover $\hat{\mathbf{d}} = \mathbf{T} / \|\mathbf{T}\|$, and apply vector Snell refraction from $n(\mathbf{r}_{\text{exit}})$ into $n_{\text{vitreous}}$.

---

## 4. Chromatic Dispersion & Aberration (LCA & TCA)

### 4.1 Dispersion Equations & Critical Caveat
- **Liou & Brennan (1997) polynomial** ($\lambda$ in $\mu\text{m}$):
  $$n(\lambda) = n(0.555) + 0.0512 - 0.1455\,\lambda + 0.0961\,\lambda^2$$
  > **Critical Warning (Atchison & Smith, 2005):** Liou–Brennan's quadratic formula assumes identical absolute $\Delta n(\lambda)$ for cornea, aqueous, lens, and vitreous (so internal surface powers do not vary with $\lambda$) and reaches a **spurious minimum at 757 nm**, turning upward into the NIR. Only use it inside `400–700 nm` for backward compatibility with Zemax Liou–Brennan sheets.
- **Atchison & Smith (2005) Cauchy Dispersion (Recommended for `350–1000 nm`):**
  $$n(\lambda) = A + \frac{B}{\lambda^2} + \frac{C}{\lambda^4} + \frac{D}{\lambda^6}$$
  Derived as a far-from-resonance approximation of Sellmeier's formula. For GRIN lenses, linearly scale a reference Cauchy curve to match the local base index at reference wavelength $\bar{\lambda}$ (e.g., `555 nm`):
  $$n_B(\lambda) = n_A(\lambda)\,\frac{n_B(\bar{\lambda})}{n_A(\bar{\lambda})}$$
- **Thibos et al. (1992) Indiana Reduced Chromatic Eye** (direct population fit of human LCA; $\lambda$ in $\mu\text{m}$):
  $$n(\lambda) = 1.320535 + \frac{0.004685}{\lambda - 0.214102}$$
  $$R_x(\lambda) = 1.68524 - \frac{0.63346}{\lambda - 0.21410}\quad [\text{diopters}]$$
  - Check: $R_x(0.400) = -1.72\ \text{D}$, $R_x(0.589) = 0.00\ \text{D}$, $R_x(0.700) = +0.38\ \text{D}$ → **total LCA $\approx 2.1\ \text{D}$ across `400–700 nm`** (matches empirical human data to `<0.05 D`!).
  - **Practical consequence:** Because the eye focuses ~`555–589 nm` (L/M cones) sharpest, **420 nm blue (S-cones)** is defocused by **`~1.1–1.4 D`**. This is why human S-cone acuity is intrinsically low and why S-cones are sparse (~5–8% of cones).

### 4.2 Transverse Chromatic Aberration (TCA)
When the chief ray enters off the **achromatic axis** (due to natural angle $\alpha$, pupil decentration, or peripheral field angle), different wavelengths land at different lateral retinal positions:
- On-axis foveal TCA: typically `0.5–1.5 arcmin` between blue and red (varies strongly across individuals).
- Off-axis peripheral TCA: grows roughly linearly with eccentricity (reaching several arcminutes at `20°–30°`), producing visible color fringing on high-contrast peripheral edges.

---

## 5. Wavefront Optics, Zernike Aberrations & PSF / MTF

Raytracing captures geometric aberrations; at small pupils (`D ≤ 3 mm`) or near best focus, **diffraction** dominates. The standard physiological-optics pipeline uses the **generalized pupil function** (Fourier optics, Goodman 2005):

### 5.1 OSA/ANSI Z80.28 Zernike Wavefront Expansion
Over normalized pupil coordinates $(\rho, \theta)$ with $\rho = r / R_{\text{pupil}} \le 1$:
$$W(\rho, \theta) = \sum_{n=0}^{N} \sum_{m=-n}^{n} c_n^m\,Z_n^m(\rho, \theta)$$
Common terms (in $\mu\text{m}$ RMS):
- Defocus: $Z_2^0(\rho) = \sqrt{3}(2\rho^2 - 1)$
- Oblique / vertical astigmatism: $Z_2^{-2}, Z_2^2$
- Coma: $Z_3^{-1}, Z_3^1$
- Spherical aberration: $Z_4^0(\rho) = \sqrt{5}(6\rho^4 - 6\rho^2 + 1)$ — **population mean `+0.10 to +0.15 μm` at `6 mm` pupil** (Thibos et al., 2002; Porter et al., 2001).
- Total higher-order aberration (HOA, $n \ge 3$) RMS: **`0.20–0.35 μm` at `6 mm` pupil**; converges near diffraction limit for `D ≤ 3 mm`.
- **Optimal balance pupil:** Roughly **`3–4 mm`** balances diffraction ($\propto 1/D$) against spherical/HOA blur ($\propto D^3$–$D^4$).
- **Off-axis field variation (Polans et al., 2015):** Beyond `~15°–20°`, oblique astigmatism and coma dominate, elongating the retinal PSF radially/tangentially.

### 5.2 Generalized Pupil Function, PSF & OTF/MTF
$$P(u, v; \lambda) = A(u, v)\,\exp\!\left(i\,\frac{2\pi}{\lambda}\,W(u, v; \lambda)\right)$$
where amplitude apodization $A(r) = 10^{-\frac{1}{2}\rho_{\text{SCE}} r^2}$ models the **Stiles–Crawford Effect I** ($\rho_{\text{SCE}} \approx 0.05\ \text{mm}^{-2}$ in intensity, so factor $\frac{1}{2}$ in amplitude).
- Coherent amplitude spread function: $\text{ASF} = \mathcal{F}\{P\}$
- Incoherent **Point Spread Function (PSF)**: $\text{PSF}(x, y; \lambda) = \frac{|\mathcal{F}\{P(u,v;\lambda)\}|^2}{\iint |\mathcal{F}\{P\}|^2\,dx\,dy}$
- **Optical Transfer Function (OTF)**: $\text{OTF}(f_x, f_y; \lambda) = \mathcal{F}^{-1}\{\text{PSF}\}$; **MTF** $= |\text{OTF}|$; **PTF** $= \arg(\text{OTF})$.
- **Diffraction cutoff (incoherent, cycles/rad):** $f_c = \frac{D}{\lambda}$ (e.g., at `D = 3 mm`, `λ = 555 nm`, $f_c = 5405\ \text{cycles/rad} \approx 94.3\ \text{cpd}$; note human optics and neural contrast drop practical resolution to `~60 cpd` = `20/20` at `30 cpd` / `20/10` at `60 cpd`).

---

## 6. Accommodation, Presbyopia & Pupil Dynamics

### 6.1 Accommodation & Hofstetter's Presbyopia Formulas
Under Helmholtz's mechanism, ciliary muscle contraction relaxes zonular tension, letting the elastic lens capsule bulge (anterior surface steepens markedly, posterior steepens slightly, central thickness increases).
- **Subjective depth of focus:** `±0.25 D` to `±0.50 D` (larger at smaller pupils).
- **Hofstetter's accommodative amplitude vs. age** (years):
  $$A_{\min} = 15.0 - 0.25\,\text{age}, \qquad A_{\text{mean}} = 18.5 - 0.30\,\text{age}, \qquad A_{\max} = 25.0 - 0.40\,\text{age}\quad [\text{D}]$$
  Clamped to $\ge 0$ (clinically hits `<1 D` effective by ~`60–65 yr`, causing presbyopia).

### 6.2 Watson & Yellott (2012) Unified Pupil Diameter Formula
*Citation: Watson & Yellott (2012), J. Vis. 12(10):12. Validated against published benchmarks to `±0.05 mm`.*

Given adapting field luminance $L$ $[\text{cd/m}^2]$, adapting field area $a$ $[\text{deg}^2]$ (for a circular field of diameter $\theta^\circ$, $a = \pi(\theta/2)^2$), observer age $y$ (years), reference age $y_0 = 28.58$, and eye factor $M(e) = 1.0$ (binocular, $e=2$) or $0.1$ (monocular, $e=1$):

$$F = L \cdot a \cdot M(e)$$
$$D_{\text{SD}}(L, a, e) = 7.75 - 5.75\,\frac{(F / 846)^{0.41}}{(F / 846)^{0.41} + 2}$$
$$A(y, L, a, e) = (y - 28.58)\,\big[0.02132 - 0.009562\,D_{\text{SD}}(L, a, e)\big]$$
$$D_U(L, a, y, e) = D_{\text{SD}}(L, a, e) + A(y, L, a, e)\quad [\text{mm}]$$

**Benchmark outputs (`60°` circular binocular field, $a = 2827.43\ \text{deg}^2$):**
- $L = 0.001\ \text{cd/m}^2$: age 25 → **`7.67 mm`**, age 70 → **`5.40 mm`** (senile miosis!)
- $L = 10\ \text{cd/m}^2$: age 25 → **`3.91 mm`**, age 70 → **`3.21 mm`**
- $L = 10000\ \text{cd/m}^2$: age 25 → **`2.15 mm`**, age 70 → **`2.19 mm`**
- **Total pupil area range:** `~2 mm` to `~8 mm` → **`~16×` (`1.2 log units`)** — a tiny fraction of the eye's `10–12 log units` visual range; retinal adaptation does the heavy lifting!
- **Melanopsin refinement:** Sustained steady-state pupil constriction is strongly driven by **ipRGC melanopsin (`480 nm`)** rather than $V(\lambda)$ alone (Spitschan, 2019). For non-white/narrowband spectra, weight adapting flux with melanopic sensitivity.
- **Pupillary Light Reflex (PLR) dynamics:** Latency `~200–300 ms`; constriction time constant `~0.25–0.5 s` (faster) vs. dilation time constant `~1.0–2.5 s` (slower, asymmetric).

---

## 7. Pre-Retinal Media Absorption, Aging, Macular Pigment & Glare

### 7.1 van de Kraats & van Norren (2007) Ocular Media Optical Density (`300–700 nm`)
*Citation: van de Kraats & van Norren (2007), J. Opt. Soc. Am. A 24(7):1842–1857.*

Spectral transmittance is $T_{\text{media}}(\lambda) = 10^{-D_{\text{media}}(\lambda)}$, where total optical density is the sum of five physical templates plus a neutral offset:

$$D_{\text{media}}(\lambda) = d_{\text{RL}} M_{\text{RL}}(\lambda) + d_{\text{TP}} M_{\text{TP}}(\lambda) + d_{\text{LY}} M_{\text{LY}}(\lambda) + d_{\text{LOUV}} M_{\text{LOUV}}(\lambda) + d_{\text{LO}} M_{\text{LO}}(\lambda) + d_{\text{neutral}}$$

| Template | Physical Origin | Formula ($\lambda$ in **nm**) | Normalization |
| :--- | :--- | :--- | :--- |
| $M_{\text{RL}}(\lambda)$ | Rayleigh scattering (all media) | $(400 / \lambda)^4$ | `1.0` at `400 nm` |
| $M_{\text{TP}}(\lambda)$ | Tryptophan / protein UV absorption | $10.68\,\exp\!\big(-[0.057(\lambda - 273)]^2\big)$ | `1.0` at `300 nm` |
| $M_{\text{LY}}(\lambda)$ | Young lens chromophore (3HKG) | $2.13\,\exp\!\big(-[0.029(\lambda - 370)]^2\big)$ | `1.0` at `400 nm` |
| $M_{\text{LOUV}}(\lambda)$ | Old lens UV chromophore | $11.95\,\exp\!\big(-[0.021(\lambda - 325)]^2\big)$ | `1.0` at `400 nm` |
| $M_{\text{LO}}(\lambda)$ | Old lens visible yellowing tail | $1.43\,\exp\!\big(-[0.008(\lambda - 325)]^2\big)$ | `1.0` at `400 nm` |

Age dependence follows a quadratic trend $d_i(\text{age}) = d_{i,0} + \alpha_i \cdot \text{age}^2$ (for `age` in years). Representative physical behavior (e.g., Pokorny et al. 1987 & van de Kraats–van Norren 2007):
- At `age = 20`: `D_lens(400 nm) ≈ 1.4–1.6`, `D_lens(450 nm) ≈ 0.25–0.30`, `D_lens(555 nm) ≈ 0.08–0.12`.
- At `age = 70`: `D_lens(400 nm) ≈ 2.8–3.5`, `D_lens(450 nm) ≈ 0.65–0.85` (severe blue attenuation / yellowing; explains why cataract extraction suddenly reveals brighter blue/violet light!).
- Above `700 nm`: cornea, aqueous, and vitreous behave primarily like **liquid water** absorption (weakly rising toward `980 nm` overtone band).

### 7.2 Macular Pigment Optical Density (MPOD)
Lutein, zeaxanthin, and *meso*-zeaxanthin reside in the inner retinal Henle fibers over the macula, peaking sharply around **`460 nm`**:
- Typical foveal peak $\text{MPOD}_0$: **`0.35–0.50`** (population range **`0.10–1.00`** → absorbing `20%–85%` of `460 nm` blue light!).
- Spatial decay with eccentricity $e$ (degrees):
  $$\text{MPOD}(e) \approx \text{MPOD}_0\,\exp\!\left(-\frac{e}{e_0}\right), \qquad e_0 \approx 1.5^\circ\text{–}2.0^\circ$$
- Normalized spectral shape peaks at `460 nm` (with secondary shoulder at `~490 nm` and drop to `<0.01` above `530 nm`).

### 7.3 Intraocular Straylight & CIE 146:2002 Disability Glare PSF
*Citation: Vos & van den Berg (1999); CIE 146:2002 (TC 1-50).*

Bright sources scatter off the cornea, lens micro-particles, vitreous, translucent iris/sclera, and fundus, adding a **veiling luminance** $L_{\text{veil}}$ $[\text{cd/m}^2]$ across the entire retina for a point glare source producing illuminance $E_{\text{glare}}$ $[\text{lx}]$ at angular separation $\theta$ (valid for `0.1° < θ < 100°`):

$$\frac{L_{\text{veil}}}{E_{\text{glare}}}(\theta, A, p) = \frac{10}{\theta^3} + \left[\frac{5}{\theta^2} + \frac{0.1\,p}{\theta}\right]\left[1 + \left(\frac{A}{62.5}\right)^4\right] + 0.0025\,p \qquad \left[\frac{\text{cd/m}^2}{\text{lx}}\right]$$

- **$A$:** Observer age in years (straylight doubles roughly every `62.5–65 yr` relative to a young baseline via the $1 + (A/62.5)^4$ term).
- **$p$:** Ocular/iris pigmentation factor (dominates for $\theta > 30^\circ$):
  - `p = 0.0`: very dark-eyed / heavily pigmented
  - `p = 0.5`: brown eyes
  - `p = 1.0`: blue-green / light Caucasian eyes
  - `p = 1.2`: very light blue eyes
- **Straylight parameter:** $s = \theta^2 \cdot (L_{\text{veil}}/E_{\text{glare}})$. Normal young eyes: $\log_{10}(s) \approx 0.8\text{–}1.0$; cataract / hazy cornea: $\log_{10}(s)$ up to `2.5` (`~40×` more scatter!).
- **Benchmark at $\theta = 10^\circ, p = 0.5$:** `0.068` (age 25), `0.081` (age 45), `0.131` (age 65), `0.180` (age 75) — a **`2.7×` rise from age 25 to 75**.
- **Fine perceptual glare structures (Ritschel et al., 2009):** For HDR point lights, the radial **ciliary corona** (fine high-frequency needles caused by forward diffraction through lens fiber cells and vitreous particles), chromatic **lenticular halo** (ring around `~3°` from radial lens fibers), and **Y-suture starbursts** arise from coherent diffraction across the pupil aperture with wavelength-dependent scaling ($\propto \lambda$).

---

## 8. Photoreceptor Waveguide Optics & Stiles–Crawford Effect

Human cone outer segments act as **dielectric waveguides** pointed toward the center of the exit pupil. Rays entering near the pupil edge strike cones obliquely and leak out of the outer segment, reducing their effective absorption:

- **Stiles–Crawford Effect of the First Kind (SCE-I):**
  $$\eta(r) = 10^{-\rho_{\text{SCE}}(r - r_0)^2}$$
  - Cones (photopic): $\rho_{\text{SCE}} \approx 0.05\ \text{mm}^{-2}$ (Applegate & Lakshminarayanan, 1993), peak typically shifted `~0.2–0.5 mm` nasally ($r_0$). At $r = 3\ \text{mm}$, efficiency drops to `~35%`!
  - Rods (scotopic): **nearly zero** directional selectivity ($\rho_{\text{SCE}} \approx 0$) — rods harvest marginal rays efficiently for low-light sensitivity.
- **Stiles–Crawford Effect of the Second Kind (SCE-II):** Subtle perceived hue shift for oblique marginal rays because waveguide modal coupling varies with wavelength and effectively alters self-screening path length.
- **Müller Cell Light-Guiding:** In the inverted vertebrate retina, glial Müller cells span the inner layers and act as low-loss optical fibers channeling light past blood vessels and inner neurons directly onto cone inner segments (Franze et al., 2007).

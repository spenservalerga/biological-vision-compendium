# 01 — Physics of Light, Spectral Radiometry, Polarization & Environmental Light Fields

To render how any biological eye functions, the **input light field** entering the cornea, ommatidial facet, or pinhole must be physically accurate across **wavelength**, **intensity (dynamic range)**, **direction**, and **polarization state**. Standard 3-channel sRGB computer graphics destroys UV/far-red channels, discards polarization, compresses ~11 orders of magnitude of natural luminance, and bakes human CIE color-matching functions into the scene itself.

---

## 1. Spectral Representation & Band Requirements

| Regime | Wavelength Range | Biological Relevance | Recommended Sampling |
| :--- | :--- | :--- | :--- |
| **UV-B** | `280–315 nm` | Absorbed by human cornea (<295 nm) and most vertebrate lenses; transmitted in some fish, insects, jumping spiders | Optional unless modeling insect/crustacean UV-B |
| **UV-A** | `315–400 nm` | Critical for bees (~340–350 nm), birds (UVS clade ~355–380 nm), mice (~360 nm), goldfish (~360 nm), mantis shrimp (~300–360 nm), jumping spiders (~360 nm) | Mandatory: `Δλ ≤ 5 nm` (`1 nm` for sharp filter edges) |
| **Visible** | `400–700 nm` | Core photoreception across nearly all image-forming eyes | Mandatory: `Δλ ≤ 5 nm` |
| **Far-Red / NIR** | `700–1000 nm` | Deep-red opsins (dragonfish *Malacosteus* ~705 nm sensitizer, goldfish ~625 nm A2 tail), human weak NIR sensitivity (>750 nm via two-photon or long tail), ocular water absorption | Recommended for aquatic/dragonfish/two-photon work |
| **Thermal IR** | `8–14 μm` | Pit viper / boa **bolometric loreal pit organs** (thermal emission from warm prey) — *not* an opsin-based optical eye | Separate thermal emission pass |

**Minimum viable universal spectral grid:** `300–750 nm` at `Δλ = 5 nm` (91 bins). For sharp avian oil-droplet cutoffs or mantis-shrimp intrarhabdomal filters, sample at `Δλ = 1 nm` or use continuous hero-wavelength spectral Monte Carlo (Wilkie et al., 2014).

### 1.1 Spectral Reflectance & Illuminant Pitfalls
- **Never upsample sRGB textures naively to UV (`300–400 nm`)** using smooth RGB basis functions; real biological surfaces (flowers, avian plumage, butterfly wings, mantis shrimp cuticle, spider silk) have sharp structural/pigment UV reflectance edges completely uncorrelated with human RGB. Use measured spectral reflectance databases (e.g., FReD floral database, natural reflectance collections).
- **Fluorescence & bioluminescence:** Many reef fish, corals, mantis shrimp, and deep-sea organisms emit narrowband bioluminescence (~460–490 nm cyan-blue; dragonfish ~705 nm far-red) or reradiate UV as visible fluorescence. A full spectral renderer represents these with a **Reradiation Matrix** (Donaldson matrix) $M(\lambda_{\text{in}}, \lambda_{\text{out}})$ and additive spectral emission $L_e^{\text{emit}}(\lambda)$.

---

## 2. Radiometry vs. Photometry vs. Quantal Units

### 2.1 Energy Radiometry to Photon (Quantal) Flux
Visual pigments obey the **Principle of Univariance** (Rushton, 1972): once absorbed, a photon triggers a binary cis→trans isomerization independent of its energy $E = hc/\lambda$. Thus biological front-ends MUST operate in **photon (quantal) units**:

$$L_q(\lambda) = L_e(\lambda) \cdot \frac{\lambda}{hc}$$

| Quantity | Energy Basis (SI) | Photon (Quantal) Basis (SI) | Conversion (`λ` in m) |
| :--- | :--- | :--- | :--- |
| Spectral Radiance | $L_e(\lambda)$ $[\text{W}\cdot\text{m}^{-2}\cdot\text{sr}^{-1}\cdot\text{nm}^{-1}]$ | $L_q(\lambda)$ $[\text{photons}\cdot\text{s}^{-1}\cdot\text{m}^{-2}\cdot\text{sr}^{-1}\cdot\text{nm}^{-1}]$ | $L_q = L_e \cdot \frac{\lambda}{hc}$ |
| Spectral Irradiance | $E_e(\lambda)$ $[\text{W}\cdot\text{m}^{-2}\cdot\text{nm}^{-1}]$ | $E_q(\lambda)$ $[\text{photons}\cdot\text{s}^{-1}\cdot\text{m}^{-2}\cdot\text{nm}^{-1}]$ | $E_q = E_e \cdot \frac{\lambda}{hc}$ |
| Molar photon flux (visual ecology) | — | $\mu\text{mol photons}\cdot\text{m}^{-2}\cdot\text{s}^{-1}\cdot\text{nm}^{-1}$ | Divide $E_q$ by $N_A \times 10^{-6}$ ($N_A = 6.02214076\times 10^{23}$) |

**Numerical sanity check:** At $\lambda = 555\ \text{nm}$ ($5.55 \times 10^{-7}\ \text{m}$), one photon carries energy $hc/\lambda \approx 3.579 \times 10^{-19}\ \text{J}$, so $1\ \text{W}$ of 555 nm light equals $2.794 \times 10^{18}\ \text{photons/s}$.

### 2.2 Human Photometry (Do Not Use for Non-Humans)
Photometric units weight energy radiance by human luminous efficiency functions:
- **Photopic luminance (CIE 1924/1931 $V(\lambda)$, peak 555 nm):**
  $$L_v = K_m \int_{360}^{830} L_e(\lambda)\,V(\lambda)\,d\lambda, \qquad K_m = 683\ \text{lm/W}$$
- **Scotopic luminance (CIE 1951 $V'(\lambda)$, peak 507 nm):**
  $$L'_v = K'_m \int_{380}^{780} L_e(\lambda)\,V'(\lambda)\,d\lambda, \qquad K'_m = 1700\ \text{lm/W}$$
- **Retinal illuminance in Trolands (Td):**
  $$T = L_v \cdot A_{\text{pupil}} \quad [\text{cd}\cdot\text{m}^{-2}\cdot\text{mm}^2 = \text{Td}]$$
  Useful for **human** psychophysics only; **invalid** for species with different focal lengths ($f$), eye sizes, or spectral sensitivities (for those, compute retinal photon irradiance $E_q$ directly via the Land & Nilsson aperture ratio $(D/f)^2$).
- **Melanopic Equivalent Daylight Illuminance (mEDI, CIE S 026/E:2018):** Weights by ipRGC melanopsin curve peaking at `480 nm` for circadian and steady-state human pupil modeling.

### 2.3 Dynamic Range of Natural Visual Environments
Biological visual systems operate across **10–12 log units** of radiance, far exceeding any display or 8-bit render buffer:

| Environment | Typical Luminance $[\text{cd/m}^2]$ | Approximate Log$_{10}$ Luminance | Visual Regime (Human) |
| :--- | :--- | :--- | :--- |
| Overcast starlight | $10^{-6}\text{–}10^{-4}$ | $-6$ to $-4$ | Absolute scotopic threshold |
| Clear starlight | $10^{-4}\text{–}10^{-3}$ | $-4$ to $-3$ | Scotopic (rods only) |
| Full moonlight | $10^{-2}\text{–}10^{-1}$ | $-2$ to $-1$ | Scotopic / low mesopic |
| Twilight / dim street lighting | $10^{-2}\text{–}5$ | $-2$ to $+0.7$ | Mesopic (rods + cones) |
| Indoor office / room | $10\text{–}300$ | $+1$ to $+2.5$ | Photopic (cones) |
| Overcast daylight sky | $10^3\text{–}10^4$ | $+3$ to $+4$ | Photopic |
| Sunlit snow / clouds | $10^4\text{–}10^5$ | $+4$ to $+5$ | Photopic (near glare) |
| Direct solar disc | $\sim 1.6 \times 10^9$ | $+9.2$ | Retinal phototoxicity |

Within any single adapted state, humans perceive roughly **3.3 log units (~2,000:1)** of simultaneous luminance dynamic range (Jiang & Fairchild, 2021; Radonjić et al., 2011).

---

## 3. Stokes–Mueller Polarization Physics

Most invertebrates (cephalopods, insects, crustaceans, spiders) and some vertebrates possess polarization sensitivity via **dichroic microvilli** or **birefringent retarders**. Track full polarization in your path tracer using **Stokes vectors** and **$4\times 4$ Mueller matrices** (since incoherent natural sunlight and multiple scattering require Stokes–Mueller rather than coherent Jones calculus).

### 3.1 The Stokes Vector
$$\mathbf{S}(\lambda) = \begin{bmatrix} I \\ Q \\ U \\ V \end{bmatrix}$$
- $I = \langle E_x^2 + E_y^2 \rangle$: total radiance ($I \ge 0$).
- $Q = \langle E_x^2 - E_y^2 \rangle$: horizontal ($+$) vs. vertical ($-$) linear polarization.
- $U = \langle 2 E_x E_y \cos\delta \rangle$: $+45^\circ$ vs. $-45^\circ$ linear polarization.
- $V = \langle 2 E_x E_y \sin\delta \rangle$: right-circular ($+$) vs. left-circular ($-$) polarization.

Physical realizability requires $I^2 \ge Q^2 + U^2 + V^2$. Derived polarization observables:
$$\text{DoLP} = \frac{\sqrt{Q^2 + U^2}}{I}, \qquad \text{AoP} = \frac{1}{2}\operatorname{atan2}(U, Q), \qquad \text{DoCP} = \frac{V}{I}, \qquad \text{DoP} = \frac{\sqrt{Q^2 + U^2 + V^2}}{I}$$

### 3.2 Canonical Mueller Matrices

#### Coordinate Rotation Matrix $R(\theta)$
Rotating a Mueller element with matrix $M_0$ by angle $\theta$ counterclockwise in the transverse plane:
$$M(\theta) = R(-\theta)\,M_0\,R(\theta), \qquad R(\theta) = \begin{bmatrix} 1 & 0 & 0 & 0 \\ 0 & \cos 2\theta & \sin 2\theta & 0 \\ 0 & -\sin 2\theta & \cos 2\theta & 0 \\ 0 & 0 & 0 & 1 \end{bmatrix}$$

#### Partial Linear Polarizer / Dichroic Photoreceptor Analyzer
With principal intensity transmittances $T_{\max}$ (parallel to microvillar axis $\phi$) and $T_{\min}$ (perpendicular), and dichroic ratio $D = T_{\max} / T_{\min}$ (typical rhabdomeric microvilli: $D \approx 2\text{–}10$; ideal polarizer: $D \to \infty$):
$$M_{\text{pol}}(0) = \frac{1}{2}\begin{bmatrix} T_{\max} + T_{\min} & T_{\max} - T_{\min} & 0 & 0 \\ T_{\max} - T_{\min} & T_{\max} + T_{\min} & 0 & 0 \\ 0 & 0 & 2\sqrt{T_{\max} T_{\min}} & 0 \\ 0 & 0 & 0 & 2\sqrt{T_{\max} T_{\min}} \end{bmatrix}$$
The transmitted/absorbed intensity for an analyzer oriented at $\phi$ is:
$$I_{\text{out}}(\phi) = \frac{T_{\max}+T_{\min}}{2}\left[I + \frac{D - 1}{D + 1}(Q\cos 2\phi + U\sin 2\phi)\right] = \frac{T_{\max}+T_{\min}}{2}I\left[1 + \frac{D-1}{D+1}\,\text{DoLP}\cos 2(\text{AoP} - \phi)\right]$$
Note the $\cos 2(\cdot)$ periodicity: linear polarization has $180^\circ$ symmetry!

#### Linear Retarder (Waveplate)
With phase retardance $\delta$ (quarter-wave plate: $\delta = \pi/2$) and fast axis at $\theta = 0$:
$$M_{\text{ret}}(\delta, 0) = \begin{bmatrix} 1 & 0 & 0 & 0 \\ 0 & 1 & 0 & 0 \\ 0 & 0 & \cos\delta & \sin\delta \\ 0 & 0 & -\sin\delta & \cos\delta \end{bmatrix}$$
In the **mantis shrimp circular polarization sensor** (midband rows 5 & 6; Chiou et al., 2008), a birefringent R8 cell acts as a quarter-wave retarder ($\delta = \pi/2$) with fast axis rotated by $\pm 45^\circ$ relative to underlying linear-analyzing microvilli of R1–R7 (oriented at $0^\circ$ / $90^\circ$):
$$M_{\text{total}} = M_{\text{pol}}(\phi_{\text{R1-7}})\,R(-\theta_{\text{R8}})\,M_{\text{ret}}(\pi/2, 0)\,R(\theta_{\text{R8}})$$
When $\theta_{\text{R8}} = 0^\circ$ and $\phi_{\text{R1-7}} = +45^\circ$ (or equivalently $\theta_{\text{R8}} = 45^\circ$ and $\phi_{\text{R1-7}} = 0^\circ$), pure RCP $[1, 0, 0, +1]^T$ transmits with $100\%$ efficiency while pure LCP $[1, 0, 0, -1]^T$ is extinguished ($0\%$) for an ideal polarizer!

#### Fresnel Reflection & Transmission Mueller Matrices
For an isotropic dielectric interface with Fresnel amplitude coefficients $r_s, r_p$ (or $t_s, t_p$), define $R_s = |r_s|^2$, $R_p = |r_p|^2$, and phase difference $\Delta = \arg(r_p) - \arg(r_s)$ (zero below Brewster's angle, $\pi$ above, variable under total internal reflection):
$$M_{\text{Fresnel}} = \begin{bmatrix} \frac{R_s+R_p}{2} & \frac{R_s-R_p}{2} & 0 & 0 \\ \frac{R_s-R_p}{2} & \frac{R_s+R_p}{2} & 0 & 0 \\ 0 & 0 & \sqrt{R_s R_p}\cos\Delta & \sqrt{R_s R_p}\sin\Delta \\ 0 & 0 & -\sqrt{R_s R_p}\sin\Delta & \sqrt{R_s R_p}\cos\Delta \end{bmatrix}$$
Notice the $(2,3)/(3,2)$ entries: **total internal reflection** (e.g., at the underwater Snell's window boundary) or metallic/birefringent reflection generates **circular/elliptical polarization** ($V \ne 0$).

### 3.3 Natural Polarization Fields
1. **Rayleigh Sky Polarization (Celestial Compass):** Single atmospheric scattering of unpolarized sunlight produces a predictable sky polarization pattern as a function of scattering angle $\gamma$ between sun direction and viewing direction:
   $$\text{DoLP}_{\text{sky}}(\gamma) = \text{DoLP}_{\max}\,\frac{\sin^2\gamma}{1 + \cos^2\gamma}$$
   - Peak polarization ($\text{DoLP}_{\max} \approx 0.6\text{–}0.85$ in clear air, lower with aerosols/clouds) occurs in a band $90^\circ$ from the sun.
   - The **e-vector (AoP)** is always **perpendicular** to the sun–zenith/sky–observer scattering plane.
   - Used for navigation by bees, desert ants (*Cataglyphis*), dung beetles, monarch butterflies, and some birds via their Dorsal Rim Area (DRA).
2. **Specular Glare on Water & Cuticle:** At Brewster's angle $\theta_B = \arctan(n_2/n_1)$ (`53.1°` for air→water), reflected light is `100%` horizontally polarized. Polarotactic aquatic insects use this to detect water (and mistake asphalt/cars for water), while fiddler crabs and water striders suppress glare using orthogonal polarization filtering.
3. **Underwater Polarization Field:** Near-surface skies viewed through Snell's window keep strong polarization; horizontally scattered underwater sunlight creates partially horizontally polarized background space-light ($\text{DoLP} \approx 0.2\text{–}0.5$ in clear pelagic water), exploited by cephalopods and pelagic fish to break silvery camouflage or boost transparent prey contrast.
4. **Biological Circular Polarization:** Rare but real — e.g., scarab beetles (chiral helicoidal chitin) and mantis shrimp (*Gonodactylaceus falcatus*, Chiou et al. 2008; Gagnon et al. 2015) produce circularly polarized signaling reflections.

---

## 4. Atmospheric & Underwater Radiative Transfer

### 4.1 Atmospheric Transmission (Terrestrial)
- **Rayleigh scattering optical depth:** $\tau_R(\lambda) \propto \lambda^{-4}$ (strong blue/UV sky radiance, sunset reddening).
- **Mie/aerosol scattering:** weakly wavelength-dependent, strongly forward-peaked phase function (solar aureole).
- **Ozone (Chappuis & Hartley bands):** cuts off terrestrial solar UV sharply below `~295 nm`.

### 4.2 Underwater Light Transport
Underwater eyes see a radically filtered, contrast-limited, scattering-dominated environment:
1. **Spectral Downwelling Attenuation (Beer–Lambert):**
   $$E_d(z, \lambda) = E_d(0^-, \lambda)\,\exp\big(-K_d(\lambda)\,z\big)$$
   Pure water absorbs red strongly ($K_d(650\ \text{nm}) \approx 0.35\ \text{m}^{-1}$) while transmitting blue-green ($K_d(475\ \text{nm}) \approx 0.018\ \text{m}^{-1}$ in Jerlov Oceanic I). By `20–30 m` depth in clear ocean water, red light disappears almost entirely; below `~200 m` only narrowband `~475–480 nm` blue survives (driving deep-sea rhodopsins to cluster around `470–485 nm`).
2. **Jerlov Water Types:** Standard spectral classifications spanning clear pelagic ocean (**I, IA, IB, II, III**, peak transmission `450–490 nm`) to chlorophyll/CDOM-rich coastal water (**1C, 3C, 5C, 7C, 9C**, peak transmission shifting green-yellow `520–575 nm`).
3. **Snell's Window:** Above-water $180^\circ$ sky compresses into an overhead cone of half-angle $\theta_c = \arcsin(n_{\text{air}} / n_{\text{water}}) \approx 48.6^\circ$ (for $n_{\text{water}} = 1.333$). Outside this cone, rays looking upward undergo **total internal reflection** off the wavy water surface.
4. **Horizontal Contrast Decay (Duntley's Equation):**
   Along a horizontal viewing path of length $d$ with beam attenuation coefficient $c(\lambda) = a(\lambda) + b(\lambda)$ (absorption + scattering) and background space-light radiance $L_b(\lambda)$:
   $$L(d, \lambda) = L_0(\lambda)\,e^{-c(\lambda) d} + L_b(\lambda)\,\big(1 - e^{-c(\lambda) d}\big)$$
   $$C(d, \lambda) = C_0(\lambda)\,e^{-c(\lambda) d}$$
   where Weber contrast is $C = (L - L_b)/L_b$. Along non-horizontal lines of sight, replace $c$ with $c(\lambda) - K_d(\lambda)\cos\theta$ (where $\theta$ is zenith angle of look direction).
5. **Scattering Phase Function:** Underwater particulates are strongly forward-scattering (mean cosine $g \approx 0.85\text{–}0.95$). Use measured **Petzold** phase functions or a two-term Henyey–Greenstein approximation (Fournier–Forand phase function for physical accuracy) inside a volumetric path tracer.

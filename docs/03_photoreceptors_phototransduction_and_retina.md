# 03 — Photoreceptors, Phototransduction, Adaptation, Retinal Circuitry & Eye Movements

Once optics form the spectral retinal image $E_q(x, y, \lambda, t)$, biological vision diverges radically from silicon CMOS cameras. Photoreceptors sample irregularly in space and color, broaden their spectra via Beer–Lambert self-screening, inject Poisson shot noise plus thermal dark isomerizations, adapt dynamically across 10+ log units via biochemical feedback ODEs, and compress signals through opponent retinal ganglion cell (RGC) pathways modulated by continuous eye movements.

---

## 1. Visual Pigment Spectral Templates

Visual pigments consist of an **opsin** protein covalently bound to a **vitamin-A chromophore** (`A1`: 11-*cis*-retinal → rhodopsins; `A2`: 11-*cis*-3,4-dehydroretinal → porphyropsins, shifted toward red in many freshwater fish and amphibians).

### 1.1 Govardovskii et al. (2000) Universal A1 & A2 Templates
*Citation: Govardovskii, Fyhrquist, Reuter, Kuzmin & Donner (2000), Visual Neuroscience 17(4):509–528.*

Total normalized absorbance spectrum is $S(\lambda) = S_\alpha(\lambda) + S_\beta(\lambda)$, parameterized solely by peak wavelength $\lambda_{\max}$ (in nm), with dimensionless reduced coordinate:

$$x = \frac{\lambda_{\max}}{\lambda}$$

#### Main $\alpha$-Band (Identical Functional Form for A1 and A2)
$$S_\alpha(x) = \frac{1}{\exp\!\big(A(a - x)\big) + \exp\!\big(B(b - x)\big) + \exp\!\big(C(c - x)\big) + D}$$

#### Secondary $\beta$-Band (Short-Wavelength *cis*-Peak)
$$S_\beta(\lambda) = A_\beta\,\exp\!\left(-\left[\frac{\lambda - \lambda_\beta}{d}\right]^2\right)$$

#### Exact Verified Coefficients Table

| Parameter | **A1 Template (Rhodopsin)** | **A2 Template (Porphyropsin)** |
| :--- | :--- | :--- |
| $A$ | `69.7` | $62.7 + 1.834\exp\!\big((\lambda_{\max} - 625)/54.2\big)$ |
| $a$ | $0.8795 + 0.0459\exp\!\big(-(\lambda_{\max} - 300)^2 / 11940\big)$ | $0.875 + 0.0268\exp\!\big((\lambda_{\max} - 665)/40.7\big)$ |
| $B$ | `28.0` | `20.85` |
| $b$ | `0.922` | `0.9101` |
| $C$ | `-14.9` | `-10.37` |
| $c$ | `1.104` | `1.1123` |
| $D$ | `0.674` | `0.5343` |
| $A_\beta$ | `0.26` | `0.37` *(literature range 0.26–0.37)* |
| $\lambda_\beta$ | $189 + 0.315\,\lambda_{\max}$ | $216.7 + 0.287\,\lambda_{\max}$ |
| $d$ | $-40.5 + 0.195\,\lambda_{\max}$ | $317 - 1.149\,\lambda_{\max} + 0.00124\,\lambda_{\max}^2$ |

**Accuracy & UV Caveat (Stavenga, 2010):**
- For $\lambda_{\max} > 400\ \text{nm}$, Govardovskii A1/A2 matches measured absorbance across $>3$ log units (better than Stavenga et al. 1993 below $10^{-3}$).
- For **UV pigments** ($\lambda_{\max} < 350\text{–}380\ \text{nm}$), the $\beta$-band term can overlap and slightly shift the nominal peak; always validate peak wavelength and avoid extrapolating blindly below `300 nm`.

### 1.2 Invertebrate Bistable Visual Pigments (Rhodopsin ↔ Metarhodopsin)
Unlike vertebrate opsins (which bleach and require RPE regeneration), rhabdomeric invertebrate opsins are **bistable**: light converts rhodopsin ($\text{R}$, absorbance $\alpha_R$) to thermally stable metarhodopsin ($\text{M}$, absorbance $\alpha_M$), and subsequent photons convert $\text{M}$ back to $\text{R}$! Under continuous monochromatic light of wavelength $\lambda$, the steady-state metarhodopsin fraction is:

$$f_{M,e}(\lambda) = \frac{1}{1 + \phi\,\alpha_M(\lambda)/\alpha_R(\lambda)}, \qquad \phi = \frac{\gamma_M}{\gamma_R}$$

where $\phi$ is the relative quantum efficiency (often $\approx 1.0\text{–}1.2$). Example: blowfly/*Drosophila* R1–6 pair is **R486 / M575** (Stavenga, 2010).

### 1.3 Beer–Lambert Self-Screening & Pigment Co-Expression
Because photons traverse a photoreceptor outer segment of finite length $l$ and peak axial optical density $D_{\max} = \kappa l$, the **absorptance** (fraction of incident photons actually absorbed) is NOT proportional to $S(\lambda)$ — it **broadens** near the peak:

$$A(\lambda) = 1 - 10^{-D_{\max}\,S(\lambda)} \qquad (\text{single pass})$$

With a reflective **tapetum lucidum** behind the retina (cats, dogs, sharks, crocodiles), light makes a **double pass**:
$$A_{\text{2-pass}}(\lambda) = 1 - 10^{-2\,D_{\max}\,S(\lambda)}$$

- Typical human axial OD: foveal cones $D_{\max} \approx 0.35\text{–}0.50$; peripheral cones $\approx 0.20\text{–}0.30$; rods $\approx 0.35\text{–}0.40$.
- **Co-expressed opsins** (e.g., mouse M/S gradient cones) undergo **mutual self-screening**:
  $$F_i(\lambda) = \frac{D_i S_i(\lambda)}{\sum_j D_j S_j(\lambda)}\left(1 - 10^{-\sum_j D_j S_j(\lambda)}\right)$$

---

## 2. Human Photoreceptor Inventory & Color Vision Variants

| Class | Gene / Opsin | Opsin Peak $\lambda_{\max}$ (in vitro) | Corneal Peak (after lens + MPOD) | Approx. Count | Axial OD $D_{\max}$ | Role |
| :--- | :--- | :---: | :---: | :---: | :---: | :--- |
| **L-cone** | *OPN1LW* | `~558.9 nm` | `~566–570 nm` | ~60% of cones | `0.35–0.50` | Photopic luminance & L−M opponency |
| **M-cone** | *OPN1MW* | `~530.3 nm` | `~540–545 nm` | ~32% of cones | `0.35–0.50` | Photopic luminance & L−M opponency |
| **S-cone** | *OPN1SW* | `~420.7 nm` | `~440–445 nm` | ~5–8% of cones | `0.30–0.40` | Blue-yellow S−(L+M) opponency |
| **Rod** | *RHO* | `~498 nm` | `~507 nm` | `~92 million` | `0.35–0.40` | Scotopic & low mesopic vision |
| **ipRGC** | *OPN4* (melanopsin) | `~480 nm` | `~490 nm` | `~1–3%` of RGCs | very low (`<0.01`) | Circadian rhythm & steady-state pupil |

*(Source: Stockman & Sharpe 2000; Curcio et al. 1990; Lucas et al. 2014. Note: Individual L:M cone ratios vary hugely across normal trichromats — from ~`1:1` to `>16:1`, mean ~`2:1`, Roorda & Williams 1999.)*

### 2.1 Color Vision Deficiencies (CVD) & Tetrachromacy
- **Dichromacy** (~2% of males): missing L (**protanopia**), M (**deuteranopia**), or S (**tritanopia**). For *visualization*, project LMS cone-space onto the observer's confusion planes passing through white and anchoring monochromatic yellow/blue (Brettel, Viénot & Mollon, 1997).
- **Anomalous trichromacy** (~6% of males): shifted M′ (deuteranomaly) or L′ (protanomaly) peak by `2–12 nm` (Machado, Oliveira & Fernandes, 2009 spectral-shift simulation).
- **Functional human tetrachromacy:** Rare heterozygous females carrying two distinct L-opsin alleles on opposite X chromosomes; requires neural post-receptoral comparison (not just 4 opsins) to demonstrate behavioral tetrachromacy.

---

## 3. Human Photoreceptor & RGC Topography

### 3.1 Curcio et al. (1990) Empirical Counts
- **Total cones:** mean **`4.6 million`** (range `4.08–5.29 million`).
- **Peak foveal cone density:** mean **`199,000 cones/mm²`** (range `100,000–324,000 cones/mm²`; **`14,804.6 cones/deg²`** in Watson 2014).
- **Rod-free foveola:** central `~0.35 mm` (`~1.25°` diameter).
- **S-cone-free tritanopic zone:** central `~20 arcmin` (`~0.33°`) contains virtually zero S-cones.
- **Total rods:** mean **`92 million`** (range `77.9–107.3 million`). Rods surge rapidly outside foveola, peaking at **`~150,000–170,000 rods/mm²`** at **`~18°–20°` eccentricity** (ring around optic nerve), then tapering to `~30,000–50,000 rods/mm²` in far periphery.

### 3.2 Watson (2014) Retinal Ganglion Cell Receptive Field (RGCf) Density Formula
*Citation: Watson (2014), Journal of Vision 14(7):15. Maps visual-field eccentricity $r$ (degrees) directly to local receptive-field density (already correcting for centrifugal **Henle fiber displacement** of RGC bodies up to `~13°–17°`, Drasdo et al. 2007!).*

$$d_{gf}(r, k) = d_{gf}(0)\left[a_k\left(1 + \frac{r}{r_{2,k}}\right)^{-2} + (1 - a_k)\exp\!\left(-\frac{r}{r_{e,k}}\right)\right] \qquad [\text{deg}^{-2}]$$

- Foveal peak total RGCf density: $d_{gf}(0) = 2 \times 1.12 \times 14804.6 = \mathbf{33{,}163.2\ \text{deg}^{-2}}$.
- Midget RGC (mRGCf) fraction:
  $$f(r) = \frac{f(0)}{1 + r / r_m}, \qquad f(0) = \frac{1}{1.12} = 0.8928, \quad r_m = 41.03^\circ$$
- Local mRGCf density: $d_{mf}(r, k) = f(r)\,d_{gf}(r, k)$ (combined ON + OFF mosaics).
- **Meridian parameters** (*visual-field* coordinates!):

| Index $k$ | Visual-Field Meridian | Corresponding Retina | $a_k$ | $r_{2,k}$ (deg) | $r_{e,k}$ (deg) |
| :---: | :--- | :--- | :---: | :---: | :---: |
| `1` | **Temporal VF** | Nasal retina | `0.9851` | `1.058` | `22.14` |
| `2` | **Superior VF** | Inferior retina | `0.9935` | `1.035` | `16.35` |
| `3` | **Nasal VF** | Temporal retina | `0.9729` | `1.084` | `7.633` |
| `4` | **Inferior VF** | Superior retina | `0.9960` | `0.9932` | `12.13` |

- **Single-polarity (ON *or* OFF) mRGCf spacing & Nyquist limit:**
  - Square-grid spacing: $s_{\text{sq}} = 1 / \sqrt{d_{mf}/2}$, Nyquist limit $\nu_N = \frac{1}{2}\sqrt{d_{mf}/2}$ (**`60.8 cpd`** at fovea).
  - Hexagonal spacing: $s_{\text{hex}} = \sqrt{\frac{2}{\sqrt{3}(d_{mf}/2)}}$, Nyquist limit $\nu_N = \frac{1}{\sqrt{3}\,s_{\text{hex}}} = \sqrt{\frac{d_{mf}}{4\sqrt{3}}}$ (**`65.4 cpd`** at fovea; **`2.06 cpd`** at `30°` nasal VF — matches Thibos/modified-Barten published `2.05 cpd`!).
- **Blind spot:** Cut out an ellipse centered at `(x = +15.0° temporal VF, y = -1.5° inferior VF)` with semi-axes `~2.5° × 3.5°`.
- **Full tabulated lookup:** See [`data/human_retinal_topography.csv`](../data/human_retinal_topography.csv).

### 3.3 Procedural Irregular Mosaic Synthesis
Real retinas are **not** strict Cartesian grids (which produce unnatural Moiré aliasing!). Follow the **ISETBio** strategy (Cottaris et al., 2019):
1. Seed a hexagonal lattice warped radially to match local target density $d(x,y)$.
2. Run 50–100 iterations of **repulsive particle / Lloyd Voronoi relaxation** weighted by $d(x,y)$ to produce locally crystalline hexagonal patches with organic disclinations (eliminating coherent Moiré fringes).
3. Assign L/M/S identities stochastically respecting the S-cone-free foveola and semi-regular S-cone repulsion (`min_dist` exclusion).

---

## 4. Quantum Catch, Noise, Phototransduction ODEs & Adaptation

### 4.1 Expected Isomerizations & Noise
For photoreceptor $i$ with effective collecting area $A_{\text{collect}, i}$ (inner segment area $\times$ Stiles–Crawford efficiency $\times$ waveguide factor), exposure/integration step $\Delta t$, and pigment quantum efficiency of isomerization $\gamma \approx 0.67$:

$$\bar{R}^*_i = \Delta t \cdot A_{\text{collect}, i} \int_{300}^{750} E_{q,\text{ret}}(\lambda)\,\gamma\,A_i(\lambda)\,d\lambda$$

**Physical noise sources (cannot be omitted in low-light rendering!):**
1. **Photon (Poisson) shot noise:** $R^*_i \sim \operatorname{Poisson}(\bar{R}^*_i)$. Limits absolute and low-light sensitivity (Rose–de Vries law: $\Delta I / I \propto 1/\sqrt{I}$).
2. **Thermal ("dark") isomerizations:** Spontaneous opsin flips indistinguishable from real photons:
   - Human/primate **rods:** $R_{\text{dark}} \approx 0.004\text{–}0.01\ \text{R}^*/\text{rod/s}$ (Baylor et al., 1980).
   - Human/primate **cones:** equivalent dark light $\approx 10^2\text{–}10^3\ \text{R}^*/\text{cone/s}$ (far noisier, setting the cone floor!).
3. **Channel / synaptic noise:** Additional Gaussian/multiplicative noise in CNG channels and inner retina.

### 4.2 Biochemical Cascade (Pugh & Lamb, 1993, 2000)
Single-photon amplification follows a 3-stage G-protein cascade in the outer segment:
1. $R^* \xrightarrow{\nu_G} G^*$ (transducin activation, rate $\sim 10^2\text{–}10^3\ \text{s}^{-1}$ per $R^*$)
2. $G^* \to \text{PDE}^*$ (phosphodiesterase hydrolyzes cGMP)
3. Reduced $[\text{cGMP}]$ closes cyclic-nucleotide-gated ($\text{CNG}$) channels (Hill coefficient $n_c \approx 3$), hyperpolarizing the cell from dark current $I_{\text{dark}}$:
   $$I(t) = I_{\text{dark}}\left(\frac{[\text{cGMP}](t)}{[\text{cGMP}]_{\text{dark}}}\right)^{n_c}$$
4. Falling intracellular $[\text{Ca}^{2+}]$ triggers **negative feedback** via GCAPs (activating guanylate cyclase to restore cGMP), recoverin (inhibiting rhodopsin kinase), and calmodulin (increasing CNG affinity), creating rapid light adaptation and biphasic impulse responses.

### 4.3 Simulation-Ready Dynamical Adaptation ODE (Clark et al. 2013; van Hateren 2005)
For real-time or full-frame simulations, solving the full spatial PDE is unnecessary. The **Clark et al. (2013) dynamical adaptation (DA)** two-state ODE accurately reproduces Weber–Fechner gain scaling, response speed-up under bright light, and biphasic overshoot/undershoot:

$$\tau_y \frac{dy}{dt} = \alpha_y\,I(t) - y(t), \qquad \tau_z \frac{dz}{dt} = \alpha_z\,I(t) - z(t)$$
$$r(t) = \frac{\alpha\,y(t)}{1 + \beta\,z(t)}$$

*(Or equivalently using cascaded low-pass filtering for $y$ and $z$, with $\tau_z > \tau_y$.)*
- **Steady-state Weber–Fechner compression:** When $I(t) = I_0$ is constant and $\beta \alpha_z I_0 \gg 1$, the gain to small modulations $\Delta I$ scales as $\frac{\partial r}{\partial I} \propto \frac{1}{1 + \beta\alpha_z I_0}$ → **contrast invariance**!
- **Typical cone timescales:** $\tau_y \approx 5\text{–}15\ \text{ms}$, $\tau_z \approx 30\text{–}100\ \text{ms}$. **Typical rod timescales:** $\tau_y \approx 40\text{–}120\ \text{ms}$, $\tau_z \approx 200\text{–}600\ \text{ms}$.
- **Static Naka–Rushton nonlinearity** (for steady-state snapshots):
  $$R(I) = R_{\max}\,\frac{I^n}{I^n + \sigma^n}, \qquad n \approx 0.7\text{–}1.0$$
  where semi-saturation $\sigma$ shifts upward with adapting background $I_{\text{bg}}$.

### 4.4 Photopigment Bleaching & Regeneration Kinetics
At high retinal illuminance (`>10^4 Td`), a significant fraction $(1 - p)$ of vertebrate photopigment becomes bleached, reducing absorptance AND causing lingering **afterimages** / dark adaptation delay:

$$\frac{dp}{dt} = \frac{1 - p}{\tau_{\text{regen}}} - \frac{I}{Q_e}\,p$$

- **Cones:** $\tau_{\text{regen}} \approx 100\text{–}150\ \text{s}$ (cone branch finishes in `~5–10 min`).
- **Rods:** $\tau_{\text{regen}} \approx 400\text{–}570\ \text{s}$ (Lamb & Pugh 2006 rate-limited recovery: ~`50%` at `6.6 min`, `90%` at `13.7 min`, `99%` at `18.9 min`; full behavioral dark adaptation takes `~25–40 min`!).
- **Mesopic transition & Purkinje shift (`0.005–5 cd/m²`, CIE 191:2010):** Both rods (via AII amacrine cells into cone bipolars) and cones drive output. Effective luminous peak shifts from `555 nm` (photopic) toward **`507 nm`** (scotopic), making blues/greens appear relatively brighter than reds at dusk.

---

## 5. Retinal Neural Encoding & Color Discrimination

### 5.1 Major Primate RGC Pathways
| Pathway | Approx. % RGCs | Chromatic Input | Spatial / Temporal Character | Functional Role |
| :--- | :---: | :--- | :--- | :--- |
| **Midget (P)** | `~70–80%` | **L − M** (fovea); mixed in periphery | Smallest RFs (1:1 foveal private line), sustained | High-acuity form & red-green color |
| **Parasol (M)** | `~8–10%` | **L + M** (achromatic) | Large RFs, fast transient biphasic, high contrast gain | Motion, flicker, low-contrast edges |
| **Small Bistratified (K)** | `~5–10%` | **S − (L + M)** | Broad RF, sustained ON-blue / OFF-yellow | Blue-yellow color opponency |
| **ipRGC** | `~1–3%` | Melanopsin + rod/cone | Very large dendritic fields, ultra-slow | Pupil size, circadian entrainment |

### 5.2 Spatiotemporal Filtering & LNP / GLM Spiking Model
Model each RGC $j$ using a **Difference-of-Gaussians (DoG)** spatial receptive field plus a biphasic temporal filter $h(t)$ (Pillow et al., 2008):

$$K_{\text{DoG}}(x, y) = w_c\,\frac{1}{2\pi\sigma_c^2}\exp\!\left(-\frac{x^2+y^2}{2\sigma_c^2}\right) - w_s\,\frac{1}{2\pi\sigma_s^2}\exp\!\left(-\frac{x^2+y^2}{2\sigma_s^2}\right)$$

Typical ratios: $\sigma_s / \sigma_c \approx 3\text{–}6$, surround balance $w_s / w_c \approx 0.7\text{–}1.0$ (strong lateral inhibition attenuates DC and enhances edges). Pass the linearly filtered drive plus spike-history refractory filter $h_{\text{ref}}$ through an exponential (or softplus) nonlinearity to obtain instantaneous firing rate $\lambda_j(t)$:
$$\lambda_j(t) = \exp\!\big(K_j * \mathbf{r}(t) + h_{\text{ref}} * s_j(t) + b_j\big), \qquad s_j(t) \sim \operatorname{Poisson}(\lambda_j(t)\,\Delta t)$$

### 5.3 Vorobyev & Osorio (1998) Receptor Noise-Limited (RNL) Color Model
*Citation: Vorobyev & Osorio (1998), Proc. R. Soc. B 265:351–358. The gold standard for quantifying **color discriminability in Just-Noticeable Differences (JNDs)** for any $n$-chromat.*

1. Compute von-Kries adapted relative quantum catches for two stimuli $a, b$:
   $$q_{i,s} = \frac{Q_{i,s}}{Q_{i,\text{bg}}}, \qquad \Delta f_i = \ln\!\left(\frac{q_{i,a}}{q_{i,b}}\right)$$
2. Compute receptor noise (Weber fraction) $e_i$ from relative abundance $\eta_i$ and single-cone noise $\omega$:
   $$e_i = \frac{\omega}{\sqrt{\eta_i}} \qquad (\text{bright light; add } 1/Q_i \text{ shot-noise term in dim light})$$
   Typical bright-light human/avian estimates: $\omega \approx 0.05\text{–}0.10$ (humans: $e_L \approx 0.015\text{–}0.02, e_M \approx 0.02, e_S \approx 0.08$).
3. Generalized $n$-receptor chromatic distance $\Delta S$ (invariant to luminance scaling!):
   - **Dichromat ($n=2$):** $\Delta S = \frac{|\Delta f_1 - \Delta f_2|}{\sqrt{e_1^2 + e_2^2}}$
   - **Trichromat ($n=3$):**
     $$\Delta S^2 = \frac{e_1^2(\Delta f_3 - \Delta f_2)^2 + e_2^2(\Delta f_3 - \Delta f_1)^2 + e_3^2(\Delta f_1 - \Delta f_2)^2}{(e_1 e_2)^2 + (e_1 e_3)^2 + (e_2 e_3)^2}$$
   - **General $n$-chromat (exact matrix form, works for tetrachromats & $n > 4$):** Let $E = \operatorname{diag}(e_1^2, \dots, e_n^2)$ and $\mathbf{1} = [1,\dots,1]^T$. Projecting out the achromatic axis $\mathbf{1}$ gives:
     $$\Delta S^2 = \Delta \mathbf{f}^T E^{-1} \Delta \mathbf{f} - \frac{(\mathbf{1}^T E^{-1} \Delta \mathbf{f})^2}{\mathbf{1}^T E^{-1} \mathbf{1}}$$
   - **Interpretation:** $\Delta S < 1$ JND is indistinguishable; $\Delta S = 1\text{–}3$ JND is near threshold; $\Delta S > 5$ JND is clearly distinct.

---

## 6. Temporal Vision, Spatiotemporal CSF & Eye Movements

- **Critical Flicker Fusion (CFF) & Ferry–Porter Law:** $\text{CFF} \approx a \log_{10}(L) + b$. Human foveal CFF peaks around **`~50–65 Hz`** (up to `~90 Hz` in bright peripheral vision); diurnal flies/honeybees reach **`200–300 Hz`**; deep-sea/toads drop to **`<10–20 Hz`**.
- **Kelly (1979) / Barten (1999) CSF:** Human spatial contrast sensitivity peaks at **`~3–6 cpd`** (photopic) and drops both at low spatial frequencies (lateral inhibition) and high frequencies (optical MTF + neural noise).
- **Macro Eye Movements:**
  - **Saccades** (Bahill et al., 1975 main sequence): duration $D(\text{ms}) \approx 2.2\,A^\circ + 21$; peak velocity up to **`500–700°/s`**; accompanied by **saccadic suppression** (~`0.5–1.0` log unit drop in M-pathway sensitivity around saccade onset).
  - **Smooth pursuit**, **Vestibulo-Ocular Reflex (VOR)** (stabilizes retinal slip during head rotation), and **Vergence** (binocular depth alignment).
- **Fixational Eye Movements (Rucci & Victor, 2015):** Even during steady fixation, the eye never sits still!
  - **Ocular drift:** Brownian-like random walk (`D ≈ 10–30 arcmin²/s`, velocity `~0.5°/s`), transforming spatial patterns into temporal modulations that **whiten** natural image $1/f^2$ spectra and enhance fine high-frequency edges!
  - **Microsaccades:** `1–3 Hz`, amplitude `5–60 arcmin`.
  - **Ocular tremor:** `30–100 Hz`, tiny amplitude (`<1 arcmin`).
  - *Rendering implication:* Static frozen eyes quickly fade via retinal adaptation (Troxler fading); **injecting drift/microsaccades into a Clark ODE retinal pipeline naturally produces sharp edge encoding!**

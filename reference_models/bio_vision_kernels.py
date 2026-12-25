"""Zero-dependency reference physics & biology kernels for the Biological Vision Compendium.

All functions use Python 3.12 standard library only and follow explicit SI / optical units:
- Wavelengths in nm (except where noted in dispersion formulas converting to um internally).
- Human schematic eye geometry in mm; +z runs from anterior corneal vertex toward retina.
- Visual-field meridians for Watson (2014): 'temporal', 'superior', 'nasal', 'inferior'.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Dict, List, Sequence, Tuple

# Exact SI (2019) physical constants
PLANCK_H_J_S: float = 6.62607015e-34
SPEED_OF_LIGHT_M_S: float = 2.99792458e8
HC_J_NM: float = PLANCK_H_J_S * SPEED_OF_LIGHT_M_S * 1e9  # ~1.98644586e-16 J*nm

# Watson (2014) J. Vis. 14(7):15 meridian parameters (visual-field coordinates)
WATSON_2014_MERIDIANS: Dict[str, Tuple[float, float, float]] = {
    "temporal": (0.9851, 1.058, 22.14),   # nasal retina
    "superior": (0.9935, 1.035, 16.35),   # inferior retina
    "nasal": (0.9729, 1.084, 7.633),      # temporal retina
    "inferior": (0.9960, 0.9932, 12.13),  # superior retina
}
WATSON_DGF0_DEG2: float = 33163.2  # 2 * 1.12 * 14804.6
WATSON_F0: float = 1.0 / 1.12
WATSON_RM_DEG: float = 41.03


# ---------------------------------------------------------------------------
# 1. Radiometry & Photopigments
# ---------------------------------------------------------------------------

def energy_to_photon_flux(irradiance_w_m2_nm: float, wavelength_nm: float) -> float:
    """Convert spectral energy irradiance/radiance to photon (quantal) flux."""
    if wavelength_nm <= 0.0:
        raise ValueError("wavelength_nm must be positive")
    return irradiance_w_m2_nm * (wavelength_nm / HC_J_NM)


def govardovskii_a1(wavelength_nm: float, lambda_max_nm: float, include_beta: bool = True) -> float:
    """Govardovskii et al. (2000) normalized absorbance template for A1 (rhodopsin) pigments."""
    x = lambda_max_nm / wavelength_nm
    a = 0.8795 + 0.0459 * math.exp(-((lambda_max_nm - 300.0) ** 2) / 11940.0)
    A, B, b, C, c, D = 69.7, 28.0, 0.922, -14.9, 1.104, 0.674
    denom = math.exp(min(700.0, A * (a - x))) + math.exp(min(700.0, B * (b - x))) + math.exp(max(-700.0, min(700.0, C * (c - x)))) + D
    s_alpha = 1.0 / denom
    if not include_beta:
        return s_alpha
    a_beta = 0.26
    lambda_beta = 189.0 + 0.315 * lambda_max_nm
    d_beta = -40.5 + 0.195 * lambda_max_nm
    s_beta = a_beta * math.exp(-((wavelength_nm - lambda_beta) / d_beta) ** 2)
    return s_alpha + s_beta


def govardovskii_a2(wavelength_nm: float, lambda_max_nm: float, include_beta: bool = True) -> float:
    """Govardovskii et al. (2000) normalized absorbance template for A2 (porphyropsin) pigments."""
    x = lambda_max_nm / wavelength_nm
    A = 62.7 + 1.834 * math.exp((lambda_max_nm - 625.0) / 54.2)
    a = 0.875 + 0.0268 * math.exp((lambda_max_nm - 665.0) / 40.7)
    B, b, C, c, D = 20.85, 0.9101, -10.37, 1.1123, 0.5343
    denom = math.exp(min(700.0, A * (a - x))) + math.exp(min(700.0, B * (b - x))) + math.exp(max(-700.0, min(700.0, C * (c - x)))) + D
    s_alpha = 1.0 / denom
    if not include_beta:
        return s_alpha
    a_beta = 0.37
    lambda_beta = 216.7 + 0.287 * lambda_max_nm
    d_beta = 317.0 - 1.149 * lambda_max_nm + 0.00124 * (lambda_max_nm ** 2)
    s_beta = a_beta * math.exp(-((wavelength_nm - lambda_beta) / d_beta) ** 2)
    return s_alpha + s_beta


def absorptance_beer_lambert(relative_absorbance: float, axial_od: float, double_pass: bool = False) -> float:
    """Convert normalized opsin absorbance S(lambda) to Beer-Lambert absorptance A(lambda)."""
    passes = 2.0 if double_pass else 1.0
    return 1.0 - 10.0 ** (-passes * axial_od * relative_absorbance)


def oil_droplet_transmittance(wavelength_nm: float, lambda_0: float, b_mid: float) -> float:
    """Hart & Vorobyev (2005) avian carotenoid oil-droplet long-pass transmittance."""
    inner = max(-700.0, min(700.0, -b_mid * (wavelength_nm - lambda_0)))
    return math.exp(-math.exp(inner))


# ---------------------------------------------------------------------------
# 2. Pre-Retinal Media, Pupil, Waveguide & Disability Glare
# ---------------------------------------------------------------------------

def van_de_kraats_media_od(wavelength_nm: float, age_years: float = 25.0) -> float:
    """Human ocular media optical density using van de Kraats & van Norren (2007) templates.

    Uses the 5 spectral templates (M_RL, M_TP, M_LY, M_LOUV, M_LO) with representative
    quadratic age-scaling coefficients yielding standard media OD across 300-700 nm.
    """
    m_rl = (400.0 / wavelength_nm) ** 4
    m_tp = 10.68 * math.exp(-((0.057 * (wavelength_nm - 273.0)) ** 2))
    m_ly = 2.13 * math.exp(-((0.029 * (wavelength_nm - 370.0)) ** 2))
    m_louv = 11.95 * math.exp(-((0.021 * (wavelength_nm - 325.0)) ** 2))
    m_lo = 1.43 * math.exp(-((0.008 * (wavelength_nm - 325.0)) ** 2))

    # Representative aging density weights consistent with van de Kraats & van Norren (2007) trends
    age2 = age_years * age_years
    d_rl = 0.08 + 5.5e-5 * age2
    d_tp = 0.25 + 1.0e-5 * age2
    d_ly = max(0.15, 0.90 - 1.2e-4 * age2)
    d_louv = 0.10 + 1.8e-4 * age2
    d_lo = 0.04 + 1.5e-4 * age2
    return d_rl * m_rl + d_tp * m_tp + d_ly * m_ly + d_louv * m_louv + d_lo * m_lo


def macular_pigment_od(eccentricity_deg: float, peak_od: float = 0.35, e0_deg: float = 1.7) -> float:
    """Macular pigment peak optical density (~460 nm) as a function of eccentricity."""
    return peak_od * math.exp(-abs(eccentricity_deg) / e0_deg)


def cie_disability_glare_psf(theta_deg: float, age_years: float = 25.0, pigment_factor: float = 0.5) -> float:
    """CIE 146:2002 / Vos & van den Berg (1999) general disability glare PSF [cd/m^2 per lx].

    Valid for 0.1 deg < theta_deg < 100 deg.
    pigment_factor p: 0.0 (very dark eyes), 0.5 (brown), 1.0 (blue-green), 1.2 (light blue).
    """
    th = max(0.1, theta_deg)
    age_term = 1.0 + (age_years / 62.5) ** 4
    return 10.0 / (th ** 3) + (5.0 / (th ** 2) + 0.1 * pigment_factor / th) * age_term + 0.0025 * pigment_factor


def watson_yellott_2012_pupil_diameter(
    luminance_cd_m2: float,
    field_area_deg2: float,
    age_years: float = 25.0,
    binocular: bool = True,
) -> float:
    """Watson & Yellott (2012) unified formula for steady-state light-adapted human pupil diameter (mm)."""
    y0 = 28.58
    m_e = 1.0 if binocular else 0.1
    f_flux = max(1e-12, luminance_cd_m2 * field_area_deg2 * m_e)
    term = (f_flux / 846.0) ** 0.41
    d_sd = 7.75 - 5.75 * term / (term + 2.0)
    age_shift = (age_years - y0) * (0.02132 - 0.009562 * d_sd)
    return max(1.5, min(9.0, d_sd + age_shift))


def stiles_crawford_efficiency(pupil_radius_mm: float, rho: float = 0.05) -> float:
    """Stiles-Crawford Effect I relative luminous efficiency for a ray at radial offset r (mm)."""
    return 10.0 ** (-rho * (pupil_radius_mm ** 2))


# ---------------------------------------------------------------------------
# 3. Retinal Topography & Universal Sensitivity
# ---------------------------------------------------------------------------

def watson_2014_rgcf_density(eccentricity_deg: float, meridian: str = "temporal") -> float:
    """Total RGC receptive-field density [deg^-2] per Watson (2014) in visual-field coords."""
    if meridian not in WATSON_2014_MERIDIANS:
        raise ValueError(f"Unknown meridian: {meridian}")
    a_k, r2_k, re_k = WATSON_2014_MERIDIANS[meridian]
    r = abs(eccentricity_deg)
    return WATSON_DGF0_DEG2 * (a_k * ((1.0 + r / r2_k) ** -2) + (1.0 - a_k) * math.exp(-r / re_k))


def watson_2014_mrgcf_density(eccentricity_deg: float, meridian: str = "temporal") -> float:
    """Combined ON+OFF midget RGC receptive-field density [deg^-2] per Watson (2014)."""
    r = abs(eccentricity_deg)
    f_midget = WATSON_F0 / (1.0 + r / WATSON_RM_DEG)
    return f_midget * watson_2014_rgcf_density(r, meridian)


def mrgcf_nyquist_cpd(eccentricity_deg: float, meridian: str = "temporal", hexagonal: bool = True) -> float:
    """Single-polarity (ON or OFF) mRGCf Nyquist spatial resolution limit [cpd]."""
    d_single = 0.5 * watson_2014_mrgcf_density(eccentricity_deg, meridian)
    if hexagonal:
        return math.sqrt(d_single / (2.0 * math.sqrt(3.0)))
    return 0.5 * math.sqrt(d_single)


def land_nilsson_sensitivity(
    aperture_um: float,
    focal_length_um: float,
    receptor_diam_um: float,
    k_per_um: float,
    length_um: float,
    broadband: bool = True,
) -> float:
    """Land (1981) / Land & Nilsson (2012) optical sensitivity S [um^2 * sr]."""
    kl = k_per_um * length_um
    if broadband:
        delta_rho = receptor_diam_um / focal_length_um
        return ((math.pi / 4.0) ** 2) * (aperture_um ** 2) * (delta_rho ** 2) * (kl / (2.3 + kl))
    return ((math.pi / 4.0) ** 2) * ((aperture_um / focal_length_um) ** 2) * (receptor_diam_um ** 2) * (1.0 - math.exp(-kl))


# ---------------------------------------------------------------------------
# 4. Exact Meridional Conicoid + GRIN Raytracers
# ---------------------------------------------------------------------------

def _conic_sag_and_slope(y: float, radius: float, conic_q: float) -> Tuple[float, float]:
    """Return conicoid sag z(y) and dz/dy for a meridional ray at height y."""
    c = 1.0 / radius
    rad = 1.0 - (1.0 + conic_q) * (c * y) ** 2
    if rad <= 0.0:
        raise ValueError(f"Ray height y={y} exceeds conicoid real domain (R={radius}, Q={conic_q})")
    s = math.sqrt(rad)
    z = (c * y * y) / (1.0 + s)
    dz_dy = (c * y) / s
    return z, dz_dy


def _snell_2d(dy: float, dz: float, nx: float, nz: float, n1: float, n2: float) -> Tuple[float, float]:
    """2D vector Snell refraction; normal (nx, nz) will be oriented against incoming direction."""
    mag_d = math.hypot(dy, dz)
    dy, dz = dy / mag_d, dz / mag_d
    mag_n = math.hypot(nx, nz)
    nx, nz = nx / mag_n, nz / mag_n
    cos_i = -(dy * nx + dz * nz)
    if cos_i < 0.0:
        nx, nz = -nx, -nz
        cos_i = -cos_i
    eta = n1 / n2
    k = 1.0 - eta * eta * (1.0 - cos_i * cos_i)
    if k < 0.0:
        # Total internal reflection
        ry = dy + 2.0 * cos_i * nx
        rz = dz + 2.0 * cos_i * nz
        return ry, rz
    c2 = math.sqrt(k)
    ty = eta * dy + (eta * cos_i - c2) * nx
    tz = eta * dz + (eta * cos_i - c2) * nz
    mag_t = math.hypot(ty, tz)
    return ty / mag_t, tz / mag_t


def _intersect_conic_2d(
    y0: float, z0: float, dy: float, dz: float, z_vertex: float, radius: float, conic_q: float
) -> Tuple[float, float, float]:
    """Intersect 2D ray with conicoid centered at z_vertex via Newton iterations."""
    s = (z_vertex - z0) / dz
    for _ in range(12):
        y = y0 + s * dy
        z = z0 + s * dz
        sag, dz_dy = _conic_sag_and_slope(y, radius, conic_q)
        f = (z - z_vertex) - sag
        df_ds = dz - dz_dy * dy
        step = f / df_ds
        s -= step
        if abs(step) < 1e-12:
            break
    y = y0 + s * dy
    z = z0 + s * dz
    _, dz_dy = _conic_sag_and_slope(y, radius, conic_q)
    return y, z, dz_dy


def _rk4_grin_step(
    y: float, z: float, ty: float, tz: float, dt: float, grad_fn
) -> Tuple[float, float, float, float]:
    """Single Sharma et al. (1982) RK4 step for dr/dt = T, dT/dt = n * grad(n)."""
    def deriv(yy: float, zz: float, tyy: float, tzz: float) -> Tuple[float, float, float, float]:
        n, dny, dnz = grad_fn(yy, zz)
        return tyy, tzz, n * dny, n * dnz

    k1 = deriv(y, z, ty, tz)
    k2 = deriv(y + 0.5 * dt * k1[0], z + 0.5 * dt * k1[1], ty + 0.5 * dt * k1[2], tz + 0.5 * dt * k1[3])
    k3 = deriv(y + 0.5 * dt * k2[0], z + 0.5 * dt * k2[1], ty + 0.5 * dt * k2[2], tz + 0.5 * dt * k2[3])
    k4 = deriv(y + dt * k3[0], z + dt * k3[1], ty + dt * k3[2], tz + dt * k3[3])
    y_n = y + (dt / 6.0) * (k1[0] + 2.0 * k2[0] + 2.0 * k3[0] + k4[0])
    z_n = z + (dt / 6.0) * (k1[1] + 2.0 * k2[1] + 2.0 * k3[1] + k4[1])
    ty_n = ty + (dt / 6.0) * (k1[2] + 2.0 * k2[2] + 2.0 * k3[2] + k4[2])
    tz_n = tz + (dt / 6.0) * (k1[3] + 2.0 * k2[3] + 2.0 * k3[3] + k4[3])
    return y_n, z_n, ty_n, tz_n


def liou_brennan_dispersion_shift(wavelength_nm: float) -> float:
    """Liou & Brennan (1997) chromatic index offset relative to 555 nm (valid 400-700 nm)."""
    lam = wavelength_nm * 1e-3  # um
    return 0.0512 - 0.1455 * lam + 0.0961 * (lam ** 2)


def trace_liou_brennan_ray(
    y0_mm: float,
    slope0: float = 0.0,
    wavelength_nm: float = 555.0,
    z_start_mm: float = -5.0,
) -> Dict[str, float]:
    """Trace an exact 2D meridional ray through the Liou & Brennan (1997) GRIN eye model.

    Returns exit position/direction after posterior lens and axial focus position z_focus_mm.
    """
    dn = liou_brennan_dispersion_shift(wavelength_nm)
    n_air = 1.0
    n_cornea = 1.376 + dn
    n_aqueous = 1.336 + dn
    n_vitreous = 1.336 + dn

    # Surface vertices (mm)
    z_c1 = 0.0
    z_c2 = 0.50
    z_l1 = 0.50 + 3.16          # 3.66 mm (anterior lens vertex, local z_A = 0)
    z_eq = z_l1 + 1.59          # 5.25 mm (lens equator plane, local z_P = 0)
    z_l2 = z_eq + 2.43          # 7.68 mm (posterior lens vertex)

    dy = slope0 / math.hypot(1.0, slope0)
    dz = 1.0 / math.hypot(1.0, slope0)
    y, z = y0_mm, z_start_mm

    # 1. Anterior cornea
    y, z, dz_dy = _intersect_conic_2d(y, z, dy, dz, z_c1, 7.77, -0.18)
    dy, dz = _snell_2d(dy, dz, -dz_dy, 1.0, n_air, n_cornea)

    # 2. Posterior cornea
    y, z, dz_dy = _intersect_conic_2d(y, z, dy, dz, z_c2, 6.40, -0.60)
    dy, dz = _snell_2d(dy, dz, -dz_dy, 1.0, n_cornea, n_aqueous)

    # 3. Anterior lens entry (Grad A: local z_A starts at 0 at z_l1)
    y, z, dz_dy = _intersect_conic_2d(y, z, dy, dz, z_l1, 12.40, -0.94)

    def grad_a(yy: float, zz: float) -> Tuple[float, float, float]:
        za = zz - z_l1
        n = (1.368 + dn) + 0.049057 * za - 0.015427 * za * za - 0.001978 * yy * yy
        return n, -2.0 * 0.001978 * yy, 0.049057 - 2.0 * 0.015427 * za

    def grad_p(yy: float, zz: float) -> Tuple[float, float, float]:
        zp = zz - z_eq
        n = (1.407 + dn) - 0.006605 * zp * zp - 0.001978 * yy * yy
        return n, -2.0 * 0.001978 * yy, -2.0 * 0.006605 * zp

    n_entry, _, _ = grad_a(y, z)
    dy, dz = _snell_2d(dy, dz, -dz_dy, 1.0, n_aqueous, n_entry)
    ty, tz = n_entry * dy, n_entry * dz

    # 4. Integrate through Grad A and Grad P via RK4
    dt = 0.04
    for _ in range(400):
        gfn = grad_a if z < z_eq else grad_p
        yn, zn, tyn, tzn = _rk4_grin_step(y, z, ty, tz, dt, gfn)
        sag_l2, _ = _conic_sag_and_slope(yn, -8.10, 0.96)
        if zn >= z_l2 + sag_l2:
            # Binary search exact crossing with posterior lens surface
            lo, hi = 0.0, dt
            for _ in range(28):
                mid = 0.5 * (lo + hi)
                ym, zm, tym, tzm = _rk4_grin_step(y, z, ty, tz, mid, gfn)
                if zm >= z_l2 + _conic_sag_and_slope(ym, -8.10, 0.96)[0]:
                    hi = mid
                else:
                    lo = mid
            y, z, ty, tz = _rk4_grin_step(y, z, ty, tz, 0.5 * (lo + hi), gfn)
            break
        y, z, ty, tz = yn, zn, tyn, tzn

    # 5. Posterior lens exit into vitreous
    n_exit, _, _ = grad_p(y, z)
    _, dz_dy = _conic_sag_and_slope(y, -8.10, 0.96)
    dy, dz = _snell_2d(ty, tz, -dz_dy, 1.0, n_exit, n_vitreous)
    z_focus = z - y * (dz / dy) if abs(dy) > 1e-12 else float("inf")
    return {"y_exit_mm": y, "z_exit_mm": z, "dy_exit": dy, "dz_exit": dz, "z_focus_mm": z_focus}


def trace_matthiessen_fish_lens(
    y0_mm: float,
    radius_mm: float = 1.0,
    n_center: float = 1.51,
    n_edge: float = 1.38,
    n_water: float = 1.333,
    c2: float = -0.13,
    c4: float = 0.0,
) -> Dict[str, float]:
    """Trace a collimated meridional ray through a spherical aquatic GRIN lens centered at z=0.

    Radial index profile: n(rho) = n_center + c2*rho^2 + c4*rho^4, clamped near n_edge at rho=1.
    Returns back focal length f_mm measured from lens center (Matthiessen ratio = f_mm / radius_mm).
    """
    if abs(y0_mm) >= radius_mm:
        raise ValueError("Ray misses spherical lens")

    z_entry = -math.sqrt(radius_mm * radius_mm - y0_mm * y0_mm)
    y, z = y0_mm, z_entry

    def grad_sphere(yy: float, zz: float) -> Tuple[float, float, float]:
        r2 = yy * yy + zz * zz
        rho2 = r2 / (radius_mm * radius_mm)
        n = n_center + c2 * rho2 + c4 * (rho2 * rho2)
        dn_dr2 = (c2 + 2.0 * c4 * rho2) / (radius_mm * radius_mm)
        return max(n_edge, n), 2.0 * yy * dn_dr2, 2.0 * zz * dn_dr2

    n0, _, _ = grad_sphere(y, z)
    dy, dz = _snell_2d(0.0, 1.0, y, z, n_water, n0)
    ty, tz = n0 * dy, n0 * dz

    dt = 0.02 * radius_mm
    for _ in range(500):
        yn, zn, tyn, tzn = _rk4_grin_step(y, z, ty, tz, dt, grad_sphere)
        if yn * yn + zn * zn >= radius_mm * radius_mm and zn > 0.0:
            lo, hi = 0.0, dt
            for _ in range(28):
                mid = 0.5 * (lo + hi)
                ym, zm, _, _ = _rk4_grin_step(y, z, ty, tz, mid, grad_sphere)
                if ym * ym + zm * zm >= radius_mm * radius_mm:
                    hi = mid
                else:
                    lo = mid
            y, z, ty, tz = _rk4_grin_step(y, z, ty, tz, 0.5 * (lo + hi), grad_sphere)
            break
        y, z, ty, tz = yn, zn, tyn, tzn

    n_exit, _, _ = grad_sphere(y, z)
    dy, dz = _snell_2d(ty, tz, y, z, n_exit, n_water)
    z_focus = z - y * (dz / dy) if abs(dy) > 1e-12 else float("inf")
    return {"z_focus_from_center_mm": z_focus, "matthiessen_ratio": z_focus / radius_mm, "y_exit_mm": y}


# ---------------------------------------------------------------------------
# 5. Stokes-Mueller Polarization Calculus
# ---------------------------------------------------------------------------

def _mat_vec4(m: Sequence[Sequence[float]], v: Sequence[float]) -> List[float]:
    return [sum(m[i][j] * v[j] for j in range(4)) for i in range(4)]


def _mat_mul4(a: Sequence[Sequence[float]], b: Sequence[Sequence[float]]) -> List[List[float]]:
    return [[sum(a[i][k] * b[k][j] for k in range(4)) for j in range(4)] for i in range(4)]


def mueller_rotation(theta_rad: float) -> List[List[float]]:
    c2 = math.cos(2.0 * theta_rad)
    s2 = math.sin(2.0 * theta_rad)
    return [
        [1.0, 0.0, 0.0, 0.0],
        [0.0, c2, s2, 0.0],
        [0.0, -s2, c2, 0.0],
        [0.0, 0.0, 0.0, 1.0],
    ]


def mueller_linear_polarizer(phi_rad: float, t_max: float = 1.0, t_min: float = 0.0) -> List[List[float]]:
    a = 0.5 * (t_max + t_min)
    b = 0.5 * (t_max - t_min)
    c = math.sqrt(max(0.0, t_max * t_min))
    base = [
        [a, b, 0.0, 0.0],
        [b, a, 0.0, 0.0],
        [0.0, 0.0, c, 0.0],
        [0.0, 0.0, 0.0, c],
    ]
    return _mat_mul4(mueller_rotation(-phi_rad), _mat_mul4(base, mueller_rotation(phi_rad)))


def mueller_linear_retarder(fast_axis_rad: float, retardance_rad: float = math.pi / 2.0) -> List[List[float]]:
    cd = math.cos(retardance_rad)
    sd = math.sin(retardance_rad)
    base = [
        [1.0, 0.0, 0.0, 0.0],
        [0.0, 1.0, 0.0, 0.0],
        [0.0, 0.0, cd, sd],
        [0.0, 0.0, -sd, cd],
    ]
    return _mat_mul4(mueller_rotation(-fast_axis_rad), _mat_mul4(base, mueller_rotation(fast_axis_rad)))


def stokes_mueller_linear_analyzer(stokes: Sequence[float], phi_rad: float, dichroic_ratio: float = 6.0) -> float:
    """Return relative photon catch for a microvillar linear analyzer with dichroic ratio D."""
    t_max = 1.0
    t_min = 0.0 if math.isinf(dichroic_ratio) else 1.0 / dichroic_ratio
    m = mueller_linear_polarizer(phi_rad, t_max=t_max, t_min=t_min)
    return _mat_vec4(m, stokes)[0]


def mantis_shrimp_circular_analyzer(
    stokes: Sequence[float],
    r8_fast_axis_rad: float = 0.0,
    r17_axis_rad: float = math.pi / 4.0,
    retardance_rad: float = math.pi / 2.0,
    dichroic_ratio: float = float("inf"),
) -> float:
    """Mantis shrimp midband rows 5/6: R8 quarter-wave retarder above R1-7 microvillar analyzer."""
    s_after_r8 = _mat_vec4(mueller_linear_retarder(r8_fast_axis_rad, retardance_rad), stokes)
    return stokes_mueller_linear_analyzer(s_after_r8, r17_axis_rad, dichroic_ratio=dichroic_ratio)


# ---------------------------------------------------------------------------
# 6. Vorobyev-Osorio (1998) RNL Color Discrimination Model
# ---------------------------------------------------------------------------

def vorobyev_osorio_rnl_jnd(q1: Sequence[float], q2: Sequence[float], noise_e: Sequence[float]) -> float:
    """Generalized n-receptor Vorobyev & Osorio (1998) chromatic contrast Delta S [JNDs].

    Uses exact projection orthogonal to the achromatic vector 1:
        Delta S^2 = df^T E^-1 df - (1^T E^-1 df)^2 / (1^T E^-1 1)
    """
    n = len(q1)
    if n < 2 or len(q2) != n or len(noise_e) != n:
        raise ValueError("q1, q2, noise_e must have identical length >= 2")
    df = [math.log(a / b) for a, b in zip(q1, q2)]
    inv_var = [1.0 / (e * e) for e in noise_e]
    quad = sum(w * d * d for w, d in zip(inv_var, df))
    proj_num = sum(w * d for w, d in zip(inv_var, df))
    proj_den = sum(inv_var)
    ds2 = max(0.0, quad - (proj_num * proj_num) / proj_den)
    return math.sqrt(ds2)


# ---------------------------------------------------------------------------
# 7. Dynamical Photoreceptor Adaptation (Clark et al. 2013 ODE)
# ---------------------------------------------------------------------------

@dataclass
class ClarkPhotoreceptorState:
    y: float = 0.0
    z: float = 0.0
    response: float = 0.0


def clark_photoreceptor_step(
    state: ClarkPhotoreceptorState,
    stimulus_rate: float,
    dt_s: float,
    tau_y_s: float = 0.010,
    tau_z_s: float = 0.060,
    alpha: float = 1.0,
    beta: float = 1.0,
) -> ClarkPhotoreceptorState:
    """Advance Clark et al. (2013) dynamical adaptation ODE using exact exponential integration."""
    ey = math.exp(-dt_s / tau_y_s)
    ez = math.exp(-dt_s / tau_z_s)
    y_new = state.y * ey + stimulus_rate * (1.0 - ey)
    z_new = state.z * ez + stimulus_rate * (1.0 - ez)
    r_new = (alpha * y_new) / (1.0 + beta * z_new)
    return ClarkPhotoreceptorState(y=y_new, z=z_new, response=r_new)

#!/usr/bin/env python3
"""Cross-language differential verification harness (Python 3.12 stdlib only).

Runs:
1. `reference_models/verify_compendium.py` (compendium & physics self-checks)
2. `cargo test --workspace` (Rust unit & schema integration tests)
3. `cargo run --quiet -p bio-cli -- bench-json` vs `reference_models/bio_vision_kernels.py`
   and asserts every scalar output agrees within `< 1e-6` relative/absolute tolerance.
"""

from __future__ import annotations

import json
import math
import subprocess
import sys
from pathlib import Path
from typing import Any, Dict, List, Tuple

REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO_ROOT / "reference_models"))

import bio_vision_kernels as pyk  # noqa: E402

TOL = 1e-6


def run_step(cmd: List[str], label: str) -> str:
    print(f"==> {label}: {' '.join(cmd)}")
    proc = subprocess.run(
        cmd,
        cwd=REPO_ROOT,
        text=True,
        capture_output=True,
        check=False,
    )
    if proc.returncode != 0:
        if proc.stdout:
            print(proc.stdout)
        if proc.stderr:
            print(proc.stderr, file=sys.stderr)
        raise SystemExit(f"FAILED: {label} (exit {proc.returncode})")
    return proc.stdout


def build_python_reference() -> Dict[str, Any]:
    area_60 = math.pi * 30.0 * 30.0
    st = pyk.ClarkPhotoreceptorState()
    clark_out: Dict[str, Dict[str, float]] = {}
    for step in range(1, 301):
        stim = 100.0 if step <= 200 else 20.0
        st = pyk.clark_photoreceptor_step(st, stim, 0.001, 0.010, 0.060, 1.0, 1.0)
        if step in (10, 50, 200, 300):
            clark_out[f"step_{step}"] = {"y": st.y, "z": st.z, "response": st.response}

    watson_out: Dict[str, float] = {}
    for m in ("temporal", "superior", "nasal", "inferior"):
        for ecc in (0.0, 5.0, 30.0):
            watson_out[f"{m}_{ecc:.0f}_rgcf"] = pyk.watson_2014_rgcf_density(ecc, m)
            watson_out[f"{m}_{ecc:.0f}_mrgcf"] = pyk.watson_2014_mrgcf_density(ecc, m)
            watson_out[f"{m}_{ecc:.0f}_nyq_sq"] = pyk.mrgcf_nyquist_cpd(ecc, m, hexagonal=False)
            watson_out[f"{m}_{ecc:.0f}_nyq_hex"] = pyk.mrgcf_nyquist_cpd(ecc, m, hexagonal=True)

    s_lin = [1.0, 0.8, 0.2, 0.0]
    s_rcp = [1.0, 0.0, 0.0, 1.0]
    s_lcp = [1.0, 0.0, 0.0, -1.0]
    s_mix = [1.0, 0.3, -0.4, 0.5]

    return {
        "energy_to_photon_flux": {
            f"lam_{lam:.0f}": pyk.energy_to_photon_flux(1.25, lam)
            for lam in (350.0, 450.0, 555.0, 650.0)
        },
        "govardovskii_a1": {
            "s_peak": pyk.govardovskii_a1(420.7, 420.7, True),
            "m_peak": pyk.govardovskii_a1(530.3, 530.3, True),
            "l_peak": pyk.govardovskii_a1(558.9, 558.9, True),
            "l_at_480_beta": pyk.govardovskii_a1(480.0, 558.9, True),
            "l_at_360_beta": pyk.govardovskii_a1(360.0, 558.9, True),
            "l_at_480_nobeta": pyk.govardovskii_a1(480.0, 558.9, False),
        },
        "govardovskii_a2": {
            "a2_520_peak": pyk.govardovskii_a2(520.0, 520.0, True),
            "a2_620_peak": pyk.govardovskii_a2(620.0, 620.0, True),
            "a2_450_620_beta": pyk.govardovskii_a2(450.0, 620.0, True),
            "a2_450_620_nobeta": pyk.govardovskii_a2(450.0, 620.0, False),
        },
        "absorptance_beer_lambert": {
            "single_pass": pyk.absorptance_beer_lambert(0.8, 0.4, False),
            "double_pass": pyk.absorptance_beer_lambert(0.8, 0.4, True),
        },
        "oil_droplet_transmittance": {
            f"lam_{lam:.0f}": pyk.oil_droplet_transmittance(lam, 515.0, 0.08)
            for lam in (450.0, 515.0, 580.0)
        },
        "van_de_kraats_media_od": {
            f"age_{age:.0f}_lam_{lam:.0f}": pyk.van_de_kraats_media_od(lam, age)
            for age in (25.0, 45.0, 75.0)
            for lam in (380.0, 420.0, 460.0, 555.0, 650.0)
        },
        "macular_pigment_od": {
            f"ecc_{ecc:.0f}": pyk.macular_pigment_od(ecc, 0.35, 1.7)
            for ecc in (0.0, 1.0, 2.0, 5.0, 10.0)
        },
        "cie_disability_glare_psf": {
            **{
                f"th10_age_{age:.0f}_p05": pyk.cie_disability_glare_psf(10.0, age, 0.5)
                for age in (25.0, 45.0, 65.0, 75.0)
            },
            "th1_age_65_p10": pyk.cie_disability_glare_psf(1.0, 65.0, 1.0),
        },
        "watson_yellott_2012_pupil": {
            "dim_25_bino": pyk.watson_yellott_2012_pupil_diameter(0.001, area_60, 25.0, True),
            "mid_25_bino": pyk.watson_yellott_2012_pupil_diameter(10.0, area_60, 25.0, True),
            "bright_25_bino": pyk.watson_yellott_2012_pupil_diameter(10000.0, area_60, 25.0, True),
            "dim_70_bino": pyk.watson_yellott_2012_pupil_diameter(0.001, area_60, 70.0, True),
            "mid_40_mono": pyk.watson_yellott_2012_pupil_diameter(10.0, area_60, 40.0, False),
        },
        "stiles_crawford_efficiency": {
            f"r_{r:.1f}": pyk.stiles_crawford_efficiency(r, 0.05)
            for r in (0.0, 1.5, 3.0, 4.0)
        },
        "watson_2014": watson_out,
        "land_nilsson_sensitivity": {
            "human_day_broadband": pyk.land_nilsson_sensitivity(2000.0, 16680.0, 2.5, 0.035, 30.0, True),
            "human_day_mono": pyk.land_nilsson_sensitivity(2000.0, 16680.0, 2.5, 0.035, 30.0, False),
            "nocturnal_broadband": pyk.land_nilsson_sensitivity(8000.0, 12500.0, 6.0, 0.035, 40.0, True),
        },
        "liou_brennan": {
            "paraxial_450": pyk.trace_liou_brennan_ray(0.1, 0.0, 450.0, -5.0),
            "paraxial_555": pyk.trace_liou_brennan_ray(0.1, 0.0, 555.0, -5.0),
            "paraxial_650": pyk.trace_liou_brennan_ray(0.1, 0.0, 650.0, -5.0),
            "oblique_555": pyk.trace_liou_brennan_ray(1.5, 0.05, 555.0, -5.0),
        },
        "matthiessen_fish_lens": {
            "paraxial_default": pyk.trace_matthiessen_fish_lens(0.05, 1.0, 1.51, 1.38, 1.333, -0.13, 0.0),
            "marginal_default": pyk.trace_matthiessen_fish_lens(0.70, 1.0, 1.51, 1.38, 1.333, -0.13, 0.0),
            "quartic_c4": pyk.trace_matthiessen_fish_lens(0.50, 1.5, 1.52, 1.38, 1.333, -0.12, -0.02),
        },
        "stokes_mueller": {
            "lin_phi0_d6": pyk.stokes_mueller_linear_analyzer(s_lin, 0.0, 6.0),
            "lin_phi45_d6": pyk.stokes_mueller_linear_analyzer(s_lin, math.pi / 4.0, 6.0),
            "lin_phi90_dinf": pyk.stokes_mueller_linear_analyzer(s_lin, math.pi / 2.0, float("inf")),
            "mantis_rcp_inf": pyk.mantis_shrimp_circular_analyzer(s_rcp, 0.0, math.pi / 4.0, math.pi / 2.0, float("inf")),
            "mantis_lcp_inf": pyk.mantis_shrimp_circular_analyzer(s_lcp, 0.0, math.pi / 4.0, math.pi / 2.0, float("inf")),
            "mantis_mix_d10": pyk.mantis_shrimp_circular_analyzer(s_mix, 0.2, 0.9, math.pi / 2.0, 10.0),
        },
        "vorobyev_osorio_rnl_jnd": {
            "trichromat": pyk.vorobyev_osorio_rnl_jnd([0.25, 0.50, 0.80], [0.30, 0.45, 0.72], [0.10, 0.05, 0.05]),
            "tetrachromat": pyk.vorobyev_osorio_rnl_jnd([0.15, 0.35, 0.60, 0.85], [0.22, 0.33, 0.58, 0.79], [0.10, 0.07, 0.06, 0.05]),
            "scale_invariant": pyk.vorobyev_osorio_rnl_jnd([1.0, 2.0, 3.0], [4.0, 8.0, 12.0], [0.10, 0.05, 0.05]),
        },
        "clark_photoreceptor": clark_out,
    }


def flatten(obj: Any, prefix: str = "") -> Dict[str, float]:
    out: Dict[str, float] = {}
    if isinstance(obj, dict):
        for k, v in obj.items():
            key = f"{prefix}.{k}" if prefix else k
            out.update(flatten(v, key))
    elif isinstance(obj, (int, float)):
        out[prefix] = float(obj)
    else:
        raise TypeError(f"Unexpected benchmark value type at {prefix}: {type(obj)}")
    return out


def main() -> int:
    run_step([sys.executable, "reference_models/verify_compendium.py"], "Python compendium verification")
    run_step(["cargo", "test", "--workspace"], "Rust workspace tests")
    rust_raw = run_step(
        ["cargo", "run", "--quiet", "-p", "bio-cli", "--", "bench-json"],
        "Rust bio-eye bench-json",
    )

    rust_flat = flatten(json.loads(rust_raw))
    py_flat = flatten(build_python_reference())

    missing_in_rust = sorted(set(py_flat) - set(rust_flat))
    extra_in_rust = sorted(set(rust_flat) - set(py_flat))
    if missing_in_rust or extra_in_rust:
        print(f"Key mismatch! missing_in_rust={missing_in_rust}, extra_in_rust={extra_in_rust}", file=sys.stderr)
        return 1

    failures: List[Tuple[str, float, float, float]] = []
    max_err = 0.0
    max_err_key = ""
    for key in sorted(py_flat):
        rv = rust_flat[key]
        pv = py_flat[key]
        scale = max(1.0, abs(pv), abs(rv))
        err = abs(rv - pv) / scale
        if err > max_err:
            max_err = err
            max_err_key = key
        if not math.isclose(rv, pv, rel_tol=TOL, abs_tol=TOL):
            failures.append((key, rv, pv, err))

    if failures:
        print(f"FAILED: {len(failures)}/{len(py_flat)} scalar checks exceeded tolerance {TOL}:", file=sys.stderr)
        for key, rv, pv, err in failures[:20]:
            print(f"  {key}: rust={rv:.15g} vs py={pv:.15g} (scaled_err={err:.3e})", file=sys.stderr)
        return 1

    print(
        f"PASS: All {len(py_flat)} Rust vs Python differential kernel checks matched "
        f"(max scaled error = {max_err:.3e} at '{max_err_key}', tol = {TOL:.1e})."
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

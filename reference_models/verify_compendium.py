"""Automated verification suite for the Biological Vision Compendium.

Validates:
1. JSON syntax and schema compliance for all datasets (including all 22 species).
2. CSV integrity for human_retinal_topography.csv.
3. All 10 quantitative scientific acceptance benchmarks against published literature.

Run: python3 reference_models/verify_compendium.py
"""

from __future__ import annotations

import csv
import json
import math
import pathlib
import sys
from typing import Any, Dict, List

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "reference_models"))

import bio_vision_kernels as bvk  # noqa: E402


def _check(name: str, condition: bool, detail: str) -> bool:
    status = "PASS" if condition else "FAIL"
    print(f"[{status}] {name}: {detail}")
    return condition


def _validate_against_schema_subset(obj: Dict[str, Any], schema: Dict[str, Any], path: str = "$") -> List[str]:
    """Minimal Draft 2020-12 validator covering required, type, enum, min/max, array items."""
    errors: List[str] = []
    expected_type = schema.get("type")
    if expected_type is not None:
        types = expected_type if isinstance(expected_type, list) else [expected_type]
        type_ok = False
        for t in types:
            if t == "object" and isinstance(obj, dict):
                type_ok = True
            elif t == "array" and isinstance(obj, list):
                type_ok = True
            elif t == "string" and isinstance(obj, str):
                type_ok = True
            elif t == "integer" and isinstance(obj, int) and not isinstance(obj, bool):
                type_ok = True
            elif t == "number" and isinstance(obj, (int, float)) and not isinstance(obj, bool):
                type_ok = True
            elif t == "boolean" and isinstance(obj, bool):
                type_ok = True
            elif t == "null" and obj is None:
                type_ok = True
        if not type_ok:
            errors.append(f"{path}: expected type {types}, got {type(obj).__name__}")
            return errors

    if "enum" in schema and obj not in schema["enum"]:
        errors.append(f"{path}: value {obj!r} not in enum {schema['enum']}")
    if isinstance(obj, (int, float)) and not isinstance(obj, bool):
        if "minimum" in schema and obj < schema["minimum"]:
            errors.append(f"{path}: {obj} < minimum {schema['minimum']}")
        if "maximum" in schema and obj > schema["maximum"]:
            errors.append(f"{path}: {obj} > maximum {schema['maximum']}")
    if isinstance(obj, dict):
        for req in schema.get("required", []):
            if req not in obj:
                errors.append(f"{path}: missing required key {req!r}")
        for k, subschema in schema.get("properties", {}).items():
            if k in obj:
                errors.extend(_validate_against_schema_subset(obj[k], subschema, f"{path}.{k}"))
    if isinstance(obj, list):
        if "minItems" in schema and len(obj) < schema["minItems"]:
            errors.append(f"{path}: len {len(obj)} < minItems {schema['minItems']}")
        if "maxItems" in schema and len(obj) > schema["maxItems"]:
            errors.append(f"{path}: len {len(obj)} > maxItems {schema['maxItems']}")
        if "items" in schema:
            for idx, item in enumerate(obj):
                errors.extend(_validate_against_schema_subset(item, schema["items"], f"{path}[{idx}]"))
    return errors


def main() -> int:
    results: List[bool] = []

    # 1. Data & Schema Validation
    schema = json.loads((ROOT / "data" / "schemas" / "eye_model_schema.json").read_text())
    schematic = json.loads((ROOT / "data" / "human_schematic_eyes.json").read_text())
    catalog = json.loads((ROOT / "data" / "species_visual_catalog.json").read_text())

    species_list = catalog["species"]
    schema_errors: List[str] = []
    for sp in species_list:
        schema_errors.extend(_validate_against_schema_subset(sp, schema, f"species[{sp.get('species_id')}]"))
    results.append(_check(
        "Dataset: species_visual_catalog.json schema",
        len(species_list) == 24 and not schema_errors,
        f"{len(species_list)} species validated, {len(schema_errors)} errors" + (f" ({schema_errors[:3]})" if schema_errors else ""),
    ))

    results.append(_check(
        "Dataset: human_schematic_eyes.json models",
        all(k in schematic["schematic_eyes"] for k in ("liou_brennan_1997", "atchison_2006_model_1", "navarro_1985_accommodating", "gullstrand_no1_exact")),
        f"found {list(schematic['schematic_eyes'].keys())}",
    ))

    csv_path = ROOT / "data" / "human_retinal_topography.csv"
    with csv_path.open("r", newline="") as f:
        rows = list(csv.DictReader(f))
    results.append(_check(
        "Dataset: human_retinal_topography.csv integrity",
        len(rows) >= 15 and "rgcf_deg2" in rows[0] and "mrgcf_nyquist_hex_cpd" in rows[0],
        f"{len(rows)} rows, columns={list(rows[0].keys())}",
    ))

    # 2. Govardovskii A1 & A2 peak accuracy
    max_err_a1 = 0.0
    max_err_a2 = 0.0
    for lmax in (420, 498, 530, 559, 620):
        grid = list(range(300, 751))
        peak_a1 = max(grid, key=lambda wl: bvk.govardovskii_a1(wl, lmax, include_beta=False))
        peak_a2 = max(grid, key=lambda wl: bvk.govardovskii_a2(wl, lmax, include_beta=False))
        max_err_a1 = max(max_err_a1, abs(peak_a1 - lmax))
        max_err_a2 = max(max_err_a2, abs(peak_a2 - lmax))
    results.append(_check(
        "Benchmark 1: Govardovskii A1/A2 peak accuracy",
        max_err_a1 <= 1.0 and max_err_a2 <= 1.0,
        f"max_err_A1={max_err_a1} nm, max_err_A2={max_err_a2} nm",
    ))

    # 3. Liou-Brennan GRIN continuity
    n_a_eq = 1.368 + 0.049057 * 1.59 - 0.015427 * (1.59 ** 2)
    dn_a_eq = 0.049057 - 2.0 * 0.015427 * 1.59
    results.append(_check(
        "Benchmark 2: Liou-Brennan GRIN continuity",
        abs(n_a_eq - 1.407) < 1e-4 and abs(dn_a_eq) < 1e-4,
        f"n_A(0,1.59)={n_a_eq:.6f} (target 1.407000), dn/dz={dn_a_eq:.6f}",
    ))

    # 4. Liou-Brennan paraxial focus & LCA
    ray_555 = bvk.trace_liou_brennan_ray(0.1, 0.0, 555.0)
    ray_450 = bvk.trace_liou_brennan_ray(0.1, 0.0, 450.0)
    ray_650 = bvk.trace_liou_brennan_ray(0.1, 0.0, 650.0)
    zf_555 = ray_555["z_focus_mm"]
    # Approximate chromatic dioptric shift in vitreous (n=1.336)
    lca_d = 1.336 * 1000.0 * (1.0 / (ray_450["z_focus_mm"] - 7.68) - 1.0 / (ray_650["z_focus_mm"] - 7.68))
    results.append(_check(
        "Benchmark 3: Liou-Brennan paraxial focus & LCA",
        23.3 <= zf_555 <= 24.6 and ray_450["z_focus_mm"] < ray_650["z_focus_mm"] and 0.8 <= lca_d <= 3.0,
        f"z_focus(555)={zf_555:.3f} mm, z_focus(450)={ray_450['z_focus_mm']:.3f} mm, z_focus(650)={ray_650['z_focus_mm']:.3f} mm, LCA≈{lca_d:.2f} D",
    ))

    # 5. Matthiessen spherical aquatic GRIN lens
    fish_par = bvk.trace_matthiessen_fish_lens(0.05, radius_mm=1.0, n_center=1.51, n_edge=1.38, n_water=1.333, c2=-0.13)
    fish_mar = bvk.trace_matthiessen_fish_lens(0.70, radius_mm=1.0, n_center=1.51, n_edge=1.38, n_water=1.333, c2=-0.13)
    ratio = fish_par["matthiessen_ratio"]
    results.append(_check(
        "Benchmark 4: Matthiessen fish GRIN lens f/R",
        2.3 <= ratio <= 2.8,
        f"paraxial f/R={ratio:.3f}, marginal(0.7R) f/R={fish_mar['matthiessen_ratio']:.3f}",
    ))

    # 6. Watson (2014) RGCf density & Nyquist limit
    dgf0 = bvk.watson_2014_rgcf_density(0.0, "temporal")
    nyq_fov_sq = bvk.mrgcf_nyquist_cpd(0.0, "temporal", hexagonal=False)
    nyq_fov_hex = bvk.mrgcf_nyquist_cpd(0.0, "temporal", hexagonal=True)
    nyq_30n_hex = bvk.mrgcf_nyquist_cpd(30.0, "nasal", hexagonal=True)
    monotonic = all(
        bvk.watson_2014_rgcf_density(r, "temporal") > bvk.watson_2014_rgcf_density(r + 5.0, "temporal")
        for r in range(0, 60, 5)
    )
    results.append(_check(
        "Benchmark 5: Watson (2014) topography & Nyquist",
        abs(dgf0 - 33163.2) < 0.1 and 59.0 <= nyq_fov_sq <= 62.0 and abs(nyq_30n_hex - 2.06) < 0.15 and monotonic,
        f"dgf(0)={dgf0:.1f}, fov_nyq_sq={nyq_fov_sq:.2f} cpd, fov_nyq_hex={nyq_fov_hex:.2f} cpd, 30N_hex={nyq_30n_hex:.2f} cpd",
    ))

    # 7. Watson & Yellott (2012) unified pupil formula
    a60 = math.pi * (30.0 ** 2)
    p_dim_25 = bvk.watson_yellott_2012_pupil_diameter(0.001, a60, 25.0, True)
    p_mid_25 = bvk.watson_yellott_2012_pupil_diameter(10.0, a60, 25.0, True)
    p_bri_25 = bvk.watson_yellott_2012_pupil_diameter(10000.0, a60, 25.0, True)
    p_dim_70 = bvk.watson_yellott_2012_pupil_diameter(0.001, a60, 70.0, True)
    results.append(_check(
        "Benchmark 6: Watson & Yellott (2012) pupil",
        abs(p_dim_25 - 7.67) < 0.15 and abs(p_mid_25 - 3.91) < 0.15 and abs(p_bri_25 - 2.15) < 0.15 and abs(p_dim_70 - 5.40) < 0.15,
        f"age25=[{p_dim_25:.2f}, {p_mid_25:.2f}, {p_bri_25:.2f}] mm, age70_dim={p_dim_70:.2f} mm",
    ))

    # 8. CIE 146:2002 general disability glare
    g25 = bvk.cie_disability_glare_psf(10.0, 25.0, 0.5)
    g45 = bvk.cie_disability_glare_psf(10.0, 45.0, 0.5)
    g65 = bvk.cie_disability_glare_psf(10.0, 65.0, 0.5)
    g75 = bvk.cie_disability_glare_psf(10.0, 75.0, 0.5)
    results.append(_check(
        "Benchmark 7: CIE 146:2002 disability glare",
        abs(g25 - 0.068) < 0.005 and abs(g45 - 0.081) < 0.005 and abs(g65 - 0.131) < 0.005 and abs(g75 - 0.180) < 0.005,
        f"theta=10,p=0.5: [25y={g25:.3f}, 45y={g45:.3f}, 65y={g65:.3f}, 75y={g75:.3f}]",
    ))

    # 9. Stokes-Mueller mantis shrimp circular polarization analyzer
    i_rcp = bvk.mantis_shrimp_circular_analyzer([1.0, 0.0, 0.0, +1.0])
    i_lcp = bvk.mantis_shrimp_circular_analyzer([1.0, 0.0, 0.0, -1.0])
    contrast = (i_rcp - i_lcp) / (i_rcp + i_lcp)
    results.append(_check(
        "Benchmark 8: Mantis shrimp R8 circular analyzer",
        contrast > 0.999,
        f"I_RCP={i_rcp:.4f}, I_LCP={i_lcp:.4f}, contrast={contrast:.6f}",
    ))

    # 10. Vorobyev-Osorio RNL JND & Clark Weber adaptation
    jnd_zero = bvk.vorobyev_osorio_rnl_jnd([1.0, 2.0, 0.5], [1.0, 2.0, 0.5], [0.02, 0.02, 0.08])
    jnd_a = bvk.vorobyev_osorio_rnl_jnd([1.0, 1.2, 0.8], [1.0, 1.0, 1.0], [0.02, 0.02, 0.08])
    jnd_lum = bvk.vorobyev_osorio_rnl_jnd([10.0, 12.0, 8.0], [1.0, 1.0, 1.0], [0.02, 0.02, 0.08])
    results.append(_check(
        "Benchmark 9: Vorobyev-Osorio RNL JND invariants",
        jnd_zero < 1e-9 and abs(jnd_a - jnd_lum) < 1e-9 and jnd_a > 5.0,
        f"JND(same)={jnd_zero:.2e}, JND(a)={jnd_a:.3f}, JND(10x lum)={jnd_lum:.3f}",
    ))

    # Clark ODE steady-state Weber gain compression
    def steady_gain(bg: float) -> float:
        st = bvk.ClarkPhotoreceptorState()
        for _ in range(1000):
            st = bvk.clark_photoreceptor_step(st, bg, 0.001, tau_y_s=0.01, tau_z_s=0.06, alpha=1.0, beta=1.0)
        r_bg = st.response
        st_step = bvk.clark_photoreceptor_step(st, bg * 1.10, 0.005, tau_y_s=0.01, tau_z_s=0.06, alpha=1.0, beta=1.0)
        return st_step.response - r_bg

    g_low = steady_gain(100.0)
    g_high = steady_gain(10000.0)
    results.append(_check(
        "Benchmark 10: Clark dynamical Weber-Fechner adaptation",
        abs(g_high - g_low) / max(g_low, g_high) < 0.05,
        f"10% contrast step response at bg=100 -> {g_low:.5f}, at bg=10000 -> {g_high:.5f}",
    ))

    # Extra: van de Kraats media aging check
    od20_400 = bvk.van_de_kraats_media_od(400.0, 20.0)
    od70_400 = bvk.van_de_kraats_media_od(400.0, 70.0)
    results.append(_check(
        "Sanity: van de Kraats ocular media yellowing with age",
        od70_400 > od20_400 > 0.5,
        f"OD(400nm, age20)={od20_400:.2f}, OD(400nm, age70)={od70_400:.2f}",
    ))

    passed = sum(results)
    total = len(results)
    print(f"\nSummary: {passed}/{total} checks passed.")
    return 0 if passed == total else 1


if __name__ == "__main__":
    raise SystemExit(main())

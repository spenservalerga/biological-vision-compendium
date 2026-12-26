#!/usr/bin/env python3
"""Master Phase 7 Scientific Audit & Release Gate for the Biological Vision Rendering System.

Executes and aggregates PASS/FAIL verdicts across:
  1. Python golden oracle & JSON/CSV dataset schema verification (`verify_compendium.py`)
  2. Cross-language Rust-vs-Python `< 1e-6` differential parity (`differential_verify.py`)
  3. Rust 10-Benchmark (B1–B10) & 15-Pitfall (P1–P15) integration test suite
  4. Tier 1 WGSL shader validation & Tier 1 vs Tier 2 radiometric/JND parity (`bio-eye gpu-check`)
  5. Static Stage 1 crate-boundary invariant scan (zero sRGB/display leakage in core physics crates)
  6. Native Python bindings (`bio_vision_rs` via `crates/bio-py` C-ABI) end-to-end test suite

Strictly Python 3.12 standard library (zero external dependencies).
"""

from __future__ import annotations

import argparse
import json
import pathlib
import re
import subprocess
import sys
import time
from typing import Any, Dict, List, Tuple

ROOT = pathlib.Path(__file__).resolve().parent.parent

STAGE1_CRATES = [
    ROOT / "crates" / "bio-optics" / "src",
    ROOT / "crates" / "bio-retina" / "src",
    ROOT / "crates" / "bio-scene" / "src",
    ROOT / "crates" / "bio-render" / "src",
]

# Patterns forbidden as executable symbols/types inside Stage 1 physics/biology crates
FORBIDDEN_STAGE1_PATTERNS = [
    (re.compile(r"\bstruct\s+\w*Srgb\w*\b"), "sRGB struct definition in Stage 1 crate"),
    (re.compile(r"\bfn\s+\w*srgb\w*\b"), "sRGB conversion function in Stage 1 crate"),
    (re.compile(r"\blms_to_linear_srgb\b"), "LMS-to-sRGB projection inside Stage 1 crate"),
    (re.compile(r"\blinear_to_srgb\b"), "sRGB gamma encoding inside Stage 1 crate"),
]


def run_cmd(cmd: List[str], cwd: pathlib.Path = ROOT) -> Tuple[int, str, str, float]:
    t0 = time.perf_counter()
    proc = subprocess.run(cmd, cwd=cwd, text=True, capture_output=True)
    dt = time.perf_counter() - t0
    return proc.returncode, proc.stdout, proc.stderr, dt


def audit_stage1_crate_boundaries() -> Tuple[bool, str]:
    violations: List[str] = []
    scanned_files = 0
    for src_dir in STAGE1_CRATES:
        for rs_file in sorted(src_dir.rglob("*.rs")):
            scanned_files += 1
            text = rs_file.read_text(encoding="utf-8")
            for lineno, line in enumerate(text.splitlines(), start=1):
                stripped = line.lstrip()
                if stripped.startswith("//"):
                    continue
                for pat, reason in FORBIDDEN_STAGE1_PATTERNS:
                    if pat.search(line):
                        rel = rs_file.relative_to(ROOT)
                        violations.append(f"{rel}:{lineno}: {reason}")
    if violations:
        return False, f"{len(violations)} violations across {scanned_files} files: {violations[:5]}"
    return True, f"0 sRGB/display leaks across {scanned_files} Stage 1 Rust source files"


def main() -> int:
    parser = argparse.ArgumentParser(description="Run full Biological Vision scientific audit")
    parser.add_argument("--json-out", type=pathlib.Path, default=None, help="Optional JSON report path")
    parser.add_argument("--release", action="store_true", help="Run Cargo checks with --release")
    args = parser.parse_args()

    cargo_mode = ["--release"] if args.release else []
    checks: List[Dict[str, Any]] = []

    def record(name: str, passed: bool, elapsed_s: float, detail: str) -> None:
        status = "PASS" if passed else "FAIL"
        print(f"[{status}] {name} ({elapsed_s:.2f}s) — {detail}")
        checks.append({
            "name": name,
            "passed": passed,
            "elapsed_s": round(elapsed_s, 3),
            "detail": detail,
        })

    # 1. Cross-language differential verification (includes verify_compendium.py + workspace tests + 154 parity checks)
    rc, out, err, dt = run_cmd([sys.executable, "scripts/differential_verify.py"])
    parity_line = next(
        (ln.strip() for ln in reversed(out.splitlines()) if "parity" in ln.lower() or "passed" in ln.lower()),
        out.strip().splitlines()[-1] if out.strip() else err.strip(),
    )
    record("Differential Oracle (Python + Rust + <1e-6 Parity)", rc == 0, dt, parity_line)

    # 2. Rust 10-Benchmark (B1-B10) & 15-Pitfall (P1-P15) integration test suite
    rc, out, err, dt = run_cmd(
        ["cargo", "test", *cargo_mode, "-p", "bio-cli", "--test", "scientific_benchmarks_and_pitfalls"]
    )
    summary_line = next(
        (ln.strip() for ln in out.splitlines() if ln.strip().startswith("test result:")),
        err.strip().splitlines()[-1] if err.strip() else "no output",
    )
    record("10 Quantitative Benchmarks (B1–B10) & 15 Pitfalls (P1–P15)", rc == 0, dt, summary_line)

    # 3. Tier 1 WGSL shader validation & Tier 1 vs Tier 2 radiometric/JND parity
    rc, out, err, dt = run_cmd(["cargo", "run", *cargo_mode, "--quiet", "-p", "bio-cli", "--", "gpu-check"])
    gpu_detail = err.strip()
    gpu_ok = False
    if rc == 0:
        try:
            payload = json.loads(out)
            n_shaders = len(payload.get("validated_shaders", []))
            h_par = payload["parity_human_flower"]
            b_par = payload["parity_honeybee_flower"]
            t720 = payload["throughput_720p_human"]
            gpu_ok = (
                n_shaders == 4
                and h_par["passes_2pct_and_05jnd_gate"]
                and b_par["passes_2pct_and_05jnd_gate"]
                and t720["dispatch_workgroups"][:2] == [80, 45]
            )
            gpu_detail = (
                f"{n_shaders}/4 WGSL shaders valid; "
                f"human parity={h_par['mean_rel_r_star_error_pct']:.3f}% R* / {h_par['mean_abs_jnd_error']:.3f} JND; "
                f"bee parity={b_par['mean_rel_r_star_error_pct']:.3f}% R* / {b_par['mean_abs_jnd_error']:.3f} JND; "
                f"720p CPU-f32={t720['cpu_f32_frame_ms']:.2f} ms ({t720['estimated_fps_cpu_f32']:.1f} FPS)"
            )
        except Exception as exc:
            gpu_detail = f"Failed to parse gpu-check JSON: {exc}"
    record("Tier 1 WGSL Shaders & Tier 1 vs Tier 2 Parity Gate", gpu_ok, dt, gpu_detail)

    # 4. Static Stage 1 crate-boundary invariant scan
    t0 = time.perf_counter()
    ok_bounds, bounds_detail = audit_stage1_crate_boundaries()
    record("Stage 1 vs Stage 2 Architectural Boundary Scan", ok_bounds, time.perf_counter() - t0, bounds_detail)

    # 5. Native Python bindings (`bio_vision_rs` / `crates/bio-py`)
    py_test_dir = ROOT / "python" / "tests"
    if py_test_dir.exists() and any(py_test_dir.glob("test_*.py")):
        build_cmd = ["cargo", "build", *cargo_mode, "-p", "bio-py"]
        rc_b, _, err_b, dt_b = run_cmd(build_cmd)
        if rc_b != 0:
            record("Python Bindings (`bio_vision_rs` / `bio-py`)", False, dt_b, err_b.strip().splitlines()[-1])
        else:
            rc_t, out_t, err_t, dt_t = run_cmd(
                [sys.executable, "-m", "unittest", "discover", "-s", "python/tests", "-v"]
            )
            combined = (err_t + "\n" + out_t).strip().splitlines()
            last_ln = combined[-1] if combined else "no output"
            ran_ln = next((ln for ln in reversed(combined) if ln.startswith("Ran ")), last_ln)
            record("Python Bindings (`bio_vision_rs` / `bio-py`)", rc_t == 0, dt_b + dt_t, f"{ran_ln} ({last_ln})")

    passed = sum(1 for c in checks if c["passed"])
    total = len(checks)
    print(f"\nScientific Audit Summary: {passed}/{total} gates passed.")

    if args.json_out is not None:
        args.json_out.parent.mkdir(parents=True, exist_ok=True)
        args.json_out.write_text(
            json.dumps({"passed": passed, "total": total, "checks": checks}, indent=2) + "\n",
            encoding="utf-8",
        )

    return 0 if passed == total else 1


if __name__ == "__main__":
    raise SystemExit(main())

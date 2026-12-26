# AGENTS.md — Biological Vision Compendium & Rendering Engine

This repository contains both the **Biological Vision Compendium** (scientific documentation, datasets, and Python reference kernels) and the complete **Rust Biological Vision Rendering System** (`v0.1.0`, Phases 0–7) with native Python 3.12 bindings (`bio_vision_rs`).

## Workspace Layout

```text
biological-vision-compendium/
├── DEVELOPMENT_PLAN.md              # 8-milestone Gemini Neon + Orchestrator roadmap (Phases 0–7, complete)
├── BENCHMARK_REPORT.md              # Measured Phase 7 scientific audit & release performance report
├── README.md                        # Compendium master index & physical conventions
├── Cargo.toml                       # Rust workspace root (9 crates)
├── .agents/
│   ├── rules/bio-vision-invariants.md   # Always-on physics/biology invariants
│   └── skills/bio-vision-reference/     # Compendium & verification skill
├── docs/                            # 7 scientific reference documents (01–07)
├── data/                            # JSON schema, 24-species catalog, human eyes, retinal topography CSV
├── reference_models/                # Pure Python 3.12 golden oracle & compendium verifier
├── python/
│   ├── pyproject.toml               # Python package metadata for `bio_vision_rs`
│   ├── bio_vision_rs/               # Zero-dep Python 3.12 ctypes bindings to `libbio_py` + `.npy` loader
│   └── tests/                       # End-to-end Python FFI & parity tests
├── scripts/
│   ├── differential_verify.py       # Cross-language Rust-vs-Python parity check (< 1e-6)
│   └── audit_benchmarks_and_pitfalls.py  # Master Phase 7 audit (B1–B10, P1–P15, GPU, Stage 1/2, Python FFI)
└── crates/
    ├── bio-schema/                  # Typed loaders & semantic validators for data/
    ├── bio-optics/                  # Radiometry, Stokes-Mueller, filters, glare, pupil, RK4 GRIN, 4 optical front-ends
    ├── bio-retina/                  # Govardovskii A1/A2, oil droplets, Watson 2014, mosaics, RNL JND, Pugh-Lamb/Clark ODEs
    ├── bio-scene/                   # Spectral photon-flux (300-750 nm), Stokes-Mueller media/BRDFs, BVH & 7 test scenes
    ├── bio-render/                  # Tier 2 multi-threaded spectral/polarimetric MC renderer, Stage 1 .npy/.bioframe, oculomotor
    ├── bio-gpu/                     # Tier 1 real-time WGSL compute shaders (Naga-validated) + f32 parity/720p runner
    ├── bio-viz/                     # Stage 2 human-viewable projections (sRGB, Brettel/Machado CVD, JND, PNG) + 24-species workbench
    ├── bio-py/                      # Panic-safe C-ABI shared library (`libbio_py`) for Python (`bio_vision_rs`)
    └── bio-cli/                     # `bio-eye` CLI + 10-benchmark / 15-pitfall integration test suite
```

## Key Commands

Run from `/home/antigravity/biological-vision-compendium`:

- **Run master Phase 7 scientific audit (all 10 benchmarks, 15 pitfalls, parity, GPU, boundaries, Python bindings):**
  ```bash
  python3 scripts/audit_benchmarks_and_pitfalls.py --release
  ```
- **Run all Rust unit & integration tests + strict Clippy & rustdoc gates:**
  ```bash
  cargo test --workspace
  cargo clippy --workspace --all-targets -- -D warnings
  RUSTDOCFLAGS="-D warnings" cargo doc --workspace --no-deps
  ```
- **Run cross-language differential verification (`< 1e-6` Rust-vs-Python parity):**
  ```bash
  python3 scripts/differential_verify.py
  ```
- **Build & test Python 3.12 bindings (`bio_vision_rs`):**
  ```bash
  cargo build --release -p bio-py
  python3 -m unittest discover -s python/tests -v
  ```
- **Inspect species, benchmarks, renders, workbench & performance profile via `bio-eye` CLI:**
  ```bash
  cargo run --quiet -p bio-cli -- list-species
  cargo run --quiet -p bio-cli -- inspect odontodactylus_scyllarus
  cargo run --quiet -p bio-cli -- bench-json
  cargo run --quiet -p bio-cli -- scene-check
  cargo run --quiet -p bio-cli -- optics-check
  cargo run --quiet -p bio-cli -- retina-check
  cargo run --quiet -p bio-cli -- render-flagship
  cargo run --release --quiet -p bio-cli -- gpu-check
  cargo run --quiet -p bio-cli -- viz-workbench
  cargo run --release --quiet -p bio-cli -- profile
  ```

## Engineering Conventions
- Follow [`.agents/rules/bio-vision-invariants.md`](.agents/rules/bio-vision-invariants.md) strictly on all optical, radiometric, and retinal code.
- Keep `bio-optics` and `bio-retina` dependency-light (`serde` only for serialization) and deterministic in `f64`.
- Keep all Python scripts and `bio_vision_rs` strictly Python 3.12 standard library (no third-party packages required; NumPy optional).
- Any change to a mathematical kernel in `bio-optics` or `bio-retina` must pass `python3 scripts/audit_benchmarks_and_pitfalls.py` before finishing.

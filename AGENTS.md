# AGENTS.md — Biological Vision Compendium & Rendering Engine

This repository contains both the **Biological Vision Compendium** (scientific documentation, datasets, and Python reference kernels) and the **Rust Biological Vision Engine** workspace.

## Workspace Layout

```text
biological-vision-compendium/
├── DEVELOPMENT_PLAN.md              # 8-milestone Gemini Neon + Orchestrator roadmap (Phases 0–7)
├── README.md                        # Compendium master index & physical conventions
├── Cargo.toml                       # Rust workspace root
├── .agents/
│   ├── rules/bio-vision-invariants.md   # Always-on physics/biology invariants
│   └── skills/bio-vision-reference/     # Compendium & verification skill
├── docs/                            # 7 scientific reference documents (01–07)
├── data/                            # JSON schema, 24-species catalog, human eyes, retinal topography CSV
├── reference_models/                # Pure Python 3.12 golden oracle & compendium verifier
├── scripts/
│   └── differential_verify.py       # Cross-language Rust-vs-Python parity check (< 1e-6)
└── crates/
    ├── bio-schema/                  # Typed loaders & semantic validators for data/
    ├── bio-optics/                  # Radiometry, Stokes-Mueller, filters, glare, pupil, RK4 GRIN raytracers
    ├── bio-retina/                  # Govardovskii A1/A2, oil droplets, Watson 2014, RNL JND, Clark ODE
    ├── bio-scene/                   # Spectral photon-flux (300-750 nm), Stokes-Mueller media/BRDFs, BVH & test scenes
    ├── bio-render/                  # Tier 2 multi-threaded spectral/polarimetric MC renderer, Stage 1 .npy/.bioframe, oculomotor
    ├── bio-gpu/                     # Tier 1 real-time WGSL compute shaders (Naga-validated) + f32 parity/720p runner
    ├── bio-viz/                     # Stage 2 human-viewable projections (sRGB, Brettel/Machado CVD, JND, PNG) + 24-species workbench
    └── bio-cli/                     # `bio-eye` CLI (list-species, inspect, bench-json, scene/optics/retina/gpu-check, render, viz)
```

## Key Commands

Run from `/home/antigravity/biological-vision-compendium`:

- **Run all Rust unit & integration tests:**
  ```bash
  cargo test --workspace
  ```
- **Run full cross-language differential verification (Python compendium checks + Rust tests + `< 1e-6` Rust-vs-Python parity):**
  ```bash
  python3 scripts/differential_verify.py
  ```
- **Inspect species, benchmarks, renders & workbench via `bio-eye` CLI:**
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
  ```

## Engineering Conventions
- Follow [`.agents/rules/bio-vision-invariants.md`](.agents/rules/bio-vision-invariants.md) strictly on all optical, radiometric, and retinal code.
- Keep `bio-optics` and `bio-retina` dependency-light (`serde` only for serialization) and deterministic in `f64`.
- Keep all Python scripts strictly Python 3.12 standard library (no third-party packages required).
- Any change to a mathematical kernel in `bio-optics` or `bio-retina` must pass `python3 scripts/differential_verify.py` before finishing.

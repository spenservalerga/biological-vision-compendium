---
name: bio-vision-reference
description: Index and workflow for the Biological Vision Compendium documents, machine-readable datasets (24 species, 4 human schematic eyes, retinal topography), Python reference kernels, Rust workspace crates, and differential verification suite.
---

# Biological Vision Compendium & Engine Reference

Use this skill whenever implementing, modifying, or validating optical, photoreceptor, retinal, polarization, or comparative-species modules in this repository.

## 1. Authoritative Documentation (`docs/`)
- `README.md` — Master index, 9-stage biological vision pipeline, and unit/coordinate conventions.
- `docs/01_physics_of_light_and_radiometry.md` — Spectral photon-flux radiometry (`300–750 nm`), Stokes–Mueller calculus, Rayleigh sky, underwater optics (Jerlov, Snell's window, Duntley).
- `docs/02_human_eye_optics_and_anatomy.md` — Gullstrand, Navarro (1985), Liou–Brennan (1997), Atchison (2006), Sharma RK4 GRIN raytracing, Thibos (1992) LCA, Zernike/FFT PSF, Hofstetter presbyopia, Watson–Yellott (2012) pupil, van de Kraats–van Norren (2007) media aging, MPOD, CIE 146:2002 disability glare, Stiles–Crawford.
- `docs/03_photoreceptors_phototransduction_and_retina.md` — Govardovskii (2000) A1/A2 templates, invertebrate bistable equilibrium, Beer–Lambert self-screening, Curcio (1990) & Watson (2014) topography, Poisson/dark noise, Pugh–Lamb & Clark (2013) ODEs, M/P/K/ipRGC pathways, LNP/GLM spiking, Vorobyev–Osorio (1998) RNL JND, eye movements.
- `docs/04_comparative_animal_eye_architectures.md` — Land & Nilsson 10 eye types, universal sensitivity, Matthiessen spherical aquatic GRIN lenses, multifocal lenses, Banks (2015) pupil ecology, tapetum, avian oil droplets (Hart & Vorobyev 2005), polarization vision, and exotic species case studies.
- `docs/05_rendering_system_architecture.md` — Tier 1 (real-time GPU) & Tier 2 (offline spectral/polarimetric MC) architecture, 4 pluggable optical front-ends, Stage 1 vs. Stage 2 output boundary.
- `docs/06_validation_benchmarks_and_pitfalls.md` — 10 quantitative acceptance benchmarks and Top 15 scientific pitfalls.
- `docs/07_bibliography_and_datasets.md` — 87 peer-reviewed citations, CIE standards, and datasets.

## 2. Machine-Readable Datasets (`data/`)
- `data/schemas/eye_model_schema.json` — JSON Schema Draft 2020-12 for species profiles.
- `data/species_visual_catalog.json` — 24 schema-validated species profiles (human, cat, dog, mouse, horse, eagle, owl, zebra finch, gecko, chameleon, goldfish, four-eyed fish, spookfish, octopus, nautilus, bay scallop, jumping spider, honeybee, dragonfly, fruit fly, hawkmoth, lobster, peacock mantis shrimp, box jellyfish).
- `data/human_schematic_eyes.json` — Gullstrand, Navarro, Liou–Brennan, Atchison, Thibos, van de Kraats, Watson (2014), and human photopigment constants.
- `data/human_retinal_topography.csv` — 52 rows spanning `0°–80°` across all 4 visual-field meridians.

## 3. Codebase & Reference Oracle
- `reference_models/bio_vision_kernels.py` — Pure Python 3.12 stdlib golden mathematical oracle.
- `reference_models/verify_compendium.py` — 14-check compendium & physics benchmark verifier.
- `crates/bio-schema` — Typed `serde` + `csv` loaders and semantic validators.
- `crates/bio-optics` — Radiometry, Stokes–Mueller polarization, pre-retinal filters, glare, pupil, Stiles–Crawford, Land–Nilsson sensitivity, Liou–Brennan & Matthiessen RK4 GRIN raytracers.
- `crates/bio-retina` — Govardovskii A1/A2 templates, Beer–Lambert absorptance, avian oil droplets, Watson (2014) topography & Nyquist limits, Vorobyev–Osorio RNL JND, Clark (2013) adaptation ODE.
- `crates/bio-cli` — `bio-eye` CLI (`list-species`, `inspect <species_id>`, `bench-json`).
- `scripts/differential_verify.py` — Cross-language differential verification harness (`< 1e-6` Rust-vs-Python parity).

## 4. Standard Verification Commands
Always run these from the repository root after making changes:
```bash
python3 reference_models/verify_compendium.py
cargo test --workspace
python3 scripts/differential_verify.py
```

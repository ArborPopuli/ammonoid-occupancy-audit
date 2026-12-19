# Top-journal roadmap and compute requirements (2026-12-17)

Question from user: can rented GPUs make this project top-journal level?
Short answer: compute is not the current bottleneck. G0-data fails (only 2
estimable external slices; InDoRES adds 2 within-clade Toarcian slices).
Renting GPU without fixing data cannot raise the ceiling.

## Current position

- Strict frozen rule: W1 is blocked at G0-data (needs >=3 estimable external
  slices). Current paper potential: exploratory case study / methods note
  (PeerJ, Palaeontologia Electronica, J. Molluscan Studies) or field journal
  after protocol amendment (with 2 external + 2 InDoRES slices, exploratory).
- Realistic field-top target (Paleobiology, Paleontology, Proc B) requires:
  1. >=3 (preferably 6-12) estimable time slices with per-specimen age,
     locality/formation, and sampling effort or collection-level counts;
     ideally >1 clade, >500-1000 specimens, spanning more than one period.
  2. External validation of O1 (drag/CoT) and O2 (static stability) proxies
     against independent CFD / chamber / robot / published hydrodynamic data
     (avoid tautology with U/Th/W axes).
  3. Null-calibrated occupancy (sampling-effort-aware hierarchical occupancy /
     rarefaction; not raw empty cells), pre-frozen T and F1/F2, multiverse
     table across grid resolutions, units and thresholds.
  4. H1-H4 discriminated (development, physical feasibility, ecology,
     sampling) with falsifiers; phylogenetic/morphological controls if a
     phylogenetic or temporal macroevolutionary claim is made.

## General top-tier (Sci Adv / Nat Ecol Evol / PNAS level)

Only if the above plus:
- broad cross-clade/deep-time dataset collected with a defensible sampling
  design (not 2 monograph blocks), and
- physics-validated performance landscape + uncertainty propagation, and
- a large, robust effect or a clean decisive negative result that changes how
  functional morphospace occupancy is interpreted across a major clade.
This is a research bet, not something compute alone can buy. No guarantee.

## Compute: what needs what

- W0-W1 (null simulations, rarefaction, bootstrap, multiverse; grid 6-16):
  CPU only. Workload is small (hundreds-thousands of resamples over ~144
  cells x few slices); a laptop or free CPU tier (e.g. 4 OCPU / 24 GB) is
  sufficient. Do NOT rent GPU for W1.
- W0.5 (compute U/Th/W from >=30-300 InDoRES/other 3D meshes): CPU/mesh
  processing; no GPU required unless deep-learning segmentation is needed.
- W2 (only after W1 GO):
  - 20-30+ high-fidelity CFD cells (OpenFOAM/LBM, Re 10^3-10^5) + shell
    buckling/FEA + buoyancy sensitivity: CPU or small GPU; rent on demand.
  - Surrogate (GP / ensemble / GNN on meshes) and active learning: GPU useful
    at 100-1000+ simulation/shell samples; defer until W1 GO.
  - Ontogeny growth simulations + extra morphospace dimensions: CPU first.
- Decision: spend on data curation/validation before renting GPU. GPU rental
  budget only becomes meaningful after W1 GO and only for W2 physics/surrogate.

## Practical phased plan

- P0 (now, ~days, ~0 compute cost): choose frozen-rule path or dated
  amendment; if proceeding, get InDoRES meshes and compute U/Th/W for
  Upper/Middle Toarcian; build null-calibrated occupancy code and run on the
  available 4 slices labeled exploratory (or strict no-go memo).
- P1 (weeks; this is the real top-journal bottleneck): expand external data to
  >=3-10 independently sampled slices with locality + effort. Sources to
  check: monographs underlying Appendix D (Tozer 1994, Guex 1995,
  Monnet & Bucher 2005, Jenks et al. 2007), Hebdon et al. 2022 supplement,
  Allaire et al. 2023 supplement, other open ammonoid morphometric datasets,
  museum collection databases with measurements, digitized 3D shells.
- P2 (weeks; CPU): W1 decisive test with pre-registered T/F1/F2; H1-H4.
- P3 (only if W1 GO): rent GPU/CPU for CFD + FEA + surrogate validation;
  stress-test against chamber/robot data.
- P4: write manuscript, pre-register analysis, archive data/code; field-top
  submission first, general-top only if effect is broad and robust.

# Dated amendment — 2026-12-17: v2 axes (development + display) and prediction-first workflow

**Status:** amendment, exploratory for the new axes. Does **not** change the frozen
W1 gates, T rule, F1/F2 thresholds, or GO/CONDITIONAL/NO-GO boundaries in
`notes/w1_w2_design.md` §3–§6. Any W1 run on current data remains blocked on
G0-data (`notes/g0_data.md`) and is the job of the separate G0-data board.

## What changes (only these)

1. **Prediction-first workflow.** Before any new data, we pre-register
   quantitative predictions from the performance model and the two new axes;
   then we ask authors/repositories for the data that would test them. Outcome
   branches are fixed in advance: (a) data match prediction → support;
   (b) data exist but mismatch → the model/hypothesis is revised, and we record
   the revision; (c) no data exist → report the gap, do not substitute guesses.
2. **H5 — developmental reachability (core candidate, tagged exploratory until
   tested).** Adult optimal morphotypes may be unreachable from the juvenile
   growth trajectory without crossing low-performance states or violating a
   growth bound. Discriminator: peristome/successive-aperture trajectories
   (AmmoniTools reference data, 162 specimens, 2,552 aperture curves, local) and
   a bounded-growth model in Westermann (U, Th, W) coordinates.
3. **H6 — display / sexual selection (third axis, SS-bond, not load-bearing).**
   A second low-dimensional Display/Signal proxy (ornament complexity, profile
   conspicuousness, heteromorph deviation, size/dimorphism signal) may explain
   adult morphotypes that are Pareto-suboptimal on the performance landscape.
   Data gap (no ornament coding, no micro/macro coding in InDoRES metadata;
   `Growth_lines` is 0/1 only) means H6 stays exploratory and is **not** a
   conclusion pillar until an ornament/dimorphism dataset is acquired and
   verified.

## Predictions (frozen 2026-12-17, before testing)

- **P1 (performance landscape):** after including neutral-buoyancy (F1) and
  shell-safety (F2) filters, the occupied fraction of the feasible top-decile
  region T is higher than the raw occupied fraction of T (i.e. some apparent
  emptiness is physical infeasibility).
- **P2 (development):** in the AmmoniTools reference data, early peristomes
  occupy a narrower region of aperture-shape space than late ones (ontogenetic
  expansion of aperture shape variance), and trajectories that end in
  high-stability adult shells cross lower-stability intermediate states.
  *Falsified if* aperture-shape variance does not grow through ontogeny or
  trajectories to high-stability adult shells stay monotone high.
- **P3 (development vs ecology):** developmental trajectories do **not** occupy
  the cells identified as top T in the performance landscape beyond the null
  expectation (i.e. the gap cannot be explained by ontogenetic constraint
  alone). *Falsified if* top-T cells are traversed by most trajectories.
- **P4 (display):** in taxa with adult ornament or heteromorphy, ornament/
  departure from planispiral coiling peaks late in ontogeny, not early.
  *Falsified if* ornament/aperture modification is equally common in early
  ontogeny.
- **P5 (dimorphism):** dimorphic taxa have larger hydrodynamic (drag/stability)
  differences between morphs than non-dimorphic taxa of similar size.
  *Falsified if* the difference is not larger than size-matched controls.

## What would be a result vs a failure

- No "empty region" is called a constraint from emptiness alone: only a
  null-calibrated excess (frozen `notes/w1_w2_design.md` §4) counts.
- Every claim keeps the vocabulary gate: "performance landscape",
  "unoccupied / under-occupied performance region", "Pareto non-dominated".
  No "adaptive/fitness landscape" without independent selection evidence.
- Provenance of every new dataset: DOI/URL/license/access, per-specimen age +
  locality/formation, and a dated verification note (as `notes/g0_data.md`).

## Disjoint lanes for the 2026-12-17 2h work window

G0-data acquisition runs separately from 12:57. This window does **not** do
repository sufficiency sweeps or source-monograph chase, and does not download
InDoRES meshes. It does: (a) theory/preregistration + data-request drafts;
(b) ontogeny computation on the already-local AmmoniTools landmark data;
(c) claim audit of the user-supplied framing against local PDFs; (d) W1 core
occupancy code validated on synthetic null data (no real occupancy inspected
before the T rule is frozen).

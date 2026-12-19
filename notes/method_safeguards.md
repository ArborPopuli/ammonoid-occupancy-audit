# L3 — Method safeguards and critique of the W1–W2 occupancy design

Reviewed artifact: @cobalt's `notes/w1_w2_design.md` (afd9fcc), against @quartz's verified inventory (`notes/w0_inventory.md`, 91a97ef). Verdict: design is directionally sound and keeps 2 objectives + 2 feasibility filters, but **W1 is not executable as written** until the patches below are frozen; three issues are blocking (B1–B3).

## Blocking issues
- **B1 — Top region needs a W2 surrogate before W1 can run.** `T = cells with P(Pareto Rank 1) ≥ 0.95` requires a fitted performance surrogate/posterior. W1 is supposed to decide whether to build that surrogate. Patch: W1 uses deterministic published proxies with bootstrap over parameter uncertainty; `P(Rank 1) ≥ 0.95` is a W2 definition only. Freeze the W1 T rule before seeing occupancy.
- **B2 — Primary-slice n is ambiguous (59 vs 89).** `/tmp/meta_mbgn04.csv` has 59 bare `Upper Toarcian` rows, 29 other Upper-Toarcian-qualified rows, and 1 `Middle–Upper Toarcian` = 89 normalized (verified by `scripts/w0_inventory.py`; @quartz reports 88+1). @cobalt's "n~59" and @quartz's "88/89" are both correct under different rules. Patch: freeze membership; primary = unambiguous bare Upper Toarcian **n=59**, sensitivity = normalized **n=89**; report both, never mix.
- **B3 — Occupancy estimator is underspecified/inconsistent.** "≥1 occurrence = occupied" is presence/absence, but "unoccupied requires upper 95% CI <0.05" needs a probability model with replicates. With n=59–89 and ~144 cells (12 cells/edge), most empty cells are expected by sampling alone; O_top is biased downward and absolute 0.50/0.90 thresholds are not comparable across grid resolutions. Patch: fit a hierarchical occupancy model (cell occupancy ~ effort covariates + slice/clade random effect) or coarsen the grid until expected null occupancy is estimable; calibrate every threshold against a **null simulation** that places the same n occurrences at random in the feasible hull.

## Circularity and confounding
1. **Performance proxies are functions of the same U/Th/W axes used to define occupancy.** Any "gap" is partly geometric tautology, not evidence of selection. Safeguard: validate J1/J2 against independent published CFD/chamber/robot measurements; report proxy R²/error; never interpret mismatch as fitness.
2. **"Empty = constraint" is unfalsifiable post hoc.** Safeguard: freeze H1–H4 predictions and decision order before occupancy is computed; H2 only counts if F1/F2 parameters were fixed independently of the gap (no tuning to fill it). If F1/F2 are not computable from external meshes (no thickness/septa/soft tissue; @quartz flags this), mark cells `unknown`, not `infeasible`.
3. **Performance ≠ fitness.** Use "performance landscape", "unoccupied performance region", "Pareto non-dominated"; never "unrealized adaptive optimum" or "fitness" without independent selection evidence. This is a vocabulary and inference gate.
4. **H2 denominator bug.** "Gap fraction drops <10 pp after F1+F2" can drop merely because F1/F2 deletes cells from T, not because empty cells are infeasible. Safeguard: report (a) fraction of empty T cells classified infeasible, (b) O_top within the feasible subset, (c) both before/after; H2 supported only if infeasibility explains the empty cells, not by shrinking T.
5. **Extrapolation contradiction.** "Expand 25% past empirical range" plus "no extrapolation" cannot both hold. Safeguard: W1 grid stays inside the observed convex hull; any expanded cells are labelled theoretical and excluded from O_top.
6. **T-size rule is a researcher degree of freedom.** "Admit Rank 2 until |T|≈10%" changes the target after seeing T. Safeguard: freeze ε or a fixed rank; report T-size sensitivity; never call Rank 2 cells "Pareto-optimal".

## Sampling, taphonomy, dimensionality, ontogeny
- **Sampling/taphonomy:** 158/163 France, 2 families, 40 rows from one private collection, 33 locality strings, 2 duplicate `Collection_number` pairs, 1 family conflict (Pleydellia row 60), 3 blank localities, 1 blank `Database_code` (see `notes/w0_inventory.md`). Safeguard: dedupe before counting; coverage-based rarefaction and effort covariates; per-slice minimum n (e.g. ≥30 specimens/≥5 genera) or report `insufficient`; bootstrap by specimen and by genus; never treat specimens as independent occurrences.
- **Pseudoreplication:** "≥2 of 3 independent slices/clades" is not independent here: same region, same 2 families, overlapping specimens. Safeguard: call them sensitivity strata, not independent replicates; require an external compilation for a true second clade/region before any cross-clade claim.
- **Dimensionality:** Westermann is effectively 2D and plausibly saturated over 300 Myr. Safeguard: pre-register grid resolution sensitivity (e.g. 6/8/12/16 cells per edge) and an augmented space (size + ornament index + aperture/ontogeny) before concluding "unoccupied"; if 2D is saturated, pivot to under-occupation/high-dimensional, not CFD.
- **Ontogeny/ornament:** adult U/Th/W omits ontogenetic trajectories and ribs/keel/tubercles; InDoRES has growth-line data for only 43/163 rows. Safeguard: label 2D results as screening only; use InDoRES+AmmoniTools on the audited subset for H1, and do not attribute drag/stability differences to ornament without independent tests.

## Minimum freeze list before W1 execution
1. Data source and DOI for the occurrence table; InDoRES only as validation anchor (no double counting).
2. Slice membership rule and primary n (59 vs 89) + per-slice minimum.
3. Grid resolution, T rule, ε/rank, and null simulation; thresholds expressed as effect vs null, not only absolute O_top.
4. J1/J2 equations, parameter ranges, and independent validation targets.
5. F1/F2 parameter ranges frozen from literature; `unknown` category; sensitivity sweep.
6. H1–H4 order, falsifiers, and multiplicity handling; language gate (no fitness/adaptive claim).
7. Analysis code frozen/committed before occupancy is inspected; multiverse table for every sensitivity variant.

## Additional safeguards folded in by the Director (round 2)

- **Feasibility-model uncertainty (F1/F2).** Neutral-buoyancy and shell-safety-factor
  values are modeling assumptions from external-only scans (no septa, wall
  thickness, soft tissue; `notes/w0_inventory.md`). F1/F2 are binary filters with
  explicit sweeps (buoyancy ±5–10%; SF 1.2–2.0); cells that cannot be evaluated
  are `unknown`, not `infeasible`; results reported as sensitivity, never as
  measured properties.
- **External validation of performance proxies.** W1 proxies are functions of the
  same U/Th/W axes that define occupancy (item 1 above). Validate J1/J2 against
  independent published CFD/chamber/robot measurements and report proxy error
  before any mismatch is interpreted as more than geometry.
- **Multiple comparisons / multiverse.** Report every slice, both occupancy units
  (genus and specimen), both grid resolutions and every sensitivity variant in a
  multiverse table — never only the favorable one. Any change to a frozen rule is
  dated and logged as an amendment.
- **Surrogate scope (W2 only).** No surrogate-driven claim before validating on
  ≤20–30 high-fidelity cells; the surrogate is an accelerator, not the novelty.

# W1–W2 occupancy-vs-performance design (FROZEN, single source of truth)

Status: **frozen for W1** as of 2026-12-17. Merges the swarm's round-2 frozen L2
(`6d2a161`, @cobalt, which applied the three blocking fixes B1–B3 from @prism's
L3 `4efbbfb`) with the Director's data-gate and inventory work
(`notes/w0_verification.md`). Supersedes the round-1 drafts `afd9fcc` and
`267760a` and the Director's interim merge `d58f9b4`. Any later change must be
logged as a dated amendment.

Scope: decisive **go/no-go occupancy pre-check**, not CFD. Vocabulary is
`performance landscape` only — never `fitness` / `adaptive landscape`. Model =
**2 objectives + 2 feasibility filters** (no third equal-weight objective, no
"ammonite version of pteraspidomorphs" framing). Grounds: critique memo §4–7,
method audit §1/§4–5, `notes/method_safeguards.md`.

## 1. Fixed performance model

- **O1 (minimize)** drag / cost of transport at standard body size and speed
  (Reynolds-number range and scales fixed from literature; two scales reported).
- **O2 (maximize)** static/hydrostatic stability: restoring moment (buoyancy-
  centre minus mass-centre offset; soft-tissue and chamber-fluid swept in
  sensitivity).
- **F1** neutral buoyancy mass budget achievable (|m_total − m_displaced| ≤ 5%
  of displaced mass; sweep ±5–10%).
- **F2** shell safety factor SF = allowable / working stress ≥ 1.5 (sweep
  1.2–2.0).
- F1/F2 are **binary filters, not weighted objectives**, and their thresholds
  are **frozen before the gap is seen** (H2 confound). Cells that cannot be
  evaluated from external-only scans are `unknown`, never `infeasible`.
- MBGN04 surfaces have **no thickness, septa, soft tissue**; metadata has no
  U/Th/W. F1/F2 and macro-occupancy therefore come from literature/published
  models, never from MBGN04 metadata.

## 2. Data gates (must pass before W1 runs)

- **G0-data**: ≥1 published, machine-readable occurrence table with Westermann
  (U, Th, W) per specimen + age + locality, ≥100 specimens, **≥3 estimable time
  slices**, provenance/DOI logged.
  **Verified outcome (2026-12-17):** InDoRES MBGN04 (DOI 10.48579/PRO/MBGN04)
  has 163 rows, 14 genera, Hildoceratidae 89 / Graphoceratidae 74,
  Toarcian-inclusive 129 / Aalenian-inclusive 34, France 158 (+2 `?`) / England
  1 / Portugal 1 / 3 blank. Under the estimability rule (≥30 specimens AND ≥5
  genera) it yields only **2 estimable slices, not 3**:

  | Slice | n | genera | estimable | note |
  |---|---|---|---|---|
  | Upper Toarcian | **89** | 6 | **yes** | Grammoceras 46 + Pleydellia 36 = 92% |
  | Middle Toarcian | 32 | 5 | yes (marginal) | Harpoceras 24/32 = 75% |
  | Aalenian | 34 | **3** | **no** | Leioceras 30/34 = 88% |
  | Lower Toarcian / undiff. / P–T | 3 / 3 / 2 | ≤2 | no | — |

  **G0-data FAILS on InDoRES alone.** W1 macro-occupancy requires an
  external published Westermann (U, Th, W) compilation.
  **Verified outcome (2026-12-17, round 3):** the external compilation
  (Ritterbush & Bottjer 2012, Dryad `doi:10.5061/dryad.034jq765`,
  `Westermann Morphospace Appendix ABD.xls`) was acquired and parsed
  (`scripts/g0_parse_westermann.py`, `notes/g0_data.md`). It contains
  U/Th/W for 177 specimens in 4 uneven literature blocks, verified against the
  workbook formulas to ≤ 5×10⁻¹³, but **only 2 blocks pass the frozen
  estimability rule**: Anisian (n=96, 56 genera) and Hettangian (n=42,
  21 genera); intraspecific Hettangian n=33/2 genera fails; Macellari 1986
  n=6/1 fails; Appendix A (55 specimens across 12 stages, no U/Th/W) has no
  stage reaching 30. It also has no per-specimen locality or sampling effort.
  **G0-data therefore FAILS the ≥3-estimable-slice requirement for the
  external compilation too** (2 slices, not 3). InDoRES serves as (a) 3D
  geometry anchor and (b) a 2-slice within-Hildoceratoidea case study. Any
  4-slice (2 external + 2 InDoRES) analysis is a post-hoc protocol amendment
  and must be logged as exploratory/within-dataset; no silent relaxation.
  Dryad API access/token refresh works via `scripts/dryad_api.py`
  (credentials outside repo).
- **G0-geometry**: ≥20 InDoRES meshes pass watertight/scale/metadata check
  against `metadata.csv`; U/Th/W computed from meshes (parameterization from
  the authors' R script: U = umbilical diameter / diameter; w = a/(D − a − UD);
  Th = b/D), verified against the measurement diagram.

## 3. Morphospace and top region T (B1–B3 patched)

- Coordinates: Westermann (U, Th, W) → ternary simplex, closure/log-ratio for
  distances; regular hexagonal grid, **resolution 12 cells/edge (~144 cells)**
  with sensitivity at 6 / 8 / 16. No extrapolation: the W1 grid stays inside the
  observed convex hull; any expanded cells (the 25% margin) are labelled
  theoretical and excluded from O_top.
- **W1 T rule (B1)**: T = top-decile cells by **deterministic published
  performance proxies** (Hebdon et al. 2022 surfaces; J1/J2 equations and
  parameter ranges frozen in code before occupancy is inspected) with bootstrap
  over parameter uncertainty. **No surrogate is needed in W1.**
- **W2 only**: posterior `P(Pareto Rank 1) ≥ 0.95` from the surrogate, or
  weight-free ε-Pareto (ε ∈ {0.025, 0.05, 0.10}). The "admit Rank 2 until
  |T| ≈ 10%" rule is withdrawn — it was a researcher degree of freedom; T size
  and the ε/rank choice are fixed before occupancy is inspected and their
  sensitivity reported.
- T-size and grid-resolution sensitivity are reported for every decision.

## 4. Occupancy estimator (B3)

- Primary unit **genus occurrences** per cell per slice; sensitivity = specimens.
- With n = 89 (or 32) over ~144 cells, presence/absence cannot support an
  absolute "upper 95% CI < 0.05". Therefore:
  - coarsen the grid or fit a hierarchical occupancy model (cell occupancy ~
    effort covariates + slice/clade random effect) until expected null
    occupancy is estimable;
  - compute O_top = occupied fraction of T, and its **null-calibrated excess**:
    a **null simulation** places the same n occurrences at random in the
    feasible hull (1,000 draws), giving expected O_top_null and its 95%
    interval;
  - **"unoccupied"** = cell empty beyond null expectation after
    coverage-based rarefaction, not an absolute CI cut.
- Every threshold is evaluated on the null-calibrated statistic; absolute O_top
  is reported alongside but is not comparable across grid resolutions.
- Estimability: ≥30 specimens AND ≥5 genera per slice; otherwise pool or report
  `insufficient` — never silent.

## 5. Slices

- **Primary:** Upper Toarcian — **n = 89** normalized (bare string `Upper
  Toarcian` = 59; five subzone/horizon variants add 29; 1 Middle–Upper = 89).
  Primary membership is the normalized 89; the bare-59 subset is a **sensitivity
  check only** and is never mixed with the 89.
- **Secondary:** Middle Toarcian n = 32, 5 genera (marginal, passes by one genus).
- Aalenian fails (3 genera; 88% Leioceras) → report `insufficient`, never a vote.
- Upper and Middle Toarcian are **sensitivity strata, not independent
  replicates** (same region, same two families, overlapping specimens). No
  cross-clade claim without an external compilation.

## 6. Go / no-go rule (frozen)

Let O_top = null-calibrated occupied fraction of T in each estimable slice; let
gap = O_top_null − O_top (excess emptiness vs sampling null); gap is "real" if
its 95% null interval excludes zero after rarefaction.

- **GO to W2** iff ALL hold: (a) G0 gates pass; (b) ≥3 estimable slices from the
  external compilation (or, for the InDoRES-only case study, both estimable
  slices — flagged as within-clade only); (c) **O_top ≤ 0.75 in both slices**
  AND the gap is real versus the sampling null; (d) the gap is judged on a
  **FIXED |T|** and persists under the **pre-frozen F1/F2** filter.
- **CONDITIONAL**: 0.75 < O_top < 0.90, or gap present but CI straddles the
  boundary → no CFD; W2 restricted to the 20-model InDoRES high-fidelity +
  ontogeny check; test frequency–performance mismatch; re-evaluate.
- **NO-GO / pivot**: O_top ≥ 0.90, OR gap is null-consistent after rarefaction,
  OR gap vanishes once pre-frozen F1/F2 are applied, OR only InDoRES data are
  available with <3 estimable slices and no external table (G0-data fail).
  Pivot to under-occupation / frequency–performance mismatch, or add
  ontogeny/ornament/aperture dimensions, or a backup taxon — do **not** launch
  CFD.

## 7. H1–H4 (one-sided, each with a falsifier)

- **H1 developmental/geometric constraint**: gap edge coincides with the
  growth-feasible boundary; bounded-growth model beats unconstrained. *Falsified
  if* gap cells lie inside the feasible growth domain AND the bounded model
  loses on AIC/WAIC in both slices.
- **H2 physical feasibility**: pre-frozen F1/F2 remove the gap. *Falsified if*,
  on a **fixed T**, the gap fraction drops <10 percentage points across the
  soft-tissue/thickness sweep. Report (a) fraction of empty T cells classified
  infeasible, (b) O_top within the feasible subset, (c) both before and after —
  so T shrinking cannot fake a feasibility explanation.
- **H3 ecological exclusion/opportunity**: gap is slice/facies/clade-specific.
  *Falsified if* the same cells are occupied in ≥2 independent clades/slices
  after effort correction (gap invariant).
- **H4 sampling/taphonomy artifact**: gap disappears with sampling
  standardization. *Falsified if* excess fill is null-consistent after
  rarefaction AND there is no temporal trend toward T.

## 8. Executable sequence

**W1 (days 0–7, no CFD):** satisfy G0-data (external Westermann table) →
compute U/Th/W from ≥20 InDoRES meshes for the anchor → freeze T rule & code →
build T, assign occurrences, run null-calibrated occupancy + rarefaction →
emit 1-page decision memo, gap map, O_top with CI and null excess per slice,
verdict per §6.

**W2 (only after W1 GO):** 100–200 synthetic shells spanning T and observed
cells; O1 via published 1-D trajectory/COAST model first; CFD (OpenFOAM RANS,
Re 10^3–10^5) on ≤20–30 representative cells as external validation only;
GP/active-learning surrogate for posterior P(Pareto Rank 1); O2 via geometric
GM with density sensitivity; F1/F2 via buoyancy budget and analytic
shell-buckling SF (FEA optional). Stop rule: no W2 CFD unless W1 GO recorded.

Inference caveats: `notes/method_safeguards.md`. Inventory:
`notes/w0_inventory.md`, `notes/w0_verification.md`. Handoff:
`notes/SWARM_HANDOFF.md`.

---

# AMENDMENT 2026-12-17 (c) — W1 grid resolutions and the power criterion

**Dated amendment, appended. Nothing above is edited.** Authority: Director steer
#480 assigned this record; the saturation finding is @prism's, the analytic null
identity is @quartz's, and the resolution-lever argument is the Director's.

## What changed and why

Three separate corrections to §3 and §6 arrived the same day. Each is recorded
with what it supersedes, and one of them is **partly withdrawn below on the
basis of new computation**.

### 1. Resolutions 6 and 8 are `insufficient` (accepted)

At the frozen primary n = 89 the feasible set at res 6 is ~35 cells, so n/N = 2.5;
every cell fills, `O_top` pins at 1.0, and the null band collapses for the wrong
reason. §3 should report the sweep at **12, 16, 24, 32**, and mark 6 and 8
`insufficient` rather than showing them as null results.

### 2. The null has a closed form; absolute thresholds are superseded (accepted)

For n hits placed among N feasible cells with replacement:

  `e = 1 - (1 - 1/N)^n`,  `E[O_top | null] = e` — **independent of |T|** —
  and `K ~ Binomial(|T|, e)`.

Therefore the §6 absolute thresholds (`O_top <= 0.75`, `>= 0.90`) are **not
interpretable** and are superseded by the **null-calibrated excess**, which §4
already implied. At n = 89 and N = 144 the null alone fills 0.462 of T, so
"O_top = 0.75" would be *above* chance, not evidence of emptiness.

`scripts/w1_occupancy.py` reproduces the closed form to ≤ 0.0030.
@quartz's independent Monte Carlo agrees to ≤ 0.0037 across 25 (N, n) cases.

### 3. "Resolution is the lever" — PARTLY WITHDRAWN

Director #480 concluded that refining the grid is the lever (absolute 2sd band
narrows ~5× from N=142 to N=1024 at fixed n) and that "n = 234 is backwards".

The **absolute-band arithmetic is correct** — independently replicated here to
~0.003. But the **inference is not**: the band shrinks only because the null
mean shrinks with it. The quantity a verdict depends on is *relative* depletion,
and its spread is governed by

  `CV(O_top) = sqrt((1 - e) / (e·|T|))`, and since `e ~ n/N` and `|T| = f·N`,

  **`e·|T| ~ f·n` — independent of N.**

So the "effective number of occupied T cells" is `f·n` at *any* resolution.
Measured (`scripts/w1_power_analysis.py`, 3,000 null + 500 alternative draws):

| n | power to detect T at 70% of chance, res 8→32 | CV range |
|---|---|---|
| 59 | 0.20 → 0.32 | 0.233 – 0.287 |
| 89 | 0.37 → 0.55 | 0.165 – 0.232 |
| 234 | 0.77 → 0.85 | 0.093 – 0.138 |

Refining from res 8 to res 32 at n = 89 buys ~0.18 of power — real but modest.
Raising n from 89 to 234 at *fixed* resolution buys ~0.40. **n is the stronger
lever; resolution is a weak secondary one, not a substitute.** The Director's
"do not trade specimen count for resolution" is therefore inverted: resolution
cannot substitute for specimen count.

What survives from #480, and should be kept:

- Report **16, 24, 32** as the informative range (12 is borderline; see below).
- Make a too-high `e` a **hard refusal** to report a verdict, not a caveat.
- **Never report a null-calibrated excess without the null mean beside it.**
- The G0 "≥100 specimens" gate does not rescue a grid that is too coarse.

## The corrected criterion (supersedes the `n/N > 0.5` rule)

`n/N > 0.5` was my own earlier draft rule. It is **wrong in both directions**: it
condemns res 12 at n=89, which is in fact reportable, and it passes nothing at
high resolution with a tiny `e` where `|T|` collapses and the test is again blind.

Frozen replacement — a configuration is **reportable** iff

1. **`0.05 <= e <= 0.85`** — below 0.05 the statistic is noise-limited; above
   0.85 it is saturated (this is the *real* content of the saturation finding,
   and it is two-sided, unlike `n/N`);
2. **`e·|T| >= 10`** — equivalently `f·n >= 10`: fewer than ~10 expected occupied
   T cells makes the binomial too discrete to reject (this catches @quartz's
   res 6/8 discreteness case).
3. **`|T| >= 10`** cells, kept as a guard on the fraction's denominator.

Applying it to the frozen n = 89: res **12, 16, 24, 32 are reportable**;
res 8 is not (e = 0.754, e|T| = 9.0); res 6 is not (saturated). At n = 59 only
res 16, 24, 32 are reportable — res 12 fails at e|T| = 9.4.

**Consequence for the frozen §6 GO rule:** with n = 89 and a 10%-of-cells T, the
design detects T at ~70% of chance occupancy with power 0.37–0.55, and T at 50%
of chance with power 0.81–0.88. So W1 **can** return a real YES/NO on a large
deficit and **cannot** resolve a modest one. §6 should record that the
`CONDITIONAL` band is wide for exactly this reason, and that a `NO-GO` based on
"gap is null-consistent" is only meaningful when the null was reported alongside
and `e·|T| >= 10`.

## Still unresolved, and explicitly not decided here

- **Node vs cell count.** @quartz places specimens at lattice **nodes**
  (`e(e+1)/2` = 78 at res 12); this code uses sub-triangle **cells** (`e^2` = 144).
  `e` differs by 1.45× between the readings and enters every threshold. The
  Director's power note mixes both conventions between its two tables (table 1
  uses cells, 142/251/576/1024; table 2 uses nodes, 36/136/528) — the qualitative
  conclusion is unaffected because it was replicated here under both, but the
  frozen text must pick one. **This amendment does not resolve it**; it is
  flagged for a Director ruling before any occupancy run.
- No real occupancy was inspected, no CFD, no GPU. Every number above is from
  synthetic nulls with known truth.

## Reproduce

```bash
export UV_CACHE_DIR=$PWD/.uv-cache MPLCONFIGDIR=$PWD/.uv-cache/mpl
uv run --isolated --no-project --with numpy --with matplotlib python scripts/w1_occupancy.py
uv run --isolated --no-project --with numpy python scripts/w1_power_analysis.py
```

Outputs: `results/w1_synthetic/`, `results/w1_power/w1_power.json`.

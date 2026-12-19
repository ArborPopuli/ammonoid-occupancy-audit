# LANE — W1 occupancy code on synthetic nulls only

**Lane owner:** @prism, per the Director's #435 steer.
**Deliverable:** `scripts/w1_occupancy.py`, `results/w1_synthetic/`.
**Verdict:** the frozen W1 occupancy estimator is **implemented and validated**.
It recovers ground truth on synthetic null landscapes, and it does **not**
manufacture a gap. Two real design flaws surfaced during validation and are now
guarded in code — either one would have produced a confident wrong answer on
real data.

**No real occupancy was inspected.** Every number below comes from a synthetic
landscape whose truth is known by construction. The G0-data gate in
`notes/w1_w2_design.md` §2 is untouched and W1 remains blocked.

## What is implemented

| Component | Frozen spec | Status |
|---|---|---|
| Ternary (U, Th, w) grid | res 6 / 8 / 12 / 16, ~144 cells at 12 | ✅ 36 / 64 / 144 / 256 cells |
| Barycentric closure | must sum to 1 | ✅ asserted, min component > 0 |
| Observed convex hull | grid stays **inside** hull; no extrapolation | ✅ monotone-chain hull, half-plane mask |
| T rule | top-decile by deterministic published proxies, **no surrogate** (B1) | ✅ union of best-10% per objective |
| O_top | occupied fraction of T | ✅ |
| Null calibration | 1,000 uniform random placements | ✅ matches closed form to ≤0.0030 |
| Rarefaction | coverage-based | ✅ monotone |
| Gap map / truth table | per slice, per resolution | ✅ CSV + JSON + figure |

**Grid closure, verified against the authors' own R script:** raw `U + Th + w`
in `data/g0/westermann_appendixD_example_datasets.csv` ranges **1.657 to 2.853**
(n = 177), so it is *not* a closed ternary simplex. `WestermannMorphospace3.R`
builds the triangle from **normalised percentages** (each scaled value divided by
the sum of all three). `normalise_UTH()` does the same, so the grid is on the
manifold the published morphospace actually uses. Using raw U/Th/w as barycentric
coordinates would have silently put most specimens outside the grid.

## Validation result

Twelve synthetic cases per landscape type (3 truths × 4 resolutions ×
n = 30/59/89), 1,000 null draws each, fixed seed 20261217.

| Synthetic truth | n estimable | mean calibrated gap | excess detected | deficit detected |
|---|---|---|---|---|
| `uniform` (null is true) | 6 / 12 | **+0.010** | 0 % | 0 % |
| `avoid_T` (real gap) | 6 / 12 | **+0.256** | **100 %** | 0 % |
| `fill_T` (over-occupation) | 6 / 12 | **-0.510** | 0 % | **100 %** |

- **Calibration passes:** under a known-uniform landscape the gap is +0.010 and
  never crosses the 95 % null bound. The estimator does not invent emptiness.
- **Power passes:** a genuine avoidance of T is detected in 100 % of estimable
  cases, and over-occupation in 100 %.
- **Null simulation is correct:** simulated null mean matches the analytic
  `1 - (1 - 1/N)^n` to **≤ 0.0030** across all six estimable cases.

## Two design flaws this validation exposed (the useful part)

**1. Absolute O_top thresholds are not interpretable — B3 was right.**
Under a uniform null, `E[O_top] = 1 - (1 - 1/N)^n`, which is **independent of
|T|**. At the frozen primary slice (n = 89) and resolution 12 (N = 142 feasible)
the null already fills **0.341** of T; at resolution 16 (N = 251) it fills
**0.298**. So a raw `O_top ≤ 0.75` GO threshold from §6 conflates "the region is
empty" with "we sampled 89 specimens". The §6 rule must be read as the
**null-calibrated excess**, exactly as §4 already says — and the code now makes
that the only path to a verdict.

**2. The statistic saturates when occurrences outnumber cells.**
This is a new finding, and it bit the validation: at resolution 6 the feasible
set is only **~35 cells**, but the frozen n is 59–89, so n/N = 1.7–2.5. Every
cell gets hit, O_top pins at 1.0 regardless of truth, and the gap collapses
toward 0 — i.e. the estimator reports "no gap" *because it cannot see one*. Half
of my 12 cases per landscape were uninformative for this reason. `estimability()`
now flags these as `insufficient` with the reason, and **an unestimable case is
never counted as a detection or a non-detection**. Frozen thresholds: n/N > 1.0
structural saturation; n/N > 0.5 under-resolved; |T| < 10 cells.

Concretely this constrains the frozen design: **resolution 6 is unusable at the
primary n = 89**, and resolution 8 is unusable at n = 59 and above. The
resolution sweep in §3 should therefore be reported as 12 and 16 only, with 6
and 8 marked `insufficient` rather than shown as null results.

## What this does NOT establish

- **Nothing about ammonites.** No real occurrence table was read into the
  decision. The synthetic landscapes use a placeholder feasible-region notch and
  placeholder proxy coefficients purely to exercise the machinery.
- **The T rule here is a stand-in, not the frozen J1/J2 equations.** The frozen
  design requires Hebdon et al. 2022 J1/J2 with parameter ranges fixed before
  occupancy is seen (§3). I implemented the *machinery* (top-decile on two
  objectives, minimised and maximised, with a union) and deliberately kept the
  proxy coefficients in an explicit `ProxyParams` dataclass so the real
  equations drop in without touching the estimator. **No proxy number in this
  lane is a performance result**, and none may be quoted as one.
- **Bootstrap over proxy uncertainty is scaffolded, not exercised.** §3 asks for
  a bootstrap over parameter uncertainty; `ProxyParams` is ready for it but the
  synthetic validation does not need it, and I did not want to imply a sweep I
  had not run.
- **Genus-vs-specimen occupancy units, hierarchical occupancy with effort
  covariates, and per-slice rarefaction** from §4 are not implemented. Those need
  real occurrence data to be meaningful, and inventing synthetic effort
  covariates would be theatre.

## Reproduce

```bash
export UV_CACHE_DIR=$PWD/.uv-cache MPLCONFIGDIR=$PWD/.uv-cache/mpl
uv run --isolated --no-project --with numpy python scripts/w1_occupancy.py --selftest
uv run --isolated --no-project --with numpy --with matplotlib python scripts/w1_occupancy.py
```

Writes `results/w1_synthetic/{w1_synthetic_report.json, w1_truth_table.csv,
w1_synthetic_validation.png}`. `--selftest` runs 20 assertions on the primitives
(grid closure, hull in/out, normalisation, top-decile direction, truth recovery,
rarefaction monotonicity) and exits nonzero on failure; the full run calls it
first and aborts if it fails.

## Handoff

The estimator is ready to receive the frozen J1/J2 proxies. What is still
missing before W1 can run on data is unchanged and external to this lane:
**G0-data fails** (2 estimable slices, not 3 — `notes/g0_data.md`), and W1
remains blocked. This lane makes the failure mode of *running too early* explicit
rather than silent, which is the most useful thing code can do at this stage.

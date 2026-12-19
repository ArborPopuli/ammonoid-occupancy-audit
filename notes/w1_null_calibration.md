# W1 null calibration — the frozen O_top gate is not usable as an absolute number

Date: 2026-12-17. Script: `scripts/w1_null_calibration.py`.
Output: `data/g0/w1_null_calibration.json`. Amendment item (d):
*"W1 core occupancy code validated on synthetic null data (no real occupancy
inspected before the T rule is frozen)"*. **No real occupancy was read.**

This is a **measurement of the gate**, not a change to it. GO=0.75 / CONDITIONAL /
NO-GO=0.90 are untouched; the question asked is what a dataset containing **no
performance signal at all** produces under those thresholds.

## Method

The null hypothesis is "morphology is unrelated to performance". Then occurrences
scatter uniformly over the `M` feasible cells, and the occupied fraction of any
fixed region of `|T|` cells (the top decile) has a closed form — each of `n`
independent points misses a given cell with probability `(1 − 1/M)^n`:

$$E[O_{top}] = 1 - \left(1 - \tfrac{1}{M}\right)^{n}$$

independent of *which* cells `T` contains. The Monte Carlo draws `n` cells with
replacement, keeps the **distinct** set, and counts how many fall in `T`
(`sims=8000`, seed 20261217). Because `T`'s identity cannot matter by
exchangeability, this is a hard calibration rather than one arbitrary layout.

**The harness checks itself before reporting.** Section [1] compares Monte Carlo
against the closed form and exits non-zero on disagreement > 0.01. It caught two
real bugs, both mine, both fixed:

1. Summing one hit per *occurrence* instead of counting distinct *cells* — at
   M=36, n=89 it reported 2.48, i.e. a fraction above 1.
2. A "pigeonhole saturation" shortcut returning 1.0 when n > M — wrong because
   the draws are **with replacement**, so a cell is still missed with probability
   `(1−1/M)^n` (= 0.082 at M=36, n=89). Removed; the closed form is correct for
   n > M as written.

Post-fix agreement: max |analytic − MC| = **0.0021** (tol 0.01) → PASS.

## Result 1 — grid resolution alone flips the verdict (n=89, InDoRES Upper Toarcian)

| cells/edge | M cells | \|T\| | null O_top | 95% interval | verdict on pure noise |
|---:|---:|---:|---:|---|---|
| 4 | 16 | 2 | **0.997** | [0.918, 1.075] | **NO-GO** |
| 6 | 36 | 4 | **0.919** | [0.650, 1.187] | **NO-GO** |
| 8 | 64 | 6 | 0.754 | [0.409, 1.099] | CONDITIONAL |
| 10 | 100 | 10 | 0.591 | [0.286, 0.896] | **GO** |
| **12** | **144** | **14** | **0.462** | [0.201, 0.723] | **GO** |
| 16 | 256 | 26 | 0.294 | [0.119, 0.469] | **GO** |

Null `O_top` spans **0.294 → 0.997** across resolutions. The *same* zero-signal
data set is a decisive NO-GO at 36 cells and a decisive GO at 144. Since the
design itself cites "~144 cells (12 cells/edge)" without fixing it as a frozen
constant, this is an unforced degree of freedom in a gate whose thresholds are
absolute.

## Result 2 — at the design's own 144 cells, noise passes GO almost always

| n | null O_top | P(pure noise ⇒ GO) |
|---:|---:|---:|
| 31 | 0.194 | **1.000** |
| 32 | 0.200 | **1.000** |
| 46 | 0.274 | **1.000** |
| 59 | 0.337 | **1.000** |
| 89 | 0.462 | **0.988** |
| 96 | 0.488 | **0.980** |

At every slice size actually available in this project (31, 32, 42, 46, 50, 59,
89, 96), a dataset with **no relationship between morphology and performance**
produces `O_top` far below 0.75 and therefore **passes GO** 98–100% of the time.

**So the GO verdict, as currently specified, is the default outcome of chance.**
A GO result on real data would carry essentially zero evidential weight; the
test has no power against its own null because `n` (~10²) is comparable to the
cell count (~10²), and the expected occupied fraction is driven by `n/M`, not by
selection.

## Consequence — what W1 must report instead

`O_top` must be reported as an **excess over the null at a fixed, pre-registered
resolution**, and the gate must be rewritten in those units before any real data
is touched. Concretely (proposal, not yet frozen — it needs a dated amendment and
@cobalt's sign-off since L2 owns the gate):

- Fix the grid to one resolution **in writing** before running (144 cells is the
  design's own number; it should be a constant, not "~").
- Report `O_top` and `O_null` side by side, plus the calibrated quantity
  `excess = O_top − O_null`, with the null interval from this harness.
- Rewrite the thresholds against the *excess* or against a p-value
  `P(O_top ≥ observed | null)`, e.g. GO iff `excess ≤ −0.15` **and** the one-sided
  p is below a frozen α. Under the null at 144 cells, `O_top=0.462`; a "gap"
  claim requires observed occupancy *below* that band, not below 0.75.
- Report the multiverse over resolutions for the same data, per the L3 safeguard
  that forbids reporting only the favourable grid.

**This is the B3 patch made concrete.** L3 said the thresholds were "not
comparable across grid resolutions" and that `O_top` "is biased downward by
sampling alone"; those were qualitative warnings. They are now quantified, and
the downward bias is much larger than the gate's whole dynamic range
(0.75→0.90 is 0.15; the null spans 0.70).

## Limits of this note

- The null is **uniform over feasible cells**. Real occurrences are clumped by
  phylogeny and facies, which typically *increases* variance beyond the binomial
  intervals given here; the "noise passes GO" conclusion is therefore a lower
  bound on the problem, not a worst case.
- It assumes cells are exchangeable and ignores imperfect detection, which a
  hierarchical occupancy model would add. That refinement changes the interval
  width, not the sign of the bias.
- Nothing here validates the performance proxies (J1/J2) or F1/F2; those remain
  separate blocking items.

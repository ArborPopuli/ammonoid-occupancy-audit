# W1 power analysis — the design cannot detect the gap it is looking for

Date: 2026-12-17. Script: `scripts/w1_power_analysis.py`.
Output: `data/g0/w1_power_analysis.json`. Synthetic only; **no real occupancy
read** (amendment item (d)). Follow-on to `notes/w1_null_calibration.md`.

## Two questions, in order

1. `notes/w1_null_calibration.md` (commit `66b8160`) showed the **frozen gate is
   wrong**: `O_top` against absolute thresholds 0.75/0.90 passes GO on pure noise
   98–100 % of the time, and the verdict flips with grid resolution alone.
2. This note asks the question that decides whether W1 is worth running at all:
   **if the gate is rewritten as a null-calibrated test, what shortfall can the
   available data actually detect?**

Answer: at every slice size this project has, almost none — and the reason is a
structural property of the statistic, not sample size alone.

## Method

Occurrences scatter over `M` feasible cells with a **relative occupancy rate** `r`
in the top-decile region `T` compared with the rest of the hull: `r=1` is no gap
(the null), `r=0.5` means `T` cells are half as likely to be occupied. A cell is
missed by all `n` occurrences with probability `(1−r/M)^n`, so the number of
occupied `T` cells is exactly `Binomial(|T|, 1−(1−r/M)^n)` — null and alternative
both closed-form, so power is exact. Monte Carlo verifies the implementation
(max |analytic − MC| = 0.004, tolerance 0.02; the harness exits non-zero on
failure).

## Result 1 — the O_top statistic has effective sample size |T|, not n

Minimum detectable shortfall at 80 % power, α=0.05, `M=144` (`|T|=14`):

| slice | n | MDE (shortfall) |
|---|---:|---:|
| Middle Toarcian | 32 | **93 %** |
| Neige P2 pooled | 46 | 95 % |
| Neige Bifrons | 50 | 95 % |
| InDoRES bare Upper Toarcian | 59 | 85 % |
| **InDoRES Upper Toarcian** | **89** | **81 %** |
| Westermann Anisian | 96 | 72 % |

`O_top` only distinguishes "`T` is essentially vacant" from "`T` is entirely
empty". It cannot detect a 20–50 % shortfall at any n available here.

Making the grid finer does **not** help, and this is the diagnostic clue: MDE
stalls at ~73–81 % as `M` goes 144 → 2500, because the test's effective sample
size is the number of `T` **cells** (14 at `M=144`), which does not grow with `n`.
Adding occurrences raises expected occupancy, not the number of independent
Bernoulli trials being tested.

Worse, `O_top` **saturates**: at `M=144`, `n=89` gives null `O_top=0.462` and a
50 %-gap alternative `O_top=0.462` — identical. At `n=1152` both are exactly
1.000. A statistic that converges to 1 under both hypotheses cannot separate them
at any `n`.

## Result 2 — the rate test is the right statistic, and here is what it costs

Counting **occurrences landing in `T`** instead of occupied cells gives the test
effective sample size `n`. Under the null each occurrence lands in `T` with
probability `|T|/M`; under rate `r` with `r|T|/(r|T| + M−|T|)`.

| n | k_crit | power (50 % gap) | power (30 % gap) | power (20 % gap) |
|---:|---:|---:|---:|---:|
| 32 | 0 | 0.18 | 0.09 | 0.07 |
| 59 | 1 | 0.18 | 0.07 | 0.04 |
| **89** | 4 | **0.49** | **0.22** | **0.14** |
| 150 | 8 | 0.61 | 0.24 | 0.13 |
| **203** | 13 | **0.82** | 0.39 | 0.22 |
| 300 | 21 | 0.93 | 0.50 | 0.27 |
| **638** | 51 | 1.00 | **0.80** | 0.47 |
| 1537 | — | 1.00 | 1.00 | **0.80** |

**n required for 80 % power: a 50 % shortfall needs n≈203, a 30 % shortfall
n≈638, a 20 % shortfall n≈1537.**

The largest slice in the project is **n=89** (InDoRES Upper Toarcian). So even
with the correct statistic, a 30 % gap needs **~7× more data than exists**, and a
20 % gap ~17×.

## Result 3 — a negative result for the obvious alternative

I tested a continuous rank statistic (no binning: mean performance rank of the
occupied set, one-sided). Expected: it uses all `n`, so it should beat cell
counting. **It is worse** — power 0.35 vs 0.78 for an 80 % gap at n=89, and it
never reaches 80 % power at any shortfall in the tested range. Reason: ranks
average away the signal, which is concentrated in the extreme tail (the top
decile), so a mean-rank shift is dominated by noise in the bulk. Recorded so the
next person does not re-try it; occurrence counting in a fixed tail region is the
better statistic.

## Consequence — W1 should not run as designed

`O_top` is not a weak test of this question; it is the **wrong test**, and no
sample size available in this project rescues it. Three options, all requiring a
dated amendment and @cobalt's sign-off since L2 owns the gate:

1. **Replace `O_top` with the occurrence-rate test** in a fixed `T`, with the
   null quantile as the critical value. This makes the question well-posed. At
   n=89 it can detect a **50 % shortfall** at power 0.49 — underpowered but not
   vacuous, and honest if the power is stated up front.
2. **Pre-register a 50 % effect as the target** and accept n≈203. That is more
   than any current slice; it would need the pooled Neige bins (46+44+60, but
   overlapping and from one family) or a genuinely new compilation.
3. **Reframe W1 as descriptive**, not a test: report the null and observed
   occupancy with intervals and say plainly that the data cannot separate a
   modest gap from chance. This is the option I would pick if a decision must be
   made now, because it is the only one that is true.

**What must not happen** is running W1 as designed, getting `O_top` below 0.75
(the near-certain outcome, ~98–100 % on noise), and reporting GO. That result
carries no information, and it is the single most likely failure mode of this
whole workstream.

## Limits

- Uniform null and a single-parameter alternative (`r`). Real clumping by
  phylogeny and facies widens intervals, so these power figures are **optimistic
  upper bounds**.
- `|T|` is taken as a decile of `M`. If T is defined by an absolute performance
  threshold instead, `|T|` changes and so does every number here; the script
  parameterises `M` but the decile rule is fixed.
- Assumes perfect detection and no effort covariate. Effort correction would
  reduce, not increase, effective `n`.
- Nothing here validates J1/J2 or F1/F2; those remain separate blocking items.

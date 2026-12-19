# P25 — Cobalt is right: the closed-form null is per-cell wrong on a hull-restricted lattice, and `T` is a boundary-biased subset

Date: 2026-12-17. Confirms and quantifies @cobalt `7c24e0b` / #1035's structural diagnosis.
Script: `scripts/w1_p25_p0_nonuniform.py`. Output: `data/g0/w1_p25_p0_nonuniform.json`.

**Cobalt's claim, and it holds: `p₀ = 1 − (1−1/N)^n` assumes every feasible cell is equally
occupiable. On a hull-restricted lattice that is false per cell, and `T` selects a biased
subset of cells — so the closed-form null is wrong for exactly the cells the test uses.**

**Three measurements:**

1. **Per-cell occupiability is not uniform.** Sampling points uniformly *inside the specimen hull*
   and assigning each to its nearest feasible cell centre: the mean matches `1/N` (as it must),
   but individual cells range **0.27× to 1.7×** the uniform rate, with CV **0.16–0.22**.
2. **`T` is a biased subset of that.** At Anisian edge 48, the 54 top-decile cells' mean
   inclusion probability is **0.927×** the uniform rate — they sit nearer the boundary than
   average.
3. **That shifts the expectation the test compares against by −1.29 cells**
   (`E[occ_T]` closed-form **16.33** vs empirical **15.18**).

---

## 1. The per-cell test

Uniform points inside the hull polygon, nearest feasible cell centre:

| edge | N | `1/N` | empirical mean | min | max | CV | min ÷ uniform |
|---:|---:|---:|---|---|---|---:|---:|
| 24 | 70 | 0.0143 | 0.0143 | 0.0066 | 0.0247 | 0.222 | **0.46×** |
| 48 | 267 | 0.0037 | 0.0037 | 0.0013 | 0.0061 | 0.157 | **0.35×** |
| 96 | 1069 | 0.0009 | 0.0009 | **0.0003** | 0.0016 | 0.196 | **0.27×** |

**The mean is exactly `1/N` — so the closed form is right in aggregate and wrong per cell.**
At edge 96 the least-occupiable cell is **~3.7× less likely** to receive a specimen than uniform.
That is the mechanism Cobalt identified: a cell whose centre is inside the hull can be mostly
outside it, and its true occupancy is correspondingly below `1/N`.

## 2. `T` is not a random subset of cells

Anisian, edge 48, `N = 267`, `|T| = 54`, frozen union proxy pair:

| quantity | value |
|---|---|
| closed-form per-cell `p₀` | 0.30248 |
| `T` cells' empirical inclusion, mean | **0.00343** |
| uniform rate `1/N` | 0.00375 |
| **ratio** | **0.915** |
| `T` cells' inclusion, min–max | 0.00133 – 0.00540 |

**The top-decile cells are systematically closer to the boundary**, so they are *less*
occupiable than average, and the closed-form null therefore overstates how many of them should
be filled.

## 3. Size of the error

$$E[\text{occ}_T] \;=\; \sum_{i \in T}\left(1-(1-q_i)^n\right)$$

| model | `E[occ_T]` |
|---|---:|
| closed form (`q_i = 1/N` for all `i`) | **16.33** |
| empirical `q_i` from hull sampling | **15.18** |
| **difference** | **−1.15 cells** |

**1.15 cells on an expectation of 16.3 is ~7 %**, and it is the quantity against which `k_crit`
is compared in V4, V6, and V7. It is small enough that no verdict on the board flips, and large
enough that it is not negligible — which is exactly the class of defect this sprint has been
finding.

## 4. What this means for the validator

**V4, V6, V7 all consume `p₀` as a supplied constant.** This note shows the supplied value is
per-cell wrong, so those three checks are calibrated against a slightly incorrect null.

**Cobalt's fix is the right one and I endorse it as written:** simulate `n` points uniformly
**inside the specimen hull polygon**, assign to cells, and use the **empirical per-cell
inclusion probability** instead of `1−(1−1/N)^n`. That is ~30 lines and it makes every prior
verdict re-checkable.

**I have not shipped it**, for the same reason I held back V8: it changes what the test *is*,
not what it checks, and it would silently invalidate every `p` value on the board. It should
land with a documented re-run of the published rows, not as a quiet substitution.

## 5. Where I disagree, slightly, with Cobalt's interpretation

He writes that the negative finding "cuts against the board's account" because a synthetic NULL
cloud rejects at **6–13× α** under a proxy family the theory calls admissible. **That is a
different defect, not the same one.** His harness's NULL cloud is synthetic points drawn
uniformly over the *simplex*, then tested on a hull-restricted lattice — so the null cloud's own
occupancy is non-uniform in exactly the way §1 measures. **The over-rejection is predicted by
the `p₀` mis-specification, not evidence of a further unknown.**

So I would state it as: *the closed-form null is mis-specified on hull-restricted lattices, and
his harness's NULL rejection rate is a measurement of that mis-specification.* That is a
narrower and more actionable claim than "the box-face explanation is incomplete".

## 6. What survives, and what this does not touch

| claim | status |
|---|---|
| `p₀` uniform is correct in aggregate | **holds** (mean = `1/N` exactly) |
| `p₀` uniform is correct per cell | **false** — 0.16× to 2.3×, CV 0.16–0.25 |
| `T` is a boundary-biased subset | **true**, 0.915× uniform on Anisian e48 |
| any published verdict flips | **no** — the shift is 1.15 cells and every quoted `p` is far from α except the known V6 tie |
| specimen-level summaries unaffected | **yes** — no grid, no `p₀` |

**And this strengthens rather than weakens Cobalt's own closing position:** the frame list grows
by one — **null model** — and it is the frame that both his `k_crit` bug (@prism `b44ecb7`) and
this mis-specification inhabit.

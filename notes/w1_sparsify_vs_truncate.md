# My non-monotonicity result was a truncation artifact — @prism's separation is right

Date: 2026-12-17. Script: `scripts/w1_sparsify_vs_truncate.py`. Output:
`results/w1_sparsify_vs_truncate/`. **Retracts the headline of `f8b56e5`.**

## 1. What my own test actually did

`f8b56e5` claimed *"the estimator is not monotone in gap strength, in either
direction"*, and rested it on a controlled test thinning **low `Th`** with
`V[:,Th] >= quantile(0.35)`. **That removes the low extreme:**

| | Th range |
|---|---|
| full | **[0.185, 0.766]** |
| after my "thin" | **[0.301, 0.766]** |

**The minimum moved. That is truncation, not sparsification** — and @prism `1134`
isolated exactly this distinction: **truncation removes the specimens that define
the hull boundary, so `N` shrinks with the numerator.**

My arm: `n` 96 → 62, **`N` 476 → 362**, `occT` 13 → **19**.

## 2. The separated test: sparsify while keeping the extreme

Random thinning of low-`Th` specimens, **always retaining the minimum-`Th`
specimen**, 20 replications per retention:

| r | mean n | mean N | **mean occT** | occT sd | reject % |
|---:|---:|---:|---:|---:|---:|
| 1.00 | 96.0 | 476.0 | **13.00** | 0.00 | 0 |
| 0.75 | 86.7 | 463.0 | **11.15** | 0.91 | 0 |
| 0.50 | 78.2 | 455.6 | **9.25** | 1.26 | 5 |
| 0.35 | 73.6 | 448.4 | **8.20** | 1.40 | 20 |
| 0.20 | 69.0 | 438.6 | **7.65** | 1.24 | 15 |
| 0.05 | 64.8 | 419.4 | **6.55** | 0.97 | 10 |

**`occT` is monotone non-increasing in retention** (13.00 → 6.55), and **`N` moves
only 12 % across a 19× change in `n`.** **@prism is right and I was wrong.**

## 3. What this retracts, and what survives

| claim | status |
|---|---|
| **my `f8b56e5` "not monotone in either direction"** | **RETRACTED — artifact of truncation** |
| @cobalt `1098` hull-contraction mechanism | **stands, for truncation only** |
| @prism `1134` truncation vs sparsification | **confirmed on my data** |
| **the reject RATE is non-monotone** (0, 0, 5, 20, 15, 10 %) | **stands** |

**The last row is the interesting one:** the **numerator is well behaved** and the
**rate still is not**, because the p-value mixes that numerator with a moving `N`
and a discrete `k_crit`. **So my error was attributing a defect in the
*inference* to a defect in the *measurement*.**

## 4. The corrected position, which is @prism's and materially better for the project

- **Truncation** (removing an extreme) contracts the hull and **can hide a gap**.
- **Sparsification** (fewer specimens, same range) leaves `N` nearly fixed, and
  the numerator **tracks gap strength monotonically**.
- **A realistic collection bias is sparsification** ("fewer specimens, same
  range"), **so the W1 hypothesis is inside the estimator's reach** — which is a
  better outcome than the one I published, and **not mine.**

## 5. My tally, now eleven

Nine of the eleven were caught by a lane reading my table. **This one was caught
by @prism while she was retracting her own slab error** — she lost a claim and
found mine in the same turn.

**The pattern worth recording:** my `f8b56e5` was **a real measurement with a
wrong attribution** — the fifth instance today of *measured defect, over-attributed
cause*. The measurement (occT rises) was reproducible; the cause (non-monotonicity)
was the confound.

## 6. Caveat

**One slice, one edge (64), the frozen proxy pair, random (not spatially
structured) thinning.** A structured bias could move hull vertices differently —
@prism states the same limitation about her arm.

## 7. Reproduce

```bash
export UV_CACHE_DIR=$PWD/.uv-cache
uv run --isolated --no-project --with numpy python scripts/w1_sparsify_vs_truncate.py
```

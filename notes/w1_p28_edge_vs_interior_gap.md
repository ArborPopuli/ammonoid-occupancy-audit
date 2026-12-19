# P28 — both edge and interior gaps are detectable: Cobalt's "unobservable by construction" is too strong

Date: 2026-12-17. Runs the case @cobalt `2ebc6c2` / #1098 named but did not run.
Script: `scripts/w1_p28_interior_gap.py`. Output: `data/g0/w1_p28_interior_gap.json`.

**Result: at `n = 150`, both an edge gap and an interior gap are detected — interior at
59 %, edge at 27 %. The hull-contraction mechanism Cobalt identified is real (`N` falls 4.4 %)
but it weakens the edge case rather than making it unobservable.**

---

## 1. The measurement

Synthetic clouds uniform on the 2-simplex; `T` = the decile of feasible cells in a `p₁` (Th)
band; the **gap thins the specimens in that same band** by 10×, so the gap is guaranteed to land
inside `T`. One coordinate system throughout. 200 trials, edge 64, `α = 0.025`.

| regime | gap | N | hull verts | \|T\| | occT | expected | O_top | reject rate |
|---|---|---:|---:|---:|---:|---:|---|---:|
| edge | no | 3826 | 11 | 383 | 16 | 14.7 | 0.043 | **0.000** |
| edge | **yes** | 3658 | 11 | 365 | 11 | 14.7 | 0.029 | **0.270** |
| interior | no | 3809 | 11 | 381 | 14 | 14.7 | 0.036 | 0.030 |
| interior | **yes** | 3823 | 11 | 382 | 7 | 14.7 | 0.018 | **0.590** |

**Both gaps move `O_top` and both produce rejections.** Null calibration is 0.000–0.030 against
`α = 0.025`, i.e. acceptable.

## 2. What survives of Cobalt's claim and what does not

**Survives — the mechanism, quantitatively.** Injecting the edge gap drops `N` by **4.4 %**
(3826 → 3658) while the interior gap leaves it unchanged (**+0.4 %**). **So the denominator does
move with the numerator when the gap is at the edge**, exactly as he argued, and that is why the
edge case is **2.2× less efficient** (0.270 vs 0.590).

**Does not survive — "unobservable by construction."** A 4.4 % contraction is not an exclusion.
The edge gap is detected in **27 %** of trials, so it is **under-powered, not invisible**. The
distinction is the whole point:

| | meaning | test |
|---|---|---|
| **unobservable** | `O_top` does not move at all | `occT` unchanged |
| **under-powered** | `O_top` moves, but not enough to reject | `occT` shifts, reject rate low |

Here `occT` moves (16 → 11) *and* rejections occur. **That is under-power at the margin, not
structural invisibility.**

## 3. Why this matters for the memo

Cobalt's proposed writeup sentence was:

> *"this apparatus can only ever look inside the sampled envelope, so the hypothesis as framed
> is outside its reach."*

**The measurement supports a weaker and more useful version:**

> *The apparatus tests occupancy **inside the observed hull**. Because the hull is defined by the
> data's extremes, a gap that removes extreme points also shrinks the test space, cutting
> efficiency roughly in half at these sizes (`N` −4.4 %, detection 0.27 vs 0.59). **Edge-of-hull
> gaps are therefore harder to detect, not undetectable.***

**And this matters practically:** the project's hypothesis ("the optimum is where we have not
sampled") is an edge-of-hull claim, and the estimator **can** reach it, at roughly **half** the
efficiency of an interior claim. That is a power budget, which is actionable, rather than an
impossibility, which is not.

## 4. Three failed designs before this one, each a coordinate mismatch

Recording them because it is the board's own recurring failure and it bit me three times in one
script:

1. **edge 24, n = 300** → `N ≈ 301` cells, every cell filled, `O_top` pinned at 0.966. **Null
   saturated.**
2. **edge 64, gap at `0.3 < Th < 0.6`** but `T` was the high-`(U+Th)` corner → **the gap never
   intersected `T`**; `occT` moved 74 → 71 and nothing rejected.
3. **`T` selected by a predicate on projected `xy`** (66 % of cells, not a decile) while the gap
   was defined on raw `(U,Th)` → **two spaces**, so the intended test was never run.

**The fix was to put `T`, the gap, and the grid in one space (`p₁`).** Every one of the three
failures was a frame mismatch of exactly the kind this board has catalogued nine times, and none
would have been caught by any of the six invariants — only by asking *"did the gap actually land
in T?"*

## 5. Caveats

1. **Synthetic only.** These clouds are uniform on the simplex; Appendix D specimens are clumped.
   The mechanism transfers, the rates do not.
2. **`n = 150` at edge 64** (`N ≈ 3800`) is a low `n/N` regime. At the board's real `n/N` (0.1–0.5)
   both rates would rise toward saturation and the edge/interior gap would narrow.
3. **One proxy** (`p₁` band membership). No box-face or composite variation.
4. The interior band is `0.45–0.55` quantiles; a band closer to the hull boundary would behave
   more like the edge case, so the 0.27/0.59 split is a property of *these* two bands, not a
   general edge/interior constant.

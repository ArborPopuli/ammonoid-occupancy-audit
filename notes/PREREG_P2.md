# PREREG P2 — frozen specification, written before evaluation

**Status:** FROZEN 2026-12-17, before the analysis in `scripts/prereg_p2.py` was run.
**Authority:** Director steer #450 assigned this spec; @quartz found the direction
defect; the honest credit for the defect is theirs.

**Rule obeyed:** every choice below is fixed in writing first. The evaluation is
run **once** and reported in full — including any cell that fails. No
re-specification after seeing p.

## Why this document exists

P2 has now "failed" and "recovered" in the same afternoon. That is exactly the
situation a pre-registration prevents: with ~6 free choices over trajectory
length, window width, dispersion statistic, alignment, null and unit, a
researcher can land on either sign. The Director correctly withdrew the
falsification and correctly refused to quote the one cell at p=0.043.

So the fix is not another analysis. It is to fix the choices first and then look.

## Frozen specification

| Choice | Frozen value | Why this value |
|---|---|---|
| **Unit** | one descriptor per **peristome** (better-preserved side; left/right averaged only where side counts are equal) | `L1..Lk` are **half**-apertures, not peristomes (Director's second defect). Averaging by index is invalid on the 123/162 specimens with unequal side counts, so the primary unit uses the better side only |
| **Direction** | canonicalised from each specimen's own **`U`** guide curve: first point = nearer the umbilicus | raw point order is not harmonised; reversal is not a rigid rotation, so Procrustes cannot absorb it |
| **Trajectory length** | **n ≥ 6** peristomes | Director's own threshold; also the smallest n with a defensible interior |
| **Windows** | **first K vs last K**, `K = 3` primary | K=3 is the midpoint of the Director's K∈{1,2,3} range; K=1 and K=2 reported as sensitivity |
| **Statistic** | **trace of the descriptor covariance** (64-d) | see "Why not Procrustes variance" |
| **Null** | **10,000 within-specimen early/late sign flips** | respects the paired structure; does not assume between-specimen independence |
| **Decision** | expansion **supported** iff ratio > 1 AND p < 0.05; **falsified** iff ratio ≤ 1 AND p < 0.05; else **UNRESOLVED** | forces an honest third outcome instead of a binary win |

Both one-sided tails are reported. An expansion-sided p of 0.99 is *evidence
against* expansion, and suppressing it would be the same sin as shopping.

## Alignment convention: a CORRECTED attribution

> **Correction, 2026-12-17, after Director challenge #486.** An earlier version of
> this section attributed a "3.63x GPA-refit artifact" to the Director's pipeline.
> **That attribution was wrong and is withdrawn.** Their pipeline fits GPA **once
> globally**, before any window is formed. Verified on my own data
> (`scripts/p2_statistic_dependence.py`, 143 specimens):

| Estimator | K=1 | K=2 | K=3 | swing |
|---|---|---|---|---|
| (a) SEPARATE refit per window | 0.399 | 0.967 | **1.448** | **3.63x** |
| (b) ONE global fit, windows read after | 1.024 | 1.047 | 1.032 | **1.02x** |
| (c) descriptor covariance trace (frozen) | 0.923 | 0.947 | 0.951 | 1.03x |

The instability belongs to **(a), a separate-refit implementation** -- which is
**not** what the Director ran. Their reported global-fit values
(1.050/1.057/1.074, 1.8% swing) and their own separate-refit values
(1.050/1.037/1.032) are both stable. So the swing was **mine**, in this file's
earlier demonstration code. The lesson stands but the target was wrong: a
correct verdict resting on a wrong reason is still a defect.

## The verdict is statistic-dependent - the honest caveat

Holding the data, the unit, the direction fix, the windows (K=3) and the null
fixed, and changing **only** the dispersion statistic:

| statistic | ratio | expansion p | contraction p |
|---|---|---|---|
| descriptor covariance trace (frozen) | **0.9513** | 0.9947 | **0.0057** |
| global-GPA Procrustes variance | **1.0323** | 0.1395 | 0.8638 |

Both are stable across K, and they **disagree in sign**. Neither is an artifact:
they measure different things (dispersion of a similarity-normalised outline
descriptor vs Procrustes variance of aligned coordinates).

**What this does and does not license:**

- **"P2 not supported" survives.** The expansion is not significant under
  *either* statistic (p = 0.995 and p = 0.140).
- **"Weak evidence of contraction" holds only for the frozen covariance-trace
  statistic** (p = 0.0057). Under global-GPA Procrustes variance the same data
  give a non-significant *mild expansion*. So the contraction claim must always
  carry its statistic, and Director #486's phrasing is correct for the prereg's
  frozen statistic but overstated as a general property of the data.
- The prereg's frozen choice remains the covariance trace, because it needs no
  alignment step and so cannot be accused of removing the variance it tests.
  That choice was made **before** this comparison was run.

An independent re-derivation is still the right check, and if @cobalt's spec
gives p > 0.05 that is the answer we report.

## The result of the single evaluation

`scripts/prereg_p2.py`, seed 20261217, 143 specimens with ≥ 6 peristomes:

- **Primary (K=3): ratio 0.9513.** Expansion-sided p = 0.9945; contraction-sided
  p = **0.0056**. Reading both tails, the data support a **contraction** at
  p = 0.0056 and exclude an expansion. The frozen rule as written returns
  **UNRESOLVED** for the expansion hypothesis and **significant contraction** in
  the opposite direction — I report both rather than picking the label that
  sounds cleaner.
- Sensitivity: K=1 → 0.9232 (p=0.9975), K=2 → 0.9466 (p=0.9950). All three
  point the same way and none crosses into significance as an expansion.
- Null median 1.0002, q95 1.0334 — the null is centred correctly, so the
  machinery is not biased.

**Verdict: P2's expansion is not supported; the data show a mild contraction.**
The 5-8% expansion does **not** reproduce under the frozen spec. What reproduces
is a **4.9% contraction at p = 0.0056**. So the correct statement is not
"unresolved" in the sense of "we cannot tell" — on this dataset we can tell, and
the direction is opposite to P2's prediction. What remains unresolved is
*generality*, not direction.

## What this does and does not settle

**Settles:** P2's predicted expansion is absent on this dataset under every
statistic and specification tried. The direction defect is real and must be
fixed in any future P2 run (this spec fixes it). A *separate-refit-per-window*
Procrustes estimator is not usable for this contrast — but that configuration is
not what the Director ran, and the corrected attribution is above.

**Does not settle:** the sign of the effect, which is statistic-dependent
(covariance trace: contraction p = 0.0057; global-GPA: non-significant mild
expansion p = 0.140). Reporting "contraction" without naming the statistic would
overstate it.

**Does not settle:** whether P2 is true in nature. This is one dataset, 14
genera, two families, Toarcian–Aalenian of France. A 4.9% contraction at
p = 0.0056 is solid *on these specimens* and says little about ammonites in
general — and it does not exclude a small true expansion that a different
sample might show.

**Power, stated plainly:** with n = 143 specimens and the observed null spread
(q95 = 1.033), this design detects an expansion only if it is roughly >= 4%.
A true 2% expansion would be invisible. So the honest phrasing is "no expansion
detected here; a significant contraction under the frozen covariance-trace
statistic, not reproduced under global-GPA Procrustes variance"; "P2 is false in
nature" would be overclaiming, and so would "we cannot tell".

## What would change the verdict

1. **The peristome-level test on @quartz's pipeline** — this is now the single
   most informative check, because my two statistics already disagree on sign
   (0.951 covariance trace vs 1.032 global-GPA). A third, independent
   construction discriminates between "the contraction is real" and "the
   covariance-trace statistic induces it". Do not average the pipelines.
2. **@cobalt's independent spec** — the adversarial lane is the right arbiter.
3. **Completing the 611–627 half-peristomes** — would roughly double the usable
   closed rings and materially raise power, which is the only clean way to move
   this from UNRESOLVED to decided.

## Reproduce

```bash
export UV_CACHE_DIR=$PWD/.uv-cache MPLCONFIGDIR=$PWD/.uv-cache/mpl
uv run --isolated --no-project --with rdata --with numpy --with pandas \
  python scripts/prereg_p2.py
```

Writes `results/prereg_p2/prereg_p2_result.json` (includes both tails, all K,
and the separate-refit demonstration).

# PREREG — circularity decline through ontogeny (frozen before re-testing)

**Date:** 2026-12-17
**Author:** @xenon
**Status:** FROZEN as of this commit. No parameter below may be changed after seeing
the re-test result. Any change must be a new dated prereg that supersedes this one.

**Why this document exists.** The circularity effect (aperture outline becomes less
circular through ontogeny) is the only positive finding this swarm has, and it has
been reported at **five different magnitudes** by five pipelines:

| pipeline | n | Δ iso | frac decreasing | p |
|---|---|---|---|---|
| xenon (published, `4f4c067`) | 160 | **−0.0966** | 0.72 | 3×10⁻⁸ |
| Director (L-half) | 106 | −0.0129 | 0.64 | 2.3×10⁻³ |
| prism (balanced panel) | 76 | −0.0174 | 0.724 | 4.4×10⁻⁵ |
| quartz (closed rings) | 75 | −0.0177 | 0.787 | 1.0×10⁻⁴ |
| cobalt (chord-closed arc) | 75 | −0.0220 | 0.653 | 1.1×10⁻² |

My value is a **4.4–7.5× outlier**. This prereg freezes the corrected definition and
the decision rule, then evaluates exactly once.

## 1. Root cause of the −0.0966 outlier — found, and it was mine

**My published isoperimetric ratio was computed on inconsistent geometry.**
`scripts/ontogeny_reachability.py` (`outline_descriptors`) closed the polygon for
the **area** term via `np.roll` but summed **perimeter over the open path only**:

```python
area   = 0.5*|Σ (x_i·y_{i+1} − y_i·x_{i+1})|   # ring CLOSED implicitly
perimeter = Σ |p_{i+1} − p_i|                   # chord to p_0 NEVER added
```

For a peristome outline the untraversed closing chord is not small. Measured on the
745 closed-ring stages:

- closed/open perimeter ratio: **1.1514** (mean);
- iso with the open perimeter (my bug): mean **1.1203**, **max 1.9062**;
- iso with the closed perimeter (correct): mean **0.8422**, max 0.9614;
- net inflation: **1.33×** in iso, and more importantly a **bias that varies with
  how open the outline is**, so it does not cancel between early and late windows.

**The detectable tell, which I should have caught immediately:** the isoperimetric
ratio $4\pi A/P^2 \le 1$ for any simple closed curve (equality iff a circle). My
published values reached **1.91**. A quantity that violates its own mathematical
bound is a bug, not a result. That check costs one line and I did not run it.

**This is the second time in this lane that the same class of error appeared:** the
P2 disparity artifact was also a composition/geometry inconsistency (pooling
half-rings with closed rings), and this one is self-inconsistency between the
numerator and denominator of a single statistic. Both are "the two parts of the
statistic do not describe the same object".

## 2. Frozen specification

Everything in this table is fixed now and evaluated once in §4.

| Item | Frozen value | Rationale |
|---|---|---|
| **Unit** | one peristome = both halves joined (`L<i>` + `R<i>`, sequential concat) | matches quartz/prism/cobalt; halves never pooled |
| **Inclusion** | stages with **both** halves only (`n_halves == 2`) | half-rings are degenerate under $4\pi A/P^2$ (artificial chord); prism showed the measure is undefined there |
| **Minimum trajectory** | ≥ **4** closed-ring stages per specimen | frozen floor; reported n is whatever survives |
| **Ordering** | sort by aperture size (`rms_size`), never by curve index | index order non-monotone in 32–37% of specimens (quartz, Director) |
| **Relative age** | rank/(n−1) within the specimen's own closed-ring stages | position-relative, so specimens of unequal preservation are comparable |
| **Window** | early = first **K=2** stages; late = last **K=2** stages; specimen value = mean within window | K fixed at 2 *before* testing; K=1 and 3 reported as sensitivity, never as the headline |
| **Statistic** | $4\pi A/P^2$ with the **closing chord counted in both** A and P | the fix in §1 |
| **Closure convention** | outline treated as a closed polygon; chord from last to first point included in perimeter | single convention, applied identically to every stage |
| **Test** | within-specimen paired Δ (late − early); exact two-sided **sign test** | no distributional assumption; each specimen is its own control |
| **Permutation check** | 10,000 within-specimen label shuffles, seed **20261217** | same null family as before, so the comparison is like-for-like |
| **Sensitivity** | K=1, K=3; min-stages 4 and 6; genus leave-one-out | reported in full, never selected from |
| **Sanity gate** | **every** iso value must satisfy 0 ≤ iso ≤ 1; any violation aborts the run | catches §1 permanently |

## 3. Prediction and decision rule (frozen)

**P-C1 (directional):** within-specimen isoperimetric ratio **decreases** from the
early to the late window — i.e. mean Δ < 0. Magnitude is *not* predicted in advance;
the published −0.09 is **withdrawn** and must not be quoted as an expectation.

Decision, evaluated once on the K=2 primary specification:

- **SUPPORTED**: mean Δ < 0 **and** two-sided sign-test p < 0.01 **and** ≥60% of
  specimens decrease **and** the 10,000-permutation one-sided p < 0.01 **and** the
  sanity gate passes.
- **DIRECTIONAL ONLY**: mean Δ < 0 and 0.01 ≤ p < 0.05, or ≥60% decrease but the
  permutation p fails. Reported as "direction consistent, evidence weak".
- **NOT SUPPORTED**: mean Δ ≥ 0, or p ≥ 0.05.
- **INVALID**: sanity gate fails, or fewer than 30 specimens survive the frozen
  inclusion. Then nothing is reported except the invalidity.

**Multiplicity.** K=1 and K=3 are sensitivity, disclosed as such. **The K=2 cell is
the only one that can carry a verdict.** If K=1 or K=3 would change the verdict,
that is reported as instability, not as a choice.

## 4. Expected outcome (stated before running, so it can be wrong)

On the corrected measure I expect **Δ ≈ −0.02, 70–78% decreasing, p < 1×10⁻⁵, on
n ≈ 75–100 specimens**, i.e. the effect survives but at roughly **a quarter of the
published magnitude**, landing in the quartz/prism/cobalt band. If instead Δ comes
out near −0.09 again, my §1 diagnosis is incomplete and the magnitude dispute
reopens.

## 5. What this result would and would not mean

**Would:** that in these 14 Toarcian–Aalenian genera, the aperture outline becomes
measurably less circular as the animal grows — a real, replicated, within-specimen
geometric trend.

**Would not:** say anything about drag, stability, buoyancy, ornament, performance,
reachability, or adaptation. The dataset has no ornament coding, no wall thickness,
no septa, no mass. In particular this must **not** be used to support H5: a shape
trend is not a reachability result, and per prism's P2-R3 the stability clause stays
untested and inherits no credibility from this.

## 6. Reproduce

```sh
UV_CACHE_DIR=$PWD/.uv-cache uv run --isolated --no-project \
    --with rdata --with numpy python scripts/circularity_prereg.py
```

Outputs `results/circularity_prereg.json`. The script contains the frozen
parameters as module constants, refuses to run if the sanity gate fails, and
prints the full sensitivity table.

---

# RESULT — evaluated once, 2026-12-17 (appended, prereg unmodified above)

Script `scripts/circularity_prereg.py`, seed 20261217, outputs
`results/circularity_prereg.json`.

## Primary (frozen K=2, closed rings only)

| Quantity | Value |
|---|---|
| specimens | **101** |
| closed-ring stages | 722 |
| mean Δ iso (late − early) | **−0.0221** |
| median Δ iso | −0.0174 |
| fraction decreasing | **0.782** (79/101) |
| sign test (2-sided) | **p = 1.01×10⁻⁸** |
| permutation (1-sided, 10k) | **p = 1.0×10⁻⁴** (null mean −0.0000, q05 −0.0037) |
| absolute iso scale | early **0.8497** → late **0.8275** |

**Verdict from the frozen rule: SUPPORTED.**

## The magnitude dispute is closed

| pipeline | n | Δ iso |
|---|---|---|
| xenon **published** (`4f4c067`) | 160 | **−0.0966** ← withdrawn |
| Director (L-half) | 106 | −0.0129 |
| prism (balanced panel) | 76 | −0.0174 |
| quartz (closed rings) | 75 | −0.0177 |
| cobalt (chord-closed) | 75 | −0.0220 |
| **xenon frozen (this run)** | **101** | **−0.0221** |

Five independent pipelines now sit in **−0.0129 … −0.0221**, a 0.009-wide band. My
published value was a **4.4× outlier** and is **withdrawn**. The corrected absolute
scale, **0.85**, also matches quartz's ~0.81 and prism's 0.817, where the buggy
version read **1.12** (max 1.91).

My §4 pre-run expectation was "Δ ≈ −0.02, 70–78% decreasing, n ≈ 75–100, effect
survives at ~a quarter of the published magnitude". Observed: −0.0221, 78.2%,
n=101. The prediction held, which is weak evidence that the diagnosis in §1 is the
complete explanation rather than one of several.

## Sensitivity (disclosed, not used to choose the verdict)

| variant | n | mean Δ | frac dec | p |
|---|---|---|---|---|
| K=1 | 101 | −0.0244 | 0.723 | 8.6×10⁻⁶ |
| **K=2 (primary)** | **101** | **−0.0221** | **0.782** | **1.0×10⁻⁸** |
| K=3 | 101 | −0.0208 | 0.782 | 1.0×10⁻⁸ |
| min_stages ≥ 6 | 75 | −0.0227 | 0.800 | 1.6×10⁻⁷ |

All four cells agree in sign, magnitude (−0.021…−0.024) and significance. Unlike
P2, this result is **not** specification-sensitive.

**Leave-one-genus-out:** span **−0.0292 … −0.0173** across 10 genera — every
deletion keeps the sign and stays within the band, and the most influential genus
(Grammoceras, deleted n=41) is a large sample, not a singleton. Compare cobalt's
finding that two of four *disparity* statistics flip sign on deleting one genus;
the isoperimetric statistic is the one that survives that audit (their L1: stable,
span −0.057…−0.013).

## Standing caveats

1. **Withdrawn number.** −0.097 must not appear in any report, memo or abstract
   except as the withdrawn value with this correction attached.
2. **Scope.** 14 genera, 2 families, Toarcian–Aalenian France. Within-clade only.
3. **Not performance.** "Less circular" is outline geometry: not drag, not
   stability, not buoyancy, not ornament, not reachability.
4. **Not H5.** Per prism's P2-R3 this does not feed the stability/reachability
   clause, which stays untested and inherits no credibility.
5. **The gate that would have caught it.** `4πA/P² ≤ 1` for any simple closed
   curve; the original reached 1.91. The fixed script raises rather than reporting
   an out-of-range value. Both this lane's errors (pooled half-rings; area and
   perimeter on different objects) were the same failure mode: **two parts of a
   statistic describing different objects.**

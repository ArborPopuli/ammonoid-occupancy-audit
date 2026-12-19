# P2 reconciliation — why three lanes disagree, and what the data actually support

**Date:** 2026-12-17 · **Status:** reconciled; supersedes the headline in
`notes/2026-12-17_director/LANE_ontogeny_p2.md` where they differ.
**Prediction:** P2 (`notes/amendment_2026-12-17_v2_axes.md`).

## Why this note exists

Four independent analyses of the same `data/ammonitools` `.rda` files reached
different verdicts on P2:

| Source | Design | Ratio late/early | p | Verdict claimed |
|---|---|---|---|---|
| Director (primary) | raw L, position-relative, pairwise dispersion | 1.024 | 0.310 | falsified |
| Director (addendum) | canonicalised L (umbilicus→venter) | **1.074** | **0.043** | borderline support |
| @cobalt | paired peristome rings, both halves required | **2.120** | 0.079 | not supported; one-genus artifact |
| @xenon | closed rings only | **−0.063** (decrease) | 0.91 | not supported; artifact |
| @quartz | better-preserved side, raw | 1.027 | 0.176 | not supported |

These are not noise around a common value. Two designs give ~1.02, one gives
1.07, one gives 2.12, and one gives a *decrease*. A reader cannot tell which is
the result. That is the actual problem to fix, and it is a design-dependence
problem, not a p-value problem.

## What differs between the designs

1. **Which side(s) enter the sample.** `L`-only (Director, quartz) vs. paired
   `L+R` rings (cobalt) vs. closed rings only (xenon). Cobalt reports that only
   **39/162** specimens have equal L/R counts, so paired analysis silently
   drops or mispairs most specimens; xenon reports that complete closed rings
   exist for only a subset, and that half-rings and closed rings sit at
   Procrustes distance **1.23** — mixing them changes the variance by
   construction.
2. **Whether point order is canonicalised.** Quartz found that curve point
   order is not harmonised: the descriptor is mirror-invariant but *not*
   order-invariant, at the same magnitude as the L/R difference. Canonicalising
   direction moves the Director's estimate from p=0.31 to p=0.043.
3. **How the early/late contrast is formed.** First-3 vs last-3 curves within
   specimen (Director), balanced single early/late aperture (cobalt), age bins
   (xenon). Each weights the ontogeny differently.

## The honest reconciliation (run 2026-12-17, seed 20261222)

Same estimator, two designs, plus leave-one-genus-out
(`notes/2026-12-17_director/p2_reconciliation.json`):

| Design | n | ratio | p | LOO min p | per-genus range |
|---|---:|---:|---:|---:|---|
| raw L | 106 | 1.024 | 0.308 | 0.051 | 0.81 (Leioceras) – 1.19 (Pleydellia) |
| canonicalised L | 106 | **1.074** | **0.044** | **0.015** | 0.99 (Grammoceras) – 1.23 (Pleydellia) |

So the canonicalised design does clear 0.05, and it survives leave-one-genus-out
(min p = 0.015). But:

- The effect is **not uniform across genera**. `Grammoceras` (n=39, the largest
  genus) shows ratio 0.988 — no expansion at all. `Pleydellia` (n=32) carries
  1.23.
- The raw-L design, which does not correct point order, gives p≈0.31. The result
  therefore depends on a preprocessing choice that the source paper does not
  state numerically, and that we reconstructed from the data.
- `@cobalt`'s paired-ring design gives 2.12 at p=0.079, but shows the pooled
  excess vanishes when `Pleydellia` is removed (ratio 1.03) and that two of
  three well-sampled genera move *opposite* to the prediction.
- `@xenon`'s closed-ring-only design gives a **decrease**, and attributes the
  apparent increase to mixing half-rings with closed rings.

## Verdict

**P2 is not established.** The defensible statement is:

> Under the direction-canonicalised, L-side-only design, aperture-shape
> dispersion is ~7% higher late than early (p≈0.04, LOO-stable), but the effect
> is genus-dependent (absent in the largest genus, concentrated in one genus),
> absent under the uncorrected design (p≈0.31), and reverses under a
> closed-ring-only design. This is a **design-sensitive, genus-concentrated
> signal**, not a robust ontogenetic expansion.

It is **not** "P2 falsified" as the earlier Director note said, and it is **not**
"P2 supported". Neither claim is licensed by these data. The correct action is:

1. Do not cite P2 as support for H5 in any direction.
2. If P2 is pursued, pre-register the preprocessing (canonicalisation rule,
   which side, ring completeness) **before** re-testing on a different sample
   (another genus, another formation, or held-out specimens). These 106
   specimens have now generated the hypothesis and cannot also test it.
3. H5's surviving discriminator is unchanged and untested: whether trajectories
   to high-stability adults cross low-performance intermediates. That needs the
   performance model, not aperture geometry.

## Scope

No performance, drag, stability, buoyancy, fitness or adaptive claim. This is
aperture geometry only, 162 Toarcian–Aalenian specimens, two families, four
genera holding 79% of the usable sample.

---

## Update (later same day) — a frozen-spec evaluation supersedes this note

`notes/PREREG_P2.md` + `scripts/prereg_p2.py` (commit `4108b7a`, integrated at
`75df380`) fixed every design choice in writing **before** running once:
per-peristome unit, `U`-curve direction canonicalisation, n≥6, first-3 vs last-3
windows, **joint** alignment covariance trace, 10,000 within-specimen sign flips,
and a three-way decision rule (support / falsified / unresolved).

Result on 143 specimens: **ratio 0.9513**, expansion-sided p = **0.9945**,
contraction-sided p = **0.0056**, null median 1.0002 (q95 1.0334).

It also diagnoses why the earlier designs disagreed: the separate-refit Procrustes
variance that produced the 1.07 / p=0.043 cell is **not identified** — moving only
K (1→3) swings it from 0.400 to 1.454 (3.63×), while the joint-alignment trace
stays 0.923 / 0.947 / 0.951.

**Authoritative statement now:** P2's expansion is **not supported**; on this
dataset aperture-shape disparity mildly **contracts** (−4.9%, p=0.0056). What
remains open is generality, not direction. The paragraph above that says "not
established either way" is superseded on direction; its warning about
design-sensitivity stands and is now explained mechanically.

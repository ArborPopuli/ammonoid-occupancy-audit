# Dated amendment 2026-12-17 (b) — P2 re-registration after falsification

**Status:** amendment. Changes **only** the development-axis prediction P2 in
`notes/amendment_2026-12-17_v2_axes.md`. Does **not** touch the frozen W1 T rule,
F1/F2 thresholds, GO/CONDITIONAL/NO-GO boundaries, or the G0-data gate.

**Trigger:** P2 was frozen 2026-12-17 *before* testing and has now been tested
three independent ways. It failed all three. A frozen prediction that fails must
be **re-registered in writing**, not quietly dropped — otherwise the next analyst
re-derives it and the record looks like it was never tested.

## What was tested, and what happened

P2 as frozen: *"early peristomes occupy a narrower region of aperture-shape space
than late ones (ontogenetic expansion of aperture shape variance)"*.

| Analysis | n | Statistic | Result | Verdict |
|---|---|---|---|---|
| Director, position-relative (`LANE_ontogeny_p2.md`) | 106 spec | trace late/early | **1.018**, p=0.437 | flat |
| Director, Procrustes-free descriptors | 106 spec | dispersion | **1.023**, p=0.281 | flat |
| @prism, balanced panel (own script `cdffc46`) | 106 spec × 8 | trace late/early | **0.961**, null q95 1.032, p=0.970 | contraction |
| @xenon, closed rings only (`4f4c067`) | 745 rings | disparity change | **-0.063**, p=0.913 | contraction |
| @xenon, pooled all rings | 1372 | disparity change | +0.029, p=1e-4 | rejected — composition |

**No analysis finds the predicted expansion.** The pooled @xenon figure is the
only positive one and it is the one that is confounded (below). Two independent
designs land on *contraction*, one on *flat*: the honest summary is **"flat to
weakly contracting, never expanding"**, and P2's directional claim is falsified.

## The confound that produced the one positive result

Peristomes come in two preservation states: a **closed ring** (both `L_i` and
`R_i` present) or a **half ring** (one side only). These are not exchangeable —
they sit at large Procrustes distance (@xenon: 1.23 on a 0–2 scale), and the
closed-ring share varies systematically:

- **with ontogenetic position** (prism, 1,367 slots): closed fraction
  **0.694 → 0.607 → 0.384** across tertiles of relative ontogeny. This is
  structural, not biological: closed slots are indices `1..min(n_L, n_R)`, so
  the closed share *must* fall late unless pairing is not by index.
- **with stratigraphic age** (@xenon, 19 French age strings): closed fraction
  **0.44 (Toarcien) → 0.64 (Aalénien)**, so age bins also shift composition.

Both gradients mean a *pooled* disparity-vs-position or disparity-vs-age
statistic measures preservation as much as morphology. My own reconciliation
confirms the size of the effect: standardising the closed-ring share to a
constant 0.553 moves the pooled late/early trace ratio from **0.942 to 0.965**,
i.e. composition accounts for **0.023 of a 0.058 move — about 40%**.

**Consequence:** every future disparity-across-ontogeny or disparity-across-age
statistic in this project must be computed **within one preservation state**, or
composition-standardised. Reporting only the pooled number is not acceptable.

## The one signal that does survive (and it is NOT P2's claim)

Aperture **shape complexity** moves in a consistent direction even though shape
*variance* does not. Using the scale-free isoperimetric ratio $4\pi A/P^2$ on
true closed rings (prism, `L_i` + reversed `R_i`, 32 points per half):

| Design | n | Result | Test |
|---|---|---|---|
| Balanced panel (>=6 closed rings, first 6) | 76 spec | **0.8171 -> 0.7930**, -0.0241 | within-specimen, 21/76 increase, sign test **p = 4.4e-05** |
| Within-specimen last-first, all closed rings | 101 spec | median **-0.0296** | 69.3% decrease |
| Half-ring, balanced panel (contrast only) | 106 spec | median -0.0088, 53.8% decreasing | **not interpretable as signal** — see below |

**The half-ring row is a null result and must not be read as support.** The
isoperimetric ratio $4\pi A/P^2$ presumes a **closed** curve; on a half-ring the
polygon is closed by an artificial chord, so the number measures the chord, not
the aperture. Its flatness (median -0.0088, 53.8% decreasing, a coin flip)
confirms the measure is degenerate there rather than confirming the effect. Only
the closed-ring rows carry the claim.

**Late apertures are less circular than early ones** — a directional change in
*shape*, not an expansion of *variance*. @xenon reports -0.0966 / 72% of
specimens on their ring construction; my magnitude is smaller (-0.024 to -0.030)
because of different half-ring resampling and a different early/late rule, but
the **sign and significance reproduce**. I record the discrepancy rather than
pick the favourable number.

**A fragility in this statistic, documented so nobody falls in it:** the
*absolute* per-specimen change is robustly negative (median -0.0174, 72.4%
decreasing, sign test p = 4.4e-05), but the *cross-sectional* quartile
comparison is **not stable** - its sign depends on how relative ontogeny is
defined:

| `t` defined by | quartile means (0 to 3) | late/early ratio |
|---|---|---|
| `k = min(n_L, n_R)` (closed-ring count) | 0.779 / 0.766 / 0.753 / 0.725 | **0.930** |
| `k = max(n_L, n_R)` (all slots) | 0.726 / 0.735 / 0.767 / 0.811 | **1.116** |

The reason is measurable: `corr(k, iso) = +0.427` when `k` is the closed-ring
count, but **-0.063** when `k` is the slot count, so the "late" bin is enriched
in rounder specimens under one definition and not the other. **The between-bin
comparison therefore supports either sign depending on a free choice and must
not be quoted at all.** Only the within-specimen, balanced-panel test is
reportable, and it says: late apertures are less circular.

## Re-registered predictions (effective 2026-12-17, before any new data)

**P2-R1 (replaces P2 clause 1) — aperture-shape disparity.**
Aperture-shape disparity is **flat or contracting** through ontogeny; it does
**not** expand. *Falsified if* a within-specimen, composition-controlled test on
an independent sample gives a late/early disparity ratio > 1 with the null 95%
bound excluded.

**P2-R2 (new) — aperture complexity.**
Per-aperture shape complexity increases through ontogeny: the isoperimetric
ratio $4\pi A/P^2$ on closed rings **decreases** from first to last aperture
within a specimen. *Falsified if* the within-specimen median change is ≥ 0, or
the sign test p > 0.05, on an independent sample. This is a **shape** claim, not
a variance claim, and it replaces the "expansion" route entirely.

**P2-R3 (unchanged from P2 clause 2) — the performance-reachability clause.**
Trajectories to high-stability adult shells cross lower-stability intermediate
states. **Still untested and still untestable on this export:** the AmmoniTools
data carry no U/Th/W per stage, no thickness, no septa, no mass. It requires the
InDoRES mesh route (`G0-geometry`) or the Peterman mass/thickness request. It
must **not** be written as supported, and must not inherit credibility from
P2-R1/P2-R2 having been tested.

## Consequences for H5 (for the prediction-package lane)

H5 must **not** be argued from "ontogenetic expansion of aperture shape". That
route is closed by three independent analyses. The two surviving hooks are:

1. **Complexity, not variance** (P2-R1/P2-R2): a directional late-increase in
   aperture complexity is compatible with a growth-bound story — complexity can
   rise while disparity stays flat — and is what H5 should bound.
2. **Reachability through low-performance states** (P2-R3): the actual H5
   content, still untested, needs the mesh route.

H5 as currently worded in `notes/amendment_2026-12-17_v2_axes.md` §2 should be
re-scoped to bound *within-trajectory complexity and reachability*, not
*between-specimen disparity growth*.

## Data-integrity corrections that ride with this amendment

- **"2,552 aperture curves" is wrong as an aperture count.** 2,552 is the
  all-curve-type total (L 1,039 + R 1,084 + U 267 + V 162). Half-aperture curves
  number **2,123**; the 429 `U`/`V` curves are umbilical and ventral **guide**
  curves, not apertures. Quote "162 specimens, 2,552 digitised curves (2,123
  half-aperture)" or simply "162 specimens". @xenon and the Director both flag
  this and it is confirmed by direct load here.
- **Closed ring count depends on the pairing rule.** By-index pairing gives
  **756** closed rings over **1,367** slots (611 half-only). @xenon's 745 / 1,372
  and 627 half-only differ by a handful — most likely boundary handling of the
  final partial ring. Neither is wrong; **state the rule when quoting the count.**
- **Half-ring data are worth requesting.** 611–627 slots keep only one side.
  Completing them would roughly double usable closed rings, which is the single
  cheapest improvement to every statistic in this lane.

## Reproduce

Reconciliation numbers above come from the committed pipeline:

```bash
export UV_CACHE_DIR=$PWD/.uv-cache MPLCONFIGDIR=$PWD/.uv-cache/mpl
uv run --isolated --no-project --with rdata --with numpy --with pandas \
  python scripts/ontogeny_reachability.py
```

plus the closed-ring isoperimetry and composition-standardisation checks
described here (run against the same `.rda`, seed 20261217). The of-record P2
numbers remain the Director's in `notes/LANE_ontogeny_p2.md`; this amendment
does not overwrite them.

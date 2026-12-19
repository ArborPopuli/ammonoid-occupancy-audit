# Lane (b) — Ontogeny reachability on the local AmmoniTools reference data

> ## ⚠ CORRECTION 2026-12-17 — the −0.0966 isoperimetric magnitude is WITHDRAWN
>
> The figure **−0.0966** in this note was computed with **inconsistent geometry**:
> `outline_descriptors()` closed the polygon for the area term (`np.roll`) but
> summed perimeter over the **open** path, omitting the closing chord. On the 745
> closed-ring stages that inflated the ratio to a mean of 1.12 and a max of 1.91 — but $4\pi A/P^2 \le 1$ for any simple closed curve, so that value was
> impossible and was the tell.
>
> Corrected and **re-tested under a frozen prereg** (`notes/PREREG_circularity.md`,
> `scripts/circularity_prereg.py`): **Δ = −0.0221, n = 101, 78.2% decreasing,
> sign p = 1.0×10⁻⁸, permutation p = 1.0×10⁻⁴**, absolute scale 0.85. That lands in
> the band of all four other pipelines (−0.0129…−0.0221).
>
> **The direction in this note stands; the magnitude does not.** Do not quote
> −0.0966. Everything else here (the P2 reversal, the half-ring artifact, the
> 2,552-vs-2,228 count correction) is unaffected.

**Status:** computed, with one pre-registered prediction **not supported** and one
apparent support shown to be a landmarking artifact. Exploratory; no performance,
drag, stability or fitness claim is made anywhere in this note.

**Lane:** (b) of the 2026-12-17 v2-axes window, per
`notes/amendment_2026-12-17_v2_axes.md` §3 (H5) and §"Predictions" (P2, P4).
Base commit `e9fd2b7`.

**Reproduce:**

```sh
UV_CACHE_DIR=$PWD/.uv-cache uv run --isolated --no-project \
    --with rdata --with numpy --with matplotlib \
    python scripts/ontogeny_reachability.py
UV_CACHE_DIR=$PWD/.uv-cache uv run --isolated --no-project \
    --with rdata --with numpy python scripts/ontogeny_robustness.py
```

Outputs: `results/ontogeny_summary.json`, `results/ontogeny_per_specimen.csv`,
`results/ontogeny_robustness.json`, `results/fig_ontogeny_reachability.png`.
Frozen parameters (seed 20261217, 64-point resampling, 4 age bins, 10,000
permutations, 2,000 bootstrap replicates, minimum 4 stages) are written into
`ontogeny_summary.json` under `frozen_parameters`.

## Headline

**P2's first clause is not supported, and the one number that seemed to support
it is an artifact of incomplete peristome landmarking.** Restricted to peristomes
where both landmarked halves survive (the only stages that are actually closed
rings), cross-specimen aperture-shape disparity **decreases** through ontogeny
(−0.063, p = 0.91) instead of increasing (+0.029, p = 1×10⁻⁴ pooled over all
stages). The pooled result is reproduced by the changing mixing ratio of
half-rings and closed rings alone, which sit at Procrustes distance **1.23**, close
to the maximum of 2.

What *does* hold is a different, robust ontogenetic signal, and it is not the one
P2 predicted: the aperture outline becomes **less circular** through growth
(isoperimetric ratio 4πA/P² falls by 0.097, p = 3×10⁻⁸, 72% of specimens), and it
survives every subset we tried.

## Data integrity: what these files actually contain

The brief describes "162 specimens, 2,552 3D aperture curves". Both specimen
totals reproduce exactly, but the curve total is **not** a count of apertures:

| Quantity | Value |
|---|---|
| Specimens in `data_example_spec_tab.rda` | **162** |
| Specimens in `data_example_data.rda` landmarks | **162** |
| Genera / families | **14** / Hildoceratidae 89, Graphoceratidae 73 |
| Total curves in `example_data` | **2,552** |
| — peristome half-curves (`L*`, `R*`) | **2,228** (R 1,084 + L 1,039 + 105 unattributed) |
| — `U` reference curves | 162 in landmarks, **267** in `curve_info` |
| — `V` reference curves | **162** |
| Curves in `curve_info` typed `L`/`R` | **2,123** |

So **2,552 is the total of every curve type, not the aperture count**; the
aperture curves number 2,228 in the landmark payload and 2,123 in the `curve_info`
table. The two disagree by 105, and `curve_info` carries 267 `U` rows against 162
`U` keys in the landmarks. Neither discrepancy changes any conclusion below
(all results use the landmark payload directly), but **the "2,552 aperture
curves" figure should not be quoted as an aperture count** — it inflates that
quantity by ~15%.

Two further structural facts that any downstream user needs:

1. **`L<i>` and `R<i>` are the two halves of ONE peristome, not two successive
   apertures.** Verified geometrically: the nearest endpoint gap between `L1`
   and `R1` is **0.125 mm** while the centroid separation is 11.9 mm and a
   cross-paired endpoint sits 12.1 mm away. Chaining the halves at their nearest
   ends closes the ring.
2. **Only 745 of 1,372 usable stages preserve both halves**; 627 are single
   halves. This is the confound that decides the P2 verdict.
3. Growth order was **derived from the data**, not from the curve index: sorting
   by aperture size, so the 31.5% of single-side index orderings that are
   non-monotone in size do not corrupt the trajectory. Aperture RMS extent rises
   monotonically L1→R7 within a specimen (8.96 → 14.35 mm for specimen 1).

## P2 test 1 — within-specimen (each specimen its own control)

160 of 162 specimens have ≥4 stages after resampling. For each, the mean shape of
the earliest 25% of its growth span was compared to the latest 25% (GPA per
specimen, scale removed):

- mean Procrustes change **0.5757**, bootstrap 95% CI **[0.5141, 0.6344]**
- **160/160 specimens increase**, exact sign test p = **1.4×10⁻⁴⁸**

This is a real result but it is **not a test of P2**. P2 asks whether the
*dispersion across specimens* expands, i.e. whether ontogeny adds variety. A
within-specimen change of ~0.58 says only that a specimen's aperture is not
frozen through growth — which no hypothesis denies. It is reported because it
establishes the trajectories carry real ontogenetic signal, and because its
uniformity (160/160) is itself informative: the signal is not genus-specific
(every one of 14 genera, including singletons, increases).

## P2 test 2 — pooled disparity across relative-age bins (the actual P2 test)

Each specimen contributes its mean shape per relative-age bin, so all four bins
contain the same 160 specimens and the **same genus composition** — taxon
turnover between bins cannot generate the result. Cross-specimen disparity (mean
pairwise Procrustes distance):

| Relative-age bin | disparity | mean variance | n |
|---|---|---|---|
| 0–25% | 0.7291 | 0.50694 | 160 |
| 25–50% | 0.7417 | 0.61342 | 160 |
| 50–75% | 0.7479 | 0.53282 | 160 |
| 75–100% | 0.7584 | 0.50520 | 160 |

Statistic `last − first`, tested against a **within-specimen label-shuffle**
null (10,000 permutations; each specimen's own relative-age labels are shuffled
among its own stages, so specimen identity, genus composition and per-bin n are
all held fixed):

- disparity growth **+0.0293**, p = **1×10⁻⁴** (null 95th pct +0.019)
- variance growth **−0.0017**, p = **0.155** (null 95th pct +0.0159)

**The two disparity statistics disagree in sign.** That disagreement is the first
sign the pooled result is not a clean ontogenetic effect: mean pairwise
Procrustes distance rises while the actual variance about the bin centroid does
not, which happens when the mixture's composition shifts rather than its spread.

## The confound, quantified

Restricting to stages where both halves of the peristome were landmarked:

| Subset | specimens | stages | disparity growth | p | variance growth | p |
|---|---|---|---|---|---|---|
| All stages (as above) | 160 | 1,372 | **+0.0293** | 1×10⁻⁴ | −0.0017 | 0.155 |
| Closed rings only (both halves) | 101 | 722 | **−0.0629** | **0.913** | −0.0594 | **0.931** |
| Single halves only | 70 | 528 | −0.0185 | 0.411 | −0.0079 | 0.540 |

**With the confound removed the sign flips.** The pooled "growth" is produced by
the composition change, not by ontogeny. The mechanism is direct:

- a closed ring and a single half of the *same* stage are at Procrustes distance
  **1.23** (range 0–2), i.e. they are effectively different shapes;
- the closed-ring fraction rises from **0.49** in the first age bin to **0.61** in
  the last (0.45 → 0.64 by decile);
- within each completeness class, disparity *falls* through ontogeny (closed:
  0.628 → 0.558; halves: 0.287 → 0.280).

So a late-stage peristome is more likely to be a closed ring, closed rings differ
from half-rings by ~1.23, and mixing more of them raises the pooled distance
while each class individually contracts. The whole +0.029 is this arithmetic.

**Verdict on P2 clause 1 ("early peristomes occupy a narrower region of
aperture-shape space than late ones"): not supported.** The pooled support
reverses under the only subset where shape is measured consistently, and the
corrected direction is contraction, not expansion. Per the pre-registered
outcome branches (`amendment…v2_axes.md` §"What would be a result vs a failure"),
this is branch (b): data exist, they mismatch the prediction, and the hypothesis
is revised — here, to a claim about ontogenetic *canalisation* rather than
expansion, which should be re-registered before it is tested again.

## P2 clause 2 — not testable in these data

P2's second clause (trajectories ending in high-stability adults cross
low-stability intermediate states) requires a stability model in Westermann
(U, Th, W) coordinates. The AmmoniTools export carries peristome outlines only —
no whole-whorl section, no septa, no wall thickness — so U, Th and W cannot be
recovered per growth stage from it. This clause is **not tested, not assumed,
and not claimed**; it needs the InDoRES mesh route (`G0-geometry`), which is
outside this lane and still blocked.

The same limitation blocks the H5 bounded-growth model itself: a bound in
(U, Th, W) needs those coordinates at successive stages.

## What survives: the aperture becomes less circular through growth

Robust, and independent of the completeness confound:

| Measure | all (n=160) | closed rings (n=79) | single halves (n=55) |
|---|---|---|---|
| isoperimetric ratio change | **−0.0966** (p=3×10⁻⁸, 72% down) | −0.0692 (p=6×10⁻⁴) | −0.0566 (p=7×10⁻³) |
| bootstrap 95% CI (all) | **[−0.130, −0.065]** | — | — |
| aspect change | −0.189 (p=1.00, 80/160 up) | −0.044 (p=0.26) | −0.109 (p=0.59) |

The isoperimetric ratio 4πA/P² falls in **every** subset, with the 95% CI
excluding zero, so the late aperture is systematically less circular / more
peripherally elaborate than the early one. Aspect (elongation) is a **coin
flip** — 80/160, p = 1.00 — so the shape change is *not* simple elongation and
should not be described as one. Flatness (out-of-plane deviation) rises only
weakly (+0.015, p = 0.069) and does not clear a 5% threshold.

This is the one ontogenetic signal that would be worth carrying forward, and it
is **not** what P2 predicted. It is consistent with apertural elaboration (ribs,
keel, lappet-like protrusions) accumulating late, which is the P4 direction — but
these data contain **no ornament coding**, so that reading is a hypothesis, not a
result.

## P4-ish (exploratory): no late acceleration in shape change

Per-unit-relative-age shape change, early vs late window: **0.4516 vs 0.4579**
(n = 160 trajectories). The rate is flat, so these data give **no support** for
"modification accelerates late in ontogeny". P4 proper asks about ornament and
heteromorph deviation, neither of which is coded here, so P4 stays **untested**
rather than tested-and-rejected.

## What this lane does and does not license

**Licensed:**

- "In 160 AmmoniTools specimens (14 genera, Toarcian–Aalenian), aperture shape
  changes through ontogeny in every specimen, and the change is a loss of
  circularity (isoperimetric ratio −0.097, p = 3×10⁻⁸) rather than elongation."
- "The pre-registered claim that aperture-shape disparity expands through
  ontogeny is not supported by these data; the pooled support reverses when
  single-half peristomes are excluded."

**Not licensed (and not claimed anywhere above):**

- any drag, stability, buoyancy, U/Th/W or performance statement — no proxy is
  defined for them in this dataset;
- any statement that these trajectories cross or avoid high-performance regions
  (that is P3, and it needs the frozen W1 T map, which W1 cannot produce until
  G0-data passes);
- any fitness/adaptation/optimality reading of the isoperimetric trend;
- treating these 160 specimens as independent of the InDoRES 163 rows — they are
  likely overlapping or identical collections, so **no** combined n may be
  reported (same caution as `notes/method_safeguards.md` §"Pseudoreplication").

## Consequences for the swarm

1. **P2 should be amended, not quietly dropped.** Proposed replacement
   (to be re-registered before testing): *aperture shape disparity contracts or
   stays flat through ontogeny, while per-aperture complexity (isoperimetric
   deficit) increases.* It is testable on data we hold and it is what the numbers
   show.
2. **The 2,552-aperture figure must be corrected** wherever it is quoted: it is
   the all-curve-type total; apertures are 2,228 (landmarks) / 2,123 (`curve_info`).
3. **Any future H5 work needs the mesh route**, not this landmark export, because
   U/Th/W per stage are not in it.
4. **The half-ring problem is a data-request target**: 627 of 1,372 stages have
   one half only. Asking the AmmoniTools authors for the missing halves would
   roughly double usable closed rings (745 → 1,372) and materially raise the
   power of any re-registered P2 test. This is fed into `notes/data_requests.md`.

## Files

- `scripts/ontogeny_reachability.py` — main analysis (frozen parameters, GPA,
  vectorized Procrustes, within-specimen and pooled tests, figure).
- `scripts/ontogeny_robustness.py` — the three confound checks above.
- `results/ontogeny_summary.json` — every reported number, machine-readable.
- `results/ontogeny_per_specimen.csv` — per-specimen early/late descriptors.
- `results/ontogeny_robustness.json` — subset and per-genus results.
- `results/fig_ontogeny_reachability.png` — 4-panel diagnostic figure.

Note on the vectorized statistic: `disparity_fast` computes full Procrustes
distance in the complex representation as `d² = 2 − 2|⟨z₁,z₂⟩|`; it was checked
against the explicit loop implementation on random shapes and agrees to
**0.00×10⁰**. The 10,000-permutation null is only affordable because of it.

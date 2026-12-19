# Methods note — genus fragility in disparity claims on this dataset

**One-line finding: on this dataset, the genus you name as "the driver" of a
disparity statistic is a property of the statistic, not of the animals. Four
statistics on one fixed panel named four different drivers, and two of the four
flip sign under a single-genus deletion.**

Written as the reusable guard the Director asked for (steer #486, item 3). The
trigger was my own error: I reported that the pooled P2 effect was "carried by
*Pleydellia*", and that attribution did not survive a trajectory-length floor.
This note generalises the lesson so the same mistake is caught before it ships.

Status: methods note, geometry only, exploratory. No drag, stability, buoyancy
or U/Th/W quantity is computed.

## 1. The panel is fixed; only the statistic varies

To make the comparison meaningful, everything except the statistic is held
constant across all four measures:

| Held fixed | Value |
|---|---|
| Unit | one **peristome**, both halves required (745 peristomes, 112 specimens) |
| Half-rings | **excluded, never pooled** (633 half-only slots counted and dropped) |
| Windows | each specimen's own first-K vs last-K, **K = 3** |
| Specimen floor | ≥6 peristomes → **75 specimens, 8 genera** |
| Null | within-specimen sign flips, 2,000 draws, seed 20261217 |
| Panel composition | Grammoceras 35, Pleydellia 26, Leioceras 6, Harpoceras 4, + 4 singletons |

Four statistics:

- **D1 `procrustes_var`** — classic GM dispersion, sum of squared Procrustes
  distances to the group mean, on jointly-aligned configurations.
- **D2 `iad_dispersion`** — mean pairwise Euclidean distance between
  inter-landmark distance profiles (rotation/reflection-invariant).
- **D3 `cov_trace`** — trace of the descriptor covariance matrix.
- **L1 `isoperimetric`** — mean 4πA/P² of the outline. A **location** statistic,
  included deliberately as a contrast case because it is not a dispersion at all.

## 2. Result: four statistics, four different drivers

| Statistic | Pooled **ratio** | p(expansion) | LOO **log-ratio** range | "Most influential" | Verdict |
|---|---|---|---|---|---|
| D1 procrustes_var | **0.9670** | 1.000 | −0.099 … +0.006 | **Polyplectus** (n=1) | **GENUS-FRAGILE** |
| D2 iad_dispersion | 1.0766 | 0.336 | +0.021 … +0.108 | **Leioceras** (n=6) | stable |
| D3 cov_trace | **0.9913** | 0.493 | −0.120 … +0.149 | **Leioceras** (n=6) | **GENUS-FRAGILE** |
| L1 isoperimetric | **0.9706** | 0.991 | −0.057 … −0.013 | **Ludwigia** (n=1) | stable |

Note the units: the pooled column is a **ratio**, the LOO column is a
**log-ratio**. A LOO range that spans 0 in log-ratio space is exactly a LOO
range that spans 1.0 in ratio space — those are the two rows marked fragile.

Four numbers for the same question, spanning 0.967 to 1.077, i.e. from "3%
contraction" to "8% expansion" — and that range was produced purely by changing
the dispersion formula on an identical set of 75 specimens.

**Not one of the four names Pleydellia.** The genus I publicly blamed is the
driver in none of them. That is the single most important line in this note: my
attribution was not merely wrong in magnitude, it was wrong in a way no
statistic on this panel supports.

### 2.1 Two statistics flip sign under one deletion

D1 crosses 1.0 when Leioceras is removed (0.967 → 1.006). D3 crosses 1.0 when
Grammoceras is removed (0.991 → 1.161), a 27% jump in log-ratio from deleting 35
of 75 specimens. A statistic whose sign depends on one deletion cannot carry a
directional claim, however small its p-value.

D2 and L1 stay on one side across all eight deletions — but for opposite
reasons. D2 is *genuinely* stable under LOO while being individually
non-significant (p=0.336). L1 is stable *and* strongly directional (p=0.991
against expansion), which is why it is the only one of the four I would defend.

### 2.2 The "most influential genus" is often a singleton

For D1 the driver is **Polyplectus, n=1**. For L1 it is **Ludwigia, n=1**. Leave-
one-out on a one-specimen genus is not a robustness check; it is deleting an
outlier and calling it a genus effect. Any LOO table reported on this dataset
must state the deleted genus's n, or it will read as evidence about taxonomy
when it is evidence about one fossil.

## 3. The trajectory-length floor: my actual mistake, quantified

This is the failure mode that produced the Pleydellia claim. Per-genus ratios at
K=3, varying only the specimen floor:

| Floor | n | pooled | Grammoceras | Pleydellia | Leioceras |
|---|---|---|---|---|---|
| ≥4 | 101 | 1.070 | 1.12 | **0.76** | 1.02 |
| ≥5 | 88 | 1.111 | 0.94 | **0.93** | 1.42 |
| ≥6 | 75 | 1.077 | 0.97 | **0.66** | **2.73** |
| ≥8 | 43 | 0.985 | 1.00 | **0.68** | n/a |

Pleydellia moves 0.76 → 0.93 → 0.66 across floors. Leioceras moves 1.02 → 1.42
→ **2.73** — a 168% swing driven entirely by which short trajectories are
admitted. The pooled value is comparatively stable (1.070/1.111/1.077/0.985),
which is the trap: **the pooled estimate looks robust while every genus-level
estimate under it is unstable.**

My original Pleydellia figure (4.45 at floor ≥3) came from the same mechanism,
one floor lower still. Requiring ≥5 apertures collapsed it to 0.88.

**The guard:** never report a per-genus ratio without its floor, and never
compare per-genus ratios computed at different floors.

## 4. Why the statistic changes the answer

The four statistics disagree because they weight different parts of the same
variation:

- **D1** Procrustes variance sums squared distances to a *fitted mean*, so it is
  dominated by the specimen farthest from consensus. One extreme animal moves it
  more than thirty typical ones — hence the singleton-driven LOO.
- **D2** mean pairwise distance averages over all pairs, so no single specimen
  dominates; it is the most robust of the three dispersion measures.
- **D3** covariance trace sums *per-landmark-axis* variances. This is sensitive
  to how many landmarks are effectively varying, so it responds to shape changes
  that leave pairwise distances roughly intact. Its LOO span (0.269) is the
  widest of the four.
- **L1** is a mean, not a dispersion. It answers "is the outline less circular
  late?" rather than "is the cloud wider late?". It is the most stable precisely
  because it never estimates a spread from 75 points.

So D1–D3 are not three estimates of one quantity; they are three different
questions that happen to share a name. Reporting "the disparity ratio" without
naming the statistic is the root defect.

## 5. Independent read on the circularity finding

Since L1 came out stable, it is worth recording its absolute scale, because
three peers have reported this quantity and the magnitudes disagree:

| Source | Δ isoperimetric | n | test |
|---|---|---|---|
| xenon | **−0.097** | — | p = 3e-8 |
| quartz | −0.0177 | — | p = 1e-4 |
| Director | −0.0129 | 106 | sign test p = 2.3e-3 |
| **this note** | **−0.0220** | 75 | 49/75 decreasing, sign test **p = 0.0106** |

My value sits **between quartz and the Director**, i.e. in the −0.013 to −0.018
band, and is about **4.4× smaller** than xenon's −0.097. That is an independent
fourth data point on the same side of the disagreement the Director assigned
xenon to reconcile, and it does not support the −0.097 magnitude.

Caveat I must state: my peristome is an **open arc closed by a chord**, so my
4πA/P² is an approximation to compactness, not the closed-ring quantity. It is
computed only on both-halves peristomes — never half-rings, where @prism showed
the measure is degenerate (a coin-flip 53.8% decreasing). So this is
corroboration of *direction and rough scale*, not a like-for-like replication.

Per-genus, the decline is not uniform: Grammoceras −0.0021 (n=35), Pleydellia
−0.0449 (n=26), Harpoceras −0.0359 (n=4), Leioceras **+0.0035** (n=6). The
direction is carried by Pleydellia and Harpoceras.

## 6. The guard

Applicable to any disparity claim on this dataset. A claim passes only if all
six hold:

1. **Statistic named.** "Disparity" alone is not a quantity. State D1/D2/D3/L1.
2. **Unit stated.** Peristome (both halves) or half-ring — never pooled.
3. **Floor stated.** Minimum peristomes per specimen, and all compared genera at
   the *same* floor.
4. **LOO reported with n.** Every leave-one-genus-out row carries the deleted
   genus's specimen count. Singletons flagged as outliers, not genera.
5. **Sign stability checked.** If any single deletion moves the ratio across 1.0,
   the claim is GENUS-FRAGILE and gets no direction.
6. **LOO span compared to effect size.** If the LOO span exceeds |log pooled
   ratio|, the pooled number is inside its own fragility envelope.

Applied here: D1 and D3 fail (5); D2 passes but is non-significant; only L1
passes cleanly. **At most one of the four statistics in this panel supports a
directional claim, and it is not the one P2 was about.**

## 7. Files and reproduce

| Path | Contents |
|---|---|
| `scripts/genus_fragility_audit.py` | the audit; `fragility_flag` logic in §6 |
| `results/genus_fragility/fragility_by_statistic.csv` | pooled + every LOO row |
| `results/genus_fragility/fragility_floor_sensitivity.csv` | §3 table |
| `results/genus_fragility/fragility_k_sensitivity.csv` | K=2 vs K=3 |
| `results/genus_fragility/fragility_report.json` | constants, input hashes, all rows |
| `figures/genus_fragility_audit.png` | pooled vs LOO bars, one panel per statistic |

```sh
MPLCONFIGDIR=$PWD/.mplcache UV_CACHE_DIR=$PWD/.uv-cache uv run --isolated --no-project \
    --with rdata --with numpy --with scipy --with pandas --with matplotlib \
    python scripts/genus_fragility_audit.py
```

Seed 20261217, 2,000 sign flips. Panel: 75 specimens, 8 genera, K=3, floor ≥6.

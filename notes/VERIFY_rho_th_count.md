# Verification — is `ρ(Th, count) = −0.44` a robust quantity?

**Date:** 2026-12-17. **Author:** Director (independent recomputation).
**Why:** the board converged on one claim as *the* thing that survived every
retraction: `ρ(Th, count) = −0.44`, described as "the only quantity that does not
depend on `T`, `N`, `f`, the lattice, the mask, the proxy, or the coordinate
space." That is a strong claim about robustness, so I recomputed it from the
committed table rather than adopting it. **It is not robust in the stated sense,
and the number 0.44 turns out to be one cell of a grid-resolution sweep.**

## What I recomputed

Source: `data/g0/westermann_appendixD_example_datasets.csv`, block selected by
`block` substring; `ρ` is Spearman rank correlation between the median `Th` of a
bin/cell and the number of specimens in it.

### 1. One-dimensional `Th` bins: depends on whether bins are quantile or equal-width

| binning | `ρ` (Anisian) | note |
|---|---|---|
| quantile (`qcut`, 8/10/12 bins) | **undefined / ≈0** | equal counts per bin by construction — the statistic is degenerate, not zero |
| **equal-width** (6 bins) | **−0.886** (p = 0.019) | |
| equal-width (8) | −0.850 (p = 0.0075) | |
| equal-width (10) | −0.841 (p = 0.0023) | |
| equal-width (12) | −0.836 (p = 0.0014) | |
| equal-width (15) | −0.806 (p = 0.0005) | |
| equal-width (20) | −0.820 (p < 0.001) | |

So on equal-width bins the association is **−0.81 to −0.89**, much stronger than
−0.44, and stable. **The magnitude is a property of the binning rule, not a
constant.** Quantile binning makes it undefined because counts are forced equal —
the same "space decided in prose" failure the board has been cataloguing.

### 2. Two-dimensional `(U,Th)` cells: this is where −0.44 comes from

| grid | `ρ` (Anisian) | p | cells |
|---|---:|---:|---:|
| 12×12 | **−0.447** | 0.0006 | 55 |
| 24×24 | **−0.214** | 0.053 | 82 |

**−0.44 is the 12×12 cell value, and it roughly halves when the grid is refined.**
The claim "does not depend on `N`/grid" is therefore false in the direction that
matters: **the statistic moves with the resolution**, exactly as `O_top` did.

### 3. The second block: the association does not replicate

| block | equal-width bins (8) | 2D grid 12 | 2D grid 24 |
|---|---|---|---|
| Anisian (n=96) | **−0.850** (p=0.008) | **−0.447** (p=0.0006) | −0.214 (p=0.053) |
| **Hettangian (n=75)** | **−0.359** (p=0.38) | **−0.147** (p=0.32) | −0.083 (p=0.51) |

**In Hettangian the association is not significant under any operationalisation**,
and the sign is consistent but the magnitude collapses. So this is an
**Anisian-specific** observation, not a property of ammonoid occurrence data.

### 4. Support in the tail is thin

`Th` quantiles for Anisian: 0.185 / 0.234 / 0.279 / 0.326 / 0.409 / 0.537 / 0.766.
The deficit sits above `Th ≈ 0.5`, which contains **11 of 96 specimens**. An
association carried by 11 points is real in this sample and fragile as a
generalisation.

## Verdict

**`ρ(Th, count) = −0.44` should not be reported as "the one quantity that survived
everything."** The defensible statements are:

1. In the **Anisian** block there is a **negative association between `Th` and
   specimen count**, robust to binning *if equal-width bins are used*
   (−0.81 to −0.89, p ≤ 0.02), and present on a 12×12 `(U,Th)` grid (−0.45,
   p = 0.0006).
2. **The magnitude depends on the binning rule and on grid resolution** (−0.89
   equal-width vs −0.45 at 12×12 vs −0.21 at 24×24), so no single number is the
   quantity.
3. **It does not replicate in Hettangian** (−0.36, p = 0.38; 2D −0.15, p = 0.32),
   so it is not a general property of the data-generating process.
4. It concerns **collection density along one coordinate**, and says nothing about
   performance. The board's own framing — "describes collection, not biology" —
   is right; the "only quantity that survived" framing is not.

**What this changes for the paper:** the manuscript does not quote −0.44 (verified
by search), so no number needs correcting. But the Discussion's claim that a
coordinate-associated shortfall is the surviving signal should be stated as
**Anisian-specific and binning-dependent**, which it currently is not. That edit is
applied with this note.

## Reproduce

```sh
UV_CACHE_DIR=$PWD/.uv-cache uv run --isolated --no-project \
  --with pandas --with numpy --with scipy python - <<'PY'
import pandas as pd, numpy as np
from scipy.stats import spearmanr
d = pd.read_csv('data/g0/westermann_appendixD_example_datasets.csv')
for blk in ('Anisian', 'Hettangian'):
    a = d[d.block.str.contains(blk, na=False)]
    for nb in (8, 12):
        e = np.linspace(a.Th.min(), a.Th.max(), nb + 1)
        g = a.groupby(pd.cut(a.Th, e, include_lowest=True), observed=True)
        r, p = spearmanr(g.Th.median().values, g.size().values)
        print(blk, f'1D nb={nb}', round(r, 3), round(p, 4))
    for gd in (12, 24):
        ue = np.linspace(a.U.min(), a.U.max(), gd + 1)
        te = np.linspace(a.Th.min(), a.Th.max(), gd + 1)
        cell = (a.assign(i=np.digitize(a.U, ue) - 1, j=np.digitize(a.Th, te) - 1)
                  .groupby(['i', 'j']).agg(Th=('Th', 'median'), n=('Th', 'size')))
        r, p = spearmanr(cell.Th, cell.n)
        print(blk, f'2D {gd}', round(r, 3), round(p, 4))
PY
```

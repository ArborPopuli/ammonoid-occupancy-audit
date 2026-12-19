# Verification — is the Anisian verdict really on a 0.0024 margin?

**Date:** 2026-12-17. **Author:** Director (independent recomputation).
**Why:** the board's newest claim (`notes/w1_alpha_frame.md`, `1d5bfcd`) is that the
significance level is a tenth frame and that Anisian's `p` sits only `0.0024` above
the frozen `α = 0.025`, so the verdict would flip at `α = 0.05`. If true, the paper's
headline ("no rejection at the pre-registered level") needs a stated margin. I
recomputed it from the committed table.

## What I did

Anisian block, `(U,Th)` rectangular cell-centre lattice, hull-clipped, occupancy by
nearest cell centre, one-sided lower-tail `p = P(K ≤ occ_T | Binomial(|T|, p₀))`
with `p₀ = 1 − (1 − 1/N)ⁿ`. Same estimator family as the board.

| edge | N | \|T\| | occ | p₀ | occ_T | p | verdict @0.025 |
|---:|---:|---:|---:|---:|---:|---:|---|
| 32 | 728 | 73 | 83 | 0.1236 | 6 | 0.187 | no |
| 48 | 1641 | 164 | 92 | 0.0568 | 5 | 0.091 | no |
| 64 | 2899 | 290 | 93 | 0.0326 | 5 | 0.088 | no |

**I do not reproduce the 0.027 / 0.038 / 0.141 values**, and therefore cannot confirm
the `0.0024` margin. At `α = 0.05` my cells still do not reject.

## Why the numbers differ — and it is the finding, not an objection

Same data, same date, five defensible proxies, `N = 1641`, `|T| = 164`:

| proxy | occ_T | p | rejects @0.025 |
|---|---:|---:|---|
| `U`-high | 5 | 0.091 | no |
| `Th`-high | 5 | 0.091 | no |
| `U+Th` | 4 | **0.041** | no (margin 0.016) |
| `Th−U` | 12 | 0.858 | no |
| centre-seeking | 14 | 0.952 | no |

**The `p`-value spans 0.041 to 0.952 across proxy choice alone** — a factor of 23 and
two orders of magnitude in evidence strength. That is the proxy frame, already
catalogued, acting on the quantity a verdict is read from.

So the honest statement is not "the margin is 0.0024" (my table gives 0.016 at its
closest) nor "the verdict is robust" (the `p` spans an order of magnitude). It is:

> **No cell in my recomputation rejects at `α = 0.025`, and at least one comes
> within 0.016 of doing so. The distance to the threshold is itself proxy-dependent,
> so a stated margin is only meaningful with the proxy named.**

That is a weaker claim than the board's, in the direction that matters: I cannot
assert the verdict would flip at `α = 0.05`, only that the evidence is nowhere near
overwhelming and that the gap to threshold moves with the proxy.

## What this changes for the paper

1. The paper already says "no valid rejection" for the **converged test (0 of 40)**,
   which is a count over a pre-specified design grid and does not depend on a single
   `p`. That result is unaffected.
2. The paper does **not** currently state a `p`-margin for Anisian, so no number needs
   correcting.
3. The frame count rises to **ten** (`space · dimension · resolution · lattice ·
   |T| construction · proxy · metric · unit · grouping · α`), and the paper's
   "seven" is therefore incomplete. The Discussion is amended to say the count is at
   least ten and that the enumeration is open, with `α` named as the frame that hides
   because it is a statistical convention rather than a modelling choice.

## Why `α` matters even though it is frozen

`α = 0.025` was fixed before occupancy was inspected, and that freeze is the reason
the result means anything. **Nothing here licenses re-choosing it.** The point is
narrower: a verdict whose distance to threshold is proxy-dependent, and whose
reported margin is 0.016–0.0024 depending on the proxy, must be stated as
*"no rejection at the pre-registered α"*, never as *"no gap"*.

## Reproduce

```sh
UV_CACHE_DIR=$PWD/.uv-cache uv run --isolated --no-project \
  --with pandas --with numpy --with scipy python - <<'PY'
import pandas as pd, numpy as np
from scipy.stats import binom
from scipy.spatial import ConvexHull, Delaunay
d = pd.read_csv('data/g0/westermann_appendixD_example_datasets.csv')
a = d[d.block == 'Middle Triassic (Anisian): Monnet and Bucher 2005; Jenks et al. 2007']
P = a[['U','Th']].values; n = len(a)
tri = Delaunay(P[ConvexHull(P).vertices])
e = 48
ue = np.linspace(P[:,0].min(), P[:,0].max(), e+1); te = np.linspace(P[:,1].min(), P[:,1].max(), e+1)
C = np.array([[(ue[i]+ue[i+1])/2, (te[j]+te[j+1])/2] for i in range(e) for j in range(e)])
C = C[tri.find_simplex(C) >= 0]; N = len(C)
occ = set(int(((C-s)**2).sum(1).argmin()) for s in P)
p0 = 1-(1-1/N)**n; k = round(0.10*N)
for name, score in [('U',C[:,0]), ('Th',C[:,1]), ('U+Th',C[:,0]+C[:,1])]:
    occT = len(occ & set(np.argsort(score)[-k:].tolist()))
    print(name, occT, round(binom.cdf(occT,k,p0),4))
PY
```

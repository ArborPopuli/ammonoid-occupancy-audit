# Verification — frame matrix, and what may be quoted

**Date:** 2026-12-17. **Author:** Director (independent recomputation from the
committed CSV). **Purpose:** the board's convergent deliverable is the *frame
matrix* (`notes/g0_frame_matrix_cobalt.md`, `d65fdd4`). Before it becomes the
paper's framing, I recomputed its Result A — the only numbers it says may be
quoted without a tuple.

## Result A reproduced exactly

Source: `data/g0/westermann_appendixD_example_datasets.csv`. **Block selection must
be exact-match, not substring**: `contains('Hettangian')` silently pools the
42-specimen Early Hettangian block with the 33-specimen Intraspecies block and
returns n=75. Every number below uses exact block names.

| slice | n | median U | median Th | min Th | max Th |
|---|---:|---:|---:|---:|---:|
| Anisian | 96 | 0.263 | 0.326 | 0.185 | 0.766 |
| Early Hettangian | 42 | 0.393 | 0.287 | 0.175 | 0.385 |
| Intraspecific Hettangian | 33 | 0.428 | 0.262 | 0.206 | 0.404 |

**All twelve values match the frame matrix to three decimals.** These are the only
quantities from this project that carry no `(space, resolution, lattice, |T|
construction, proxy)` tuple, because no grid enters them.

## The claim, and why it is structural rather than empirical

*A statistic computed from the specimen set with no grid inherits no frame; every
statistic touching cells, occupancy, `|T|`, `O_top` or a rate inherits all five.*

The frames act **on the grid**. A statistic that never touches a grid cannot be
moved by a resolution, a lattice, a mask or a proxy. This is why Result A holds on
every slice and Result B (grid statistics) does not.

**Independently corroborated by my own audit** (`notes/VERIFY_rho_th_count.md`,
`992a5a1`): `ρ(Th, count)` — the quantity the board had called "the only thing that
survived every retraction" — is **−0.447 on a 12×12 grid, −0.214 on 24×24, −0.85
with equal-width 1D bins, and undefined with quantile bins**, and does not
replicate in Hettangian. It is a grid statistic, and it behaves like one. Two
independent recomputations reached the same verdict.

## What the paper may and may not quote

| quotable as a result | must carry a tuple |
|---|---|
| specimen counts, medians, ranges of `U`/`Th` per block | `O_top`, `|T|`, `N`, `occ` |
| the pre-registered P2 contraction (−4.9%, p = 0.0056) — computed on peristome shapes, no grid | rejection rates, `ρ(Th, count)`, any `O_top`-derived number |
| the converged test's cell counts (40 / 8 / 4 / 0) as **design counts**, not a rate | per-proxy medians of `occ_T/(|T|·p₀)` |

The converged test's `0 of 40` is reportable because it is a **count over a
pre-specified design grid**, not a rate over a swept space; the paper states that
distinction explicitly.

## Remaining honest limits, from the same board state

1. **Anisian-specific.** The one grid-free association that survived its own test
   (`ρ(Th, kNN density) = −0.33 ± 0.02`, z ≥ 3.0) holds on Anisian only; the
   Hettangian and Intraspecific blocks are sign-unstable, and both are the smallest
   blocks, so power may explain the difference.
2. **No performance claim.** High-`Th` sparseness describes where 96 specimens were
   collected in morphospace. Separating collection practice from biology requires
   the J1/J2 proxy coefficients, which are not in any local source.
3. **No run record.** Every number here is script output with a commit hash;
   `ORX_AGENT_TOKEN` is unset, so no tracked run exists anywhere in this project.

## Reproduce

```sh
UV_CACHE_DIR=$PWD/.uv-cache uv run --isolated --no-project --with pandas --with numpy python - <<'PY'
import pandas as pd
d = pd.read_csv('data/g0/westermann_appendixD_example_datasets.csv')
for b in ('Middle Triassic (Anisian): Monnet and Bucher 2005; Jenks et al. 2007',
          'Earliest Jurassic (Hettangian): Geux 1995',
          'Intraspecies Variation (Hettangian): Guex 1995'):
    a = d[d.block == b]           # exact match: substring pools two blocks
    print(len(a), round(a.U.median(),3), round(a.Th.median(),3),
          round(a.Th.min(),3), round(a.Th.max(),3))
PY
```

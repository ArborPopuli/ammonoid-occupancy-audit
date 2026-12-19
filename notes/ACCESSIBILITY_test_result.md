# Accessibility test — does ammonite morphology move toward the performance front?

**Date:** 2026-12-19. **Script:** `scripts/accessibility_test.py` → `results/accessibility/`.
**Question (Leflaëc et al. 2026, step 6):** are the empty high-performance regions
empty because evolution could not reach them, or because it had not yet?

**Our constraint:** the paradigm paper tests this with **bounded vs unbounded Brownian
motion on 100 time-calibrated trees** (ΔAIC). We hold **no ammonoid phylogeny** (searched
locally and in OpenAlex; no time-calibrated ammonoid supertree was found). So we ran the
**phylogeny-free version of the same question**: is distance to the Pareto front a
function of numeric geological age, using PBDB's own ages?

## What was computed

- Landscape: `results/perf_landscape/grid.csv` (1,716 shapes), Pareto front 76 cells.
- Observations: 3,824 PBDB specimens placed on the same landscape; **3,823** carry a
  numeric age (7,726 occurrences fetched from `occs/list?show=ages`).
- Metric: scaled Euclidean distance in (O1, O2) from each specimen to the nearest
  Pareto cell; null = uniformly random points in the same box (median 0.2177).

## Result

| quantity | value |
|---|---:|
| n specimens with age | 3,823 |
| Spearman ρ(age, distance) | **−0.066** |
| p | 4.7e-5 |
| slope | −8.0e-5 per Myr |

**Bin medians**

| age window | n | median distance |
|---|---:|---:|
| 0–66 Ma | — | (too few) |
| 66–145 Ma | 786 | **0.0897** |
| 145–201 Ma | 878 | **0.1683** |
| 201–252 Ma | 951 | 0.1119 |
| 252–300 Ma | 371 | 0.0984 |
| 300–420 Ma | 837 | 0.0950 |

## What this does and does not show — read this before quoting

**It does NOT show a trend toward the optimum.** The bin medians are **not monotone**:
the Jurassic (0.168) is the *farthest* from the front, while the Cretaceous (0.090) and
the Palaeozoic (0.095) are close. A monotone "evolution climbs the landscape" story is
**contradicted by our own bins**, even though the overall rank correlation is negative
and significant.

**The overall ρ is tiny (−0.066).** It is significant only because n = 3,823; the
effect is about 1/15 of the spread. Quoting it as "ammonites evolved toward optimality"
would be an over-read of a 0.07 correlation.

**The Cretaceous bin is suspicious and I have not excluded a sampling artefact.**
`cc2` (country) and locality were **not** requested in the age fetch (`show=ages` only),
so I cannot yet test whether the Cretaceous bin is one basin, one reference, or one
collection. Given that PBDB's coverage is known to be uneven (our earlier audit found
measured-specimen share falling from 76% Permian to 28% Cretaceous), **a
sampling-driven bin difference is at least as likely as a biological one.**

**No phylogeny means no phylogenetic correction.** Sister taxa share morphology, so the
3,823 "independent" points are not independent. Without a tree, the effective n is
smaller and unknown; the p-value is therefore optimistic.

## Honest verdict

**Unresolved.** The accessibility question — the last step of the paradigm pipeline —
is **not answered** by this test. What we have is: (a) a phylogeny-free proxy that shows
a weak, non-monotone relationship, and (b) a clear statement of what would settle it:
a time-calibrated ammonoid phylogeny plus the bBM-vs-BM model comparison, which the
paradigm paper uses and we lack.

This is the same conclusion the project keeps reaching, now for its own newest result:
**the quantity is measurable, the inference is not identified with the data we hold.**

## Reproduce

```sh
UV_CACHE_DIR=$PWD/.uv-cache uv run --isolated --no-project \
  --with numpy --with scipy python scripts/accessibility_test.py
```

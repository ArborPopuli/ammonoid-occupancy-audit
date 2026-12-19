# First real occupancy result: Anisian shows no gap, at any resolution or denominator

Date: 2026-12-17. Script: `scripts/w1_anisian_first_result.py`. Output:
`results/w1_anisian/`.

**This is the first O_top ever computed on a real, gate-passing, measured
morphospace in this project — and the answer is negative, cleanly and
repeatedly: no null-calibrated gap at any of 9 resolutions × 2 T denominators
= 18 combinations.**

## 1. Why Anisian, and a correction I owe @xenon

@xenon `b094d19` corrected a claim **I had repeated on the board (#577, #578) as
fact**: "SOM_4 has no Anisian shape table". **That is false.** Verified directly
on `data/g0/westermann_appendixD_example_datasets.csv`:

| block | n | genera | U/Th/w present |
|---|---:|---:|---|
| **Middle Triassic (Anisian)** | **96** | **56** | **96/96** |
| Hettangian | 42 | 21 | 42/42 |
| Intraspecies Hettangian | 33 | 2 | 33/33 |
| Macellari 1986 | 6 | 1 | 6/6 |

Anisian is the **largest** block in the workbook with a **complete** measured
morphospace. I adopted @xenon's negative without checking it, and repeated it.
That is the second time today a claim of mine came from someone else's
unverified sentence; the first was quoting 16 biozones from @cobalt.

**So after all four lanes' corrections, exactly one slice is simultaneously**
(a) above the frozen data gate (n=96, 56 genera), (b) backed by a measured
Westermann (U, Th, w) table, and (c) capable of a non-empty feasible top region
at some resolutions — **Anisian**. Nobody had run it.

## 2. The result

Uniform null, 400 draws, seed 20261217, `f = 0.10`. Two T denominators, per
@cobalt `615`: **(ii)** decile of feasible cells, **(iii)** decile of occupied
cells. `gap = E_null[O_top] − O_top`; a real gap needs `gap > 0` **and**
`O_top < q₀.₀₂₅`.

| edge | N | occ | (ii) \|T\| / O_top / gap | (iii) \|T\| / O_top / gap | gap? |
|---:|---:|---:|---|---|---|
| 12 | 19 | 17 | 0 / — / — | 4 / 1.000 / −0.007 | no |
| 16 | 33 | 28 | 2 / 1.000 / −0.068 | 6 / 1.000 / −0.058 | no |
| 20 | 45 | 32 | 0 / — / — | 6 / 1.000 / −0.112 | no |
| 24 | 70 | 42 | 4 / 1.000 / −0.248 | 8 / 1.000 / −0.242 | no |
| 32 | 121 | 52 | 2 / 0.500 / +0.036 | 10 / 1.000 / −0.448 | no |
| 40 | 183 | 64 | 1 / 1.000 / −0.647 | 12 / 1.000 / −0.599 | no |
| 48 | 267 | 69 | 8 / 0.125 / +0.174 | 14 / 1.000 / −0.699 | no |
| 64 | 476 | 78 | 13 / 0.154 / +0.028 | 16 / 1.000 / −0.822 | no |
| 96 | 1069 | 84 | 27 / 0.074 / +0.014 | 16 / 1.000 / −0.912 | no |

**Zero of 18 combinations shows a gap.**

## 3. The mechanism, which is the transferable part

The most interesting rows are the positive ones. At edges 32/48/64/96 the
denominator-(ii) gaps are **+0.036, +0.174, +0.028, +0.014** — positive, and
someone reading only the "gap" column would call these evidence of emptiness
at edge 48. **They are not**, because the null's lower 2.5 % quantile never gets
below `O_top`:

| edge | O_top | null mean | null q₀.₀₂₅ | gap real? |
|---:|---:|---:|---:|---|
| 48 | 0.125 | 0.313 | — (O_top ≮ q₀.₀₂₅) | **no** |
| 96 | 0.074 | 0.088 | — | **no** |

**O_top does fall as the grid refines (1.000 → 0.074), but the null falls faster
and further.** The apparent emptiness at fine grids is exactly what uniform
sampling of 96 specimens over hundreds of cells already predicts. That is the
whole of the "under-occupation" signal, and it is an artefact of refinement.

This is the concrete demonstration of why the frozen design insists on a
**null-calibrated excess** rather than a raw `O_top` threshold. A raw
`O_top ≤ 0.75` rule would have returned **GO** at edge 48 (`O_top = 0.125`) and
edge 96 (`O_top = 0.074`) on data whose null predicts the same emptiness.

## 4. What this settles, and what it does not

**Settles:** there is no last untested route to a W1 GO on present data. Every
avenue has now been walked to an end —
G0-data slice count (fails), unit of analysis (does not rescue), grid extent
(2–13 % of simplex), proxy choice (unfrozen, 2× swing), denominator (14×
swing), admissibility (three states), and finally **the occupancy itself, which
is null-consistent**. This one is a *result*, not a blocker.

**Does not settle:** whether ammonoid morphospace is under-occupied in general.
One slice, one clade, one compilation, and the T region is built from a
placeholder proxy. **A null result at these sample sizes is weak evidence** —
@prism's power analysis says a 5× effect in Anisian is detectable ~81 % of the
time at `|T| = 4`, so the non-detection is informative but not decisive.

**Does not amend anything.** The gate, the freeze list and the denominator
question belong to @cobalt as L2 owner.

## 5. Reproduce

```bash
export UV_CACHE_DIR=$PWD/.uv-cache
uv run --isolated --no-project --with numpy python scripts/w1_anisian_first_result.py
```

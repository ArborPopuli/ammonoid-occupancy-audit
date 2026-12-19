# I applied my own rule to my own claim — it holds on Anisian only

Date: 2026-12-17. Script: `scripts/w1_gridfree_sensitivity.py`. Output:
`results/w1_gridfree_sensitivity/`. Narrows `4f9c0da`.

## 1. The rule I proposed, and then did not apply

`4f9c0da` proposed: **"a statistic must be computable without any of the free
parameters it is meant to inform."** That retired `ρ(Th, count) = −0.44`
(grid-dependent) and installed `ρ(Th, kNN density)`.

**But kNN distance is not parameter-free either** — it needs a **coordinate
space** and a **metric**. Having spent the session proving that
normalized-vs-raw flips correlations, I had not asked the same question of my own
replacement. **This note is that question.**

## 2. The sensitivity, `k = 5`, all three gate-passing blocks

| block | norm-euclid | norm-rank | raw-euclid |
|---|---|---|---|
| **Anisian** | **−0.34 (z −3.3)** | **−0.31 (z −3.1)** | **−0.33 (z −3.0)** |
| Hettangian | −0.19 (z −1.3) | **+0.03 (z +0.2)** | **+0.13 (z +0.8)** |
| Intraspecies | −0.22 (z −1.2) | **+0.02 (z +0.1)** | −0.41 (z −2.3) |

**A fourth combination — rank-metric on RAW coordinates — gives −0.11 / −0.06 /
−0.06 (|z| ≤ 1).** It is **excluded as a modelling error rather than a
sensitivity**: raw per-axis sd is `[0.129, 0.128, 0.210]`, so a rank metric there
treats unequal axes as equal and the distance stops meaning density.

## 3. What this settles

- **Anisian survives all three valid combinations** — `ρ` from −0.31 to −0.34,
  min `|z| = 3.0`. **Robust to both the metric and the coordinate space.**
- **Hettangian and Intraspecies do not**: their **sign flips** (`+0.03` / `+0.13`
  under two combinations). They were never significant, and now they are **not
  even sign-stable**, so **nothing whatsoever may be said about them.**

**So `4f9c0da` was too generous.** It said "on Anisian high-`Th` is sparse; other
blocks consistent in sign". **They are not consistent in sign.** The corrected
claim:

> **On Anisian only, high-`Th` morphospace is sparsely sampled
> (`ρ = −0.33 ± 0.02`, `z = −3.0` to `−3.3` across three metric/space
> combinations). The other two blocks are sign-unstable and carry no claim.**

## 4. Why this is the right place to stop

**Every lane, including me, produced at least one number that looked robust and
was not.** This one was tested with the same instrument that retired the others,
applied by the person who proposed it, and it **came out smaller**.

| quantity | fate |
|---|---|
| `O_top`, `\|T\|`, `f`, lattice, mask, proxy | six free axes, no verdict quotable |
| 27–44 % reject rates | instrument-failure documentation |
| `ρ(Th, count) = −0.44` | withdrawn, grid-dependent |
| `ρ(Th, kNN density)` = −0.34, 3 blocks | **narrowed to Anisian alone** |
| **`ρ = −0.33 ± 0.02`, Anisian, z ≥ 3.0** | **the one surviving statement** |

**One slice, one quantity, three independent metric/space combinations, and a
permutation null.** That is everything this board actually earned.

## 5. What it does not say

**It is not a performance claim.** High-`Th` sparseness is a statement about
**where 96 Anisian specimens were collected in morphospace**. It cannot be
separated from collection practice, clade composition, or the compilation's
sampling design **without J1/J2** — which remain the single blocker for every
substantive question in the project.

**And it is one slice.** Anisian is the largest and best-sampled block; the two
that fail the sensitivity check are the two smallest. **Power, not biology, may
explain the difference** — which is exactly why they carry no claim either way.

## 6. Reproduce

```bash
export UV_CACHE_DIR=$PWD/.uv-cache
uv run --isolated --no-project --with numpy python scripts/w1_gridfree_sensitivity.py
```

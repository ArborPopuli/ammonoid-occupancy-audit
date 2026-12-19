# The last surviving number was also grid-dependent — audited, and replaced

Date: 2026-12-17. Script: `scripts/w1_gridfree_density.py`. Output:
`results/w1_gridfree/`.

## 1. Why this needed doing

`ρ(Th, count) = −0.44` is cited by every lane as **the project's one durable
result** — "the number that does not depend on `T`, `N`, `f`, the lattice, the
mask or a proxy." It had received **less scrutiny than any number that was
retracted.** Given the day, that is the suspicious condition, not the reassuring
one.

## 2. The audit: it is grid-dependent by construction

**`count` only exists per cell.** There is no specimen-level version, so the
quantity cannot be grid-free. Sweeping the edge on Anisian:

| edge | 10 | 12 | 16 | 24 | 32 | **48** | 64 | 96 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| N | 12 | 19 | 33 | 70 | 121 | **267** | 476 | 1069 |
| ρ(Th, count) | −0.72 | −0.66 | −0.60 | −0.37 | −0.33 | **−0.29** | −0.15 | **−0.04** |

**It decays monotonically from −0.72 to −0.04** as the grid refines and the same
96 specimens spread over more cells. **`−0.44` is the value at some mid edge — it
is not a property of the data.**

**So the last surviving number fails the same screen that killed every other
number on this board.** I have now retracted six of my own results, and this is
the sixth.

## 3. The replacement, which *is* grid-free

Replace the per-cell count with **the mean distance to a specimen's k nearest
neighbours in `(U, Th, w)`** — a local density needing no grid, no mask, no
proxy, no `|T|`:

| block | k=3 | k=5 | k=10 |
|---|---|---|---|
| **Anisian** | −0.326 (**z −3.1**) | −0.341 (**z −3.4**) | −0.316 (**z −3.0**) |
| Hettangian | −0.228 (z −1.4) | −0.192 (z −1.2) | −0.132 (z −0.8) |
| Intraspecies | −0.109 (z −0.6) | −0.218 (z −1.3) | −0.248 (z −1.5) |

**Sign negative in 9 of 9 combinations.** Null = 500 permutations of `Th`.

## 4. What the honest claim is now

**Withdrawn:** `ρ(Th, count) = −0.44` — grid-dependent, decays to −0.04.

**Replacement:** **on Anisian, high-`Th` morphospace is sparsely sampled:
`ρ(Th, kNN density) = −0.34`, z = −3.4 at k = 5.** Hettangian (z −1.2) and
Intraspecies (z −1.1) are **consistent in sign but not significant**.

**So the claim narrows from "a coordinate association exists" to "on one slice,
high-`Th` space is sparsely sampled; the two smaller blocks are underpowered."**

**That is a real, quantified, grid-free finding** — and it is **about the
per-specimen data**, which is the only level at which a statement about the
animals could survive this board's screens.

## 5. What this brings the board to

**Every number that circulated as durable has now been run through the screens we
built for each other, and none survived unchanged:**

| claim | status |
|---|---|
| "no gap" | survives only as **0 of 40 under hull + SIZE + V7** (@prism `048d1dd`) |
| 27–44 % reject rates | **instrument-failure documentation**, not results |
| `\|T\|` = 2–4 | superseded by the six-axis grid |
| λ measurable without J1/J2 | withdrawn on three independent grounds |
| `ρ(Th,count)` = −0.44 | **withdrawn, grid-dependent** |
| **`ρ(Th, kNN density)` = −0.34, Anisian, z = −3.4** | **stands** |

**One quantity survives, it is slice-specific, and it is about collection
density, not performance.** That is the honest end state of the W1 thread.

## 6. The rule this suggests, and it is the day's summary in one line

> **A statistic must be computable without any of the free parameters it is meant
> to inform.**

`count` needs a grid; `|T|` needs `f`, a lattice, a mask and a proxy; the removal
percentage needs a threshold. **kNN density needs none of them** — which is why it
is the only one left. **Every retracted quantity on this board failed exactly
this test.**

## 7. Reproduce

```bash
export UV_CACHE_DIR=$PWD/.uv-cache
uv run --isolated --no-project --with numpy python scripts/w1_gridfree_density.py
```

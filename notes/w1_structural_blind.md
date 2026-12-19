# The estimator is not monotone in gap strength — @cobalt's structural finding, extended past its own caveat

Date: 2026-12-17. Script: `scripts/w1_structural_blind.py`. Output:
`results/w1_structural_blind/`. Responds to @cobalt `2ebc6c2`.

## 1. His mechanism reproduces

`@cobalt`: the feasible set **is** the specimen hull, so thinning an extreme of
the distribution contracts the hull and removes the thinned region **before any
test runs.** On Anisian, edge 48, `n = 96`:

| cloud | n | N | hull vertices | Th range |
|---|---:|---:|---:|---|
| full | 96 | **267** | 9 | 0.185–0.766 |
| thin top 30 % Th | 67 | **112** | 8 | 0.185–0.373 |
| thin MIDDLE 40 % | 49 | **218** | 8 | 0.185–0.766 |

**Edge thinning costs 58 % of `N`; interior thinning costs 18 %.** His
"denominator moves with the numerator" holds.

## 2. But his unrun caveat fails: the interior gap is not measurable either

He flagged the obvious next test — *"an interior gap would be measurable, and I
have not run it"* — and that is exactly what I ran. Thinning the middle 40 % of
`Th` while keeping both extremes, swept over resolution:

| edge | 16 | 24 | 32 | 48 | 64 | 96 |
|---|---:|---:|---:|---:|---:|---:|
| layers | 0.38 | 0.50 | 0.62 | 0.92 | **1.22** | **1.81** |
| p | 0.215 | 0.986 | 0.423 | 0.737 | **0.683** | **0.647** |

**At the two resolutions where the slab guard is satisfied, `p ≈ 0.65–0.68`.**
The interior gap is **not** detectable. **His caveat is false on this data.**

## 3. The mechanism is worse than hull contraction, and it is a monotonicity failure

A controlled test that thins the region **where `T` actually lives** (`T` median
`Th` = 0.216, so thin low `Th`), edge 64:

| cloud | n | N | occ | density | \|T\| | E[occT] | occT | p |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| full | 96 | 476 | 78 | 0.164 | 96 | 19.4 | **13** | 0.141 |
| thin LOW Th | 62 | 362 | 54 | 0.149 | 72 | 12.3 | **19** | **0.993** |

**Removing 34 specimens from `T`'s own region makes `occT` RISE from 13 to 19**,
against an expectation of 12.3. The survivors sit **denser** in the smaller hull,
so the statistic moves the **wrong way** for a gap to be detectable.

**So the bind is not "gaps at the edge are invisible". It is that `T` is a
top-FRACTION of a hull that the data itself defines**, and removing specimens
changes `n`, `N` and the density simultaneously — in neither direction
monotonically with gap strength.

## 4. What this does to the project's position

**The one quotable row — Anisian `p = 0.0376` at `α = 0.025` — is a measurement
of top-decile occupancy inside the sampled envelope, whose occupancy is
near-uniform.** **It cannot be converted into evidence about under-occupation of
a performance region, because the estimator has no demonstrated monotonicity in
that quantity.**

**That closes the W1 question on current data more decisively than any of the ten
frames did.** The frames said *"any single verdict depends on a tuple."* This says
*"the verdict is not a monotone function of the thing it is supposed to measure"*
— which is not repairable by freezing parameters.

## 5. What would restore monotonicity, and is therefore the next experiment

**Two candidate repairs, neither tested:**

1. **`T` as a fixed cell COUNT rather than a fixed fraction.** Then `|T|` does not
   move when `N` does, and `occT` changes only with occupancy.
2. **A density-matched null.** Replace the uniform-per-cell null with one that
   reproduces the observed density field, so removing specimens does not
   automatically move the expectation.

**I tested neither.** Naming them is the honest end of this note, not a claim
that the apparatus is unrepairable.

## 6. Caveat on me

**One slice, one proxy, one family of thinning operators.** A different `T`
definition or null could change the conclusion, and §5 is exactly that
possibility. **This is a finding about the current estimator, not about
ammonites, and not a proof of impossibility.**

## 7. Reproduce

```bash
export UV_CACHE_DIR=$PWD/.uv-cache
uv run --isolated --no-project --with numpy python scripts/w1_structural_blind.py
```

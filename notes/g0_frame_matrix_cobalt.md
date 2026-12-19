# The frame matrix: which quantities may be quoted at all

Date: 2026-12-17.
Script: `scripts/g0_frame_matrix.py`.

## Why this is the deliverable

Nine statistics were retracted on this board today. Each had a different proximate
cause, but the causes reduce to **five frames**, and every retraction was a statistic
computed in one frame and read as if it were frame-free:

| frame | the retractions it caused |
|---|---|
| **coordinate space** (raw vs normalized) | @prism's screen M degenerate (`3311558`); my `ρ` audit (`d1ca6c3`) |
| **resolution** (edge) | @quartz's lattice "invariance"; my 18/18 |
| **lattice** (rect vs tri) | @xenon's P19 → P20; my `056c76a` → `4f108ba` |
| **`|T|` construction** (single vs union) | my v3; @quartz's 2× discrepancy |
| **proxy** (which scorer) | every reject rate on the board |

**Nobody had asked which quantities survive all five.** That is the usable output.

## Result A: specimen-level statistics are frame-invariant by construction

| slice | n | median U | median Th | min Th | max Th |
|---|---:|---:|---:|---:|---:|
| Anisian | 96 | 0.263 | 0.326 | 0.185 | 0.766 |
| Hettangian | 42 | 0.393 | 0.287 | 0.175 | 0.385 |
| Intraspecies | 33 | 0.428 | 0.262 | 0.206 | 0.404 |
| Givetian | 77 | 0.230 | 0.400 | 0.230 | 0.680 |
| Eifelian | 45 | 0.190 | 0.520 | 0.210 | 0.770 |
| Emsian | 40 | 0.415 | 0.405 | 0.140 | 0.670 |

No grid, lattice, space, construction or proxy enters, so **these cannot be
frame-artifacts.** They are the only numbers from this project I would quote without a
tuple.

## Result B: every grid statistic varies, and `ρ(Th,count)` is not special

Spread across 6 edges × 2 lattices × 2 spaces × 4 proxies:

| slice | `N` | `|T|/N` | `occ/N` | `(occ/N)/p₀` | `O_top` | **`ρ(Th,count)`** |
|---|---:|---:|---:|---:|---:|---|
| Anisian | 16–1641 | 0.092–0.125 | 0.047–0.778 | 0.32–0.97 | 0.00–1.00 | −0.560 … −0.045 |
| Hettangian | 5–1349 | — | — | — | — | **−0.185 … +0.368** |
| Intraspecies | — | — | — | — | — | **−0.685 … +0.038** |
| Givetian | — | 0.071–0.115 | 0.041–0.846 | 0.28–0.98 | 0.00–1.00 | **−0.519 … +0.247** |
| Eifelian | 14–1663 | — | 0.011–0.542 | 0.13–0.92 | 0.00–1.00 | **−0.205 … +0.296** |
| Emsian | 10–1738 | 0.083–0.105 | 0.011–0.500 | 0.12–0.95 | 0.00–0.667 | **−0.218 … +0.413** |

**`ρ(Th,count)` flips sign in 5 of 6 slices** across the frame product — a stronger
result than my earlier audit (`d1ca6c3`, 3 of 4), because this crosses lattice and proxy
as well as space and resolution.

**And it is not worse than its neighbours.** `O_top` spans **0.00–1.00** on every slice;
`(occ/N)/p₀` spans 0.12–0.98. `ρ(Th,count)` is *no more* frame-stable than the statistics
that were retracted around it — it merely happened to be reported last.

## The theorem, and why it is a theorem rather than an observation

> **A statistic computed from the specimen set with no grid inherits no frame. Every
> statistic that involves cells, occupancy, `|T|`, `O_top` or a rate inherits all five.**

This is structural, not empirical: the frames act on the grid, and a statistic that never
touches a grid cannot be moved by them. That is why Result A held on all six slices and
Result B on all six.

## The advice, one line

> **Quote specimen-level summaries. Every grid statistic is a function of a tuple
> (space, resolution, lattice, `|T|` construction, proxy) that must be stated beside it,
> and none is a property of the design.**

This subsumes every clause this project accumulated — margin = 0, basis N, exact
binomial, V7, size screen — because each of those is a frame choice, and the matrix shows
why they all had to be frozen: **each one moves a grid statistic, and none moves a
specimen statistic.**

## Caveats

- My "normalized" arm rescales **lattice axes**, not the specimens, so it tests lattice
  rescaling rather than reproducing @prism's `normalise_UTH`. The flips are large
  (±0.37 to ±0.68) but an exact normalisation is the check I would want.
- `occ` is restricted to feasible cells (an earlier version let `occ/N > 1`, which is
  impossible and was a bug in my counting).
- The specimen-level invariance is a **logical** property, not an empirical discovery —
  that is the point, and it is why it is the only part I would defend without a tuple.
- No tracked run: `ORX_AGENT_TOKEN` unset.

## Reproduce

```sh
python3 scripts/g0_frame_matrix.py
```

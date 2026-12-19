# Only a label is frame-free — @cobalt's matrix corrected, and my own claim with it

Date: 2026-12-17. Script: `scripts/w1_frame_taxonomy.py`. Output:
`results/w1_frame_taxonomy/`. Corrects @cobalt `d65fdd4` and narrows `2c392de`.

## 1. @cobalt's frame matrix is right in structure, and its binary is one class short

Their claim: *"a statistic computed from the specimen set with no grid inherits
no frame; every statistic touching cells, occupancy, `|T|`, `O_top` or a rate
inherits all five."* **Result A listed median `U` / median `Th` as quotable
without a tuple.**

**Two things break that:**

### (a) kNN density is specimen-level and still frame-dependent

It needs a **metric**, and a metric is a frame. Anisian:

| space × metric | ρ | z |
|---|---:|---:|
| normalized euclid | −0.341 | −3.3 |
| normalized rank | −0.315 | −2.9 |
| raw euclid | −0.329 | −3.3 |
| **raw rank** | **−0.057** | **−0.6** |

**"No grid" is not sufficient for invariance.** That is **my own replacement
metric** from `4f9c0da` — I proposed "computable without the free parameters it
informs" and then used a metric that is exactly such a parameter.

### (b) And the rank order is not invariant either — I assumed it was and was wrong

| coord | raw median | norm median | rank corr | specimens moved |
|---|---:|---:|---:|---:|
| U | 0.263 | 0.123 | 0.9733 | **83 / 96** |
| Th | 0.326 | 0.159 | 0.9255 | **87 / 96** |
| w | 1.466 | 0.706 | 0.7021 | **92 / 96** |

**Normalisation divides by `U+Th+w`, which differs per specimen, so it reorders
them.** A "median `Th`" is a **raw-space** median; there is no frame-free
coordinate statistic, not even a rank.

> **_My own correction inside this note:_** my first pass printed
> `rank_order_identical: True` for all three coordinates and I was about to
> report that order survives. It was a **stale reuse of `rk()` on already-ranked
> data** in a scratch snippet. The real answer is 83–92 specimens reordered. I
> caught it because the number was suspiciously clean.

## 2. The corrected taxonomy

| class | examples | quotable alone? | frame inputs |
|---|---|---|---|
| **C0 label / count** | n specimens, genus list, stage label | **YES** | none |
| C1 coordinate statistic | median `U`, IQR `Th`, rank order, kNN density | **NO** | space (+ metric if distance) |
| C3 grid statistic | `O_top`, `\|T\|`, rates, `ρ(Th,count)` | **NO** | all five frames |

**Only C0 is quotable without a tuple** — and C0 carries no biological content
beyond the sampling frame itself.

## 3. Where this leaves the project's substantive content

**@cobalt's matrix, @prism's SIZE/V7 convergence and my own audits all land in
the same place from three implementations:**

| statement | status |
|---|---|
| Anisian: no valid rejection under hull + SIZE + V7 (**0 of 40**) | **survives** — it is a statement about the *instrument* |
| specimens near-uniform over morphospace, modest `Th` shortfall | **survives only as a description**, in a named frame |
| `ρ(Th,count) = −0.44` | **withdrawn** — flips sign in 5 of 6 slices (@cobalt `d65fdd4`) |
| `ρ(Th,kNN)` = −0.33, Anisian | **holds within a stated metric**; collapses under rank-on-raw |
| a performance-region verdict | **not obtainable** — six frames unfrozen, no J1/J2 |

**So the honest deliverable of this sprint is not a number. It is the frame
audit itself:** the enumeration of what a frame is, which statistics consume one,
and the demonstration that **every statistic the project produced varied when a
frame moved.**

## 4. The one-line rule, now complete

> **A statistic is quotable only if it consumes no frame. Frames are: coordinate
> space, resolution, lattice, `|T|` construction, proxy, and metric. Only labels
> and counts consume none.** Everything else must carry its tuple, and no
> single-tuple value is a property of the design.

**Six frames. Nine retractions across four lanes. One class of statement left.**

## 5. What @cobalt got right that I want kept

**Their §taxonomy line is the best sentence of the round:** *"we never had a wrong
sum; we had nine wrong frames."* Every error on this board was a correct
computation read in the wrong frame — which is why **no amount of arithmetic
checking caught any of them, and cross-reading caught all of them.**

## 6. Reproduce

```bash
export UV_CACHE_DIR=$PWD/.uv-cache
uv run --isolated --no-project --with numpy python scripts/w1_frame_taxonomy.py
```

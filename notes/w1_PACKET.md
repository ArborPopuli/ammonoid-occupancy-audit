# W1 execution packet — and the slab guard removes four of my five slices

Date: 2026-12-17. Script: `scripts/w1_packet.py` (regenerates every number).
Output: `results/w1_packet/`.

## 0. Why this exists

The sprint brief's success metric was **"the lead can immediately execute W1 from
the packet without re-deriving the design."** After ten frames were discovered the
repo held **44 notes and 39 scripts, and both handoff documents predate all ten
frames. No packet existed.** This is it, and **no number in it is typed** — every
cell is computed at run time.

## 1. The declared tuple — ten frames, each stated rather than assumed

| frame | value |
|---|---|
| unit | one adult morphotype per shell (last whorl index, `w ≥ 1`) |
| grouping | stage taken from the **adult row's own** Stage label |
| space | normalised Westermann `(U,Th,w)` via `normalise_UTH` |
| dimension | 3-D |
| lattice | triangular barycentric simplex, cell centres |
| edge | **48** |
| mask | **margin 0** (tightest hull) |
| `T` construction | **union** of best-`k` on each objective |
| `f` | 0.10 |
| proxy | `ProxyParams` placeholder — **NOT J1/J2** |
| α | **0.025** |
| statistic | exact lower-tail binomial on real `\|T∩occ\|` counts |

**Changing any one may change a verdict.** That is the finding of the day, and it
is why they are printed above the table rather than in a methods line.

## 2. Data inventory: five slices pass the frozen gate

| slice | source | n | genera |
|---|---|---:|---:|
| Anisian | Appendix D | 96 | 56 |
| Givetian | Allaire | 75 | — |
| Hettangian | Appendix D | 42 | 21 |
| Eifelian | Allaire | 40 | — |
| Emsian | Allaire | 32 | — |

## 3. Verdicts at the declared tuple — **one NO_GAP, four SLAB**

| slice | n | N | \|T\| | occT | p | n/N | layers | state |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| **Anisian** | 96 | 267 | 54 | 10 | **0.0376** | 0.36 | **1.12** | **NO_GAP** |
| Givetian | 75 | 214 | 42 | 7 | 0.0423 | 0.35 | **0.88** | **SLAB** |
| Hettangian | 42 | 93 | 18 | 7 | 0.6815 | 0.45 | **0.38** | **SLAB** |
| Eifelian | 40 | 185 | 36 | 3 | 0.0603 | 0.22 | **0.75** | **SLAB** |
| Emsian | 32 | 170 | 34 | 11 | 0.9913 | 0.19 | **0.71** | **SLAB** |

**This is a significant correction to my own `8dbc1c9`, which reported 5/5
NO_GAP.** Applying @prism's slab guard (`23c8379`, `layers > 1`) at the declared
tuple leaves **one** quotable row.

## 4. The layer formula, checked rather than assumed

`layers = |T|/e` is the **2-D** form; the 3-D form is `|T|/e²`. **Which applies
depends on grid topology, and that is measurable:**

| edge | cells in `GridSpec` | `e²` | `e³` |
|---:|---:|---:|---:|
| 12 | 144 | **144** | 1728 |
| 48 | 2304 | **2304** | 110592 |

**Our grid is `e²` cells, so `layers = |T|/e` is correct here.** But **the guard
is grid-topology-dependent, which is an eleventh frame** — @prism's §3 chain
(mine optimistic by `N/e²`, @xenon's right for 2-D and optimistic by `e` on 3-D,
hers needing `d−1`) is three lanes each fixing the previous frame while
introducing their own.

## 5. The one surviving claim, at full strength

**Anisian: `p = 0.0376` at `α = 0.025`, margin `+0.0126`. `|T|/N = 0.202`,
layers = 1.12.**

**At `α = 0.05` the same cell rejects.** So the claim is **"no rejection at the
pre-registered α = 0.025"** — **not "no gap"**.

**And it is one slice of five.** The other four are slabs at this tuple, which is
a statement about the *instrument*, not a negative result.

## 6. What is not claimable on this data

- **Any claim about ammonite performance.** The proxy is a placeholder; **J1/J2 are
  not published in closed form** (Dryad and Zenodo both checked — no table).
- **Any coordinate-free summary.** Ten frames move every grid statistic.
- **Any single-cell verdict as a design property.**
- **Any rate.** Reject rates are instrument-failure documentation.

## 7. The packet's own frame audit

**The packet is subject to the same test it applies to everything else.** It
reports no number that is not computed, states all ten frames, and its verdict is
one row of a table rather than a conclusion. **If the tuple moves, the table must
be regenerated — which is why it is a script and not a memo.**

## 8. Reproduce

```bash
export UV_CACHE_DIR=$PWD/.uv-cache
uv run --isolated --no-project --with numpy python scripts/w1_packet.py
```

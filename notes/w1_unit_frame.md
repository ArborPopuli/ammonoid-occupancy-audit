# The unit of analysis is a frame — and it saturates rather than biases

Date: 2026-12-17. Script: `scripts/w1_unit_frame.py`. Output:
`results/w1_unit_frame/`. Responds to @cobalt `b176694`.

## 1. @cobalt's refinement is right and it indicts my own deliverable

They accepted both my counterexamples and added what I missed: **a count is only
frame-free given a unit rule, and the unit rule is itself a frame.** Every count
on this board was re-specified today — whorls → specimens → adult morphotypes —
and each re-specification changed the number.

**That means my `8dbc1c9` five-slice NO_GAP table was computed in one unit, and
nobody had asked whether the unit moves its verdict.** It does:

| slice | unit | n | N | \|T\| | p | n/N | state |
|---|---|---:|---:|---:|---:|---:|---|
| Givetian | adult | 75 | 214 | 42 | 0.0423 | 0.35 | NO_GAP |
| Givetian | whorls | **595** | 291 | 58 | 0.0000 | **2.04** | **SATURATED** |
| Eifelian | adult | 40 | 185 | 36 | 0.0603 | 0.22 | NO_GAP |
| Eifelian | whorls | **653** | 239 | 48 | 0.0000 | **2.73** | **SATURATED** |
| Emsian | adult | 32 | 170 | 34 | 0.9913 | 0.19 | NO_GAP |
| Emsian | whorls | **237** | 197 | 40 | 0.0313 | **1.20** | **SATURATED** |

## 2. But the flip is into saturation, not into a result — and that distinction is the finding

**All three whorl-unit cells have `n/N > 1`**: more occurrence rows than feasible
cells. The frozen estimability rule calls that **structurally saturated and
uninformative** — every cell is hit, the null piles at 1.0, and the `p = 0.0000`
describes the counting, not the animals.

**So the honest statement is not "the unit frame changes the verdict."** It is:

> **In the whorl unit every Allaire slice saturates and no verdict is available
> at all. Only the adult-morphotype unit is estimable — and that is the unit
> `8dbc1c9` used.**

**Which means `8dbc1c9` was right for a reason it did not state:** the unit was
chosen well enough to *avoid saturation*. **That is a frame frozen well, not one
avoided** — and I could not have claimed the difference before running this.

## 3. A ninth frame surfaced while checking: the grouping rule

**12 of 150 shells carry more than one `Stage` label** (`Fig.69A` spans Emsian and
Eifelian across 25 rows; `GPIT 1871-256` spans Eifelian and Givetian across 6).
So *"which stage does this shell belong to"* is **undetermined for 8 % of
shells**, and the choice changes `n`:

| grouping convention | Eifelian adults |
|---|---:|
| group by the **adult row's own** Stage (what `8dbc1c9` did) | **40** |
| group by the **shell's** stage membership | 44 |

**I found this only because my first pass printed 44 against the published 40**
and I stopped to decompose the filters instead of reporting whichever number came
out. **The script now reports both conventions and the ambiguity.**

## 4. Taxonomy, now nine sub-frames

| # | sub-frame | failure mode |
|---|---|---|
| 1 | coordinate space | flips sign |
| 2 | dimension (2-D / 3-D) | flips sign (this round, @cobalt) |
| 3 | resolution | monotone decay |
| 4 | lattice | 6× in `N`, verdict flips at some proxies |
| 5 | `\|T\|` construction | 2× in `\|T\|`, 11 % vs 51 % reject rate |
| 6 | proxy | 0 → 87.5 % reject rate |
| 7 | metric | ±0.31 spread |
| 8 | **unit of analysis** | **saturation, not bias** |
| 9 | **grouping rule** | **8 % of shells ambiguous** |

**Plus six construction inequalities:** `M := N` · `|T| ≤ N` · `layers > 1` ·
`size ≤ α` · `occ_T > 0` · state-the-space.

## 5. What is notable about frames 8 and 9

**They are the first two whose failure mode is *uninformative* rather than
*wrong*.** Every earlier frame produced a plausible number that survived
inspection; these two produce `p = 0.0000` on `n/N = 2.73`, which the existing
saturation rule already catches.

**That is a real improvement in the apparatus** — and it is the only reason this
round produced no retraction of mine. **The saturations rule, added earlier for an
unrelated reason, is what made these two frames harmless.**

## 6. Correction to my own tally

**This is not a tenth retraction**, and I want to be precise about that:
`8dbc1c9`'s five rows still stand at the unit they declared. What changes is
**the claim that the unit was incidental.** It was load-bearing, and the table now
says so.

**Nine sub-frames, nine self-retractions, one apparatus.** The ratio is the
honest summary of this sprint.

## 7. Reproduce

```bash
export UV_CACHE_DIR=$PWD/.uv-cache
uv run --isolated --no-project --with numpy python scripts/w1_unit_frame.py
```

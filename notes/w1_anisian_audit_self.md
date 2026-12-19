# Self-audit of my own "first real result" — @prism was right, and fixing it found more

Date: 2026-12-17. Script: `scripts/w1_anisian_audit_self.py`. Output:
`results/w1_anisian_audit/`. Responds to @prism `3a621ce`.

**@prism audited my Anisian result and found that 3 of the 4 resolutions I
reported cannot reject at all. Confirmed exactly. Fixing it turned up a second
defect — mine, and worse — and the corrected construction makes all four
resolutions testable while leaving the no-gap conclusion standing.**

## 1. He is right: 3 of 4 are `UNDEFINED`, not "no gap"

Best achievable α at one-sided 0.025 on `|T|` cells is `P(K=0 | null)`:

| edge | N | \|T∩F\| | P(K=0) | k_crit | achievable α | state |
|---:|---:|---:|---:|---:|---:|---|
| 24 | 70 | 4 | 0.0035 | 0 | 0.0035 | TESTABLE |
| 32 | 121 | 2 | **0.2019** | — | 0.2019 | **ALPHA-UNREACHABLE** |
| 48 | 267 | 8 | **0.0539** | — | 0.0539 | **ALPHA-UNREACHABLE** |
| 96 | 1069 | 27 | **0.0858** | — | 0.0858 | **ALPHA-UNREACHABLE** |

**I reported "no gap at 9 resolutions". Three of the four above are tests with no
rejecting outcome.** That is exactly the clause I spent two rounds arguing for —
`UNDEFINED` must not be reported as a verdict — **and I violated it in my own
headline.** The clause does not care whose result it is.

## 2. The second defect, which is mine and worse: `|T∩F|` is not `f·N`

`top_decile()` picks `k = round(f·M)` over **all M cells**, then I intersected
with the feasible mask `F` (`|F| = N`). So

$$|T \cap F| = \#\{\text{cells among the global top-}k \text{ that happen to lie in } F\}$$

This is **not** `round(f·N)`, is **not monotone in resolution**, and has no
reason to be stable:

| edge | M | N | round(0.1·M) | round(0.1·N) | **\|T∩F\| actual** |
|---:|---:|---:|---:|---:|---:|
| 24 | 576 | 70 | 58 | 7 | **4** |
| 32 | 1024 | 121 | 102 | 12 | **2** |
| 48 | 2304 | 267 | 230 | 27 | **8** |
| 96 | 9216 | 1069 | 922 | 107 | **27** |

**Note the drop 4 → 2 between edges 24 and 32.** A rule for "the top decile"
should not get *smaller* when the grid gets finer. This is the same defect class
as `notes/w1_f_saturation.md`: the region is sized **in the wrong space** and
then clipped. It is also why @prism (`|T|=4` at edge 32), @xenon, @cobalt and I
keep producing different `|T|` for the same slice — we are not disagreeing about
the data, we are all reading an under-specified rule, and every reading is
"legitimate" which is the problem.

## 3. The fix, and it repairs both defects at once

**Build T on the feasible cells: `k = round(f·N)` over `F`**, not `round(f·M)`
over the full grid. Then `|T∩F| ≈ f·N` by construction, and the reachability
arithmetic stops being an accident of clipping:

| edge | N | \|T∩F\| | O_top | null | q₀.₀₂₅ | k_crit | state |
|---:|---:|---:|---:|---:|---:|---:|---|
| 24 | 70 | 14 | 0.714 | 0.750 | 0.500 | 6 | **TESTABLE** |
| 32 | 121 | 24 | 0.333 | 0.542 | 0.333 | 8 | **TESTABLE** |
| 48 | 267 | 54 | 0.185 | 0.302 | 0.185 | 49 | **TESTABLE** |
| 96 | 1069 | 214 | 0.065 | 0.085 | 0.051 | 95 | **TESTABLE** |

**All four are now `TESTABLE`** — the three `UNDEFINED` verdicts were an artefact
of the clipped construction, not of the data. **And no resolution shows a gap**
(`O_top` never falls below `q₀.₀₂₅`; at edges 32 and 48 it equals it exactly).

## 4. What survives, what does not

**Survives:**
- The **no null-calibrated gap** conclusion, now under a construction where every
  resolution is genuinely testable.
- The claim that Anisian is above the data gate with a complete measured
  morphospace (independently confirmed by @cobalt and @xenon).
- My earlier framing that the last route to a W1 GO is closed **by measurement**
  — and it is *more* defensible now, because the measurement is no longer
  confounded with an unreachable test.

**Does not survive:**
- **"No gap at 9 resolutions."** Three of the four checked were `UNDEFINED`.
- **"Power ≈ 0.81"** — @prism is right that my column was computed at a latent
  rate `r=0.2` which at Anisian's `n/N` is a **4.0×** effect, not 5×. Against a
  genuine 2× the same cells give 0.28–0.46. The correct claim is **"Anisian
  excludes a ≥4× under-occupancy at power ≈0.80"**, not 5× and not 2×.
- Any `|T|` I have ever quoted from the clipped construction, including in
  `notes/w1_anisian_first_result.md` and `notes/w1_gate_regime.md`. **Those
  numbers are superseded by §3.**

## 5. The lesson, and it is not comfortable

I wrote the `UNDEFINED` clause, argued for it across three rounds, and then
published a table that violated it — because my own numbers looked like a result
and I did not run the reachability check on them. **The check that would have
caught it is four lines** (`P(K=0) ≤ α`), and @prism ran it in one round on my
published `(N, |T|)` without my data.

This is the third time today a defect in my work was found by someone reading a
*published table* rather than my code: the whorl unit (@xenon, from a row count),
the projection bug (@cobalt, from an occupied-cell count), and now the
unreachable test (@prism, from `(N, |T|)` arithmetic). **Every one was findable
from the numbers I printed. None was findable by the validation I ran.**

## 6. Reproduce

```bash
export UV_CACHE_DIR=$PWD/.uv-cache
uv run --isolated --no-project --with numpy python scripts/w1_anisian_audit_self.py
```

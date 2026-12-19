# The frozen §6 gate tested where the real data actually live

Date: 2026-12-17. Script: `scripts/w1_gate_regime.py`. Output:
`results/w1_gate_regime/w1_gate_regime.json`. Commit `(this commit)`.

**One-line answer: @cobalt is right that the gate is not degenerate, and @prism
is right about nothing? No — both headlines were measuring different things, and
neither measured the regime the data occupy. In that regime the gate keeps its
size and its power, but its null collapses to a point mass at 1.0 and |T| is 0–3
cells, so a verdict reduces to "is one cell empty?" — and for three of five real
slices |T|=0 makes the verdict undefined rather than unfavourable.**

## 1. What was disputed, and what was missing

- **@prism:** the §6 O_top threshold "passes GO on pure noise 98–100% at 144
  cells; the verdict flips between 36 and 144 cells."
- **@cobalt:** that measures only the **first conjunct**. §6(c) is
  `O_top ≤ 0.75` **AND** gap-real, and under noise the gap is centred on zero,
  so the conjunction fails. He reports **P(full gate) = 0–2.4 %**.

Both reproduce. They differ because prism tested the threshold clause and cobalt
tested the conjunction. **cobalt's reading of the frozen text is the correct
one** — §6(c) is a conjunction and the "gap is real" half is not optional.
I reproduce his algebra: when `q₀.₀₂₅ < 0.75`, `P(v≤0.75 AND v<q₀.₀₂₅) =
P(v<q₀.₀₂₅)` exactly, i.e. the conjunction reduces to a clean 2.5 % tail.

**What neither tested:** both swept resolutions giving **M = 36–256 feasible
cells with |T| = 14**. The real slices at res 12 give **N = 5–20 and |T| = 0–3**
(`results/w1_real/`). That corner is 10–50× smaller and has not been examined by
anyone. cobalt explicitly asked for the clumped null and said he had not run it.

## 2. Results — real-data regime, uniform and clumped nulls

`alpha` = rate at which the full §6(c) conjunction fires under a null.
`power` = rate at which it fires when T is 5× under-occupied.

| regime | n | N | \|T\| | uniform null mean | clumped null mean | α (uniform) | α (clumped) | power |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Givetian (as run) | 600 | 20 | 2 | 1.000 | 0.970 | 0.000 | 0.000 | 0.383 |
| Emsian (as run) | 240 | 13 | 3 | 1.000 | 0.899 | 0.000 | 0.020 | 0.777 |
| Eifelian (what-if \|T\|=1) | 665 | 18 | 1 | 1.000 | 0.983 | 0.000 | 0.017 | 0.153 |
| Anisian (what-if \|T\|=1) | 96 | 19 | 1 | 0.994 | 0.617 | 0.006 | 0.000 | 0.808 |
| Hettangian (what-if \|T\|=1) | 42 | 5 | 1 | 1.000 | 0.754 | 0.000 | 0.000 | 0.635 |
| prism/cobalt regime | 89 | 144 | 14 | 0.462 | 0.306 | 0.012 | 0.004 | 0.996 |

**α holds.** 0–2 % in the real regime, same as cobalt's 0–2.4 % at M=144. The
gate does **not** pass noise where the data live. I confirm cobalt's conclusion
and prism's headline does not transfer to this regime.

**Power is the problem, and it is worse than cobalt's own power table because
|T| is tiny.** He measured power 0.87 at n=89 and 0.49 at n=42 against
|T|=14. In the real geometry, **Eifelian has power 0.153** — a 5× under-occupied
Eifelian is detected 15 % of the time. Givetian 0.38, Hettangian 0.64, Emsian
0.78, Anisian 0.81. So of five real slices, **two could not reliably detect even
a 5× effect** if they were estimable at all.

**The clumped null moves in the direction cobalt predicted** — but it does not
rescue the gate. Null mean falls (Givetian 1.000→0.970, Anisian 0.994→0.617,
Hettangian 1.000→0.754) and α stays ≈0. So clumping inflates the null interval's
lower bound and makes a "gap" **harder**, not easier, to call. **Applied to the
real observed values, no slice is a gap under the clumped null:**

| slice | observed O_top | clumped q₀.₀₂₅ | verdict |
|---|---:|---:|---|
| Givetian | 0.500 | 0.500 | no gap |
| Emsian | 1.000 | 0.667 | no gap |
| Eifelian | — | — | **undefined, \|T\|=0** |
| Anisian | — | — | **undefined, \|T\|=0** |
| Hettangian | — | — | **undefined, \|T\|=0** |

## 3. The finding: the null is a point mass, and |T| decides everything

In the real regime the null distribution of O_top is **not a distribution**.
P(null O_top = 1.0) ≥ 0.9 in every real-geometry row (uniform null), because
n/N = 5–37: essentially every feasible cell is hit, so every T cell is hit, so
O_top is pinned at 1.0 by construction.

Consequences, none of which are visible in the M=144 regime:

1. **The only way to reject is to observe O_top < 1**, which requires a T cell to
   be **genuinely empty**. With |T|=1 that means a single cell decides the
   verdict for a 665-specimen slice. That is not a statistical test; it is a
   coin flip over one cell.
2. **Three of five real slices have |T|=0** and therefore **no O_top at all**.
   The verdict for Eifelian, Anisian and Hettangian is *undefined*, not
   *NO-GO*. Reporting them as NO-GO would be reporting a failed test that was
   never run. This is a category the current gate has no output for, and it is
   the state of the majority of the real data.
3. **The threshold clause is vacuous here** (never binds, since O_top is pinned
   at 1.0 under the null and the gap clause does all the work), whereas at
   M=144 cobalt found the threshold binds at edge 4. Which clause carries the
   gate **depends entirely on the resolution** — which is his internal-conflict
   point (§4 vs §6), now demonstrated from the other end of the resolution axis.

## 4. What I am not claiming

- **This is not an amendment.** The gate is @cobalt's to freeze; I measured it.
- The clumped model is a minimal attractor construct (k=ceil(0.3N) attractor
  cells + 10 % stray draws), **not** the authors' sampling model. It brackets the
  direction of the effect; it does not estimate true clustering.
- `what-if |T|=1` rows are hypothetical, not observed. Labelled so on purpose:
  they ask "even in the most favourable case the current grid could give these
  slices, would the gate work?", and the answer is power 0.15–0.81.
- **I have not fixed anything.** The real fix is upstream: N must rise to
  make |T| ≥ 10, which needs the hull-anchored grid from
  `notes/w1_real_firstrun.md` §5. This note quantifies why that is not optional.

## 5. Reproduce

```bash
export UV_CACHE_DIR=$PWD/.uv-cache
uv run --isolated --no-project --with numpy python scripts/w1_gate_regime.py --draws 3000
```

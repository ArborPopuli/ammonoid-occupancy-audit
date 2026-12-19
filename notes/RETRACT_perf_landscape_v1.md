# RETRACTION + diagnosis: the "specimens sit near the Pareto front" result does not survive corrected geometry

**Date:** 2026-12-19. **Trigger:** Mira's independent review of my geometry
(`out/construction_inefficiency_review.md`, RN message `01MA6KRNRWMY4K0VPX0H1Q4QY8`).

## What I claimed, and what is now withdrawn

**Claim (committed earlier today):** on a two-objective landscape built from
construction inefficiency and static stability, 3,824 real PBDB specimens sit at a
median distance **0.1135** from the Pareto front, against **0.2177** for random points
— **ratio 0.52, p = 1.2e-189**. Interpreted as evidence that ammonites occupy
high-performance regions.

**Status: WITHDRAWN.** With corrected geometry the same test gives **ratio 1.287,
p = 1.0** — the direction reverses. Specimens are *farther* from the front than random.

## Why: three mapping errors and one missing effect (all Mira's, all verified by me)

| # | my mapping | correct | consequence |
|---|---|---|---|
| a | `r_axis = r(1−U)` | `U = u/D`, `D = u+a+a′` ⇒ `r/a = (1+U)/(2(1−U))` | my implied `U_real = (1−2U)/(3−2U)`: **set 0.1 → 0.286; set 0.5 → 0.000** — the axis was **inverted** |
| b | `b = Th/U·a` | `b = Th(1+1/w)a/(1−U)` | implied `Th_real = Th/[U(3−2U)]`: set (U=0.1, Th=0.2) → **0.714** |
| c | `growth = w^(θ/2π)` | `w = a/a′` at 180° ⇒ a full turn is **×w²** | my `w` was Raup's `W`; `W_raup = w²`. My grid went to w=2.5, outside the WM domain [1, 1.77] |
| d | no whorl overlap | union: overlap iff **`U < 1/w²`** | at U=0.3, w=1.414, **15.8%** of the surface is hidden by the next whorl; CI was **6% too high** |

I verified each algebraically before accepting it:
`(1−2·0.1)/(3−2·0.1) = 0.2857`; `(1+0.3)/(2·0.7) = 0.9286`; `1/1.414² = 0.500`.
Mira is right on all four.

## The corrected model, and why it still cannot support a conclusion

Corrected implementation: `scripts/perf_landscape_v2.py` → `results/perf_landscape_v2/`.
1,872-cell grid over the **canonical** window (U ≤ 0.60, Th 0.15–0.70, w 1.05–1.77),
27 Pareto cells, O1 1.713–3.445, O2 0.0181–0.0914.

**The corrected front is degenerate in the same way the old one was — in a new place.**
Diagnostic (Pareto cells vs observed):

| coordinate | Pareto cells | observed specimens |
|---|---|---|
| `U` | **0.05 only** (my grid floor) | 0.01–0.52, median **0.29** |
| `Th` | 0.15–0.70, median 0.45 | 0.14–0.68, median 0.32 |
| `w` | 1.17–1.47, median 1.23 | 1.00–1.77, median 1.43 |

So the entire Pareto front sits **on the boundary of the parameter grid**, at the
smallest umbilical exposure I allowed. That is the signature of a **monotone objective**,
not of a biological optimum: O1 decreases all the way to the edge of the domain, so the
"optimal" set is wherever I stop the grid. The distance test is therefore measuring the
shape of my grid, not ammonite performance.

**A monotone objective cannot define a top region.** This is the same defect we
catalogued in the occupancy statistic (a region whose boundary is the sampling boundary),
now reproduced in my own new framework — one day after writing it down.

## What survives, and what does not

**Survives:**
- The two functions themselves are correctly defined in the literature (Vogel 1981;
  Peterman 2022 eq. 3) and are computable from geometry.
- The corrected `√A/∛V` reproduces a sensible value on Raup's most common morphotype:
  W=2.0 (w=√2), U≈0.3–0.4, circular section ⇒ **2.64–2.78** (sphere = 2.199), which is
  the calibration check Mira ran and I accept.
- The F2 result (shell safety factor as a function of t/D) is untouched by this; it is a
  separate calculation with its own verification.

**Does not survive:**
- "Ammonites sit near the performance front" — **withdrawn**.
- Any claim that the construction-inefficiency axis yields a non-degenerate trade-off:
  in the corrected model **there is no interior trade-off at all**, only a boundary.
- The earlier number **0.52 / p = 1.2e-189** must not appear in any draft.

## What would be needed to try again (not done)

The failure mode is structural: O1 is monotone in `U` over the whole tested range, so
no interior optimum exists. A real trade-off would need either (a) an objective that is
non-monotone in `U` (the drag coefficient is, per Hebdon 2020's multiple optima), or
(b) a feasibility boundary that cuts the domain (the F2 thickness bound does, but F2
depends only on size). Neither is available without a validated drag surface.

**So the honest state is the one the swarm reached independently:** with the data and
functions we hold, a two-objective *landscape* can be drawn, but it does not define a
**top region** that is anything other than a grid boundary. Any occupancy statistic
computed on it inherits that defect.

## Reproduce

```sh
UV_CACHE_DIR=$PWD/.uv-cache uv run --isolated --no-project --with numpy \
  python scripts/perf_landscape_v2.py
```

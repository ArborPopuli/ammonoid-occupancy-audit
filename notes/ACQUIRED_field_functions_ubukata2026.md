# ACQUIRED — how the field actually defines its performance functions (Ubukata 2026 review)

**Date:** 2026-12-19. **Source:** Ubukata, T. 2026, "Functional Morphospace Analysis of
Molluscan Shells", in *Marine Mussels and Molluscs* (Springer), ch. 8, pp. 135–151,
doi:10.1007/978-981-92-0331-4_8 — **open access**, 17 pp, archived at
`refs/ubukata2026_functional_morphospace_ch8.pdf` (text in `refs/text/`).

This is the review the project needed: it states **which functions the field uses**, how
each is computed, and what each study found. It answers "别人用什么函数、怎么算" directly.

## 1. The field's standard performance functions (all of them)

| function | how it is computed | who | does it need CFD? |
|---|---|---|---|
| **construction efficiency** | ratio of internal shell volume to shell-material volume | Raup & Chamberlain 1967; Raup 1967 | **no** — geometry only |
| **construction inefficiency** | `√(surface area) / ∛(volume)` (Vogel 1981) | Parent et al. 2020 | **no** — geometry only |
| **hydrostatic stability** | relative distance from centre of volume to centre of mass, over shell diameter | Raup 1967 | **no** — needs mass distribution |
| **aperture orientation** | angle of the CG–CB line under neutral buoyancy | Swan & Saunders 1987; Saunders & Shapiro 1986 | **no** — buoyancy model |
| **drag coefficient** | tank experiments on shell models | Chamberlain 1981 | physical, not numerical |
| **drag coefficient (CFD)** | numerical flow, contoured on Westermann ternary space | Hebdon et al. 2020 | **yes** |
| **septal safety factor** | breaking stress / max principal stress (FEA) | Daniel et al. 1997; Hassan et al. 2002; Lemanis 2016, 2020 | FEA (solid) |

**This is the key finding for us.** Three of the seven standard functions
(construction efficiency, construction inefficiency, hydrostatic stability) need **no
fluid solver at all** — they are pure geometry. We have been treating CFD as the only
route to a performance axis, and it is not.

## 2. What each study concluded (the prior expectations we must not re-derive)

- **Raup 1967**: from >400 ammonoid genera, ammonoids occupy a **small region** of
  W–D space, most commonly around **W ≈ 2.0 and 0.3 ≤ D ≤ 0.4**. He tested
  construction efficiency and hydrostatic stability against that distribution and
  concluded **neither alone explains it**. Note the shape of his argument: two
  candidate functions, both computed, both insufficient — the same structure our
  project set out to test.
- **Chamberlain 1981**: tank-measured drag; the **minimum drag** region
  (W ≈ 1.9, 0.35 ≤ D ≤ 0.42) **coincides with the most abundant shapes**. This is the
  one positive "optimality" result in the ammonoid literature, and it is the thing
  our negative result sits against.
- **Hebdon et al. 2020**: CFD on Westermann space found **multiple optima** and that
  the landscape **changes with swimming velocity** — so "the optimum" is not one place.
- **Daniel et al. 1997**: FEA on septa; more complex septa → **lower** safety factors
  (counter-evidence to the Buckland hypothesis), though on an oversimplified model.
- **Lemanis 2016/2020**: FEA on CT-derived real shells; the "Buckland hypothesis" is
  **rejected** — septal complexity does not raise resistance to hydrostatic pressure.
- **Parent et al. 2020**: construction inefficiency **increases with whorl overlap**.

## 3. A computable second axis we did not have — verified locally today

The review defines `construction inefficiency = √A / ∛V` (Parent et al. 2020). I
implemented a minimal logarithmic-helicospiral shell from the Westermann triple
(`U`, `Th`, `w`) — an elliptical generating curve swept along a spiral — and computed
A and V by integration (`scripts/shell_geometry_from_westermann.py`,
`results/shell_geometry/`).

**It works, analytically, with numpy only, in under a second for 27 shapes:**

| varying | construction inefficiency `√A/∛V` |
|---|---|
| `U` = 0.1 / 0.3 / 0.5 | 2.937 → 2.662 → 2.619 |
| `Th` = 0.2 / 0.4 / 0.6 | 2.842 → 2.662 → 2.667 |
| `w` = 1.3 / 1.8 / 2.5 | 2.838 → 2.662 → 2.503 |

**The function responds to all three coordinates** — it is not a degenerate proxy of a
single axis (unlike F2, which turned out to depend on shell diameter alone). And it is
the *same* quantity the field has used since Raup 1967, so it is not our invention.

**This is the first candidate second objective in this project that is (a) computable
from data we actually hold, (b) not a placeholder, and (c) not contradicted by the
literature.**

## 4. What this does *not* buy

- It is still a **geometric** quantity, not a hydrodynamic one. It measures the cost of
  building the shell, not the cost of swimming it.
- The absolute values depend on my spiral parameterisation and the fixed relative wall
  thickness (0.05); only **relative ordering** should be read from it, and the
  parameterisation must be validated against a published shape set.
- It does not resolve the J1/J2 gap for *drag*. Drag still needs either the unrecovered
  coefficients or CFD.
- The literature already shows construction efficiency **alone does not explain**
  ammonoid occupancy (Raup 1967). So this cannot rescue the original hypothesis; it can
  only give the project a real second axis to test the *estimator* on.

## 5. Consequence for the plan

The honest re-reading of the field is:

> Ammonoid functional morphospace has **seven standard functions**; most are geometry,
> one is tank experiment, one is CFD, one is FEA. Our project behaved as though only
> CFD existed, and stalled on it. The cheaper functions are computable today.

So the local CFD question changes: **CFD is needed only for the drag axis.** Everything
else can be computed now, on this machine, without installing anything.

## Reproduce

```sh
UV_CACHE_DIR=$PWD/.uv-cache uv run --isolated --no-project --with numpy \
  python scripts/shell_geometry_from_westermann.py
```

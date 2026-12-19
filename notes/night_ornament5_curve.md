# Night task P1 — the five ornamented models: what ornament coarseness does to hydrodynamics

**Date:** 2026-12-18 night. **Source:** Peterman et al. 2025, *Paleobiology*
(doi:10.1017/pab.2025.10053): main-text Table 1, SI Tables S8 (inertia,
vacuum period), S9 (damped-oscillation fit), S13–S14 (drag coefficients at two
model scales).
**Script:** `scripts/night_ornament5_curve.py` → `results/night_ornament5/`.
**n = 5 theoretical models. Descriptive only — no inference, no p-values.**

## What the five models are

All share the same first-order conch (Westermann centre: U 0.305, W 1.452,
Th 0.457, diameter 17.5 cm) and differ only in ornament, parametrised by
amplitude Aorn/Wh and angular spacing θorn:

| model | Aorn/Wh | θorn (°) | ornament coarseness index Ic |
|---|---:|---:|---:|
| Smooth | 0.0000 | — (1/∞) | 0 |
| Fine | 0.0110 | 2 | 0.061 |
| Medium | 0.0495 | 9 | 1.24 |
| Coarse | 0.0990 | 18 | 4.95 |
| Very coarse | 0.1980 | 36 | 19.8 |

**Correction added 2026-12-19.** The functional form of Ic is *not* stated in the
paper, and I first read it as an amplitude-to-spacing ratio. It is a **product**:
fitting `Ic = k · (Aorn/Wh) · θorn` across the five rows gives `k = 1/0.36 = 2.778`
with residuals of 2–3 significant figures. The measured Dataset S1 uses a
**different constant**, `k = 1/360` (`notes/night_dataset_s1.md` §0). Two scalings
for the same index in two places; both internally consistent, neither declared.

## Result 1 — everything about static stability rises monotonically with ornament

Spearman ρ against coarseness order, n=5:

| quantity | ρ | values (Smooth → Very coarse) |
|---|---:|---|
| `St` (hydrostatic stability index) | **+1.0** | 0.044 → 0.048 → 0.049 → 0.049 → 0.049 |
| `DBM` (centre-of-buoyancy–mass distance, mm) | **+1.0** | 4.27 → 4.62 → 4.77 → 4.85 → 4.98 |
| `Ap` (projected area, cm²) | **+1.0** | 90.0 → 91.5 → 95.9 → 101.4 → 111.9 |
| `I` (total moment of inertia, animal, kg·m²) | **+1.0** | 3.00e-3 → 3.06e-3 → 3.19e-3 → 3.34e-3 → 3.67e-3 |
| vacuum oscillation period (s) | **+1.0** | 1.75 → 1.76 → 1.77 → 1.78 → 1.82 |

**Damping coefficient γ (full stability, St=0.044): ρ = +0.9**
0.1442 → 0.1435 → 0.2150 → 0.3510 → 0.3860 s⁻¹ (Fine is the one slight reversal).
Damping ratio ζ = γ/(2ω) gives the same ordering (0.0203 → 0.0203 → 0.0308 →
0.0517 → 0.0574). The paper reports all pairwise damping differences significant
except Smooth–Fine at full stability (non-overlapping 95% CIs, SI Table S9).

## Result 2 — drag is NOT monotone; medium ornament is *lower* drag than smooth

Cd at 17.5 cm shell diameter, 0.25 body-lengths/s (Re 6853):

| model | Cd | vs smooth |
|---|---:|---:|
| Smooth | 0.425 | — |
| Fine | 0.413 | −2.8% |
| **Medium** | **0.398** | **−6.4%** |
| Coarse | 0.413 | −2.8% |
| Very coarse | 0.494 | **+16.2%** |

Spearman ρ = **+0.3** at every speed and at both model scales — i.e. **no monotone
trend**. The shape is U-shaped: medium ornament reduces drag modestly, very coarse
raises it substantially. This matches the authors' own statement (p. 13 of the
article): very coarse ornamentation increases Cd by ~10–16% over smooth, while
"other ornamentation categories generally experience slight reductions in drag
coefficients (up to nearly 10%)".

## What this means for the project (and what it does not)

1. **This is the first measurement in the project that is not a placeholder.**
   These are published CFD values on real 3D-printed models at known Reynolds
   numbers — unlike the coordinate-rankers used as `ProxyParams` in the W1 tests.
2. **It is not a performance *landscape*.** It is **5 points along one line**
   (ornament coarseness at a single Westermann centre, one body chamber length,
   one size). It cannot define a top-decile region, cannot be tested for occupancy,
   and must not be used as `T`.
3. **The one thing it can do** is serve as a *shape prior* for what an ornament
   term would look like if added to a surface: monotone in stability, non-monotone
   (U-shaped) in drag. That is a hypothesis for a future landscape, not a result.
4. **Sample size warning:** n=5, one conch shape, one body-chamber length. The
   ranking is descriptive; no CI is attached to the Spearman values (they would be
   meaningless at n=5).

## What is still missing before the display axis can be tested

- the 187-species ornamentation table (Dataset S1, Zenodo 10.5281/zenodo.15596786,
  1.57 GB zip) — **downloading**, ETA ~8 h from 23:55;
- a dimorphism / sexual-maturity coding — **not present in any source we hold**;
- a per-stage (ontogenetic) ornament coding — **not present**.

So P4 ("ornament peaks late in ontogeny") and P5 ("dimorphic taxa differ more in
hydrodynamics") remain **untestable** even once the 187-species table arrives.
What the table will allow is the static H6 test: is ornament coarseness associated
with being Pareto-suboptimal on the performance landscape — and even that needs a
performance surface we do not have (J1/J2 still unrecovered).

## Reproduce

```sh
python3 scripts/night_ornament5_curve.py
```
(no external packages; reads the transcribed tables in the script, asserts by
construction; outputs `results/night_ornament5/ornament5.{csv,json}`)

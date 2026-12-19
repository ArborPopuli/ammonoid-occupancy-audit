# VERIFY — Mira's F2 delivery, independently recomputed

**Date:** 2026-12-19. **Author:** DSH (main project).
**What:** `results/f2_mira/F2_delivery.md` + `F2_table.csv` (50 rows) + `f2_calc.py`,
produced by the Mira sub-project (`ammonite-shell-strength-F2`, RN session
`ammonite-shell-strength-f2-agent-2`) as protocol §5 step 2.
**Why:** the main project's F2 filter had never been implemented. A number that
enters the paper must be recomputed by the receiving side, not accepted on a message.

## Inputs (all from Lemanis 2020, Proc. R. Soc. B 287: 20201919)

| symbol | value | source | nature |
|---|---:|---|---|
| E | 70 GPa | §2(c) | FEA setting, based on *Nautilus pompilius* nanoindentation — **proxy, not ammonite** |
| ν | 0.3 | §2(c) | assumed |
| r_in | 9.11 mm | §2(b) | FEA setting → D_in = 18.22 mm |
| t | 0.1 / 0.5 mm | §2(b), §3(d) | **FEA setting, not fossil measurement** |
| p | 1, 2, 3 MPa | §2(b) | FEA setting |
| L | 5 / 10 / 20 mm | §2(b), §3(c) | septal spacing, used only as ring spacing |
| depth | 1 MPa ≈ 100 m | §4 | paper convention (99.2 exact) |
| σ_fail | **not in Lemanis 2020** | — | handled as a free parameter |

External σ_fail proxy (clearly labelled, not Lemanis): **130 MPa [110–140]** — *Nautilus*
nacre theoretical tensile strength, from Westermann & Ward 1980 (back-calculated from
730–900 m implosion depth), quoted in Lemanis et al. 2016 Fig. 2 caption. This is a
**proxy for a different genus and a computed value, not a measurement**.

## What I recomputed (all from the delivered CSV, not from its prose)

| check | my value | in the delivery | verdict |
|---|---:|---:|---|
| σ = p·r_in/t, t=0.1, p=2 | 182.20 MPa | 182.2 | ✓ matches paper §2(c) |
| σ = p·r_in/t, t=0.5, p=2 | 36.44 MPa | 36.44 | ✓ matches paper §2(c) |
| SF_proxy = 130/σ | — | 46/50 exact | 4 rows differ by 0.06% from σ rounded to 2 d.p. — rounding, not an error |
| p_cr long cyl = 2E/(1−ν²)(t/D)³, t=0.5 | 3.1794 MPa | 3.1794 | ✓ |
| p_cr long cyl, t=0.1 | 0.0254 MPa | 0.0254 | ✓ |
| p_cr WT (L=5), t=0.1 | 1.6830 MPa | 1.683 | ✓ |
| p_cr WT (L=5), t=0.5 | 113.48 MPa | 113.481 | ✓ |
| p_cr WT (L=5), t=1.5 | 2433.35 MPa | 2433.349 | ✓ |
| t/D = t/D_in consistency | 0.027442 at t=0.5 | same | ✓ |
| thin_wall_flag | r/t<10 at t=1.0 (9.11), t=1.5 (6.07) | flagged | ✓ |

**All anchor numbers reproduce.** The delivery is internally consistent.

## Two conventions I asked to be written down (not errors, but not visible enough)

1. **D = D_in throughout**, including the buckling formula. The delivery notes
   "if D_mid were used the difference is ≤ t/D ≤ 8%" — but **its own extrapolated
   row t=1.5 mm has t/D = 0.0823, exactly at that bound**. Using D_mid lowers p_cr
   by ~3·t/D (≈ −25% at t=1.5). This must be stated as a caveat on the extrapolated
   block, not left as "≤8%" in a methods line.
2. **The σ band adds the mid-surface convention only to the upper bound**, while the
   buckling columns do not carry the same convention sensitivity at all. A one-line
   caveat is needed beside the buckling column.

Both were sent back to Mira to be added as notes; no published number is to change.

## The two rows the main project will quote (t=0.1 and 0.5 mm at p = 2 MPa)

| t (mm) | t/D | σ_hoop (MPa) | σ band | SF (σ_fail/σ) | SF at proxy 130 MPa | SF_buck long cyl | SF_buck ring L=5 |
|---:|---:|---:|---|---|---:|---:|---:|
| 0.1 | 0.005488 | **182.2** | 174.9 – 190.5 | σ_fail/182.2 | **0.71** [0.58, 0.80] | **0.013** | **0.84** |
| 0.5 | 0.027442 | **36.44** | 35.0 – 38.9 | σ_fail/36.44 | **3.57** [2.83, 4.00] | **1.59** | **56.7** |

**Reading, stated as a bound not a result:**
- at t = 0.1 mm (t/D 0.0055), the shell is **below unity safety factor at 2 MPa on
  every column** — stress SF 0.71 with the 130 MPa proxy, buckling SF 0.013 (no septa)
  or 0.84 (septa as 5 mm rings). At 2 MPa that wall would fail.
- at t = 0.5 mm (t/D 0.0274), stress SF is 3.57 and buckling SF is 1.59 (no septa) —
  feasible by the frozen threshold SF ≥ 1.5 only on the stress column.
- **This is a thickness–depth trade-off, not a statement about an ammonite**: no
  ammonite shell thickness is measured anywhere in this project, and the 70 GPa and
  130 MPa are *Nautilus* proxies.

## What this does **not** license (agreeing with Mira's own §8)

- Not a statement that ammonite t/D is 0.1 or 0.5 mm (FEA setting).
- Not a statement that ammonite σ_fail is 130 MPa (Nautilus, back-calculated).
- **Not yet a filter on our specimens**: we still have no per-specimen t/D. So F2 is
  now **computable as a function** and remains **unapplied as a filter**. The paper's
  sentence "specified but never implemented" must become "specified; computable as a
  function of t/D; not applied to specimens because no t/D is measured".
- Not an occupancy or biological result of any kind.

## Reproduce

```sh
cd results/f2_mira && python3 f2_calc.py     # rewrites F2_table.csv (50 rows)
```

Mira's own handoff (`out/F2_HANDOFF.md`) is being written on its side; this note is
the receiving-side verification and is the copy the main project treats as canonical.

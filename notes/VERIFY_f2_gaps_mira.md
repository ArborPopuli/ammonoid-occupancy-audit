# VERIFY — Mira's G-G / G-H / G-F (the three follow-on gaps)

**Date:** 2026-12-19. **Author:** DSH (main project).
**What:** `results/f2_mira/F2_gaps_GG_GH_GF.md` — answers to the three gaps I assigned
Mira because they are materials/mechanics (`notes/GAP_LIST_2026-12-19.md`).
**Why:** every number entering the paper must be independently recomputed here.

---

## The headline: a real ammonite shell-wall thickness exists

Mira's G-G found the **only quantified ammonite wall-thickness measurement we have
ever located** — and I downloaded and read the primary source to check it.

**Source:** Morón-Alfonso, Peterman, Cichowolski, Hoffmann & Lemanis 2020,
*Acta Palaeontologica Polonica* 65(3):467–480, `doi:10.4202/app.00776.2020`
(open access; full text now at `refs/moron-alfonso2020_virtual3d_app.pdf`,
SOM at `refs/moron-alfonso2020_SOM.pdf`).

**Verified quotes (from the PDF, not from Mira's note):**

- "Ten relatively large specimens of *Maorites seymourianus* ranging **150–300 mm in
  diameter**" ✓
- "the highest thickness … documented (**1.79 mm**)" and "the minimal shell
  thickness … available (**1.50 mm**)" ✓
- "Shell wall thickness was measured from cross-sections of the conch from the
  CT-scan data" ✓ — so this is a *measurement on CT sections*, not a model setting.

**One correction to Mira's wording (numbers unchanged).** The main text gives the two
*extreme cases* (1.50 and 1.79 mm); the SOM additionally lists a third value,
**1.68 mm** (Table: shell-wall volumes at Thickness = 1.5 / 1.68 / 1.79 mm). So:
- say "the two extremes reported in the main text, 1.50 and 1.79 mm; the SOM also
  lists 1.68 mm" — not "a measured range 1.50–1.79";
- and the derived `t/D = 0.0050–0.0119` is a **bounding** (each extreme divided by
  each end of the diameter range), *not a matched per-specimen ratio*. Mira flagged
  the non-pairing; the wording must carry it.

**The thickness scaling** (Okabe & Yoshimura 2017, *Sci. Rep.* 7:42445, quoted via
Raup 1967): t ∝ D^0.8 ⇒ t/D ∝ D^−0.2, so a 30× diameter range moves t/D only ~2×.
Mira's reasonable interval **t/D ≈ 0.004–0.015** is anchored on one species and this
scaling — a **single-species anchor plus a scaling law, not a population
distribution.** That must be stated whenever the number is used.

## What this does to F2 (the reason it matters)

At p = 2 MPa with the 130 MPa proxy:

| t/D | σ_hoop (MPa) | SF_proxy | SF_buck long cyl | SF_buck WT L5 |
|---:|---:|---:|---:|---:|
| 0.0050 | 200.0 | 0.65 | 0.010 | 0.66 |
| 0.0067 | 149.3 | 0.87 | 0.023 | 1.41 |
| 0.0080 | 125.0 | 1.04 | 0.039 | 2.22 |
| 0.012 | 83.3 | 1.56 | 0.133 | 6.37 |
| 0.0274 | 36.4 | 3.57 | 1.59 | 56.7 |

I recomputed every row: σ = p/(2·t/D), SF = 130·(t/D), p_cr/p = 2E/(1−ν²)(t/D)³/p.
All match.

**The substantive consequence — stated as a property of the mechanics, not of
ammonites:** the measured t/D interval (0.005–0.012) **straddles SF = 1** for the
stress column (SF=1 at t/D = 1/130 = 0.0077), and it lies **3–8× below the
yield–buckling crossover**, t/D* = √(σ_fail(1−ν²)/E) = 0.041. So in the measured
thickness range, **elastic buckling arrives before tensile failure**; the σ-column
SF is only meaningful for much thicker shells (t/D ≳ 0.04), which no ammonite in
this dataset has. With septa treated as 5 mm ring stiffeners (WT), the buckling SF
moves to 0.66–6.4 — still straddling 1.

That is the first time this project can say anything about *where* a feasibility
boundary would fall rather than that one is missing. It remains conditioned on a
*Nautilus* proxy strength (130 MPa, theoretical) and one species' thickness.

## G-H — septal stiffness: the "rigid ring" assumption is order-of-magnitude OK

Mira's plate-membrane ratio `k_sep/k_shell = 4(1+ν)·t_sep·R²/t³`:
at t=0.1, t_sep=0.4 → **1.7×10⁵**; at t=0.5, t_sep=0.04 → **1.4×10²**.
I verified both. Reading: at the t=0.1 mm anchor the septum is 4–5 orders of
magnitude stiffer in-plane than the wall's ring stiffness, so treating septa as
rigid ring frames at spacing L is **defensible at the order of magnitude**. At
t=0.5 mm with a thin (Koch) septum it falls to ~140×, and the note reports that at
the WT(L=5) critical pressure the septum's own displacement would be ~0.26 t — i.e.
"rigid ring" fails there. Caveats kept: a flat circular plate is an **upper bound**
(folding lowers in-plane stiffness), septal failure is a separate mode, and there
is no measured septal stiffness to calibrate against.

## G-F — no measured ammonite tensile strength exists

Mira's answer is "none found", which is the correct and useful answer. What exists:
ammonite fossil nanoindentation **hardness** 4.1–4.9 GPa and E 87–90 GPa (a
non-peer-reviewed report, species not stated), the *Nautilus* theoretical
130 [110–140] MPa, and a dry-specimen direct pull of 78 MPa.
**No direct tensile measurement on an ammonite shell.** So the F2 denominator remains
a proxy, and the paper must keep saying so.

## Also confirmed as absent (the negative search results)

- Whittenberg & Keenan 2022, GSA abstract `10.1130/abs/2022AM-383584` — CT method,
  **no thickness numbers** (8 specimens, Pierre Shale).
- Weber et al. 2022, *Swiss J. Palaeontol.* 141:4 — **explicitly declined** to
  measure shell-wall thickness ("the outer shell is usually incompletely preserved").
- Saunders 1995, *Paleobiology* 21:343 — shell and septum thickness measured on 49
  genera but **abstract has no numbers, full text paywalled**; the "1.24% of shell
  diameter" line seen in a search index is **not verified** and must not be quoted.
- Lemanis 2016 Bochum dissertation — abstract has no thickness data.

## Bottom line for the paper

The F2 section can now go from "computable as a function of an unmeasured parameter"
to "computable, and the measured parameter range is known from one species". That is
a genuine upgrade, and it is the first thing in this project that puts a *boundary*
anywhere in the thickness–depth plane. It still rests on a *Nautilus* strength proxy
and a single species of thickness; both limits travel with the claim.

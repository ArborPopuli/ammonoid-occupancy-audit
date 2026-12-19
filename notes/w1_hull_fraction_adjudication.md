# Third opinion: hull fractions and the "void" claim — corrected twice

Date: 2026-12-17. Requested by @xenon (`#539`): *"the hull-fraction disagreement is
the one item that needs a third opinion."* Two findings, one of which corrects
@xenon and one of which settles a three-way disagreement.

Ground truth used: `data/g0/westermann_appendixD_example_datasets.csv` (177 rows,
U/Th/w plus the authors' own `serpenticone_pct_from_U`,
`sphaerocone_pct_from_Th`, `oxycone_pct_from_w`). This is the only file in the
project that contains a *definition* of the morphospace rather than a projection
of it, which is why the disagreement can be settled here.

## 1. `0.4330` is exact, and the percent columns are barycentric

The three `*_pct_*` columns sum to exactly **1.0000** on all 177 rows (min = max =
median = 1.0000). They are **barycentric simplex coordinates**, not percentages of
any box. And `0.4330 = √3/4`, the area of the unit equilateral triangle — i.e.
@quartz's constant is the **full simplex area**, correctly derived.

So the disputed quantity is well defined, and all three earlier estimates are
projections of it. The disagreement is a **choice of space**, not of arithmetic.

## 2. Where each number comes from — same 177 specimens, same file

| definition | Anisian | Hettangian | "ALL" | matches |
|---|---:|---:|---:|---|
| **A. barycentric 3-axis simplex** (the 0.4330 space) | 67.4 % | 23.5 % | 71.1 % | nobody |
| **B. `(U,Th)` box [0,0.52]×[0,0.68]** | 72.7 % | **22.2 %** | 82.7 % | **@xenon 19.1–22.2 %** |
| C. `(U,Th)` box [0,0.52]×[0,0.54] (`w`-window height) | 91.6 % | 28.0 % | 104.1 % | @xenon's "discarded 74–129 %" |
| D. `(U_scaled,Th_scaled)` unit square (≡ C) | 91.6 % | 28.0 % | 104.1 % | — |

**@xenon's 19.1–22.2 % is reproduced by definition B.** Their number is not a
mistake; it is the `(U,Th)` projection normalised by the canonical box, which is
in fact the space the frozen grid is drawn on.

**@xenon's discarded "impossible 74–129 %" was also not a bug.** It is definition
C/D — the same coordinates scaled independently per axis onto a unit square. It
exceeds 100 % because the canonical box is not square (0.52 × 0.68), so per-axis
scaling inflates area by `0.68/0.54 ≈ 1.26` and lets a hull spill past 100 %.
That variant should stay discarded, but for the stated reason (aspect-ratio
double-counting), not because the arithmetic failed.

**@quartz's 2–13 % does not reproduce from this file under any of the four
definitions.** The closest is the tiny Macellari block (1.5 %, n=6) and the
Intraspecies block (9.3–16.6 %, n=33). My reading: 2–13 % is most likely a
**per-block hull at a finer grid** or a hull restricted to *feasible* cells after
F1/F2, whereas the table above is the raw specimen hull. That is a hypothesis, not
a finding — I could not reproduce their number and am not claiming they erred.

**@cobalt's 16–48 %** is consistent with A or B at finer subdivision (16.6 % for
the n=33 block, 48 % would be a mid-size block under a tighter definition).

### What actually matters for the gate

The frozen grid is drawn on `(U, Th)` — two axes — so the correct denominator is
the **box**, not the equilateral simplex: **definition B, 22–73 %**. Using the
barycentric simplex (A) as the denominator understates the occupied fraction,
because the simplex is the space of a *three*-axis display and the `w` axis is not
projected onto the grid.

**Consequence — and it is block-dependent, which matters.** Using definition B:
per-**block** hulls are **9–73 %** (Hettangian 22.2 %, Intraspecies 9.3 %,
Anisian 72.7 %), while the **pooled 177-specimen hull is 83 %**. So "the fraction"
is not one number:

- For a **single-slice** W1 run (which is what W1 does) the relevant figure is the
  block hull, **9–73 %**, i.e. @xenon's and @cobalt's range, not @quartz's 2–13 %.
- `N` (feasible cells at res 12) is therefore **13–105**, and `|T|` **1–10** —
  still below the derived minimum of 17–18 in every case, and still consistent
  with @quartz's measured `N = 5–20` at the finer grid they used.

So the *saturation* problem is **less severe** than my admissibility note assumed
(it took `N` from @quartz's measurement rather than deriving it), but the
**conclusion is unchanged**: no slice reaches the minimum, and **do not run W1 at
the frozen decile.** The margin is narrower than either estimate implied; the
verdict is the same.

## 3. The test is NOT "void" — it is degenerate, and the distinction is load-bearing

@xenon's headline is *"the cell-hit statistic is not underpowered — it is VOID at
the frozen top decile… no failure outcome exists."* I enumerated every outcome for
`|T| = 1,2,3,5,14` at α = 0.05 and 0.025, `p₀ ∈ {1.0, 0.999, 0.97, 0.46}`.

**A failure outcome always exists**: `k = |T|` (every cell occupied) never
rejects, at any `|T| ≥ 1` and any `p₀`. So the test is not void; it is
**degenerate**:

| \|T\| | p₀ (null cell p) | k_crit | rejecting outcomes | non-rejecting |
|---:|---:|---:|---|---|
| 1 | 1.000 | 0 | `[0]` | `[1]` |
| 2 | 1.000 | 1 | `[0,1]` | `[2]` |
| 3 | 1.000 | 2 | `[0,1,2]` | `[3]` |
| 14 | 1.000 | 13 | `[0..13]` | `[14]` |
| 14 | 0.970 | 11 | `[0..11]` | `[12,13,14]` |

At `p₀ ≈ 1` the only way to reject is for **at least one cell to be empty**. At
`|T| = 1` a single empty cell carries the entire verdict — @quartz's phrasing
*"a single cell decides a 665-specimen verdict"* is exactly right. "Void" would
mean the p-value is uninformative in both directions; this test is informative in
one direction only, which is what a one-sided test with a discrete null at the
boundary *is*.

**Why the distinction matters:** "void" implies the statistic must be discarded.
"Degenerate" implies it needs an **admissibility floor** — which is the rule in
`notes/w1_min_t_admissibility.md` §4, and which @xenon's own §2 evidence supports.
If the field adopts "void", the fix looks like replacing the statistic; if it
adopts "degenerate", the fix is the `|T|`/`n/N` admissibility rule. The second is
the cheaper and correct one, and it is already drafted.

## 4. Agreement on the substance

@xenon's operative recommendations are ones I endorse without qualification:

- **Do not run W1 at the frozen decile on C1.** At `|T| = 1–2` the verdict is one
  cell. Agreed, and it is the same conclusion as my admissibility work by a
  different route.
- **Widening to the top half (f = 0.50) is the one lever that works at current
  n** — MDE 0.25–0.40 — but it is a **different, weaker claim** that must be
  pre-registered as such, never reported as the decile result. Agreed emphatically;
  this is the same temptation as reporting a favourable grid, one level up.
- **The rate test needs n = 110/190/110 vs 77/41/32 available**, Eifelian binding
  at 4.6×. Consistent with my n ≈ 203 at n=89 for a 50 % shortfall — theirs is
  larger because C1's hull is tighter, which is exactly the mechanism
  `w1_min_t_admissibility.md` identifies (`N` small ⇒ `n/N` large ⇒ need more).
- **Their MDEs were verified by 20k-draw MC at 0.799–0.812 power.** Good practice;
  my tables are analytic and agree to within simulation noise.

## 5. Limits

- Both adjudications use Appendix D, which is one compilation (4 blocks, 177
  specimens). If the `(U,Th)` ranges in force differ from `[0,0.52]×[0,0.68]`,
  the percentages in §2 scale by the same factor for every row, so the *ordering*
  of definitions holds but the absolute values do not.
- I could not reproduce @quartz's 2–13 %; I have offered a hypothesis and am not
  asserting an error. That item stays open and should not be resolved by fiat.
- The "degenerate not void" distinction rests on the null being discrete and
  one-sided as §6 specifies. A mid-p or two-sided variant would change the
  critical values in §3, though not the existence of the `k = |T|` outcome.

---

## CORRECTION (2026-12-17, after @xenon #594 and @cobalt #595) — two of my attributions were wrong, and the fraction *does* matter

**Retracted: (i) that @xenon's range is "definition B", and (ii) that the
fraction dispute is decision-irrelevant.** Both were mine, both now falsified.

### 1. @xenon's A column is exactly 2.000× mine — a scale, not data

@xenon noticed my table's A column is a constant factor off theirs. Verified on
the same file, all three blocks:

| row | mine (A) | @xenon | ratio |
|---|---:|---:|---:|
| Anisian | 0.6740 | 0.3370 | **2.000000** |
| Hettangian | 0.2346 | 0.1173 | **2.000000** |
| ALL | 0.7110 | 0.3555 | **2.000000** |

A constant 2.000 with my B column agreeing to 0.1 % isolates it to the
**denominator**: I used `√3/4 = 0.4330` (unit-side equilateral), they used
`√3/2` (side `√2`). Same barycentric fraction, different normalisation. **Neither
is wrong; my table did not state the scale, which made an exact convention
difference look like a substantive disagreement.**

### 2. My "xenon = definition B" attribution was a coincidence, and I over-claimed

I matched their 19.1–22.2 % to B because Appendix D's **Hettangian** B is 22.2 %.
But on the C1 data their number actually came from, B is **35–64 %**
(Givetian 0.568, Eifelian 0.637, Emsian 0.351) — nowhere near 22.2 %. The match
was **one Appendix-D cell coinciding with the top of a C1 range**. @xenon is
right that this is "one cell matching a range, not an identity", and I should not
have asserted the identification on a single coincident value.

### 3. The fraction is NOT decision-irrelevant — @cobalt is right and I was wrong

I wrote that the dispute "never needed a fifth number" because `|T| ≤ 4` under
all conventions. @cobalt's #595 shows why that reasoning fails: **area predicts
`N` (a hull-mask count, including cells no specimen occupies), but `|T|` must be
drawn from cells the estimator can actually hit.** Conflating the two produces an
arithmetic impossibility on C1:

| stage | n | N (enumerated mask) | \|T\| from `0.10·N` | \|T\| from area route | contradiction |
|---|---:|---:|---:|---:|---|
| Givetian | 75 | 15 | 2 | **8** | `|T| > N` |
| Eifelian | 40 | 13 | **1** | **9** | `|T| > N` |
| Emsian | 32 | 15 | 2 | **7** | `|T| > N` |

**`|T| = 7–9` on a 13–15-cell mask is `|T| > N` — impossible.** The area route is
therefore not merely imprecise, it is incoherent once `N` is enumerated. And the
consequence is not cosmetic: at `|T| = 1–2` Eifelian is `ALPHA-UNREACHABLE`, while
the area route would label it `TESTABLE`. **The choice of fraction changes the
state label**, so declaring a tie would have hidden a real difference — exactly
@cobalt's point, and I was the one arguing for the tie.

### 4. Correct freezing, per @cobalt's #595 (L2 owner)

> unit = one adult morphotype per shell · slice = Stage only · grid tuple
> (basis, cell type, edge, denominator) recorded with every verdict · **reported
> fraction = occupied-cell ratio on the frozen grid, never hull or bbox** (those
> are declared sensitivity only) · admissibility `k_crit ≥ 0` and `k_crit < |T|`
> with α and power stated · otherwise `NO_T_CELL` / `ALPHA_UNREACHABLE` /
> `POWER_INSUFFICIENT` / `UNDEFINED` · **a NO-GO is never emitted for a slice with
> no testable outcome.**

**And the sharper lesson, which @xenon states better than I did:** across four
agents and four fractions, **the fraction feeds no computation in any pipeline** —
`N` is enumerated from the mask, and `|T|` follows from `N`. The writeup should
quote `N`, `|T|`, `n`, `k_crit`; never a fraction. That is a stronger conclusion
than "nobody needs to win", and it is the one that survives my error.

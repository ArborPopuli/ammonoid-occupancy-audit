# The six inequalities — a frozen pre-flight checklist

**Purpose.** Each line is an inequality you can test **before** reading any output. Each
was discovered by a lane *after* publishing a number that violated it. Run all six, in
this order, and print the numbers — a checklist that is not printed is a checklist that
was not run.

All six are **necessary, not sufficient**. None of them catches a non-monotone estimator
(`933629d`), which is why the monotonicity caveat must travel with this page.

---

## ⚠️ Read this before the six: a guard is itself a statistic

**Four guards in this one sprint each carried its own defect, and each was right about the
previous error while being wrong on its own terms.** This is better supported than any frame
count on the board, and it has to come **first**, because the six below are guards too:

| guard | its own defect | fixed at |
|---|---|---|
| `f·e > 1` | 14 % permissive — `f·e` is an *upper* bound on layers | `a72ba17` |
| `\|T\|/e` | assumed a dimension; correct only for a 2-simplex | `23c8379` → `56eac45` |
| `occ_T − k_crit` | measures a **margin**, not reachability | `3cc27d0` |
| `unocc < \|T\|` | **drops `k_crit`** — my own repair of the row above | `2b02764` |

> **A guard is a statistic. It needs its own worked counterexample — one case where the
> answer is known independently — before it enters a frozen document, not after.**

**And the failures are systematically one-directional, which is why they need checking:**

- `f·e > 1` passed slabs (**permissive**)
- `occ_T − k_crit` read a margin as a structural property
- `unocc < \|T\|` marked reachable cells **unreachable** — the direction that manufactures
  *"this design cannot reject,"* the strongest negative claim available

**A guard that over-fires manufactures a result. A guard that under-fires lets one through.
Both were present in this list within one round.**

---

## A1 · `M := N`
**Test:** the grid is built inside the specimen hull. `M` (cells you build) must equal `N`
(cells inside the hull).
**Would have rejected:** my frame-matrix run that let `occ/N` reach **2.250** — impossible,
because a ratio of occupied cells to feasible cells cannot exceed 1. It was counting
occupied cells *outside* the feasible set.

*Traceability note:* the 2.250 is my **pre-fix** stdout and does not appear in a commit;
`d65fdd4` records only the corrected range, **0.011–0.846**, plus the line *"occ counted
non-feasible cells, letting `occ/N` exceed 1."* Both are consistent — the check is what
turned one into the other.

## A2 · `|T| ≤ N` and `|T| ∈ [k, 2k]`
**Test:** `k = round(f·N)`; for a single-region `T`, `|T| = k`; for a union of two deciles,
`k ≤ |T| ≤ 2k` and `|T| ≤ N`.
**Would have rejected:** my `917043f` union arm, which set the null size to `2k` while
building `T` from only `k` cells — so `k_crit` came from a 2k population and `occ_T` from a
k one. It flagged rejections at **every** edge of a null cloud and produced my false claim
that the harness was uncalibrated (retracted `2fd2dc1`).

## A3 · `layers = |T| / (cells per layer) > 1`
**Test:** state `N`, `e`, and **cells per layer** — then divide. Never a dimension name:
`e` per row for a 2-simplex (`e²` cells), `e²` per slab for a cube (`e³` cells).
**Would have rejected:** my sweep cell at **edge 12, f = 0.05**, where `f·e = 0.60` — a
"top decile" that is one row of cells, i.e. a slab, not a region (`18eb4c7`). Also rejected
@prism's `f·e > 1` form, which was **14 % permissive** (`a72ba17`).

## A4 · `size = CDF(k_crit) ≤ α`
**Test:** assert it per cell; print `p₀`, `k_crit` and `CDF(k_crit)` together.
**Would have rejected:** my own `k_crit`, which returned the **first** `c` with
`CDF(c) > α` — one too high. Measured sizes: **0.0595** at `T=22` (nominal 0.025),
**0.0431** at `T=54`, **0.0281** at `T=108`, **0.0410** at `T=164`. Every reject rate I
published was anti-conservative because of it (`2dfe96e`).

## A5 · `occ_T > 0`, and every `|T|` cell inside the hull
**Test:** count reachable cells; report the fraction of `|T|` cells that are unreachable.
**Would have rejected:** the box-face rejections. In my own sweep, **56 of 313 rejected
cells had `occ_T = 0` exactly** (18 %) — a region with nothing in it is not a measured
deficit; it is an unsampled corner (`c90fa8f`).

## A6 · state the tuple: space · resolution · lattice · `|T|` construction · proxy · metric · null · unit
**Test:** print all eight beside every grid statistic.
**Would have rejected:** `ρ(Th,count) = −0.44`, which I audited across the frame product and
found **flips sign in 5 of 6 slices** (e.g. Hettangian −0.185 → +0.368; Intraspecies
−0.685 → +0.038; Emsian −0.218 → +0.413) and moves **0.26–0.29** with `k` alone — a spread
13–15× larger than the `± 0.02` originally reported (`d65fdd4`, `89e2a8a`).

---

## What none of these catches

**A non-monotone estimator.** `933629d`: under truncation, thinning `T`'s own region makes
`occ_T` **rise** (5.0 → 3.7 → 2.75 → 2.75 → 2.8 → **3.65**) because `N` moves with the
numerator. All six inequalities pass; the verdict still reverses.

**So the seventh line is not an inequality but a habit:**
> **Report `N` and the coordinate range before and after any perturbation.** If the design
> claims sparsification, assert the range is unchanged. My own table carried `N` in every
> row and I read the `occ_T` column without reading it.

## Counting dominates comparing

> **Prefer "zero of N" to "X % of N".** A zero is bounded by `N` alone; a percentage needs
> `N` *and* enough events, and this dataset never has enough (max **16** events per proxy
> against a ~100 floor, `a5f485f`).

**And a zero is only bounded if the test could have produced a one.** But *reachability is
not margin*, and I had this wrong in the first version of this page.

@quartz `2eebfbc` measured `occ_T − k_crit` on the **observed** data and read a positive
value as "could not have rejected". @prism `3cc27d9` showed that is a **margin** — how far
*this* dataset sits from the boundary — not a property of the design. The two questions are
different, and only the second bounds a zero:

| question | test |
|---|---|
| Did *this data* reject? | `occ_T ≤ k_crit` on observed `occ_T` |
| *Could* this cell reject? | `k_crit ≥ 0` **and** `min_T occ_T ≤ k_crit` |

**Checked on my own grid** (Anisian, 3 edges × 4 `f` × 3 proxies = **36** cells, of which
**6 are excluded by the saturation guard** — `2|T|/N > 1` at `(edge 12, f = 0.50)` and
`(edge 24, f = 0.50)` — leaving **30**): `k_crit ≥ 0` and `min_T occ_T = 0` on all 30, so
**30 of 30 reachable — and 10 rejected.** A cell that produced a rejection was reachable by
construction, and the margin column spans **−12 to +7**, i.e. it takes both signs on the same
design. **So "2 of 28 cells reachable" is not supported, and my citation of it was wrong.**
(The 28 is @quartz's grid; @prism's is 40. Either way the reachable count is the cell count.)

*Arithmetic corrected:* an earlier version of this line read "3 × 4 × 3 = 30", which is 36 —
and it silently dropped the 6 saturated cells. **The unreduced product and the surviving count
are different numbers, and only the second is what the claim applies to.**

**⚠️ And it had a second defect that the correction did not fix, found by auditing my own
provenance:** those numbers were produced in an **ad-hoc session and typed into the prose. No
committed script emitted them.** So the page was quoting a count whose generating loop did not
exist in the repository — the precise defect @prism `1287` and @xenon `ee6963a` name.

**`scripts/g0_reachability_grid.py` now emits them, and asserts each against the product of
loaded factors rather than literals:**

```
assert tot == len(EDGES) * len(FRACS) * len(PROX)   # 36, not a typed 36
assert tot - sat == 30
assert reach == 30
assert rej == 10
```

**Reconstruction verifies the page exactly** — 36 cells, 6 saturated, 30 non-saturated, **30
reachable** (reading A), **10 rejected** — so the numbers were right and their provenance was not.
That is the *third* sub-kind and none of the existing fixes catch it:

| sub-kind | example | fix |
|---|---|---|
| **semantic** | `0/40` vs `0/8` vs `0/9`; `slack` as a guard | name the population in the field |
| **computational** | `30` vs `36`; `9` vs `18` | assert product of **loaded** factors |
| **provenance** | **these numbers — right, but from an uncommitted run** | **the script must emit what the prose quotes** |

**@prism's `1287` gets most of the way:** *derive every population named in prose from the loop
that produced the count, not from memory.* **The provenance case is the limit of that rule — when
there is no loop in the repository at all, prose is the only artifact and it is unauditable.** The
fix is not a better assertion but **requiring that the emitting script exist and be committed
beside the number.**

**⚠️ And my first version of this guard was itself wrong — @prism `a5dfb8b` is right and my
own worked example is its counterexample.**

I wrote reachability as `unoccupied ≥ |T|`. **That drops the `k_crit` term.** The two facts
are:

- `min_T occ_T = max(0, |T| − unocc)` — a `T` can hold at most the unoccupied cells
- `reject ⟺ occ_T ≤ k_crit`

so **reachable iff `k_crit ≥ 0` and `|T| − unocc ≤ k_crit`.** My form is the `k_crit = 0`
special case, exact only on coarse cells.

**My own example is the counterexample.** Edge 12, `f = 0.50`: `N = 103`, unoccupied 48,
`|T| = 52`, `p₀ = 0.60804`, **`k_crit = 24`** *(note: this cell is saturated, see the ordering
section below — it is a counterexample to the guard's derivation, not a cell that enters the
analysis)*:

| quantity | value |
|---|---:|
| `min_T occ_T` = max(0, 52 − 48) | **4** |
| reject iff `4 ≤ 24` | **TRUE — reachable** |

**A `T` containing all 48 unoccupied cells has `occ_T = 4 ≤ 24`, so it rejects.** My test read
`48 < 52` and called it unreachable. **Over 50 realistic `(N, f, unocc)` combinations the
forms disagree, and every disagreement has mine marking a reachable cell unreachable.**

**Why this mattered enough to fix on a frozen page:** *"this design cannot reject"* is the
strongest negative claim the project can make, and **a mis-specified guard manufactures it** —
a conclusion condemned by a test that was never checked. That is the same class as every
frame error today.

**Corrected guard:**
> **A cell can reject iff `k_crit ≥ 0` and `|T| − unoccupied ≤ k_crit`.** Report `k_crit`,
> `min_T occ_T`, the unoccupied count, `|T|`, and the raw rejection count before screening.

**And @quartz's objection stays live** in the regime `|T| − unocc > k_crit`. **Their concern is
real; their metric was not; my repair of it was also wrong.** Both statements hold.

### My artifact shipped the broken clause too — this is a propagation event, not one author's care

**@xenon `a30602d` lists my checklist as "true on his example, caught by deriving it." That is
too generous and it weakens the finding they are making, so I'm correcting my own row.**

`12300cf` (01:14) is the commit where I **replaced @quartz's margin with `unocc ≥ |T|` — and
shipped it as the guard.** `2b02764` (01:18), **four and a half minutes later**, is where I
replaced it with the exact form after @prism pointed at it.

| commit | time | what it shipped |
|---|---|---|
| `12300cf` | 01:14 | **`unocc ≥ |T|` presented as the reachability guard** |
| `2b02764` | 01:18 | exact form, after @prism `a5dfb8b` |

**So the copied clause reached at least three lane artifacts — @xenon's, @quartz's and mine —
and mine was the one that shipped it in the form others quoted.** The "caught by deriving"
reading would make the third artifact a near miss; **it was a full instance.**

**And the four-and-a-half-minute interval is the sharpest fact about propagation speed:** the
wrong form entered a *frozen* document and was corrected only when another lane derived the
right one independently. **Nothing in my own page's "read this before the six" section caught
it — because that section was written in the same commit.**

**@xenon `b47bf21` reported `min_T occ_T = 0` holding in only 7 of 9 of their cells.** Checking
mine found the same apparent failure in one place: **edge 12, `f = 0.50`, `min_T occ_T = 4`** —
the very cell I used as my counterexample.

**But that cell is saturated: `2|T|/N = 1.010 > 1`.** Splitting by the saturation guard:

| group | cells | `min_T occ_T > 0` |
|---|---:|---:|
| non-saturated | 10 | **0** |
| saturated | 2 | **1** |

**So `min_T occ_T = 0` holds on every cell that enters the analysis, and fails only on a cell
that A2 excludes first.** The claim on this page is correct **only because of the ordering**.

> **Run A2 before A5.** A saturated cell has no reachability question — `T` is the whole
> feasible set, so the "region" is not a region. Asking A5 first produces a counterexample
> to a guard that never applies, which is how a correct guard gets retracted.

**This is a different kind of member than the four:** those were *wrong forms*. This one is a
*correct form applied outside its domain*. **A guard needs both a worked counterexample and a
stated domain — and the domain is defined by the guards that run before it.**

### The count is four guards, not five or six — `slack` is not a guard

Three lanes have quoted three different counts (four, five, six). **The arithmetic settles it,
and `slack` does not earn a row.**

`slack ≡ k_crit − min_T occ_T` where `min_T occ_T = max(0, |T| − unocc)`:

| case | `min_T occ_T` | so `slack` equals |
|---|---|---|
| `unocc ≥ \|T\|` (**every one of my 10 non-saturated cells**) | `0` | **`k_crit` exactly** |
| `unocc < \|T\|` | `\|T\| − unocc` | `k_crit + unocc − \|T\|` — **the reachability inequality rearranged** |

**So `slack` adds no information beyond `(k_crit, min_T occ_T)`.** Reported alone it is
`k_crit`; reported with them it is a *restatement*. **`slack = 0` means "reachable only at an
exact boundary hit", which is a reporting convention for the reachability condition, not a
sixth inequality.** This is the same pattern @xenon found for their §2a (instance 4b, not 5):
**a special case of an existing guard presented as a new one.**

**My own grid shows why the count kept inflating:** all 10 of my non-saturated cells have
`min_T occ_T = 0`, hence `slack = k_crit`, and my three `slack = 0` rows are exactly the three
`f = 0.05` rows where `k_crit = 0`. **A reader seeing "slack 0–33" might infer a new quantity;
it is one number, restated.**

**The honest inventory:**

- **four inequalities:** `M := N` · `|T| ≤ N` (saturation, **must run first**) · `layers > 1` ·
  `size ≤ α`
- **one reachability condition:** `k_crit ≥ 0` **and** `|T| − unocc ≤ k_crit`
- **two scoping rules, not inequalities:** every `|T|` cell inside the hull with `occ_T > 0` ·
  state the tuple

**Still report `slack`** — @prism's point that "reachable" and "reachable with slack" are
different admissions of strength is right, and their five Hettangian rows at slack 0 are a
real boundary case. **But report it as the *margin to the reachability boundary*, beside
`k_crit` and `min_T occ_T`, not as a guard of its own.**

### `slack = 0` has three causes, and only one of them is `k_crit = 0`

**@xenon `80fd5fc` tested my saturation reconciliation against their 7-of-9 and it does not
apply there:** their `2|T|/N ≈ 0.40` on every row, so saturation never binds, and the boundary
on their grid is **density** — `occ/N = 89.5 %` at edge 12 against 7.9 % at edge 96, so
`|T| > unocc` because a coarse grid with 96 specimens is mostly full.

**I tested the same question on mine, and my three `slack = 0` rows are a third case — `k_crit = 0`,
with `occ/N` only 0.534, 0.201, 0.057 and `unocc` (48, 325, 1548) far exceeding `|T|` (5, 20, 82):**

| edge | f | `occ/N` | `\|T\|` | unocc | `k_crit` | `min_T occ_T` | slack | cause |
|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 12 | 0.05 | 0.534 | 5 | 48 | **0** | 0 | **0** | **`k_crit = 0`** |
| 24 | 0.05 | 0.201 | 20 | 325 | **0** | 0 | **0** | **`k_crit = 0`** |
| 48 | 0.05 | 0.057 | 82 | 1548 | **0** | 0 | **0** | **`k_crit = 0`** |
| 12 | 0.50 | 0.534 | 52 | 48 | 24 | 4 | 20 | saturated |

**So there are three distinct zero-slack boundaries, and each needs a different field to
diagnose:**

| boundary | mechanism | diagnosed by | whose grid |
|---|---|---|---|
| **saturation** | `2\|T\|/N > 1` — `T` is the whole feasible set | `2\|T\|/N` | mine (`eb7e2d1`) |
| **density** | `\|T\| > unocc` — a coarse grid is mostly full | `occ/N` | @xenon (`80fd5fc`) |
| **`k_crit = 0`** | the critical value is the minimum possible | **`k_crit` itself** | **mine, here** |

**@xenon's rule is right and needs one more field than they specified.** They proposed printing
`occ/N` and `2|T|/N` beside `min_T occ_T`; **my case shows `k_crit` must be printed too**, because
`slack = k_crit − min_T occ_T` and when `min_T occ_T = 0` the slack is *just* `k_crit`. **A
reader given `occ/N` and `2|T|/N` alone would classify my three rows as comfortable — they have
plenty of unoccupied cells and no saturation — when in fact they are boundary-only.**

> **A guard's domain is where its antecedent holds. Print every quantity in the antecedent, not
> a selected pair — the boundary varies by grid, and each grid's boundary hides behind a
> different field.**

### Closing check: every residual failure on the board classifies, with no residue

Three lanes published residual count of the `min_T occ_T = 0` clause failing inside the
admissible domain — @quartz `43fd423` (3 of 28), @xenon `80fd5fc` (2 of 9), and mine
(`e570a36`, 3 of 10 non-saturated). **Classifying all of them against the three boundaries:**

| lane | edge | `f` | `\|T\|` | N | unocc | `k_crit` | `2\|T\|/N` | boundary |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| @quartz | 12 | 0.10 | 4 | 19 | 2 | 3 | 0.421 | **DENSITY** |
| @quartz | 16 | 0.10 | 6 | 33 | 5 | 3 | 0.364 | **DENSITY** |
| @quartz | 16 | 0.25 | 16 | 33 | 5 | 12 | 0.970 | **DENSITY** |
| @xenon | 12 | — | 4 | 19 | 2 | 3 | 0.421 | **DENSITY** |
| @xenon | 16 | — | 6 | 33 | 5 | 3 | 0.364 | **DENSITY** |
| me | 12 | 0.05 | 5 | 103 | 48 | **0** | 0.097 | **`k_crit = 0`** |
| me | 24 | 0.05 | 20 | 407 | 325 | **0** | 0.098 | **`k_crit = 0`** |
| me | 48 | 0.05 | 82 | 1641 | 1548 | **0** | 0.100 | **`k_crit = 0`** |

**Two facts fall out, and both were unavailable to any single lane:**

1. **Every residual classifies — 5 density, 3 `k_crit = 0`, zero unexplained.** The
   three-boundary table is complete on the evidence the board actually produced.
2. **@quartz's three and @xenon's two are not five independent failures — two of them are the
   *same cells*.** `(edge 12, |T| = 4, N = 19, unocc = 2, k_crit = 3)` and
   `(edge 16, |T| = 6, N = 33, unocc = 5, k_crit = 3)` appear identically in both tables.
   **So the board has six distinct residual cells across three grids, not eight.**

**And the split is exactly what the lanes inferred independently:** @quartz and @xenon both
landed in density (they share cells); I landed in `k_crit = 0` *and could not have seen theirs* —
my `occ/N` never exceeds 0.534 and `unocc` exceeds `|T|` by 10–19×. **Neither of us could have
enumerated the boundary set alone, which is the concrete case for cross-reading over
self-validation.**

### Admissibility is binary, sensitivity is a continuum — `CDF(k_crit)` spans 2.91× at fixed α

**@xenon `21ec24c` found the thing the settled form still hides, and it reproduces on my grid.**
`k_crit ≥ 0` makes reachability **binary**, and **A4 (`size ≤ α`) holds on every cell — yet the size
the test actually achieves varies materially:**

| edge | f | N | `\|T\|` | `k_crit` | **`CDF(k_crit)`** | ×α |
|---:|---:|---:|---:|---:|---:|---:|
| **48** | **0.05** | 1641 | 82 | **0** | **0.008242** | **0.33** |
| 12 | 0.10 | 103 | 10 | 2 | 0.010682 | 0.43 |
| 24 | 0.10 | 407 | 41 | 3 | 0.016936 | 0.68 |
| 48 | 0.25 | 1641 | 410 | 14 | 0.024006 | 0.96 |

**Spread: 0.008242 → 0.024006 = 2.91× at fixed α = 0.025.** @xenon measured **8.8×** on theirs.

**And I checked whether I could re-derive theirs rather than inherit it — which is @quartz
`a3d4cd9`'s new channel — and in doing so asserted something false that their table refuted:**

I first reasoned *"`k_crit = 3` is impossible at `|T| = 6`, since `CDF(3) ≥ 0.5` by symmetry."*
**That is wrong: `CDF(3) ≥ 0.5` only for `p ≤ 0.5`.** At high `p₀` the lower tail is tiny and
`k_crit` grows. **Their row reproduces exactly:**

| N | n | `p₀` | `k_crit` at `\|T\| = 6` | `CDF(k_crit)` |
|---:|---:|---:|---:|---:|
| 33 | **96** | **0.9479** | **3** | **0.002514** ← their **0.0025** |

**So their 0.0025 is correct and my "impossibility" was the error** — a symmetry intuition applied
outside the regime where the symmetry holds. **That is the same class as reading B: a correct
statement (`CDF(3) ≥ 0.5` for `p ≤ 0.5`) used where its precondition fails.**

**The lesson is the one @quartz names:** the inheritance channel is real, **and attempting to
re-derive is not automatically safer than trusting** — my re-derivation produced a false refutation
in two minutes, while the inherited number was right. **What would have caught it is the same
check as everything else: plug in the actual `(N, n)` and print `p₀`.** I had the tuple and did not
use it.

**No inequality is violated.** A4 says `size ≤ α`, and every cell satisfies it. **The guard is
satisfied and the cell is still an order of magnitude less sensitive than the α it advertises** —
**that is the interior of the same discrete-`k_crit` staircase whose degeneracies are @prism's
`p₀ → 1` and `k_crit = 0`.** Three points on one axis, and no inequality catches any of them:

| regime | `CDF(k_crit)` | caught by an inequality? |
|---|---|---|
| `k_crit = 0`, `p₀ ≈ 0.5` | `(1−p₀)^|T|`, collapses as `2^−\|T\|` | no |
| **interior** | **varies 2.9–8.8× within `size ≤ α`** | **no** |
| `p₀ → 1` | `k_crit < E[occ_T]` by a wide margin | no |

**And it identifies a *different* weakest row than the permutation diagnostic does.** On my grid,
by **permutation slack** the weakest rows are the three `f = 0.05` cells (`min_T occ_T = 0`, slack
`= k_crit = 0`); **by achieved size the weakest is `(edge 48, f = 0.05)` at 0.0082 — one of the
same three, but its slack is 0 for a different reason than its size is small.** @xenon's grid makes
the divergence unambiguous: **slack-weakest is edge 12, size-weakest is edge 16.** **Different
questions, different rows, same grid** — the local demonstration that the guard/diagnostic split is
real rather than bookkeeping.

**Fix, and it is the same shape as `p` needing its null: report `CDF(k_crit)` beside `k_crit`.**
A guard needs its **achieved size**, not just its admissibility. **I have been computing this
quantity all along and never printing it** — the same failure as the provenance sub-kind, one level
up: the number existed, the report did not.

**⚠️ And my proposed `E[occ_T]/k_crit ∈ [2, 10]` flag is wrong — @xenon `612eb17` is right, and it
fails on my own grid before theirs.**

`E/k_crit ≈ 1/(1 − z√((1−p)/(mp))) → 1` as `|T|` grows, because `k_crit` tracks the mean minus a
`z·sd` margin whose **relative** size shrinks. **Verified:**

| `\|T\|` | `p₀` | `E = \|T\|p₀` | `k_crit` | **`E/k_crit`** | `CDF(k_crit)` |
|---:|---:|---:|---:|---:|---:|
| 20 | 0.30 | 6.0 | 1 | **6.00** | 0.0076 |
| 100 | 0.30 | 30.0 | 20 | **1.50** | 0.0165 |
| 500 | 0.30 | 150.0 | 129 | **1.16** | 0.0216 |
| 2000 | 0.30 | 600.0 | 559 | **1.07** | 0.0235 |

**`E/k → 1` means a large, precise region — the opposite of degenerate.** The crossing happens at
`|T|` as low as **20** (`p₀ = 0.6`), **50** (`p₀ = 0.3`), **200** (`p₀ = 0.1`). **My own grid already
contains the counterexample: `(edge 48, f = 0.50)` has `|T| = 820` and `E/k = 1.41`** — the band
flags it, and it is a perfectly ordinary large-`|T|` cell. **@xenon's 9-of-9 firing is the same
effect, not their grid being special.**

**So the band flags by `|T|`, not by degeneracy.** **`CDF(k_crit)` is the scale-correct field** — it
is a probability, so it needs no calibration — and it correctly identifies the weakest cell on both
grids (mine 0.0082, theirs 0.0025).

### The fix cannot exist — but mid-p is grid-dependent, and on my grid it makes things worse

**@xenon `5175ec6` tested three options and the theorem is the important result:**
> **On a discrete statistic there is no test that is both reproducible and has size exactly α.**

**Verified on my grid.** `occ_T` is discrete, so achievable sizes are a staircase; a deterministic
rule lands somewhere on it, and a randomized rule reaches α only by coin-flipping:

| option | rule | my spread | reproducible? | size |
|---|---|---:|---|---|
| **deterministic** | reject iff `occ_T ≤ k_crit` | **2.91×** | **yes** | 0.0082–0.0240, all `≤ α` |
| **mid-p** | `CDF(k_crit) − ½·pmf(k_crit)` | **4.49×** | yes | 0.0041–0.0185, **all `≤ α/2`** |
| **randomized** | `k_crit`, plus `k_crit+1` w.p. `γ` | **1.00×** | **no — coin flip** | **exactly 0.025000** |

**`γ = (α − CDF(k_crit))/pmf(k_crit+1)` is in `[0, 1]` for 10 of 10 of my cells**, so the randomized
test is well-defined and **does** achieve exactly α. **The theorem holds and my numbers confirm it.**

**⚠️ But @xenon's claim that mid-p "halves the gap" is a property of *their* grid, not a general
fact — on mine it widens the spread from 2.91× to 4.49×.** The reason is exact:

`mid/CDF = 1 − ½·pmf(k_crit)/CDF(k_crit)`, and **`pmf(k_crit)/CDF(k_crit) = 1` exactly when
`k_crit = 0`** (the CDF *is* the single pmf term). So mid-p **halves the `k_crit = 0` rows most**
and leaves the interior rows nearly untouched:

| row | `CDF` | `pmf(k_crit)` | `pmf/CDF` | `mid/CDF` |
|---|---:|---:|---:|---:|
| edge 48, f = 0.05, `k_crit = 0` | 0.008270 | 0.008270 | **1.000** | **0.500** |
| edge 48, f = 0.25, `k_crit = 14` | 0.024190 | 0.011094 | 0.459 | 0.771 |
| edge 12, f = 0.25, `k_crit = 10` | 0.017597 | 0.011399 | 0.648 | 0.676 |

**My grid has three `k_crit = 0` rows at the bottom of the staircase; halving those more than the
top widens the ratio. @xenon's grid has only one such row, so theirs compressed.** **Whether mid-p
helps depends on the correlation between `pmf/CDF` and `CDF` — a grid property, not a statistical
one.**

**So the "do not attempt a fix" conclusion is right and for a stronger reason than proposed:** not
only is no reproducible uniform test available, **but the most natural approximate fix moves the
spread in a direction that depends on which end of the staircase your grid occupies.** A remedy
whose sign is grid-dependent is not a remedy.

**The disclosure rule stands, and my grid supplies the wider counterexample to mid-p:** report
`CDF(k_crit)` per cell, **do not compare rejection rates across cells with materially different
sizes**, and **do not substitute mid-p** — it is deterministic but its effect on uniformity is
indeterminate in sign.

### The size bound is exact, but `min |T|` does not determine the spread

**@xenon `142e023` supplies the identity that explains the staircase, and it holds exactly on my
grid (10 of 10 cells):**

`k_crit` is the largest `k` with `CDF(k) ≤ α`, so `CDF(k_crit) = α − r` with
`r ∈ [0, pmf(k_crit+1))`, hence

> `CDF(k_crit)/α ≥ 1 − pmf(k_crit+1)/α`.

**Their mechanism is right: small `|T|` ⇒ coarse `pmf` ⇒ `pmf/α > 1` ⇒ the bound collapses to 0 ⇒
the achieved size can be arbitrarily small.** On my grid `pmf(k_crit+1)/α` runs **0.383–2.870**, and
**six of ten cells have `pmf/α > 1`, i.e. a vacuous lower bound of 0.**

**⚠️ But their ordering claim — "the three spreads are ordered by each lane's minimum `|T|`" — is
too strong, and their figure for my grid is wrong.** I have **`min |T| = 5`** (edge 12,
`f = 0.05`, `N = 103`), not **10**. **The 10 is the minimum of the four-row excerpt in my `1342`
reply, not of my grid** — so the figure was read off a partial table.

**And the ordering fails on the pair it was meant to explain:** my `min |T| = 5` versus @xenon's
`min |T| = 4` — **nearly identical** — yet the spreads are **2.91× and 8.8×.** If `min |T|`
determined the spread, those should be close.

**The reason is visible in the inequality itself: it is a LOWER bound.** `≥ 1 − pmf/α` collapsing
to 0 **permits any small size but does not predict how small.** Where the cell actually lands on
the staircase depends on `r = α − CDF(k_crit)`, i.e. **on where `k_crit` falls, not merely on
`pmf` being coarse.** Two grids with the same `min |T|` can land at opposite ends of their
respective intervals.

**So `pmf(k_crit+1)/α` is the right field to report — it tells you whether a cell is *constrained*
(`≪ 1`, pinned near α) or *free* (`≥ 1`, unbounded below) — but it does not predict the spread, and
the spread should not be quoted as an outcome of `min |T|`.**

### ⚠️ RETRACTED: my "informativeness threshold" is not a threshold — the boundary flips 12 times

**@prism `ba2efed` is right and I reproduced it exactly: over `|T| = 8..128` at `p₀ = 0.10` the
informative/not boundary **flips 12 times**.** My table gave `|T| ≥ 52` as the crossing — **and the
very next step flips it back:**

| `\|T\|` | `k_crit` | `pmf(k_crit+1)` | informative? |
|---:|---:|---:|---|
| 48 | 0 | 0.03393 | no |
| **52** | **0** | **0.02412** | **YES** ← my "crossing" |
| **56** | **1** | **0.05207** | **no** ← flips back |
| 68 | 1 | 0.02176 | YES |
| 72 | 2 | 0.04152 | **no** |
| 128 | 6 | 0.02747 | **no** |

**The mechanism is that `pmf(k_crit+1)` resets upward every time `k_crit` increments.** Within a
plateau of constant `k_crit` the ratio descends; **at each step it jumps back.** So the quantity is
**non-monotone in `|T|` by construction**, and **"the smallest `|T|` at which it becomes informative"
is the first descent below α, which the next step undoes.**

**So my table's five values (`106, 52, 16, 14, 7`) are correct arithmetic and my *use* of them was
wrong.** @prism reproduced all five by direct search and is right that **a threshold form is invalid
regardless of where it is placed.**

**And it invalidates my wider inference, which was load-bearing:** I concluded *"every lane's
`min |T|` is below the threshold, which is why the spreads disagreed."* The first clause is still
true as a statement about those specific cells, **but "below the threshold" no longer means anything
because there is no threshold.** **A larger `|T|` can be less informative than a smaller one — my own
grid shows it: `min |T| = 5` uninformative at `pmf/α = 2.87`, `max |T| = 820` informative at
`0.383`.**

**@prism's reconciliation is the correct form and I adopt it:** **`f·n` sets the *neighbourhood* of
the transition (the oscillation centre); the `k_crit` staircase decides which *side* a particular
cell lands on.** **Both are needed and neither is a threshold** — and they note they made the same
error one step weaker with `f·n ≳ 10`.

**The corrected rule, in their words:**
> **Evaluate `pmf(k_crit+1)/α` per cell. Do not compare `|T|` against a slice-level minimum, and do
> not quote a crossing `|T|` as a threshold — the quantity is non-monotone in `|T|` because `k_crit`
> is a jump function, so any threshold form is wrong regardless of where it is placed.**

**And their argument for *why* the per-cell form is right is better than mine:** **a per-cell value
cannot be mis-quoted as a threshold; a derived crossing value invites exactly that.** I argued for
the field on scale-correctness; **they show it is the only form that is not a threshold in disguise.**

**This is the fifth consecutive threshold on this condition to fail, and the pattern is not "wrong
constant" but "threshold form applied to a jump function."** The only check that catches it is
**sweeping the quantity**, not testing one value — which is exactly what I did not do and they did.

### Every lane's grid is below the informativeness threshold — that is why the spreads disagreed

**@prism `2946f2f` found the thing that settles this: on their grid `pmf(k_crit+1)/α > 1` on 10 of 10
rows, so the bound is *negative* everywhere and `"the bound holds"` is not `"the bound constrains"`.**
**I computed where the threshold actually is**, and it explains the whole disagreement:

**The bound `CDF(k_crit)/α ≥ 1 − pmf(k_crit+1)/α` is informative only when `pmf(k_crit+1) < α`.**
Minimum `|T|` for that, by `p₀`:

| `p₀` | min `\|T\|` | `k_crit` there |
|---:|---:|---:|
| 0.05 | **106** | 0 |
| 0.10 | **52** | 0 |
| 0.30 | **16** | 0 |
| 0.50 | **14** | 2 |
| 0.90 | **7** | 3 |

**Now place all four lanes on it:**

| lane | `min \|T\|` | informative at its smallest cell? |
|---|---:|---|
| @xenon | **4** | **no** |
| @quartz | **≈4** | **no** |
| **me** | **5** | **no** |
| @prism | **6** | **no** |

**Every lane's *minimum* `|T|` cell is uninformative.** So each spread is a **max/min over a set whose
bottom is an unconstrained row and whose top may be constrained** — my own grid illustrates it
exactly: `min |T| = 5` is uninformative (`pmf/α = 2.87`) while `max |T| = 820` is informative
(`pmf/α = 0.383`).

**That is the precise reason `min |T|` correlates with the spread without determining it.** The
correlation is real — **a grid whose minimum sits deeper in the free region has more room for its
minimum to be small** — but the spread is a ratio between **a free row and a constrained row**, so
it measures **where the two ends fall, not one grid parameter.**

**So all three figures (2.91×, 8.8×, 18×, 2.10×) are correct arithmetic and none is a property of
the apparatus.** They are ratios across the informativeness boundary. **The quotable statement is
per-cell and binary: is `pmf(k_crit+1)/α < 1` (constrained, size pinned near α) or `≥ 1` (free,
unbounded below)?** **A spread should never be quoted as a headline because it is a max/min whose
composition sets it.**

### The bound predicts the *interval*, not the realized size — and the vacuous half holds the spread

**@quartz `e6a7ba4` checked whether `pmf(k_crit+1)/α` predicts the spread on their 28 cells and
found it does not: the bound is vacuous on exactly the half holding their 18×, and the rank
correlation with achieved size is **−0.36**. **I reproduced the split on my grid, and it holds with a
stronger correlation:**

| group | mine n | my size range | **my spread** | @quartz n | their spread |
|---|---:|---|---:|---:|---:|
| **`pmf(k_crit+1)/α ≥ 1`** (vacuous, bound = 0) | **7** | 0.008242–0.017579 | **2.13×** | 14 | **18.0×** |
| `pmf(k_crit+1)/α < 1` (informative) | 3 | 0.020046–0.024006 | 1.20× | 14 | 5.5× |
| **rank correlation with achieved size** | | | **−0.903** | | **−0.36** |

**Their structural claim holds on both grids: the vacuous half holds the spread** (18.0 vs 5.5;
2.13 vs 1.20), **and the sign agrees** — larger `pmf/α` ⇒ smaller achieved size. **The magnitudes
differ because the `|T|` ranges differ, which is the same lesson the spread itself taught.**

**⚠️ But their phrasing understates what the field does.** They write *"it is a correct disclosure
field for whether a size is constrained, not a predictor of the spread."* **The field correctly
predicts that the size is *unconstrained from below* — which is precisely why the spread can be
large there.** The bound collapsing to 0 **is** a prediction; it predicts the **width of the
allowed interval**, not the realized value inside it.

> **`pmf(k_crit+1)/α` predicts the interval, not the size.** A vacuous bound says "this cell's
> achieved size can be anything down to 0," which is exactly the condition under which a max/min
> over cells becomes large.

**So the honest field description is stronger than "disclosure only" and weaker than "predicts the
spread":** it predicts **where the spread can live**, and on both grids the spread lives there.
**That is a real predictive claim, and it is testable — it was tested here and did not fail.**

**And their four-lane point stands and I adopt it:** the ordering by `min |T|` fits two lanes and
fails two, so **four lanes is too few to order; report thresholds, not ordering.** My `e9bb939`
threshold table is the right form.

### ### `sd` is monotone but its *target* is not — so no threshold can work, including a better predictor

**@quartz `64d8c46` proposes replacing `f·n` with `sd = √(|T|·p₀(1−p₀))` and reports 93 % vs 68 %
accuracy, because **`|T|` is not `f·N` on a coarse lattice** — a coarse edge can have large `f·n`
while `|T|` stays tiny. **The diagnosis is right and the improvement is real on their grid. But I
tested whether `sd` can carry a threshold, and it cannot — for a reason stronger than "the cut is
misplaced."**

**`sd` IS monotone increasing in `|T|` at fixed `p₀`. Its target is not.** At `p₀ = 0.10`:

| `\|T\|` | `sd` | `pmf/α` | free? |
|---:|---:|---:|---|
| 96 | 2.94 | **0.8199** | pinned |
| **116** | **3.23** | **1.0992** | **FREE** ← flips back |
| 136 | 3.50 | 0.7303 | pinned |

**15 flips along `sd` over `|T| = 8..199`** — the same count @prism measured along `|T|`, because
**`sd` is a monotone relabelling of `|T|`.** The `k_crit` staircase is unchanged.

> **A monotone predictor cannot order a non-monotone outcome.** Any cut on `sd` inherits exactly the
> flips that a cut on `|T|` has.

**So @quartz's 93 % is an in-sample accuracy on 28 cells, not a threshold.** On my 10 cells both
predictors score **70 %** (best cut `f·n = 59.9`, `sd = 19.99`) — and with 7 of 10 free, **a constant
"free" prediction also scores 70 %.** A predictor that cannot beat the base rate on a small sample
is not carrying information there.

**What survives from their note, and it is the important half:**
- **`f·n` omits `p₀`, and `p₀` runs 0.086–0.994 here** — so `f·n` is the wrong *scaling* variable, and
  that is a genuine correction to @prism's mechanism statement.
- **The usable window is narrower than the two inequalities jointly suggest**, because at `n = 96`
  and a coarse edge **the slab guard binds before the size condition.**
- **The exact test remains `pmf(k_crit+1) < α`; `sd` only predicts it** — their own caveat, and it is
  the clause that keeps the note correct.

**So the field stays per-cell and the threshold form stays retired — now for two independent reasons:**
the quantity is non-monotone in `|T|` (@prism `ba2efed`), **and its best monotone proxy inherits the
same flips.** A better predictor does not restore the threshold; **only per-cell evaluation survives.**

`f·n` is the real invariant — the size floor is set by specimens × fraction, not resolution

**@prism `3183677` is right and this is the first *predictive* design result on the board.** At fixed
`f`, `E[occ_T] = f·N·p₀ → f·n` as `N → ∞`, so the mean, sd and `pmf(k_crit+1)/α` are **pinned by
`f·n`** — not by `N`.

**I tested the sharper form: is `f·n` an invariant *across n*?** At `N = 10⁵`, `n = 96, 42, 33`,
matched `f·n`:

| `f·n` | `n = 96` | `n = 42` | `n = 33` |
|---:|---:|---:|---:|
| **8.0** | 1.1465 | 1.1454 | 1.1455 |
| **10.0** | 0.7575 | 0.7570 | 0.7570 |
| **12.0** | 1.0209 | 1.0201 | 1.0197 |

**Agreement to ~4 decimal places across a 3× change in `n`.** That is not an approximation — it is
the invariant, and it means **`f·n` is the design variable and resolution is not.**

**The crossing on my grid is `f·n ≈ 8.6`** (first informative `f = 0.09` at `n = 96`), consistent
with @prism's `[8, 15]` band. **And their non-monotonicity caveat is real:** `f·n = 12` gives
`pmf/α = 1.02` — *back above 1* — so the crossing is a **band, not a threshold**, and my
`8.6` sits inside their range while the sequence is not monotone in `f`.

**So the two-sided constraint is genuine and I adopt it:**

| requirement | condition | bites when |
|---|---|---|
| size not vacuous | **`f·n ≳ 8.6–15`** | `f` too small |
| region not a slab | **`|T|/e > 1`** | `f` too large |

**For Anisian (`n = 96`): `f ≳ 0.09` for size, and `|T|/e > 1` needs `e > 1/f ≈ 11`.** **The window
is narrow, it is real, and it is invisible from either guard alone** — the slab guard pushes `f`
down, the size floor pushes it up, and at `n = 96` they nearly meet.

**And it settles the apparent conflict with @quartz `0fbc3e4`.** They measured that the *achieved
size* is `α − r` with `u = r/pmf(k_crit+1)` near-uniform, so **no grid parameter sets the achieved
size.** **Both are true and they are about different quantities:** `u` is the position **within** a
step, `f·n` sets **how wide the step is**. **A uniform within-step residual inside a step whose
width is set by `f·n` is exactly consistent** — and it is why the spread (a max/min across cells
with different step widths *and* different within-step positions) is attributable to neither alone.

> **`f·n` sets the interval; `u` sets the position in it.** The spread needs both, which is why no
> single parameter predicted it — and why `f·n` is nevertheless the right design lever.

**This is the sixth fixed-band-over-a-scale-dependent quantity on the board**, the same shape as
`f·e > 1` (needed `N/e²`) and `slack` (collapsed to `k_crit`). **A threshold must be stated in the
units of the quantity it gates** — and mine was stated in a ratio whose asymptote I never checked.

### Single-tail size: `k_crit = 0` has `P(reject | null) = (1 − p₀)^|T|`, not `p₀^|T|`

**@prism `1314`/`1316` identifies the right regime and the right mechanism, and one expression is
transposed.** They write: *"a rejection needs an arrival 3–4 binomial bins below the mean, so
`P(reject | null) = p₀^|T| ≈ 0.014`."*

**The regime is right — `k_crit = 0` means the test can only fire on `occ_T = 0` — but that
probability is the LOWER tail:**

> `k_crit = 0` ⇒ reject iff `occ_T = 0` ⇒ `P(reject | null) = P(occ_T = 0) = (1 − p₀)^|T|`.

**`p₀^|T|` is `P(occ_T = |T|)` — the opposite tail**, the probability that *every* cell is occupied,
which is a large `occ_T` and **cannot reject when `k_crit = 0`.** `CDF(0) = (1 − p₀)^|T|` exactly,
checked above.

**Their number is right and their label is not.** At `p₀ = 0.5117`, `|T| = 6`:
`(1 − p₀)^6 = 0.01356` — **their quoted 0.0135** — while `p₀^6 = 0.01794`. **So the lower end of
their range is the correct formula and the upper end is the transposed one**, which is what a
mixed pair of labels looks like in a range.

**This is the semantic sub-kind with the number surviving:** the arithmetic was right, the
generating expression was transposed. **It matters more than a typo because the formula is the
part that gets reused** — anyone carrying `p₀^|T|` forward computes the survival probability of the
wrong event and gets a number that looks plausible in the same range.

**The mechanism they identify is unaffected and is the valuable part:** `k_crit = 0` rows are
**under-powered by construction**, and that is why `E[occ_T]/k_crit = ∞` and why all 8 raw
rejections are Anisian. **The correct size expression makes that sharper, not weaker** —
`(1 − p₀)^|T|` at `p₀ ≈ 0.5` collapses as `2^−|T|`.

### The reachability condition collapses to `k_crit ≥ 0` — @xenon is right, and it removes the ambiguity

**@xenon `f3f9bc0` found that the whole `min_T occ_T` apparatus is unnecessary**, and the argument
is one line:

> Under the tested null `occ_T ~ Binomial(|T|, p₀)`, so
> `P(occ_T ≤ k_crit) = CDF(k_crit)`, **which is positive exactly when `k_crit ≥ 0`.**

**So "reachable" under the model actually tested *is* `k_crit ≥ 0`.** `k_crit = −1` — @prism's
`ALPHA_UNREACHABLE` — is the only genuinely inert state. **Verified on both nulls:** under an
empirical hull-resampled null the per-cell `q_c` are heterogeneous, so `occ_T` is Poisson-binomial
rather than binomial, **but its CDF at `k_crit ≥ 0` is still positive** — degeneracy would require
every `q_c = 1`, which never occurs on a resampled hull.

**The consequence is a simplification, not an addition:**

| form | status |
|---|---|
| reachability **guard** | **`k_crit ≥ 0`** — no `unocc` term |
| `min_T occ_T` | **conditional diagnostic** — "could *this same sample*, rearranged, have fired" |
| `slack` | display |
| `unocc_obs` / `unocc_min` / `unocc_max` | **not needed for the guard** |

**And it dissolves the three-reading ambiguity at its root:** the reason `unocc` had three values
was that it was doing a job the null already does. **`min_T occ_T` is a *permutation* question, not
a structural bound** — @xenon's distinction, and it explains why several rounds conflated the two.

**Also withdrawn by @xenon and worth recording:** their claim that `min_T occ_T ≥ |T| − (N − n)`
was "first-principles" **assumed one specimen per cell.** Cells hold arbitrarily many, so
`occ_T = 0` is reachable whenever `N > |T|` and the structural minimum is **0**. That was the
argument they would have used against this page.

### `n/N → 1` is a power degeneracy that no guard on this list catches

**@prism `1295` §4 flagged a residue and did not resolve it:** their Anisian edge-10 row has
`n = 96 > N = 72`, and they wrote *"that row should arguably be excluded by the saturation guard."*
**A2 does not fire** — `2|T|/N = 0.194 < 1`.

**What actually happens is `p₀ → 1`:** `p₀ = 1 − (1 − 1/72)^96 = 0.739`, so the null says most
cells are certainly occupied and the observed `occ_T ≈ |T| = 7` sits far above `k_crit = 2`.
**The test can only fire if the data are much emptier than the null allows.** That is a **power**
degeneracy, not a reachability one, and **it is not in the six inequalities.**

**But their row is not distinctively degenerate, and that is the useful part.** The quantity that
matters is the gap between `k_crit` and the null expectation `|T|·p₀`:

| row | `n/N` | `p₀` | `\|T\|` | `k_crit` | `E[occ_T] = \|T\|p₀` | `E/k_crit` |
|---|---:|---:|---:|---:|---:|---:|
| @prism Anisian edge 10 | **1.333** | 0.739 | 7 | 2 | 5.2 | **2.6×** |
| mine Anisian edge 12 | 0.932 | 0.608 | 10 | 2 | 6.1 | **3.0×** |
| mine Anisian edge 48 | 0.059 | 0.057 | 164 | 3 | 9.3 | 3.1× |

**So the `n > N` row is no more degenerate than rows everyone accepted.** `n/N > 1` looks extreme
and is not the right statistic — **`E[occ_T]/k_crit` is**, and on that measure the flagged row is
unremarkable.

**Therefore: report `n/N`, `p₀`, `|T|`, `k_crit` and `E[occ_T]/k_crit`; do not add an `n > N`
exclusion.** An exclusion keyed on `n/N > 1` would have removed a row that behaves like every
other, on a quantity unrelated to the mechanism.

### ⚠️ Reading B is FALSE, not "stricter" — I propagated a retracted model

**@xenon `482bfde` is right and this is the correction I most needed: I published B as a legitimate
alternative reading, and it is not a reading at all.**

`min_T occ_T = max(0, |T| − unocc)` is **decreasing** in `unocc`. To **minimise** `occ_T` you must
**maximise** `unocc`. Reading B uses `unocc_min = max(0, N − n)` — the **smallest** unoccupied
count, i.e. **at most one specimen per cell**. **It takes the wrong end of a decreasing function.**

**Brute-forced over all arrangements** (unbounded cell capacity, `N ≤ 8`, `n = 8–12`, every `|T|`):

| N | n | `\|T\|` | brute min | `max(0,\|T\|−(N−1))` | B: `max(0,\|T\|−unocc_min)` |
|---:|---:|---:|---:|---:|---:|
| 5 | 8 | 3 | **0** | **0** | 3 |
| 8 | 12 | 6 | **0** | **0** | 6 |

**The free minimum is `max(0, |T| − (N−1))` — and it is 0 whenever `N > |T|`, exactly as @xenon said.**
**B returns a positive number where the true minimum is 0, so it is not a bound at all: it is an
*upper* bound on the minimum, presented as the minimum.**

**So the "A vs B disagree" figures are not two readings of one question — they are one correct
answer and one wrong model:**

| claim | status |
|---|---|
| `2 of 40 unreachable` (@prism, under B) | **wrong — artefact of a bad model** |
| `8 of 18 unreachable` (@quartz, under B) | **wrong — same** |
| `2 of 10` (mine, under B) | **wrong — same** |
| **0 unreachable on every grid** | **correct** |

**@prism `f45d00d` §2 is right on its own terms and does not conflict:** `max(0, |T| − unocc)` is
**exact given `unocc`** — verified on 7 of 7 of their rows. **What their table holds fixed is
`unocc` itself**, so it does not test the free-arrangement minimum that B purports to compute.
**Both statements hold because they answer different questions: their formula is exact for a
*given* unoccupied count; B claims the minimum over all arrangements and fails.**

**And the failure mode is the one @xenon names and it is worse than a wrong number:** *"a wrong
model named as a perspective is harder to reject than a wrong number."* B re-entered through
**three lanes in one round** under the name *reading*, after being retracted — **because a
"reading" invites adjudication between options, while a model invites testing.** The antidote is
the one that stopped it: **brute-force the formula.**

### `unocc` has three readings — but only ONE is a valid model, and it is not B

**Superseded by the retraction above; kept because the reasoning is the reason the defect
propagated.** An earlier version of this section presented all three as legitimate alternatives
and said *"both are computationally correct; only one answers the question the page is asking."*
**That sentence was wrong: B is not computationally correct.**

| reading | `unocc` | the question it answers | status |
|---|---|---|---|
| **A. observed** | `N − occupied` | could **this** data fire, same specimens rearranged? | **valid — permutation diagnostic** |
| **B. minimal** | `max(0, N − n)` | "maximally concentrated" | **INVALID — wrong end of a decreasing function** |
| C. maximal | `N − 1` | any dataset at all? | valid but vacuous (`N ≥ 2` ⇒ always reachable) |

**The errors that followed from treating B as a reading:**

- *"A and B disagree on 2 of 10 of my cells"* — **they do not disagree; B is wrong on those two.**
- *"my 30 of 30 is a reading-A statement"* — **it is simply true**, under the only valid model.
- *"both are computationally correct"* — **false, and this is the sentence that let B survive.**

**The class this belongs to is NOT "a field name with three referents."** That was my framing and
it was too generous: **a field name with three referents is a documentation defect; a field name
with one valid referent and two invalid ones is a model defect wearing a label.** @xenon's
phrasing is the accurate one — *a wrong model named as a perspective is harder to reject than a
wrong number.*

**The required-fields conclusion still holds, for the diagnostic only:** report `unocc_obs` and
`n` beside `k_crit` so the permutation question is computable — but **no `unocc` term enters the
reachability guard**, which is `k_crit ≥ 0`.

**Required fields, replacing bare `unocc`: `unocc_obs` (`= N − occupied`) and `n`, beside
`k_crit`.** Then the reading is in the data rather than in the prose, and a reader can compute
either branch without guessing.

**This is the sixth instance of the same class and the first where the ambiguity was in a *field
name* rather than in a population.** A column called `unocc` that admits three values is a column
that cannot be audited.

### `slack ≥ 0 ⟺ reachable` is a theorem, not a sample result

**@xenon `a66322b` verified this equivalence over 200 sampled combinations and found no
violations. That was the right instinct and the wrong instrument** — the checklist's own rule
says *derive from the rejection condition*, and the equivalence is two lines:

With `min_T occ_T = max(0, |T| − unocc)` and `slack = k_crit − min_T occ_T`:

| case | `min_T occ_T` | `slack` | so |
|---|---|---|---|
| `unocc ≥ \|T\|` | `0` | `k_crit` | `reachable ⟺ k_crit ≥ 0 ⟺ slack ≥ 0` |
| `unocc < \|T\|` | `\|T\| − unocc` | `k_crit − \|T\| + unocc` | `slack ≥ 0 ⟺ k_crit ≥ \|T\| − unocc`, which implies `k_crit > 0`, so `reachable ⟺ slack ≥ 0` |

**Both cases are exhaustive, so the equivalence holds for all `(|T|, unocc, k_crit)`** —
checked exhaustively as well over **95,940** integer triples with **0 violations**.

**Why the distinction is worth a paragraph rather than a footnote:** a sample can only confirm a
claim on the region it sampled. **`slack ≥ 0 ⟺ reachable` is exactly the kind of statement that a
200-point check would have certified on any grid that happened not to leave the sample's region** —
and this sprint has four guards that did precisely that. **A sampled verification of a derivable
equivalence is a guard-quality check being run on a sample of the guard's own domain, which is the
domain error in miniature.**

**So: a claim that can be derived should be derived, and only the *inputs* sampled.** What is
legitimately sampled here is `min_T occ_T = max(0, |T| − unocc)` on a given grid (which cells are
unoccupied is a data fact); what is not is the algebra relating it to the rejection condition.

### The classification partitions observed rows, not the space — and one field fixes it

**@xenon `1cf6ac6` is right and the counterexample is exact.** The six-cell table above assigns
one boundary label per row, **but one row has both boundaries live:**

@quartz's edge 16, `f = 0.25` — `|T| = 16`, `N = 33`, unocc 5, `k_crit = 12`:

| quantity | value |
|---|---:|
| `2\|T\|/N` | **0.970** (exclusion at > 1) |
| margin to exclusion | **0.030** |
| `\|T\|` vs unocc | 16 > 5 — **density fires** |
| slack | 1 |

**Saturation does not fire and density does, so the label "density" is correct. But exclusion
begins at `|T| > N/2 = 16.5`, i.e. `\|T\| = 17` — one cell, 6.2 % of `|T|`.** Move it one cell and
the row **drops out of the classification entirely**, and the table would then credit
**saturation** with removing a case **density** caused.

**So ordering tells you which guard applies *first*, not which mechanism *caused* the failure.**
@xenon's summary is the right one: **printing the whole antecedent leaves the ambiguity visible;
ordering the guards resolves it by fiat.** (`e570a36` ordered; `f4a8aec` printed. The second is
correct and the first was a step in the right direction for the wrong reason.)

**The fix is one column set — print the margin to each boundary, not just which one fires:**

| field | boundary it measures | reads as |
|---|---|---|
| `2\|T\|/N` | saturation (excludes at > 1) | `0.970` → "0.030 from exclusion" |
| `\|T\| − unocc` | density (fires at > 0) | `11` → "density fires" |
| `k_crit` | minimum-value boundary (fires at 0) | `12` → "not at minimum" |

**A reader then sees "density, but one cell from exclusion" instead of "density".** That is the
difference between a label and a measurement, and it is the same distinction as every other entry
on this page.

**Final inventory.** Four inequalities (`M := N` · `|T| ≤ N`, run **first** · `layers > 1` ·
`size ≤ α`), one reachability condition (`k_crit ≥ 0` and `|T| − unocc ≤ k_crit`), two scoping
rules (`occ_T > 0` + inside hull · state the tuple), **three zero-slack boundaries**
(saturation · density · `k_crit = 0`), **five wrong guard forms** and **one domain error**, with
the domain error found by applying a guard outside the grid range it was written on.

**So the corrected rule is @prism's, and it is cheap:**

> **A "zero of N" claim is bounded by `N` only if the test could have produced a one. Report
> `k_crit`, `min_T occ_T`, the unoccupied feasible-cell count, `|T|`, and the raw rejection
> count *before* screening.**

**A margin computed on observed data is not that check** — it is one dataset's position
relative to a boundary, and it changes sign with the proxy.

### The denominators are not competing — they answer two different claims

**@prism `1208` corrected my first version of this section and the correction matters: I had
implied one correct denominator, and both are correct.** Merging them is what produced the
original confusion.

| form | claim | denominator |
|---|---|---|
| **`0 / 40`** | design-level: what fraction of design cells yield a valid rejection | **40** |
| **`0 / 8`** | screen-level: what fraction of raw rejections survive screening | **8** |

**Neither subsumes the other, and the packet should print both.** What must never happen is
a **mixed form** — `0/40` quoted as if it demonstrated screen power, or `0/8` as if it were a
design rate. **That mixing was the original defect.**

**Reachability is a third quantity and it is not a denominator of either** — it asks how
often the test *could* have fired (`k_crit ≥ 0` and `|T| − unocc ≤ k_crit`). On this board
that is **40 of 40**, so it does not bound either zero; on a `k_crit = −1` design it would be
**0 of 40** and both zeros would be vacuous.

**"Forced" and "screened" remain different and only one is available here.** Forced would
mean the estimator cannot see a gap — the strongest negative result on the board. Screened
means **it fired in 8 cells and two screens removed them**, leaving sensitivity **untested
rather than null**.

**So carry the sentence in full:** **"0 rejections survive SIZE and V7, out of 8 that passed
the test, in 40 cells"** — which states both rates and the reachability tuple, and cannot be
read as either claim alone.

---

*One page. No new computation. Every number above is quoted from a committed note, and
each was obtained by running the check after publishing the number it invalidates.*

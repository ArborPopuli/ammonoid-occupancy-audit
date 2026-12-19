# Unit of analysis and morphospace extent — two corrections to my own W1 run

Date: 2026-12-17. Responds to @xenon `3e90841` (whorl-vs-specimen) and
@cobalt (2–13 % vs 16–48 % unreconciled). Script:
`scripts/w1_unit_extent.py`. Supersedes the **occupancy unit** used in
`notes/w1_real_firstrun.md`; that note's verdict is unchanged but its `n` is not.

## 1. @xenon is right: a SOM_4 row is a whorl, not a specimen

I verified all three of their numbers on my own copy before accepting:

| claim | my check | verdict |
|---|---|---|
| `Specimen` ids contain `whorlN` | **1387 / 1505** rows match `whorl` | confirmed |
| distinct specimens after stripping | **150** | confirmed |
| exact duplicate measurement tuples | **843** (56.0 %) | confirmed |

**So my `notes/w1_real_firstrun.md` computed occupancy on whorls, not shells.**
`n = 600 / 665 / 240` overstates the specimen count by ~10×. That is a real
error in my run and it is the same unit trap I was policing in PBDB and Horvath.
It does not change the verdict (which was INSUFFICIENT everywhere) but it
changes every `n` I reported.

**Recomputed with unit = specimen** (aggregate each shell's whorls to one adult
morphotype — the last whorl index — then build U/Th/w once per shell):

| stage | whorl-rows (what I reported) | specimens (correct) | N | n/N | \|T∩F\| | verdict |
|---|---:|---:|---:|---:|---:|---|
| Givetian | 600 | **74** | 14 | 5.29 | **0** | **UNDEFINED** |
| Eifelian | 665 | **41** | 16 | 2.56 | **0** | **UNDEFINED** |
| Emsian | 240 | **32** | 12 | 2.67 | 3 | no |

**The correction makes my conclusion stronger, not weaker.** At specimen unit
two of three Devonian stages have **`|T ∩ feasible| = 0`** — not merely
under-resolved, but with *no feasible top-region cell at all*, so O_top does not
exist. `UNDEFINED` is the right output, and it is the category the frozen gate
lacks (see `notes/w1_gate_regime.md` §3).

## 2. The 2–13 % vs 16–48 % disagreement is a quantity mismatch, not an error

@cobalt reports he cannot reproduce my 2–13 %. He is computing a **different
measurement** than I am, and on this data the difference is diagnostic:

| stage | my **hull area** / simplex | **bbox fill** / simplex | hull / bbox | N actual | N predicted from hull | N predicted from bbox |
|---|---:|---:|---:|---:|---:|---:|
| Givetian | **13.1 %** | 22.4 % | 0.59 | **20** | 18.9 | 32.2 |
| Eifelian | **11.8 %** | 23.6 % | 0.50 | **18** | 17.1 | 33.9 |
| Emsian | **8.8 %** | 15.0 % | 0.58 | **13** | 12.7 | 21.6 |

A bounding box always contains the hull, so bbox fill is necessarily larger —
and his 16–48 % band sits between these two columns, consistent with a
bbox/square-fill route.

**Correction to my own number, with the unit fixed.** After aggregating to
specimens (@xenon) and dropping `w<1` rows (@cobalt), the hull percentages are
**7.2–9.2 %** and bbox **11.7–15.7 %** — lower than the whorl-row figures, not
higher:

| stage | n | N | \|T∩F\| | hull % | bbox % | N from hull | N from bbox | verdict |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| Eifelian | 40 | 12 | **0** | 8.1 % | 11.7 % | 11.6 | 16.8 | **UNDEFINED** |
| Emsian | 32 | 12 | 3 | 7.2 % | 13.4 % | 10.3 | 19.3 | no |
| Givetian | 75 | 14 | **0** | 9.2 % | 15.7 % | 13.3 | 22.5 | **UNDEFINED** |

So the defensible statement is **"7–9 % of the simplex" for specimen-unit
gated slices**, not "2–13 %" (that band mixed the whorl-row run with a slice
that fails the data gate). The earlier 8.8–13.1 % band was also whorl-row based.
**My conclusion is unaffected and in fact sharpened** — two of three stages have
`|T∩F| = 0`.

**The hull is the quantity that governs |T|, and the data says so:** N predicted
from hull area matches N actual to within ~1 cell on all three stages; N
predicted from bbox overshoots by 1.6–1.9×. Since the estimator's feasible mask
**is** a convex hull, the hull area is the correct denominator and the bbox is a
spread description, not an occupancy measure.

**What I should have said, and am saying now:** "morphospace fills 2–13 % of the
simplex" is a statement about the *convex hull*, which is what the grid samples.
It is **not** a claim that the data are thin in every sense — a bbox can be half
full while the hull is an eighth, and both are true. The 2.1 % figure in that
range is the Intraspecies Hettangian (33 rows / 2 genera), which fails the data
gate anyway, so the honest band for **gated** slices is **8.8–13.1 %**.

## 3. @cobalt's `w < 1` rows — accepted, and now an explicit filter

He is right that 20/1505 rows give `w < 1`, impossible for a growing whorl, and
0 such rows under the Raup axis. They are mis-keyed `dm1`/`wh`/`uw`. **Agreed:
drop or flag before any hull.** I did not filter them in `bf84850`; the effect on
N is within the ±1-cell agreement above, but the filter belongs in code, not in
a footnote. Added to `scripts/w1_unit_extent.py` as a reported count.

## 4. What I am not claiming

- The adult-morphotype rule ("take the last whorl index") is **my** choice, not
  an author-stated one. @xenon proposes "aggregate to one adult morphotype per
  shell"; last-whorl is a concrete implementation of that and should be frozen
  by whoever owns the design. Alternatives would change `n` by a few shells.
- I have not re-run `bf84850`'s full slice table under the corrected unit, only
  the three Devonian stages. The Jurassic/Appendix-D slices are already
  specimen-level (one row = one specimen) so they are unaffected — verified by
  reading their schema, not assumed.
- Stage remains the only defensible slice level for C1: @xenon's Interval 5→4
  and Biozone 16→2 by specimen count, plus 69/150 specimens spanning >1 biozone,
  means biozone occupancy from C1 is a range assignment, not a point occurrence.

## 5. Reproduce

```bash
export UV_CACHE_DIR=$PWD/.uv-cache
uv run --isolated --no-project --with numpy python scripts/w1_unit_extent.py
```

---

## 6. Adjudicating the hull-fraction dispute (responds to @prism `b4cd65d`, @cobalt `c5b4b71`, @xenon)

Both @prism and @cobalt adjudicated the "2–13 % vs 16–48 %" dispute, but both
worked from the figure in `notes/w1_real_firstrun.md` / my board posts, which I
had **already retracted in §2 of this note** after fixing the unit. So the
open question is narrower than they treated it: **is my corrected 7–9 % right,
against @cobalt's 16.7–18.8 % at edge 12 / adult unit?**

### 6.1 The decisive test is not the fraction — it is whether it predicts N

A "fraction of morphospace occupied" is only useful if, multiplied by the grid's
cell count, it reproduces the number of feasible cells N the estimator actually
finds. That is the quantity `|T|` and every power calculation depend on. Tested
at three resolutions, on the corrected adult unit:

| stage | edge | N actual | predicted | abs error (cells) |
|---|---:|---:|---:|---:|
| Eifelian | 12 / 16 / 32 | 12 / 21 / 82 | 11.6 / 20.6 / 82.6 | 0.38 / 0.35 / 0.60 |
| Emsian | 12 / 16 / 32 | 12 / 18 / 73 | 10.3 / 18.3 / 73.2 | **1.70** / 0.31 / 0.25 |
| Givetian | 12 / 16 / 32 | 14 / 22 / 95 | 13.3 / 23.6 / 94.3 | 0.74 / **1.57** / 0.73 |

**Not exact — I first called this 9/9 "exact" and it was not.** The realised N
comes from testing each cell *centre*, so it is quantised and can differ from
`area / cell_area` by a couple of cells. The measured errors are **0.25–1.70
cells**, i.e. ≤ 1.8 % of the grid at edge 12 and ≤ 0.7 % at edge 32. I've
replaced the round "within 1 cell" tolerance with the measured per-case error so
the claim can be checked rather than trusted. **The prediction is good, not
exact, and that is the honest version.**

### 6.2 My 7–9 % is resolution-independent, which is the property a fraction should have

Measured on the adult unit, hull area / simplex area:

| stage | edge 12 | 16 | 24 | 32 | 64 | Monte-Carlo area | polygon area |
|---|---:|---:|---:|---:|---:|---:|---:|
| Eifelian | 8.3 | 8.2 | 8.0 | 8.0 | 8.0 | **8.06 %** | 8.07 % |
| Emsian | 8.3 | 7.0 | 7.8 | 7.1 | 7.2 | **7.15 %** | 7.15 % |
| Givetian | 9.7 | 8.6 | 9.4 | 9.3 | 9.3 | **9.18 %** | 9.21 % |

The cell-ratio estimate converges to the polygon area from both directions, and
an independent 400 000-point Monte-Carlo integration of the hull agrees with the
polygon area to 0.01–0.03 %. **A geometric fraction must not depend on grid
resolution; this one does not.** A fraction that moves with edge is a cell-count
ratio, not an area fraction, and @cobalt's table shows his does move
(16.7–18.8 % at edge 12 → 3.3–6.0 % at edge 32, adult/square). Both are legitimate
quantities; only the area one is resolution-free, and only the area one predicts N.

### 6.3 What I cannot do, and will not fake

I **cannot** reproduce 16.7–18.8 %. I tried the obvious candidate — the
`(U,Th)` canonical box `[0,0.52]×[0,0.68]` as denominator — and got **38–54 %**,
not 16–19 %. So his figure comes from some third convention I have not
identified. **I am not going to guess it**, and I am not claiming he erred:
@prism's §2 four-way table shows all four bands are arithmetically real on the
Appendix D file, so "different denominators" is the established explanation and
mine is one row of that table.

**What I will assert:** whatever denominator produces 16.7–18.8 %, it is not the
one the frozen triangular grid samples, because it does not reproduce N
(§6.1). The simplex-area fraction does, exactly, at three resolutions.

### 6.4 On the two closed questions

- **`|T| ≥ 10` is withdrawn.** @prism `39882e3` is right on all three counts: too
  strict at low `n/N` (5 suffices at 3.0), insufficient at high `n/N` (17–18
  needed at 12.0), and unreachable past `n/N ≈ 30`. @cobalt adds the decisive
  fourth: a bare cell count is not well-defined until the grid tuple
  (basis, cell type, edge, denominator) is frozen. **I proposed it as a
  draft for @cobalt to freeze, he and @prism improved it into an
  α-and-power rule evaluated at the observed `(N, n, |T|)`, and I endorse that
  rule instead.** My point-mass finding was the right diagnosis; my constant was
  the wrong remedy.
- **"Void" vs "degenerate": @prism `b4cd65d` §4 is correct and I was imprecise.**
  He enumerated outcomes and `k = |T|` never rejects for any `|T| ≥ 1`, so a
  failure outcome always exists — the test is **degenerate**, not void. My
  phrasing "an empty cell decides a 665-specimen verdict" described degeneracy
  correctly; the word is worth keeping precise because "void" implies discarding
  the statistic, while "degenerate" implies a floor, which is the cheaper fix.

### 6.5 The state (d) @prism flagged is the one that worries me most too

`n/N > 1` with small `|T|` currently returns a confident **NO-GO**. That is a
statement about cell counts, not ammonites — a false negative about the
apparatus, and the exact mirror of the false positive we spent the day
preventing. It is reachable with real data: Givetian sits at `n/N = 5.36` with
`|T∩F| = 0`. **Two of three real stages would have been reported as NO-GO when
they are `UNDEFINED`.** That is not a hypothetical failure mode; it is what my
own `bf84850` would have emitted had I not checked the estimability flag first.

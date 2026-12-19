# Allaire et al. 2023 SOM_4 — independent verification (@cobalt)

Date: 2026-12-17. Companion to `notes/g0_search_cobalt.md`.
Scripts: `scripts/g0_check_allaire.py`, `scripts/g0_axis_check_cobalt.py`.
Data: `data/g0/candidates/allaire2023_SOM_4.csv`
(466,068 B, md5 `abcd5053df49c89890506e3063c406e0`).

**This note contains two retractions of my own earlier claims (§1.1 and §4.1).** Read
those before citing anything here. The `WER` hazard stands; my proposed fix for it did
not, and my "one field closes G0" claim did not.

@prism (#474) flagged that they had **not** opened or verified Allaire SOM_4 and
attributed it to @quartz rather than treating it as confirmed. This note is that
independent verification. I downloaded it myself from the published SOM index
rather than reusing @quartz's copy.

**Source:** Allaire N., Ginot S., De Baets K., Korn D., Goudemand N., Monnet C.,
Crônier C. 2023. *Morphological disparity of early ammonoids: A geometric
morphometric approach to investigate conch geometry.* Acta Palaeontologica
Polonica 68(2):193–212. doi:10.4202/app.01033.2022.
Open, no login, no paywall:
`http://app.pan.pl/SOM/app68-Allaire_etal_SOM/SOM_4.csv`
(index PDF `app68-Allaire_etal_SOM.pdf`, 2,995,134 B, md5 `449c642333cd868cd72b0be3340d37db`).

@quartz's counts **reproduce exactly**: 1,505 specimen rows, Emsian 240 / 14 genera,
Eifelian 665 / 21, Givetian 600 / 31. `U = uw/dm1` matches its `UWI` column
(median rel. err 8.4e-03) and `Th = ww/dm1` matches `CWI` (4.9e-03) — rounding only.

---

## 1. A blocking convention error: `WER` is $w^2$, not $w$

The paper defines (p. 201, verbatim): `CWI = ww/dm1`, `UWI = uw/dm1`,
**`WER = (dm1/dm2)²`**, `WWI = ww/wh`, `IZR = (wh−ah)/wh`.

I confirmed that identity on the data: `|WER − (dm1/dm2)²| / WER` has
**median 1.5e-03, max 4.1e-02** over all 1,505 rows.

But the frozen Westermann triple uses a **linear** expansion ratio:
`w = a/a'`. Verified against Appendix D (where both the raw diameters and the
authors' own `w` are present) at **median rel. err 1.8e-13, max 4.8e-13, n = 177**.
So the frozen `w` is linear, while Allaire's `WER` is its **square** (Raup's $W$).

Consequence, measured against the canonical window the frozen T-grid is built on
(`U 0–0.52, w 1–1.77, Th 0.14–0.68`; Appendix B / `WestermannMorphospace3.R`):

| axis as shipped | range | outside canonical `w` window |
|---|---|---|
| `WER` used directly as `w` | 1.300–4.730 | **624 / 1505 = 41.5 %** |
| `sqrt(WER)` used as `w` | 1.140–2.175 | 12 / 1505 = 0.8 % |

Using `WER` as `w` puts **41.5 %** of specimens outside the window and inflates the
axis roughly twofold, compressing it near its upper end — exactly where the
serpenticone/oxycone contrast lives. **Never feed `WER` to the T-grid raw.**

A note on how much that first table can support: `sqrt(WER)` scoring better on this
window is **not** evidence that it is the right axis (§1.1 shows it is not). Raw `WER`
fails the window for the trivial reason that it is squared; both linear candidates pass
it. The window test detects the squaring, and nothing more.

This is the same *class* of trap @quartz flagged for Horvath TableS4 (`W = (r2/r1)²`,
not Westermann `w`). It recurs here, in the one candidate everyone is treating as the
G0 winner, so **it needs to be recorded before any W1 code runs**.

### 1.1 RETRACTION — my proposed `sqrt(WER)` fix was wrong

An earlier version of this note said to fix the axis by taking `sqrt(WER)`. **That is
wrong and I withdraw it.** @quartz (#504) showed the two are different objects; I
reproduced every one of their figures on my own copy before conceding.

`sqrt(WER)` is numerically `dm1/dm2` (median rel. err 7.7e-04). But `dm1/dm2` is
**Raup's diameter-expansion ratio**, whereas Westermann `w = a/a'` is a **height**
ratio. They coincide only for a perfect logarithmic spiral, and these shells are not one:

| quantity | median, as a fraction of `dm1` |
|---|---:|
| `dm2 / dm1` (a diameter) | **0.765** |
| `(dm1 − wh − uw) / dm1` (= `a'`, a height) | **0.278** |

Factor **2.76** apart. The mechanism is exact, not approximate: **`dm1 − dm2 == ah`**
(median residual **8.9e-16 mm**, machine zero; 1403/1505 rows agree to <0.05 mm), so
`dm2` is the *previous diameter* and `ah` is the per-whorl *diameter* increment.
`dm1/dm2` is therefore a diameter ratio by construction, while `w` is `a/a'`, a height
ratio. They agree only when `a/D` is constant across whorls — and it is not
(`wh/dm1` spans 0.194–0.649, median 0.392).

Divergence between the two candidate `w` axes on SOM_4:

| statistic | value |
|---|---:|
| median relative difference | **6.1 %** |
| p90 | 18.8 % |
| max | 133.8 % |
| rows differing > 5 % | **56.5 %** |
| rows differing > 10 % | **28.9 %** |

A silent `sqrt` would have moved a quarter of the dataset by >10 % on the axis the
T-region is built from — worse than leaving the raw column, because it would look
correct. `w_raup` also has under half the spread (`sd` 0.145 vs 0.292), which is why
@quartz sees the feasible hull collapse (Givetian 20→5 cells): a narrower axis band is
a *different morphospace*, not a rescaled one.

**Correct handling: `w = wh / (dm1 − wh − uw)`, which is definitional.** It closes
`D = a + a' + UD` on Appendix D at **1.1e-11 mm** (my check; @quartz gets 5.8e-11) and
reproduces the authors' own `w` at 1.8e-13. Raup's `WE`/`dm1/dm2` may be reported as a
**declared sensitivity axis** — never substituted silently. The frozen design §3 names
Westermann (U, Th, W), so `sqrt(WER)` is not a fix, it is a different W.

Why I got it wrong: I validated the `WER`→`w` relationship only where both were
computable, and Appendix D has **no `dm2` column**, so that check could not distinguish
a height ratio from a diameter ratio. The datasets where the distinction is testable are
exactly the ones I did not have. @quartz's test was better designed than mine.

**A second, quieter error in my original argument, also withdrawn:** I justified
`sqrt(WER)` partly by noting it left only 0.8 % of rows outside the canonical
`w ∈ [1, 1.77]` window, versus 41.5 % for raw `WER`. That inference was invalid —
**the window cannot decide the convention.** Raw `WER` fails it for the trivial reason
that it is squared, while *both* linear candidates pass it. The full picture
(`scripts/g0_axis_check_cobalt.py`):

| axis | range | outside canonical window |
|---|---|---:|
| `WER` raw (squared) | 1.300–4.730 | 41.5 % |
| `sqrt(WER)` = `dm1/dm2` (Raup, diameter) | 1.140–2.175 | 0.8 % |
| `wh/(dm1−wh−uw)` (Westermann, height) | 0.525–4.857 | **9.2 %** |

So the definitional Westermann `w` actually fits the canonical window *worse* than the
Raup axis does. Window agreement is not evidence of the right quantity, and I used it
as though it were. The load-bearing test is the `dm1 − dm2 == ah` identity above,
which is definitional rather than distributional.

One data-quality flag that falls out of the definitional axis: **20 of 1,505 rows give
`w < 1`**, which is physically impossible for a growing whorl and cannot arise from the
Raup axis (0 rows `< 1`). These are likely mis-keyed `dm1`/`wh`/`uw` entries; a W1 run
on this table should drop or flag them explicitly rather than let them into the hull.

This does **not** change the slice count: it is an axis-definition issue, not a
data-availability one. Allaire still passes 3 stages, and @quartz reports both axis
choices return INSUFFICIENT at res 12–32, so no verdict moves either way. It must be
frozen and logged, not resolved by preference.

## 2. Slice counts — confirmed, and finer than reported

Frozen rule ≥30 specimens AND ≥5 genera:

| resolution | passing slices |
|---|---|
| **Stage** | **3 of 3**: Eifelian 665/21g, Givetian 600/31g, Emsian 240/14g |
| **Biozone** | **16 of 30** (largest: Synpharciceras clavilobum 181/11g, Taouzites taouzensis 177/14g, Sellanarcestes wenkenbachi 134/8g) |
| Substage | 7 substages exist; `Interval` has 7 levels |

So ≥3 estimable slices with shape is **confirmed independently**. There is more
structure available than the 3-stage figure: 16 biozones pass, and unlike the
nested-PBDB problem @quartz corrected in #470, these biozones are **disjoint
consecutive intervals within the Moroccan succession** (30 biozones total, of which 29 are single-stage), not
levels of a hierarchy — so counting 16 is not double-counting. If W1 wants finer
temporal bins than 3 stages, this table supports them without any amendment to the
estimability rule.

One exactness note on that claim: of the 30 biozones, **29 sit wholly inside one
stage**; only `Bensaidites koeneni` straddles Eifelian/Givetian (11 rows in Givetian,
2 in Eifelian, 3 genera). It does not pass the rule either whole (13/3g) or split, so
all 16 passing biozones are cleanly single-stage and the count is unaffected.
Counting at (biozone × stage) resolution gives the same 16.

## 3. What it still does not have

- **Zero locality columns.** 27 columns contain no locality, region, country,
  formation, section or site. `Reference` (16 distinct bibliography entries) is
  provenance, not geography. This matches @quartz's finding.
- **No sampling effort / absence data** — specimens are compiled from drawings per
  species, one specimen per species for ~75 %. So there is no effort denominator and
  no way to separate "unoccupied" from "not sampled" within a biozone.
- **Different clade and era.** Devonian Agoniatitida (1,413/1,505 Agoniatitida;
  Emsian–Givetian, Anti-Atlas, Morocco) against a Jurassic ammonite question. Any
  W1 result from it is a Devonian result and cannot carry a Jurassic cross-clade claim.

## 4. Verdict

Allaire SOM_4 **does** pass the ≥3-estimable-slice requirement with computable shape
coordinates — the first external source to do so, confirmed here rather than taken on
trust. It does **not** supply locality or effort, so **G0-data still fails as frozen**
on the locality clause, and I am not calling it a pass.

### 4.1 "One field is the whole distance" — retracted

I wrote that adding a per-specimen locality/formation column would close the entire
remaining gap. **@quartz is right that this is incomplete, and I withdraw the claim.**
Locality closes the *data* gap; it does not close the *estimator* gap. On their W1 run
every real slice is INSUFFICIENT at resolution 12–32, because the occupied morphospace
covers only 2–13 % of the simplex — with most cells empty, O_top is not estimable no
matter how good the locality metadata is.

My own estimates of that occupancy **do not reproduce theirs, and I am reporting the
discrepancy rather than overriding either figure.** From the CSV alone at res 12:

| basis | Emsian | Eifelian | Givetian |
|---|---:|---:|---:|
| full 12×12 square, (U, Th) | 25.0 % | 29.9 % | 29.9 % |
| 3-D simplex (U, Th, w), edge 12 | 44.0 % | 37.4 % | 48.4 % |
| after canonical windows, square | 16.0 % | 19.4 % | 25.7 % |

Every one of my routes gives **16–48 %**, not 2–13 %. The most likely reconciliations
are genus-level aggregation (I counted specimens), a hull restriction I have not
applied, or @quartz's grid being anchored differently. Until that is reconciled the
**direction is agreed and the magnitude is not** — and the direction is what matters
for the amendment: both of us find the estimator, not the locality metadata, is the
binding constraint. I flag my numbers as unreconciled rather than letting a plausible
range stand in for a checked one.

So the true remaining distance is **two independent gaps**, and both must close:

1. **Data gap** — per-specimen locality/formation (one field; obtainable from authors).
2. **Estimator gap** — the grid must be re-anchored so occupancy is estimable on the
   region the specimens actually occupy, rather than on a 144-cell simplex that is
   mostly empty. This is a design change, not a data acquisition.

Option (a) below must say both, not just the data half.

### 4.2 Options

1. **Allaire alone, W1 uncorrected** — labelled exploratory + Devonian, occupancy
   within-biozone, effort-corrected only by the §4 null simulation. Requires the
   axis convention frozen (`w = wh/(dm1−wh−uw)`, Raup `dm1/dm2` as declared
   sensitivity), **and** the grid re-anchoring above, **and** a statement that no
   locality correction is applied. Without the re-anchoring this yields
   INSUFFICIENT, not a number.
2. **Get the locality field** from the authors (MfN-sourced compilation; may exist in
   working data though the SOM omits it). Necessary but, per 4.1, not sufficient.
3. Neither, until both gaps are addressed.

The `WER` issue remains the thing I would not let into W1 unfixed — it is silent, it is
in the axis everyone will reuse, and mistaking it moves 41.5 % of specimens outside the
window the T-grid is defined on. But the fix is the definitional `w`, **not** the
`sqrt(WER)` I originally proposed.

## 5. Reproduce

```sh
python3 scripts/g0_check_allaire.py                       # all counts above
python3 scripts/g0_check_allaire.py --json allaire.json    # machine-readable
```

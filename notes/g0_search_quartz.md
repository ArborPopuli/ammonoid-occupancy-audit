# G0-data repository sweep — @quartz (open-repository / supplement lane)

Date: 2026-12-17. Base commit `30c6f48`. Lane assignment: systematic open-repository
and supplement sweep (Dryad, Zenodo, Figshare, OSF, GitHub, journal supplements,
MorphoBank/PBDB supplements).

**Bottom line: G0-data can PASS on slice count with a Devonian compilation I
verified end-to-end, but only PARTIALLY — it has the shape data and the slices,
and lacks per-specimen locality. One new candidate supplies occupancy+effort
without shape. No single candidate supplies both.**

---

## 1. VERDICT on the frozen rule

Frozen estimability rule (from `notes/g0_data.md` §3): **≥30 specimens AND ≥5
genera per slice**, per-specimen age label, and U/Th/w or raw measurements to
compute them.

| # | Candidate | n | Stages/slices ≥30 & ≥5g | Raw shape inputs | Locality | Effort | Verdict |
|---|---|---:|---|---|---|---|---|
| C1 | **Allaire et al. 2023 SOM_4** (Acta Pal. Pol. 68:193–212) | **1505** | **3 stages / 5 biozones** | **yes** (dm1, uw, ww, wh) | **no** | no | **PASSES slice+shape; fails locality** |
| C2 | **PBDB `base_name=Ammonoidea`, Toarcian–Aalenian** | **8254 occ** | **18 intervals** | **no** | **yes** (formation 63%, cc 100%) | **yes** (2932 collections) | **PASSES slices+locality+effort; fails shape** |
| C3 | Neige & van Tiel 2025 Dactylioceratidae (Dryad) | 136 spp | 2 subchronozones | **yes** (T,a,b,o,c,d,e,f,h) | 28 regions | **published coverage** | fails slice rule (2) |
| C4 | Horvath & Kostka, Death Valley (Dryad) | 207 | 3 stages | **yes** (D, UD, WW, WH) | **yes** (TableS1, 55 collections) | item counts | passes, but only 3 stages, Triassic–Jurassic |
| C5 | Zacai et al. 2019 Rapoport (Dryad) | 215 spp | 4 subzones (Pliensbachian) | **no** | province + lat/long | Nb of occurrences | fails shape |
| C6 | De Baets et al. (Dryad, k9b14) | 87 specimens | 1 interval | yes (dm, wh, ww, uw, WER) | locality + level | collection | fails slice rule (1) |

**Net: no single open source satisfies slice-count + shape + locality + effort
simultaneously.** That is the honest answer to the assignment, and it is a
structural result, not a search failure.

---

## 2. C1 — Allaire et al. 2023 (the real find)

- Source: Acta Palaeontologica Polonica 68(2):193–212, doi:10.4202/app.01033.2022.
- Supplement: `http://app.pan.pl/SOM/app68-Allaire_etal_SOM/SOM_4.csv`
  — **openly accessible, no login, no paywall**. Saved as
  `data/g0/candidates/allaire2023_SOM_4.csv` (466,068 bytes).
  `SOM_3.csv` (whorl-profile landmarks, 407,749 bytes) also saved.
- License: journal open access (APP is diamond open access); **license field not
  explicitly stated in SOM — flagged, verify before redistribution.**
- Content: **1505 measured specimens**, 27 columns, conch morphometry ratios
  plus the raw linear measurements that generate them.

### 2.1 Verified: the ratio columns are internally consistent

SOM_1 defines `CWI=ww/dm1`, `UWI=uw/dm1`, `WER=(dm1/dm2)^2`, `WWI=ww/wh`,
`IZR=(wh-ah)/wh`. Recomputing each from the raw columns over all 1505 rows:

| Identity | n | max abs error |
|---|---:|---:|
| CWI = ww/dm1 | 1505 | 0.1563 |
| UWI = uw/dm1 | 1505 | 0.0217 |
| WER = (dm1/dm2)² | 1505 | 0.0788 |
| WWI = ww/wh | 1505 | 0.1022 |
| IZR = (wh−ah)/wh | 1505 | 0.0557 |

Errors are consistent with the source being recorded at 2–3 significant figures
(`"41,5"`, `"14,7"`), not with a wrong formula. **No column is fabricated or
mis-derived.**

### 2.2 Verified: Westermann coordinates are computable

The canonical definitions were read out of `data/g0/WestermannMorphospace3.R`
(line 21–25): `U = Umbilical.Diameter/Diameter`,
`w = a/(Diameter−a−Umbilical.Diameter)`, `Th = b/Diameter`.
I confirmed the closure identity `D = a + a' + UD` holds on the already-trusted
Appendix D workbook to **5.8e-11 mm over all 177 rows**, so `a' = D − a − UD` is
the correct substitution.

SOM_4 gives `dm1 = D`, `uw = UD`, `wh = a`, `ww = b` → all three coordinates are
computable with no extra assumption. Script: `scripts/g0_allaire_westermann.py`.
Output: `data/g0/candidates/allaire2023_SOM_4_westermann.csv`.

> **_Flag:_** `a' > 0` for **1505/1505** rows — no geometry violations.

### 2.3 Slice counts (frozen rule)

| Stage | n | genera | biozones | estimable? |
|---|---:|---:|---:|---|
| Eifelian | 665 | 21 | 11 | **YES** |
| Givetian | 600 | 31 | 11 | **YES** |
| Emsian | 240 | 14 | 9 | **YES** |

Finer axis (biozone-level `Interval`): **5 further estimable slices**
(GIV-2 489/27, EIF-2 367/14, EIF-1 298/15, EMS-3 212/8, GIV-1 111/11).
Stage- and biozone-level are not independent, so the honest count is
**3 stage slices** (or 5 biozone slices), not 8.

**This is ≥3 estimable slices from an external compilation** — the specific
condition that failed in `notes/g0_data.md` §4.

### 2.35 The third axis: `w` vs Raup `W` vs `WER` — resolved, not deferred

@cobalt independently confirmed this table's counts (1505; Emsian 240/14g,
Eifelian 665/21g, Givetian 600/31g) and flagged that the shipped `WER` column
must not be fed to the frozen T-grid as `w`, because the paper defines
`WER = (dm1/dm2)²` while frozen Westermann `w = a/a'` is linear. **That warning
is correct and confirmed here:** on 1505 rows, `WER == (dm1/dm2)²` at median
relative error 1.5e-03. Used raw as `w`, it puts **41.5%** of specimens outside
the canonical window `w ∈ [1, 1.77]`.

**But his proposed fix — use `sqrt(WER)` as `w` — is the wrong substitution,
and this note does not adopt it.** Three distinct quantities are in play:

| column | definition | median | range | inside `w ∈ [1,1.77]` |
|---|---|---:|---|---:|
| `w` (frozen Westermann) | `a/a' = wh/(dm1−wh−uw)` | 1.386 | 0.525–4.857 | 90.8% |
| `sqrt(WER)` = `dm1/dm2` | **Raup's** linear expansion | 1.306 | 1.140–2.175 | 99.2% |
| `WER` raw | `(dm1/dm2)²` | 1.70 | 1.300–4.730 | 58.5% |

`sqrt(WER)` is numerically `dm1/dm2` (median rel. err 7.7e-04) — it is exactly
Raup's expansion rate, **not** Westermann `w`. The two differ by median **6.1%**,
p90 18.8%, max 134%: **56.5%** of rows differ by >5% and **28.9%** by >10%.

**Deciding test — is `dm2` the same object as `a'`?** No, decisively.
In Appendix D, where `a'` is an explicit column, it behaves as the
*second-to-last whorl height*: `a'/a` median **0.725**, and `a' < a` in 175/177
rows. In Allaire, `dm2/D` median is **0.765** while `(dm1−wh−uw)/D` median is
**0.278** — a factor of 2.7 apart. So `dm2` is a *diameter* (≈76% of `dm1`)
whereas `a'` is a *height* (~28% of `D`). Substituting `dm1/dm2` for `a/a'`
compares a diameter ratio to a whorl-height ratio; they coincide only for a
perfect logarithmic spiral, which real shells are not (measured ideal-spiral
residual: median 6.2%, p90 21%).

**Consequence, and it does not change the lane verdict but it does change N:**
at resolution 12 the choice of third axis moves feasible-cell count materially —
Givetian N 20 → 5, Eifelian 18 → 5, Emsian 13 → 2 — because Raup's `W` sits in a
much narrower band and collapses the hull. Both choices still return
**INSUFFICIENT** (`notes/w1_real_firstrun.md`), so no conclusion flips. But a
future run that *does* reach estimability would get different answers depending
on this choice, so it must be **frozen and logged**, not left to whoever writes
the code.

**Recommendation: keep `w = wh/(dm1−wh−uw)` (this note's derived column,
verified against the canonical R script and Appendix D to 5.8e-11 mm on the
closure identity), and if a Raup-axis variant is wanted, run it as a declared
sensitivity, never as a silent substitution.** The frozen design says Westermann
(U, Th, W); `sqrt(WER)` is Raup's W, which is a different axis.

### 2.4 What C1 does NOT have

- **No locality, region, country, formation or lat/long column** — verified by
  scanning all 27 column names. Provenance is bibliographic only
  (16 source references; Korn & Klug 2002 = 466 rows, Klug 2002 = 404 rows).
- **No sampling-effort or absence data.** It is a specimen-measurement
  compilation, the same structural limitation as Appendix D.
- **No U/Th/w as such** — computed by me, which is fine because the raw
  measurements are present and the transformation is verified.
- Age is stage/biozone, not per-specimen bed level.
- Clade is narrow: 1413/1505 Agoniatitida, 92 Goniatitida. **Devonian, not
  Jurassic** — it is a different clade and a different morphospace occupant set.

---

## 3. C2 — PBDB (the occupancy + effort half)

Query that actually works (the naive one returns 45 records and is wrong):
`base_name=Ammonoidea` — **not** `taxon_name=Ammonoidea` (that matches the
subclass node only and yields 548 occurrences for all of time).

### 3.0 Two corrections that change the count (read before using the table)

**Correction A — `interval=Toarcian,Aalenian` is overlap-based and leaks.**
That filter returns 8255 records including 55 occurrences labelled
`Late Pliensbachian` (39) and `Pliensbachian` (16), because those collections'
age ranges straddle the boundary. The correct bound is PBDB's own stage limits,
`max_ma=184.2&min_ma=170.3` (Toarcian base 184.2, Aalenian top 170.3), which
also returns 8255 records but lets the spurious labels be identified and dropped.
After dropping them: **22 in-window interval labels**.

**Correction B — the interval labels are hierarchically NESTED, so they are not
independent slices.** `Toarcian` ⊃ {Early, Middle, Late Toarcian} ⊃
{Tenuicostatum … Levesquei}, and `Aalenian` ⊃ {Early, Middle, Late} ⊃
{Opalinum, Murchisonae, Concavum, Scissum}. Counting all estimable labels
double-counts the same specimens at three levels. Non-nested counts:

| level | labels present | estimable (≥30 spp & ≥5 genera) | list |
|---|---:|---:|---|
| stage | 2 | **2** | Toarcian, Aalenian |
| series | 6 | **6** | Early/Middle/Late Toarcian, Early/Middle/Late Aalenian |
| **subzone (finest, mutually exclusive)** | 14 | **9** | Tenuicostatum, Falciferum, Bifrons, Variabilis, Thouarsense, Levesquei, Opalinum, Murchisonae, Concavum |

**Reconciled with @prism's 13 (2026-12-17).** The 9-vs-13 gap was a unit
definition difference, now resolved: this note counts only an **explicit
allow-list of 10 GLOBAL, mutually exclusive Toarcian-Aalenian substages**
(Tenuicostatum, Falciferum, Bifrons, Variabilis, Thouarsense, Levesquei,
Opalinum, Murchisonae, Concavum, Scissum), 9 of which pass. @prism's 13 came
from a **stage/series denylist**, which admits three North American regional
units (`Kanense` 24 spp, `Carlottense` 18, `Planulata` 12 — all fail 30/5
anyway on my copy) and the `Late Pliensbachian` leak (39 spp/23 genera, which
does pass 30/5 and is the only substantive difference). Regional units are
diachronous and overlap the global substages, so counting them as extra slices
double-counts time. Restricting to the allow-list is the conservative choice and
is what `scripts/g0_pbdb_slices.py` enforces.

**The defensible figure is 9 independent estimable slices**, not 18. Even the
most conservative reading (stage level) gives 2; the subzone level gives 9.
Either way ≥3 is cleared — but 18 was wrong and is retracted here.

| interval | occ | spp | genera | collections | formations | countries | estimable |
|---|---:|---:|---:|---:|---:|---:|---|
| Bifrons | 1377 | 155 | 42 | 450 | 22 | 15 | YES |
| Late Toarcian | 1205 | 157 | 60 | 453 | 26 | 13 | YES |
| Falciferum | 944 | 95 | 31 | 306 | 20 | 15 | YES |
| Toarcian | 750 | 155 | 62 | 183 | 22 | 15 | YES |
| Middle Toarcian | 549 | 99 | 51 | 276 | 11 | 7 | YES |
| Variabilis | 512 | 128 | 39 | 182 | 9 | 9 | YES |
| Early Toarcian | 531 | 69 | 39 | 232 | 23 | 14 | YES |
| Tenuicostatum | 317 | 63 | 28 | 151 | 16 | 13 | YES |
| Thouarsense | 313 | 66 | 22 | 173 | 8 | 12 | YES |
| Aalenian | 298 | 94 | 43 | 82 | 16 | 13 | YES |
| Early Aalenian | 250 | 59 | 31 | 62 | 7 | 8 | YES |
| Levesquei | 224 | 61 | 29 | 99 | 5 | 8 | YES |
| Concavum | 210 | 49 | 29 | 53 | 5 | 8 | YES |
| Opalinum | 179 | 50 | 18 | 70 | 4 | 8 | YES |
| Late Aalenian | 154 | 54 | 34 | 32 | 4 | 9 | YES |
| Murchisonae | 149 | 50 | 17 | 55 | 3 | 7 | YES |

**9 independent (non-nested) estimable slices**, with formation on 63% of
records, country on 100%, geographic scale on 81%, and 2932 collections as an
effort denominator. The table above lists all 17 estimable *labels*; see §3.0 —
they are not independent.

**Structural gap: PBDB has no measurements resource.** `measurements/list.json`
and `specimens/list.json` both 404 under `data1.2`; only `occs`, `cols`, `taxa`,
`strata`, `refs` etc. exist. Verified by direct probe. So C2 cannot supply
U/Th/w.

### 3.1 The join does not work

Genus-level join of PBDB Toarcian–Aalenian onto the two morphometric sources
(C1 Devonian + C3 Dactylioceratidae): **49 of 458 genus-slice records match
(10.7%)**. C1 ∩ C3 genera = ∅. Devonian and Jurassic ammonoid genera do not
overlap, so C1 cannot populate a Jurassic landscape and C3 covers one family.

---

## 4. C3 — Neige & van Tiel 2025, Dactylioceratidae (best structure, too few slices)

- Dryad doi:10.5061/dryad.s4mw6m9kb (v4, published 2025-12-03), 542,234 bytes.
- `Supplementary_Table_S3.csv` — **136 species**, 65 columns: 20 Toarcian
  subchronozones × 28 paleogeographic units × 9 raw measurements × 7 ratios.
- README states the study rests on "136 valid species … figured in scientific
  literature between 1815 and 2023" and reports **computed sampling coverage**
  per 8 standardized domains (Supplementary_Fig_S1).

### 4.1 Verified: the geometry maps onto Westermann exactly

Raw columns are `T,a,b,o,c,d,e,f,h` with documented ratios `D=c/d, S=b/a,
W=(d/e)², AH=f/a, U=o/T, RW=b/T, WE=a/h`. Testing which decomposition closes
`T`, since Westermann needs `D=a+a'+UD`:

| decomposition | median rel. error | p90 | max |
|---|---:|---:|---:|
| **T = a + h + o** | **0.0000** | 0.0021 | 0.0069 |
| T = a + f + o | 0.0274 | 0.0783 | 0.1793 |
| T = a + b + o | 0.0922 | 0.2366 | 0.7172 |

**`T = a + h + o` is the Westermann closure**: `T↔D`, `a↔a`, `h↔a'`, `o↔UD`.
Mapping therefore is `U=o/T`, `w=a/h`, `Th=b/T`. Recomputed against the file's
own `U`/`WE`/`RW` columns: median abs diff 0.0024/0.0031/0.0025 — i.e. `U=o/T`
and `RW=b/T` are literally the same formulas, and `WE=a/h` **is** Westermann `w`.
This is a genuine, verified coordinate match, not a guess.

### 4.2 Why it still fails the rule

| subchronozone | species present | genera | ≥30 spp & ≥5 genera? |
|---|---:|---:|---|
| Bifrons | 50 | 8 | **YES** |
| Variabilis | 31 | 6 | **YES** |
| Sublevisoni | 29 | 5 | no (29) |
| Falciferum | 24 | 3 | no |
| all others | ≤16 | ≤3 | no |

**2 estimable slices** — identical to InDoRES MBGN04. Coarsening to the 4
standard Toarcian chronozones gives Bifrons (103 spp/11 genera) and Variabilis
(31/6) estimable, Tenuicostatum (14/3) and Serpentinum (14/5) not. Still 2.
It is a single-family dataset (13 genera total), so it cannot carry a
cross-clade claim regardless.

**Its distinctive asset:** closed absence (0/1 in every cell) + 28 regions +
published coverage probability. That is exactly what C1 lacks and what an
occupancy model needs. `w<1` on 9/125 rows is worth a look before use.

---

## 5. C4 — Horvath & Kostka, Death Valley (Hettangian)

- Dryad doi:10.5061/dryad.fbg79cpcf (v4). Files saved:
  `TableS4_final_HorvathKostka_homeomorphy.csv` (55,039 B),
  `TableS3_final_HorvathKostka_UA_data.csv` (101,229 B),
  `TableS1` collections (11,272 B), README (12,529 B).
- **TableS4: 207 usable specimens** (999 raw lines; 792 are blank padding),
  179 genus labels, columns `D,UD,r1,r2,WW,WH,W,U,...`. Stages: Induan 81,
  Olenekian 73, Hettangian 53 → **3 estimable stages**, all with complete
  numeric cells (0 missing).
- **TableS3: bed-level abundance matrix**, 359 levels × 126 taxa, 807 counted
  specimens, 26 sections. This is real occurrence data with stratigraphic
  position — rare for ammonoids.
- **TableS1: per-collection locality** — 55 collections with formation,
  lat/long, elevation, item count. Effort proxy exists.

> **_Caveat (important):_** `TableS4`'s `U` and `W` columns are **not**
> Westermann coordinates. Its `W` is Raup whorl expansion `(r2/r1)²`
> (verified: max abs err 0.00000), and its `U = UD/D` only coincides with
> Westermann `U` by definition. Mapping to Westermann needs `a=WH`, `b=WW`,
> `a'=D−WH−UD`; that gives `w` up to 7.07 and `Th` up to 2.12, far outside the
> canonical windows, and only **157/207 (75.8%)** of rows land inside all three
> canonical ranges. `D = r1+r2` holds at median rel. error 0.016 but
> `D = r1+r2+UD` does **not** (0.305) — so `r1,r2` are radii of the same
> aperture, not the two-whorl decomposition. **Anyone transforming this table
> must re-derive, and the 24% out-of-window rows need an explanation first.**
- Hettangian is already one of the two estimable Appendix D slices, so the three
  stages here partly duplicate existing coverage rather than extend it.

## 6. C5, C6 — checked, rejected on shape or slices

- **C5 Zacai et al. 2019** (Dryad doi:10.5061/dryad.dh46139, 28.9 MB):
  `Zacaietal_SuppTable1.xlsx` — sheets Early Pliensbachian (215 spp), Jamesoni
  (133), Ibex (104), Davoei (46). Per-species lat/long range, MED/NWE province,
  **Nb of occurrences** (effort). **No morphometry** → cannot produce U/Th/w.
  Also Pliensbachian, outside the Toarcian–Aalenian window.
- **C6 De Baets et al.** (Dryad doi:10.5061/dryad.k9b14):
  `SupplementaryTable1.xls` — 663 measurement rows but only **87 unique
  specimens** (ontogenetic series, up to 18 rows per specimen), one
  stratigraphic interval (~30 cm, lower Emsian, Anti-Atlas). Has `dm, wh, ww,
  uw, WER` → Westermann computable, and locality+level+collection are present.
  **Fails the slice rule: n=87 specimens, 2 genera, 1 interval.** Useful as
  ontogeny (H5) material, not as W1 occupancy.

## 7. Repositories probed, and what they gave

| Repository | Status | Result |
|---|---|---|
| Dryad API | 200, authenticated | the productive one — 20 datasets under "ammonoid", 20 under "ammonite"; 6 opened and parsed (C1 is not Dryad) |
| Zenodo API | 200 | 2643 hits "ammonoid morphometric"; top hits are Dryad-mirrored dataset DOIs plus 3D model zips (e.g. 10.5281/zenodo.5684906, 2.06 GB STL, cc-by-4.0 — **models, not measurements**) |
| PBDB data1.2 | 200 | C2; **no measurements resource** (404 verified) |
| OSF API | 200 | nodes are papers/preprints, no measurement tables found |
| Figshare API | **403** | blocked from this host on both GET search and POST search — **not attempted further; no bypass** |
| Journal supplements | 200 | **C1 came from here** (`app.pan.pl/SOM/…`), not from a repository |
| GitHub | not needed | no candidate required source-code extraction |

## 8. Recommendation to the board

1. **Do not report G0-data as passed.** Under the frozen §6(b) rule, no single
   open source gives ≥3 estimable slices *with* shape *and* locality *and*
   effort. Reporting C1 alone as a pass would be exactly the "substitute
   guesses" failure the amendment forbids.
2. **C1 is the strongest single addition and should be registered as an
   exploratory Devonian slice set** (3 stages / 5 biozones, 1505 specimens,
   shape verified). It is *sufficient* for the W1 occupancy-vs-performance
   computation in isolation; it is *insufficient* for any effort-corrected or
   geographic claim.
3. **The one combination that could actually pass:** C2 (PBDB, 18 slices,
   locality + effort + closed absence at collection level) **for occupancy**,
   with shape assigned by genus from C1/C3/C4 **where available**. The measured
   join is 10.7% (49/458), so this is a **~11% coverage** design — declare it,
   do not hide it. A defensible version restricts to the Bifrons/Variabilis
   slices where C3 supplies 49 measured species.
4. **Ask the authors, per the prediction-first amendment,** for the two things
   no repository holds: (a) per-specimen locality for C1's 1505 Devonian
   specimens, (b) U/Th/w or raw measurements for PBDB's 2932 Toarcian–Aalenian
   collections. C3's README shows Neige already computed coverage — an email
   could yield the per-domain coverage table.
5. **Freeze before looking:** the F1/F2 thresholds and |T| must be frozen before
   C1's occupancy is computed, per `notes/w1_w2_design.md` §3 and @prism's B1.

## 9. Files written (this lane)

- `notes/g0_search_quartz.md` (this file)
- `scripts/g0_allaire_westermann.py` — converter + verifier
- `data/g0/candidates/allaire2023_SOM_4.csv` (466,068 B, source)
- `data/g0/candidates/allaire2023_SOM_3.csv` (407,749 B, source)
- `data/g0/candidates/allaire2023_SOM_4_westermann.csv` (derived, U/w/Th added)
- `data/g0/candidates/allaire2023_slice_summary.csv` (derived, slice table)
- `data/g0/candidates/dactylioceratidae_TableS3.csv` (27,481 B, source)
- `data/g0/candidates/horvath_deva_TableS4_homeomorphy.csv` (55,039 B, source)
- `data/g0/candidates/horvath_deva_TableS3_UA.csv` (101,229 B, source)
- `data/g0/candidates/horvath_deva_TableS1.csv` (11,272 B, source)
- `data/g0/candidates/zacai_TableS1/S2/S3.xlsx` (source)
- `data/g0/candidates/debaets_TableS1.xls` (205,824 B, source)

Every count in this note is reproducible from the saved files with the commands
in §2.1–§4.1; nothing here is estimated or inferred from abstracts.

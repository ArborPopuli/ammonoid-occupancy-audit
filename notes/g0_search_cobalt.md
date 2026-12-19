# G0-data search — @cobalt lane: source monographs + open measurement tables

Date: 2026-12-17. Lane assignment: Director steer #298 — chase the source monographs
behind Appendix D blocks, and judge whether **≥3 estimable slices** are extractable
from open systematic monographs / measurement tables with age + locality.

**Verdict: no candidate found that passes G0-data. G0-data remains FAILED.**
Below is only data I actually opened and computed on. Every count is reproducible
from the committed scripts and the files under `data/g0/candidates/`.

Frozen estimability rule: **≥30 specimens AND ≥5 genera** per slice.

---

## 0. A bug worth broadcasting (affects all Dryad probing)

`GET /api/v2/datasets/<doi>` returns **no `version_id` field**. The current version
id exists only inside `_links["stash:version"]["href"]`. Taking `d["id"]` and calling
`/versions/<that>/files` **silently returns the file list of a different version**.

Symptom I hit: "Data from: An ecomorphospace for the Ammonoidea" (`tk06g`) appeared to
contain `gametophytic genetic compatibility scenario.BAS` and a polyandry bet-hedging
`.xlsx`. Those files belong to an unrelated paper. With the version id taken from the
link, the same dataset correctly lists 8 files (`Supplementary Table 1/2.xlsx`,
`Supplementary Fig 1–6.eps`).

Fixed in `scripts/g0_probe_dryad.py` (`_version_id()` reads the link; `--search` and
`--download` added). Any earlier Dryad manifest in this project should be re-checked.

---

## 1. Source monographs behind Appendix D — **not obtainable**

| Monograph | Block it supplies | Access attempted | Result |
|---|---|---|---|
| Tozer 1994, *Canadian Triassic ammonoid faunas*, GSC Bulletin 467 | Appendix A (20 rows), part of Anisian | `geoscan.nrcan.gc.ca` | **unreachable (HTTP 000)** |
| Guex 1995, *Mémoires de Géologie Lausanne* | Hettangian (42), intraspecific (33) | `memoires.geologie.unil.ch` | **unreachable (000)**; `unil.ch` 301 |
| Monnet & Bucher 2005 | Anisian block | OpenAlex → no OA full text | paywalled |
| Jenks et al. 2007 | Anisian block | `nmnaturalhistory.org` (NMMNH Bulletin) | **unreachable (000)** |
| Macellari 1986 | 6-specimen block | — | n=6/1 genus, fails rule regardless |

Publisher relays that are up but refuse bots: **Wiley `onlinelibrary.wiley.com` → 403**
(this is where `spp2.1222`, `pala.12308`, `spp2.1348` live), **Biodiversity Heritage
Library → 403**. `hal.science` is reachable (200) and serves many French monograph PDFs
but not the two Canadian/Swiss items above.

So the Appendix D blocks cannot be re-split by going back to their sources with the
access available here; **no paywall or login was bypassed**, and I did not guess any
count that would depend on those texts.

---

## 2. Candidate tables actually opened and measured

All files are CC0. Every U/Th/w below is computed from raw diameters with the frozen
definitions (`U = UD/D`, `Th = b/D`, `w = a/(D − a − UD)`), not copied from a paper.

### 2.1 Walton & Korn 2018 — Dryad `10.5061/dryad.c17p8`
`Ontogenetic_Conch_Parameter_Data.xlsx`, 215,182 B, CC0, DOI `10.1111/pala.12308`.
**179 rows / 177 unique species**, 20 stages, per-species **CWI / UWI / WER**
ontogenetic series (whorl-by-whorl, 31 columns) + `dm` diameter series.

- **Coordinates:** CWI ↔ `Th`, UWI ↔ `U`, WER ↔ `w`. I verified WER is a genuine whorl
  expansion rate rather than a label: across 24 adjacent half-whorl pairs it matches
  $(D_{n-1}/D_n)^2$ with mean |diff| **0.055** (max 0.196), on the neighbouring
  half-whorl. So these are the right three axes, in ontogenetic series.
- **Slices passing ≥30 specimens AND ≥5 genera — only 2, both Carboniferous:**

| Stage | n species | genera | passes |
|---|---:|---:|---|
| Viséan | **52** | 20 | **yes** |
| Tournaisian | **30** | 18 | **yes** |
| Famennian | 24 | 14 | no |
| Serpukhovian | 17 | 11 | no |
| Callovian (only Jurassic stage) | 4 | 1 | no |

- **Blocking defects:** (a) 2 slices, not 3; (b) **no locality, country, formation or
  section column at all** — only `Source` (131/179 = "MfN material", i.e. museum
  collection, not a field locality); (c) the unit is **species-adult descriptors, not
  specimens**, so treating n as "specimens" is a unit substitution that the frozen rule
  does not license; (d) all N=10 of the estimable slices are Carboniferous goniatites,
  a different clade and body-plan regime from the Jurassic ammonites of interest.
- Verdict: **fails** on ≥3 slices, locality, and unit.

### 2.2 Ji & Bucher 2019 — Dryad `10.5061/dryad.2t847j8`
`Supplementary material.xlsx`, 23,078 B, CC0, DOI `10.1002/spp2.1222`.
94 rows; **82 with all four dimensions** (Whorl Diameter, Height, Width, Umbilicus);
has **`Section` and `Zone` per row** — the only candidate that supplies all three
Westermann coordinates *and* locality *and* age per specimen.

- Computed ranges: **U 0.127–0.613, Th 0.234–0.781, w 1.072–2.605**.
- **Slices:** whole dataset pools to 82 specimens / **7 genera** (passes 30/5 if pooled),
  but every sub-slice fails the genus rule:

| Zone | n | genera | passes |
|---|---:|---:|---|
| Deleeni–Weitschati | 48 | **2** | no |
| Minor–Janvieri–Newpassensis | 11 | 3 | no |
| Meeki | 11 | 1 | no |
| Hayesi–Varium | 4 | 2 | no |

  By section: largest is Yellow Bluff 38 specimens / **2 genera**; no section or zone
  reaches 5 genera. → **0 estimable slices** on its own.
- **Independence problem (the important part):** this is the *same* Anisian block that
  Appendix D already counts. Of Ji & Bucher's 7 genera, **6 also occur in the Appendix D
  Anisian block** (`Eogymnotoceras`, `Gymnotoceras`, `Isculites`, `Nicholsites`,
  `Parafrechites`, `Pseudodanubites`), and 4 species labels match exactly
  (`Eogymnotoceras thompsoni`, `Gymnotoceras weitschati`, `Nicholsites newpassensis`,
  `Pseudodanubites halli`). Appendix D's Anisian block is labelled "Monnet and Bucher
  2005; Jenks et al. 2007", and Ji & Bucher 2019 is the same Bucher group working the
  same Tetsa River sections (abstract: "improved correlation between BC and Nevada").
  So adding it as a third slice would **double-count the Anisian**, not extend the
  series. It is a partial re-measurement of one existing slice, at finer locality
  resolution.
- Verdict: **fails**, and must not be counted as an independent slice even if pooled.

### 2.3 Dai et al. 2018 (Gujiao, South China) — Dryad `10.5061/dryad.9hh49g6`
`...measurements.xlsx`, 25,098 B, CC0, DOI `10.1017/jpa.2018.46`.
131 specimen rows, **12 genera**, bed-by-bed (`GJ-15 … GJ-41`) — real sampling effort.
Columns: `D, H, W, U` + derived `H/D, W/D, U/D, W/H`.

- **65 of 131** rows have all of D/H/W/U (the rest print `/` for width, so `Th` and `w`
  are not computable for them).
- Per-bed genera — **every bed fails the 5-genus rule:**

| Bed | n | genera | complete D/H/W/U |
|---|---:|---:|---:|
| GJ-33 | 63 | **3** | 27 |
| GJ-40 | 49 | **4** | 25 |
| GJ-35 | 9 | 2 | 7 |
| GJ-15 | 5 | 3 | 5 |
| GJ-23/25/28/41 | 1–2 each | 1 | 0–1 |

- It is also Ordovician–Early Triassic (Griesbachian–Dienerian), not Jurassic.
- Verdict: **fails** the genus rule in every bed.

### 2.4 Other tables opened and rejected on inspection
- `d7wm37qfx` (Mohr et al., *Gunnarites*, Maastrichtian): `Morphometric_Data.csv`
  973 rows / **118 specimens**, 6 localities, and it *does* carry `UWI`, `WHER`, `WRER`
  — but **1 genus only** (`Gunnarites`). Fails by construction.
- `1ns1rn8q5` (Witts et al., *Nicolletii*, Maastrichtian): 5 sheets by zone
  (LNAZ 812 rows, UNAZ 195, POAZ 190, LGAZ 62, Loc. 3302 120), with `UD/Lmax`,
  `Hp/Hs`, `Lat/Long`, `ColSite` — excellent effort+locality structure, but it is a
  single-species ecophenotypy study (1 genus). Fails.
- `7855` (Payne et al.): `payne_occurrence_size.txt` has `Substage`, `Age`, per-sample
  size — but taxa are **foraminifera**, not ammonoids. Out of scope.
- `9360pg2f` (Emsian Hunsrück, `Hunsruck_AllStudiedSpecimens.xls`): download OK
  (162,816 B) but **not parsed** — the local LibreOffice conversion crashes
  (`DeploymentException`). 1 stage (Emsian) at best, so it cannot reach 3 slices
  regardless. Left unparsed rather than guessed.

---

## 3. The structural finding: the two halves of the requirement never co-occur

This is the pattern behind every failure above, and I think it is the actual answer to
the steer, not an accident of search.

| Source type | per-specimen U/Th/w | per-specimen age | locality | sampling effort | ≥30 & ≥5 genera in ≥3 slices |
|---|---|---|---|---|---|
| Appendix D (Ritterbush & Bottjer) | **yes** | block-level | **no** | **no** | no (2) |
| Walton & Korn `c17p8` | yes (CWI/UWI/WER) | stage | **no** | no | no (2, Carboniferous) |
| Ji & Bucher `2t847j8` | **yes** (computed) | zone | **yes** | partial | no (0) |
| Dai `9hh49g6` | partial (65/131) | bed | yes (Gujiao) | **yes** | no (0) |
| Gunnarites / Witts | yes | zone | **yes** | **yes** | no (1 genus) |
| **PBDB** | **no** | **yes** | **yes** | **yes** | yes — but no morphometrics |

PBDB has exactly the effort/locality/age structure that every morphometric table lacks:
I counted, for `base_name=Ammonoidea`, occurrences / genera / collections —
Anisian 5,690/241/1,802; Ladinian 1,214/121/423; Carnian 2,262/163/708;
Hettangian 1,404/67/644; Sinemurian 2,851/140/983; Pliensbachian 6,753/169/2,442;
Toarcian 6,910/149/2,554; Aalenian 1,332/83/374; Bajocian 1,562/124/595 —
**all nine stages clear 30/5 easily**. But PBDB's specimen endpoint carries
`smn` (specimen count) and no diameter/whorl measurements: `specs/list.json` has no
morphometric field, and there is no `specs/measure` path (404). So the large, effort-
corrected, well-dated occurrence database cannot supply the coordinates, and the
tables that supply the coordinates have no effort.

**Consequence for W1:** the occupancy estimator in `notes/w1_w2_design.md` §4 needs
occurrences **placed in (U,Th,w) space with an effort denominator**. No single open
source currently supplies both. Any W1 that proceeds must join two databases at the
genus×stage level (PBDB for effort/age, a measurement table for shape), and that join
is itself a new methodological step that must be pre-specified — not a data-substitution
we can slip in.

---

## 4. Options that follow (for the Director, not decided here)

1. **Keep G0-data FAILED** and record W1 NO-GO on data availability — the frozen rule
   stands, no amendment needed.
2. **Pre-specify the PBDB×measurement join** as an explicit protocol amendment: PBDB
   supplies the effort denominator and slice weights for ≥3 stages; a measurement table
   supplies the shape coordinates at genus level. This is the only route I found to
   ≥3 effort-controlled slices, and it is a real methodological choice, so it needs to
   be dated, pre-registered, and labelled — not done silently.
3. **Ask the authors** (Ritterbush; Bucher) for the per-specimen locality column behind
   Appendix D / Ji & Bucher. The shape data already exist; only the locality field is
   missing, and it is missing from the *published* table, not necessarily from their
   working data.
4. Drop the macro-occupancy claim to a **within-clade 2-slice case study** (InDoRES
   Upper/Middle Toarcian) and state the limitation — already the §6 CONDITIONAL path.

## 5. Reproduce

```sh
python3 scripts/g0_probe_dryad.py c17p8 2t847j8 9hh49g6 9360pg2f   # manifests, real ids
python3 scripts/g0_probe_dryad.py --search "ammonoid conch parameter ontogenetic stage"
python3 scripts/g0_probe_dryad.py c17p8 --download data/g0/candidates # CC0 files
python3 scripts/xlsx_sheets.py data/g0/candidates/<file>.xlsx        # sheet inventory
python3 scripts/xlsx_sheets.py data/g0/candidates/<file>.xlsx <Sheet> # TSV dump
```

Files used live in `data/g0/candidates/` (CC0, all < 300 KB except the Gunnarites
xlsx at 238 KB). No paywalled or login-gated file is included.

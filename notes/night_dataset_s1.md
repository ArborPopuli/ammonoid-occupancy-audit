# Night task P2 — Dataset S1: the 187-species ornamentation table, analysed

**Date:** 2026-12-19 (overnight). **Source:** Peterman et al. 2025 *Paleobiology*,
Dataset S1, extracted from Zenodo record `10.5281/zenodo.15415736`
(zip `Ammonoid_Ornamentation_SI_FINAL_V3.zip`, 1,567,944,883 bytes,
md5 `7177fa1394f6b807ad69de6f6facde6e` — **verified byte-exact**).
Sheet extracted: `Dataset S1 - ornamentation measurements/DatasetS1_OrnamentationMeasurements_FINAL(V3).xlsx`.
**Script:** `scripts/night_dataset_s1.py` (extraction);
analysis below is ad-hoc and recorded in `results/night_dataset_s1/`.

---

## 0. First, four data-integrity facts that differ from the paper's description

| What the paper says | What the file contains |
|---|---|
| "187 ammonoid **species**" | **186 rows, 185 unique species** (one species, `Andiceras trigonostomum`, appears twice with different Period labels) |
| "52 families" | **52 families — confirmed** |
| Periods "Jurassic and Cretaceous" | 99 Jurassic, 84 Cretaceous, **2 "Jurassic-Cretaceous"**, and **1 misspelled "Cretaceuos"** |
| Coarseness index as amplitude/spacing **ratio** | **CI = AMP/Wh × Spacing × (1/360)**, exact to 2.8e-19 across all rows — it is a **product**, not a ratio |

That last one matters and is not a quibble: a product increases with *both* amplitude
and spacing, so "coarse" means *large and widely spaced*, not *large relative to
spacing*. My own P1 note (`notes/night_ornament5_curve.md`) described Ic as
`Aorn/Wh` combined with spacing without stating the functional form; **this is the
correction** — for the five theoretical models, `Ic ≈ AMP × Spacing / 0.36`, a
different constant from Dataset S1's `1/360`, i.e. the paper uses **two different
scalings in two places**. Both are internally consistent; neither is stated.

Other verified facts:
- `U% + W% + Th% = 1.0000` exactly for every row (0 rows outside ±0.01). The
  coordinates are proportions, not raw measurements.
- `Specimen#` is missing for **158 of 186** rows — only museum specimens (YPM,
  UMNH, UUIP) carry one. The 140 Treatise-sourced rows are identified only by
  plate/figure reference inside the `Source` string.
- **30 of 186 rows (16.1%) have CI = 0** — these are the "smooth" conchs, which the
  SI legend says were assigned near-zero spacing deliberately.

---

## 1. Ornament coarseness along the three coordinates (descriptive, n=186)

Spearman ρ against the coarseness index:

| coordinate | ρ | p | reading |
|---|---:|---:|---|
| `W%` (whorl expansion) | **−0.292** | 5.2e-05 | coarser ornament sits at *lower* expansion |
| `U%` (umbilical exposure) | **+0.222** | 2.3e-03 | coarser ornament sits at *higher* exposure |
| `Th%` (thickness) | **+0.211** | 3.9e-03 | coarser ornament sits at *thicker* whorls |

All three p-values are descriptive only: the 186 rows are species, not independent
draws (52 families, median 2 rows/family), so the effective n is smaller and no
confirmatory claim is made here.

## 2. The clearer result: smooth and ornamented conchs occupy opposite ends

Splitting on CI = 0 (30 smooth vs 156 ornamented), Mann–Whitney:

| coordinate | smooth (median) | ornamented (median) | U | p |
|---|---:|---:|---:|---:|
| `W%` | **0.512** | **0.329** | 3609 | <1e-4 |
| `U%` | **0.290** | **0.412** | 1448 | 0.0010 |
| `Th%` | 0.184 | 0.217 | 1563 | 0.0040 |

Read in Westermann terms: **smooth conchs are the serpenticone end** (high whorl
expansion, low umbilical exposure — thin, widely-coiled shells), and **ornament is
concentrated toward the more involute, thicker, more exposed-umbilicus middle**.

The quartile breakdown sharpens it and shows the smooth shells are not spread evenly:

| `W%` quartile | n | smooth | % smooth | median CI |
|---|---:|---:|---:|---:|
| Q1 (low W) | 47 | 5 | 11% | 7.7e-04 |
| Q2 | 46 | 0 | **0%** | 1.6e-03 |
| Q3 | 46 | 5 | 11% | 5.4e-04 |
| **Q4 (high W)** | 47 | **20** | **43%** | **1.5e-04** |

| `U%` quartile | n | smooth | % smooth | median CI |
|---|---:|---:|---:|---:|
| **Q1 (low U)** | 47 | **18** | **38%** | **1.6e-04** |
| Q2 | 46 | 3 | 7% | 1.1e-03 |
| Q3 | 46 | 3 | 7% | 1.1e-03 |
| Q4 (high U) | 47 | 6 | 13% | 5.5e-04 |

**43% of the highest-expansion quartile is smooth, against 0% in the second
quartile.** That is a U-shaped (actually J-shaped) distribution, not a monotone
trend, and it is the opposite of what "ornament increases drag, so smooth shells
should be fast-swimming oxycones" would predict: the smooth shells are at the
*serpenticone* end, which is the high-drag end of the classical account.

## 3. Period

| period | n | median CI | median AMP | smooth |
|---|---:|---:|---:|---:|
| Jurassic | 99 | 4.9e-04 | 0.0294 | 12 |
| Cretaceous | 85 | 1.1e-03 | 0.0433 | 17 |
| Jurassic–Cretaceous | 2 | 1.2e-04 | 0.0123 | 1 |

Cretaceous ornament is **2.2× coarser** at the median, but Mann–Whitney gives
**p = 0.071** (n=99/85) — not significant at 0.05, and the sampling is 52 families
of opportunistic museum/Treatise coverage, not a designed comparison. **No claim.**

## 4. What this does and does not license

**Licensed (descriptive, one dataset):**
- The ornament data are internally consistent and usable.
- There is a strong, easily-verified association between being *smooth* and sitting
  at the **high-W / low-U** (serpenticone) corner.
- Any future analysis of the display axis must control for `W%` and `U%`, because
  ornament and shape are confounded in this sample by construction of the
  collection, not by biology.

**Not licensed:**
- **Anything about performance.** These rows carry no drag, no stability, no
  Reynolds number. Linking them to the P1 five-model curve would be an
  extrapolation from 5 modelled points at one conch shape to 186 species.
- **The display hypothesis H6.** It requires a test of whether ornament explains
  *departure from Pareto optimality*, and there is no performance surface (J1/J2
  still unrecovered).
- **Sexual dimorphism (P5).** There is **no dimorphism field** in this table, and
  none in any other source held. P5 remains untestable.
- **Ontogenetic ornament (P4).** No per-whorl or per-stage coding. Untestable.
- **Any inference.** 186 rows / 52 families / median 2 per family, sampled from
  museum drawers and two Treatise volumes. The effective sample size for any
  family-level statement is nearer 52 than 186.

## 5. Why this matters for the paper

The paper's Discussion currently says the display axis is unaddressed. This
dataset now makes one part of it *addressable* — a clean, checkable statement that
ornament is confounded with the serpenticone corner of Westermann space. That is
worth one short paragraph and one figure in a revision, and **nothing more**:
it is a description of a museum sample, not a test of a functional hypothesis.

## Reproduce

```sh
# extraction (needs the 1.57 GB zip present and complete)
UV_CACHE_DIR=$PWD/.uv-cache uv run --isolated --no-project \
  --with pandas --with openpyxl python scripts/night_dataset_s1.py
# cleaned table used for the numbers above
# results/night_dataset_s1/dataset_s1_clean.csv
```

# G0-data verdict — Ritterbush & Bottjer (2012) Appendix workbook

Date: 2026-12-17. Script: `scripts/g0_parse_westermann.py`. Parser:
`scripts/dryad_api.py` (authenticated Dryad API access).

## 1. Access and provenance (verified)

- Dataset: Dryad `doi:10.5061/dryad.034jq765`, version 1 (version id 91972),
  companion to Ritterbush & Bottjer 2012, *Paleobiology* 38(3):424–446.
- Files (Dryad API `/api/v2/versions/91972/files`):
  - id 485518 `Westermann Morphospace Appendix ABD.xls`, 144,384 bytes,
    Dryad digest md5 `9303becddb67c5f9315d6e5720c620de`.
  - id 485519 `Westermann Morphospace Appendix C.pdf`, 96,013 bytes,
    Dryad digest md5 `fc0ac15980dc8e15cf228cc255793018`.
- Local copies in `data/g0/` match both API digests (the user's browser
  downloads; independently re-verified against `/api/v2/files/<id>` `digest`).
- **API token refresh now works.** With the Dryad API account credentials
  (stored outside the repo in `~/.config/dryad/credentials.env`, chmod 600;
  the screenshot values had two OCR-visible ambiguities: the client ID contains
  `...ztbzwwS8...` with two `w`, and the secret starts with lowercase `l`, not
  digit `1`):
  - `POST https://datadryad.org/oauth/token` with
    `grant_type=client_credentials&client_id=...&client_secret=...` returns
    `access_token` with `expires_in=35999` (10 h).
  - `GET /api/v2/files/<id>/download` with `Authorization: Bearer <token>`
    works (redirect to S3; the bearer header must be dropped on redirect or S3
    answers 400). The PDF download through the API reproduced the exact md5;
    the XLS endpoint returned 429 on API re-download in this session, so its
    md5 equality was verified through the API `digest` field instead.
  - `scripts/dryad_api.py token [--force]` caches a token in
    `~/.cache/dryad/token.json` and refreshes it when <30 min remain;
    `scripts/dryad_api.py download <file_id> <out>` performs an authenticated
    download. Credentials are never committed.
- Raw workbook is `.xls`; converted with LibreOffice headless to
  `data/g0/Westermann_Appendix_ABD.xlsx` (needed because no Python xls reader is
  installed). Appendix C is a 5-page PDF describing the scaling constants.

## 2. What the workbook contains (as shipped by the authors)

Sheet names are misleading; data are documented as-is:

| Sheet name | Internal title | Content | Rows / notes |
|---|---|---|---|
| `Supplementary Applendix A` (typo in original) | Appendix A | Monograph measurements with stage, region/country, author, plate, genus, species, raw d,e,a,a',a'',b and old-equation columns N–S | **55 specimens**, 39 genera, 12 stages |
| `Supplementary Appendix B` | Appendix B | Scaling constants (U 0–0.52; w 1–1.77; Th 0.14–0.68) and treatise morphotype-cluster specimens (Sphaerocones/Serpenticones/Oxycones) + solver trials | not an occurrence table (no age/locality) |
| `Supplementary Appendix D` | "Appendix B: Example application datasets" (typo in original) | 4 literature blocks: raw Diameter, d, a, a', b → **U, Th, w**, scaled values, and percent coordinates | **177 specimens**, 78 genera, 4 blocks |

Definitions verified from sheet formulas (and equal to the authors' R script
once `UD = D − a − a'`): `U = (D − a − a')/D`, `Th = b/D`, `w = a/a'`;
scaled `U/0.52`, `(w−1)/0.77`, `(Th−0.14)/0.54`; percent coordinates
`Q = U%` (serpenticone), `R = Th%` (sphaerocone), `S = w%` (oxycone).
Recomputed values match the workbook's cached values to ≤ 5×10⁻¹³ (all
177 rows; max abs diff U 4.9e-13, Th 4.9e-13, w 5.0e-13, percent 5.0e-13).

Outputs (committed):
- `data/g0/westermann_appendixA_measurements.csv` (55 rows)
- `data/g0/westermann_appendixD_example_datasets.csv` (177 rows, U/Th/w and
  percent coordinates + cached values for verification)
- `data/g0/westermann_slice_summary.csv` (all slice counts)

## 3. Slice estimability (frozen rule: ≥30 specimens AND ≥5 genera)

**Appendix D (the only sheet with Westermann U/Th/w and per-specimen age labels):**

| Block label in sheet | n | genera | largest genus | estimable |
|---|---:|---:|---|---|
| Middle Triassic (Anisian): Monnet and Bucher 2005; Jenks et al. 2007 | **96** | **56** | Gymnotoceras 5 | **YES** |
| Earliest Jurassic (Hettangian): Geux 1995 [sic] | **42** | **21** | Discamphiceras 7 | **YES** |
| Intraspecies Variation (Hettangian): Guex 1995 | 33 | **2** | Psiloceras 26 (79%) | no (genus rule) |
| Macellari 1986 (no age stated; Anagaudryceras = Late Cretaceous) | 6 | 1 | Anagaudryceras 6 | no |

**Appendix A (12 stages):** largest stage is Hettangian with 16 specimens /
8 genera; none reach 30 specimens → **0 estimable stages**. Also
Appendix A's columns are old equations (N–S), not the Westermann U/Th/w
triplet, and have no locality finer than region/country.

## 4. Verdict: G0-data **FAILS** (as frozen)

- Specimen count threshold is met (177 in Appendix D; 232 with Appendix A),
  and U/Th/w are machine-readable and arithmetically verified.
- **Slice replication fails:** only **2 estimable time slices** (Anisian,
  Hettangian), not ≥3. This is the same count as InDoRES MBGN04
  (Upper Toarcian n=89/6; Middle Toarcian n=32/5; Aalenian fails 34/3).
- Structure also falls short of an *occurrence* table: Appendix D has
  monograph block labels but **no per-specimen locality/region**, no sampling
  effort or absence data, only 4 uneven blocks; it is a morphometric
  measurement compilation from monographs, and blocks pool specimens across
  different authors and likely regions. Appendix A has region but no U/Th/w.
- Therefore, under the frozen W1 design §6 criterion (b), **GO is blocked**:
  the external compilation cannot provide ≥3 estimable slices, and no second
  external compilation is on hand.

## 5. Consequences and decision options

1. **Strict (current frozen rule):** record W1 NO-GO on data availability;
   do not run CFD/surrogate; pivot to a data-acquisition step or a different
   framing. The design's own pivot options: under-occupation /
   frequency–performance mismatch on available data, add dimensions, or a
   backup clade.
2. **Dated protocol amendment (post-hoc; log explicitly):** run W1 as a
   **4-slice, 2-dataset exploratory occupancy check** — external Appendix D
   Anisian (96/56) + Hettangian (42/21) and InDoRES Upper Toarcian (89/6) +
   Middle Toarcian (32/5). This gives 4 estimable slices, but they come from
   two datasets with different clades (Anisian, Hettangian, and
   Hildoceratoidea) and different data-generating processes (monograph
   measurements vs InDoRES 3D-collection metadata), and the external dataset
   lacks geographic effort control. It would have to be labelled exploratory /
   within-dataset and cannot support a cross-clade macroevolutionary claim.
   It requires computing U/Th/w for ≥30 InDoRES meshes (W0.5) — the meshes
   are not yet downloaded in this worktree and metadata has no U/Th/w.
3. **Acquire a second external compilation** with age + locality + U/Th/w (or
   raw measurements to compute them) to reach ≥3 estimable external slices
   before any decisive W1 test.

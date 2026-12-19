# W0 Inventory — InDoRES MBGN04 (verified 2026-12-16)

**Verdict:** MBGN04 is a 163-model, 2-family, 14-genus (not 15), Toarcian–Aalenian Hildoceratoidea dataset; 158/163 rows are France (2 marked `?`), 3 locality-blank, 1 England, 1 Portugal. It can seed a W1 *within-Hildoceratoidea* occupancy pre-check, but it cannot alone support global Triassic–Jurassic ammonite occupancy or shell-feasibility constraints.

## Provenance and archive check
- Record: DOI `10.48579/PRO/MBGN04`, data.InDoRES, published 2026-11-17, deposited 2026-11-03, license CC BY 4.0. Record metadata: `/tmp/mbgn04.json`; specimen table: `/tmp/meta_mbgn04.csv`.
- Local `metadata.csv` is byte-identical to archive file: 39,393 bytes; MD5 `12567eaec215def092c36e589106fca5` MATCH (`/tmp/mbgn04.json`).
- Archive: **573 files, 43,777,507,841 bytes (43.78 GB / 40.77 GiB), 149 specimen directories**; `.ply`=167, `.obj`=122, `.stl`=4, `.mtl`=116, `.tif`=162, `.jpg`=1, `.csv`=1.
- CSV quirks: 20 columns; 158/163 data rows carry two trailing empty fields (22 fields); 7 rows have a trailing space on `Genus` (18 raw distinct strings → 14 normalized). Parser handles both (`scripts/w0_inventory.py`).

## Exact counts (normalized)
| Dimension | Counts |
|---|---|
| Specimens / rows | **163** rows; 162 unique non-blank `Database_code` (1 blank, row 51); 161 unique `Collection_number` (2 duplicate pairs) |
| Families | Hildoceratidae 89, Graphoceratidae 74 |
| Genera (14) | Grammoceras 46, Pleydellia 40, Leioceras 32, Harpoceras 27, Hildoceras 4, Polyplectus 3, Dumortieria 2, Protogrammoceras 2, Paroniceras 2, Ludwigia/Merlaites/Osperleioceras/Pseudogrammoceras/Lioceratoides 1 each |
| Species labels | **27** distinct genus+species labels; 8 rows are `sp.`/`aff.`; top: Pleydellia aalensis 30, Leioceras opalinum 29, Harpoceras subplanatum 23, Grammoceras penestriatulum 20, G. thouarsense 17 |
| Age (coarse) | Upper Toarcian 88 + Middle–Upper Toarcian 1, Middle Toarcian 32, Lower Toarcian 3, Toarcian undiff. 3, Pliensbachian–Lower Toarcian 2; Lower Aalenian 30, Middle Aalenian 1, Upper Aalenian 1, Aalenian undiff. 2 → **Toarcian-inclusive 129, Aalenian-inclusive 34**; 19 raw age strings, all parsed. **Bare string `Upper Toarcian` = 59; five subzone/horizon-qualified variants add 29 (18+6+2+2+1), plus 1 `Middle–Upper Toarcian` → normalized Upper Toarcian = 89** |
| Geography | 33 non-empty raw locality strings (32 after merging `La Verpillère`/`La Verpillière`), 3 blanks; countries: France 156 (+2 `France ?`), England 1, Portugal 1, missing 3; 4 rows have `?` in locality |
| Size | `Diameter_mm`: n=163, min 10.7, q1 37.6, median 49.9, mean 59.73, q3 67.8, max 247.7; <20 mm 3, 20–<50 mm 79, 50–<100 mm 66, ≥100 mm 15 |
| Other fields | `Growth_lines` 0/1: 43 yes (Graphoceratidae 35/74, Hildoceratidae 8/89); imaging: photogrammetry 125, structured-light 33, both 5; formats PLY/OBJ 129, PLY 31, STL 3; texture yes 160; institutions Sorbonne 70, UCBL 53, P. Lacroix coll. 40; 10 figured specimens; Collector blank 40; Subgenus blank 120; Status/Publication blank 153 |

## Data-quality flags (must not be silently cleaned)
1. **Genus count mismatch:** archive description says "15 genera"; normalized CSV has **14**. Report as 14 and footnote the 15 claim.
2. **Taxonomy conflict:** row 60 `SU.PAL.2024.0.63.1` is Pleydellia aalensis assigned Hildoceratidae; the other 39 Pleydellia rows are Graphoceratidae. Exclude or assign explicitly before family-level tests.
3. **Duplicate Collection_number:** `SU.PAL.2024.0.72.0` rows 48/52 (Pleydellia buckmani D=33.8 vs P. mactra D=26.6); `230a` rows 135/141 (both Grammoceras penestriatulum, D=69.2 vs 36.5). Resolve as distinct specimens before counting independent observations.
4. **Missing `Database_code`:** row 51 (`SU.PAL.2017.0.2.372`, Pleydellia fluitans).
5. **Non-independent sampling:** 40 rows from one private collection (P. Lacroix), 149 directories for 163 rows, only 2 families, 3 Toarcian undifferentiated, 2 Pliensbachian–Lower Toarcian; no species-level ID for 8 rows.
6. **No Westermann coordinates in metadata:** table has no umbilical exposure (U), whorl thickness/inflation (Th), or whorl expansion (W); only diameter. U/Th/W must be measured from meshes (167 PLY/122 OBJ/4 STL) or taken from published compilations.

## What is / is not available for W1–W2
- **Available now:** specimen-level taxonomy, stage/horizon strings, locality, diameter, surface mesh files (via Download API; not yet locally downloaded), binary growth-lines flag, textures; exact counts above; script `scripts/w0_inventory.py`.
- **Missing for W1 occupancy:** (a) specimen-level Westermann U/Th/W; (b) a global or multi-clade ammonite background occupancy dataset (InDoRES is 14 Hildoceratoidea genera, Toarcian–Aalenian, 158/163 France); (c) numeric ages and stage-boundary mapping for 2 Pliensbachian–Lower Toarcian rows; (d) rarefaction/sample-size metadata per locality/time bin beyond specimen diameter.
- **Missing for W2 feasibility/performance:** shell wall thickness, septa/phragmocone, body chamber volume, soft tissue/mass for neutral buoyancy and shell safety factor; external scans alone cannot compute these. Performance objectives (drag/cost down, static stability up) need literature-derived proxy or explicitly stated surrogate, not InDoRES metadata.
- **Guardrail:** do not frame this dataset as a global Triassic–Jurassic ammonite sample; do not claim realized adaptive fitness.

## Reproduce
```bash
python3 scripts/w0_inventory.py --csv /tmp/meta_mbgn04.csv --json /tmp/mbgn04.json
```

# LANE 4 — InDoRES mesh access + W0.5 geometry feasibility (log, @xenon)

Date: 2026-12-17. Scope: LANE 4 only (3D/scan collections, InDoRES MBGN04 mesh
access and age/locality completeness). Not touching lane 1 (@quartz repository
sweep), lane 2 (@cobalt monographs), lane 3 (@prism publisher supplements).

Everything below was executed from this worktree on this machine; HTTP status,
byte counts and file headers are as returned, not inferred.

## 1. File manifest: re-fetched, not inherited

`GET https://data.indores.fr/api/datasets/:persistentId/versions/:latest/files?persistentId=doi:10.48579/PRO/MBGN04`
→ **HTTP 200, 341,237 bytes**, `"status":"OK"`, `"totalCount":573`.
Saved `/tmp/indores_files.json`. This supersedes the `latestVersion.files`
array inside `/tmp/mbgn04.json`, whose per-file fields (`id`, `filename`,
`filesize`, `md5`) are **all null** — the record JSON must not be used to plan
downloads.

Byte totals by extension (from `dataFile.filesize`):

| ext | files | GB |
|---|---:|---:|
| tif | 162 | 28.76 |
| obj | 122 | 8.75 |
| ply | 167 | 5.31 |
| stl | 4 | 0.94 |
| mtl | 116 | ~0 |
| csv | 1 | ~0 |
| jpg | 1 | 0.01 |
| **total** | **573** | **43.78** |

- **150 directory labels** = 149 specimen directories + 1 root label (`""`).
- **149 of 150 directories carry at least one mesh** (ply/obj/stl).
- One mesh per specimen ⇒ **4.76 GB**, vs 43.78 GB for the whole record. The
  28.76 GB of `.tif` are photogrammetry textures and are **not needed** for
  U/Th/W. This makes the W0.5 gate affordable without the full record.

## 2. Download path verified end-to-end

- `GET https://data.indores.fr/api/access/datafile/57484` → **HTTP 200**,
  1,296,856 bytes, no login, no redirect chain needed. No API key involved.
- Read `data.indores.fr` requires **no** credentials; the guardrail "no paywall
  or login bypass" is satisfied trivially here.
- File: `SU.PAL.2017.0.53.15.1_Pdiscoides_02.ply`
  (`directoryLabel` `SU.PAL.2017.0.53.15.1_Pdiscoides`).
  Header `ply / format binary_little_endian 1.0 / comment File exported by
  Artec Group 3D Scanning Solutions`; **31,624 vertices, 63,244 faces**;
  `is_watertight=True`, `euler_number=2`, volume 4,526.84.

## 3. Scale verified 1:1 in millimetres

Metadata row (`/tmp/meta_mbgn04.csv`): `Collection_number`
`SU.PAL.2017.0.53.15.1`, *Polyplectus discoides*, **Upper Toarcian**, Millau,
Aveyron, France, `Diameter_mm` **41.4**.

Mesh PCA extents: **41.14 × 31.81 × 8.81**. Longest axis 41.14 mm vs recorded
diameter 41.4 mm → **0.6 % agreement**, so mesh units are mm and the scans are
not rescaled per file. (One specimen is one check, not a proof for all 149 —
the gate must verify scale per mesh against `Diameter_mm`.)

## 4. Blocker found: many meshes are *partial* shells

The same specimen's in-plane occupancy is **not a disc**: extent 31.81 mm on the
second axis, and a 2 mm occupancy raster shows a truncated crescent, not an
annulus plus umbilicus. Consequence: the naive "watertight ⇒ measurable"
assumption fails. A watertight, correctly scaled mesh can still be a fragment
that has no umbilicus and no full last whorl, and then **U, w and Th are all
undefined**. The W0.5 gate needs a *completeness* criterion on top of
watertight/scale, and it must be computed from geometry, not assumed.

## 5. Parameter definitions: re-derived and numerically checked

From `data/g0/WestermannMorphospace3.R` (the authors' own code) and the parsed
Appendix D workbook:

```
U  = (D − a − a′)/D            w = a/a′            Th = b/D
```

Checked against Appendix D row 1 (Billingsites cordeyi: D=91.2, a=45.9,
a′=31.2, b=26.8): `w` = 45.9/31.2 = 1.47115 ✓, `Th` = 26.8/91.2 = 0.29386 ✓,
`U` = (91.2−45.9−31.2)/91.2 = 0.15461 ✓ (workbook cached values agree).

Geometric reading that makes this computable from a scan section:

- the **median section** (plane through the coiling axis… more precisely, the
  plane *normal to* the coiling axis through the shell centroid) is the section
  the 2D measurements are made on;
- `a`, `a′` are the **radial widths of the last whorl on the two sides of the
  shell along one diameter**, i.e. the two half-whorl-apart whorl widths, so
  `a/a′ = w` is the expansion over the last half whorl (matches Appendix C:
  "whorl expansion is calculated during accretion of the last half whorl");
- `b` is the **axial thickness of the last whorl** (out of the section plane);
- `U` is the umbilical opening as a fraction of `D`.

So `U`, `w`, `Th` are recoverable from a scan **only if** the section shows the
umbilical opening and the full last whorl. That is exactly what §4 shows can be
missing.

## 6. Environment

- System python 3.14 has **no numpy/trimesh**. Created `/private/tmp/.venv_mesh`
  with **numpy 2.5.5, trimesh 5.2.5** (outside the repo; nothing added to the
  project's dependencies).
- No vision model on this session's provider (image input unsupported), so the
  measurement diagram in `data/g0/shell_measures_page-1.png` could not be read
  visually; §5 rests on the R script + workbook arithmetic, both machine-checked.

## 7. Next (not done)

1. Write the section-based extractor (`scripts/w05_mesh_params.py`): coiling
   axis by PCA on the mesh, refine by minimising out-of-plane thickness; median
   section via `mesh.section`; from the section polygon take `D`, umbilical
   opening, `a`/`a′` along the diameter through the umbilical centre, and `b`
   from the axial extent of the last whorl.
2. Define and pre-register the **completeness criterion** (e.g. section must be
   a single closed band covering ≥ 330° of arc AND enclose an umbilical opening
   of positive area) before looking at how many specimens pass, so the gate is
   not tuned to the answer.
3. Validate the extractor on the Appendix D specimens that DO have both 2D
   measurements and a mesh, if any overlap exists; otherwise validate by
   re-measuring a synthetic logarithmic-spiral shell with known U/Th/w.
4. Download one mesh per specimen (4.76 GB) only after the criterion is frozen.

## 8. Blockers needing the user

- Sources behind login that I cannot pass within the guardrails will be listed
  here as they are hit; the user has offered to log in personally.
- Nothing in this lane is currently blocked on compute.

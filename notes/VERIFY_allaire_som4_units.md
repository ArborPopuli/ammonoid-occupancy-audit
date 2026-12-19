# Verification record — Allaire SOM_4 measurements, decimal commas, and the 150-shell count

**Date:** 2026-12-17. **Author:** Director (independent recheck, not a lane claim).
**Purpose:** settle three numbers that appear inconsistently across the board
(`n` per stage; measurement coverage; whether SOM_4 yields a computable Westermann
triple), because the paper quotes them.

## 1. A parsing trap that produced a false "no measurements" reading

`data/g0/candidates/allaire2023_SOM_4.csv` stores **decimal commas inside quoted
fields** (`"41,5"`, `"0,41"`). Read with a default CSV reader that treats those
as strings, every measurement column silently becomes `NaN`:

| read as | `dm1` filled | `uw` filled | `wh` filled | `U,w,Th` computable |
|---|---:|---:|---:|---:|
| default parser (strings) | 208/1505 | 178/1505 | 265/1505 | **0 / 1505 (false)** |
| decimal-comma aware | 1505/1505 | 1505/1505 | 1505/1505 | **1505 / 1505** |

I hit this myself and briefly concluded the G0 front-runner had no usable
measurements. **That was wrong, and it is the same class of error the board has
been cataloguing all day: a parser returning a plausible answer to the wrong
question.** The lane script `scripts/g0_allaire_westermann.py` already handled it
correctly (`num()` replaces `,` with `.`), so the derived file is sound.

**Re-verified on the derived file** (`allaire2023_SOM_4_westermann.csv`):
1{,}505 rows; `U` ranges 0.000–0.661, `w` 0.525–4.857, `Th` 0.042–0.922; all three
present on **1505/1505** rows.

## 2. The specimen counts: 41 / 32 / 77

A SOM_4 row is a **whorl**, not a specimen (1,387/1,505 ids carry a `whorlN`
suffix). Aggregating each shell's whorls to one adult morphotype (the row with the
largest `dm1`) gives:

| Stage | whorl rows | **adult shells** | shells with `w ≥ 1` |
|---|---:|---:|---:|
| Eifelian | 665 | **41** | 41 |
| Emsian | 240 | **32** | 31 |
| Givetian | 600 | **77** | 77 |
| **total** | **1,505** | **150** | **149** |

`150` distinct shells confirms the unit audit. The per-stage counts **41 / 32 / 77**
are reproduced two independent ways (max-`dm1` row; and modal stage per shell), and
they are what the paper quotes.

**One inconsistency remains on the board:** `notes/w1_unit_and_extent.md` states
`Givetian n = 74` in one table and `75` in another, against the verified **77**.
Neither 74 nor 75 reproduces under the max-`dm1` rule. The paper uses **77** and
this note is the authority for it until someone shows a rule that yields 74/75.

**12 of 150 shells appear in more than one stage** (max 2), so stage sums are not
a partition of shells; a shell is assigned to the stage of its adult row.

## 3. What this does and does not change

- **Changes:** the paper's Table 2 `n` column is now 41 / 32 / 77 (was 40 / 32 / 75,
  taken from the inconsistent note), and the "150 specimens" figure stands.
- **Does not change:** the G0 verdict. Allaire still lacks per-specimen locality
  and sampling effort, and the specimen-unit `|T∩F|` is still 0 for two of three
  stages, so those slices report `UNDEFINED` rather than a verdict.
- **Does not change** any occupancy number: the Anisian slice used for the real
  test comes from the Westermann Appendix D workbook, not from SOM_4.

## Reproduce

```sh
UV_CACHE_DIR=$PWD/.uv-cache uv run --isolated --no-project --with pandas --with numpy python - <<'PY'
import pandas as pd, numpy as np
d = pd.read_csv('data/g0/candidates/allaire2023_SOM_4_westermann.csv', header=0)
d['shell'] = d['Specimen'].astype(str).str.replace(r'\.?whorl\d+.*$', '', regex=True)
d['dm1n']  = pd.to_numeric(d['dm1'].astype(str).str.replace(',', '.'), errors='coerce')
adult = d.loc[d.groupby('shell')['dm1n'].idxmax()]
print(len(adult), adult.groupby('Stage').size().to_dict())
PY
```

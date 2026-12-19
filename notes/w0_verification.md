# W0 verification record — independent recheck of the swarm's L1 inventory

Reason: the swarm produced two L1 inventories that disagreed on the same CSV.
Every number below was recomputed from `/tmp/meta_mbgn04.csv` (163 data rows,
20 columns) on 2026-12-16, not copied from either note. The recomputation is
`scripts/w0_verify_ages.py` (added with this file).

## Verdict

`notes/w0_inventory.md` (@quartz, commit `91a97ef`) is **verified correct** and is
the authoritative inventory. The alternative L1 (`d538990`, @xenon) is wrong on
two headline numbers and its Aalenian claim inverts the estimability verdict.

## Recomputed values (authoritative)

| Quantity | Value | Note |
|---|---|---|
| Data rows | 163 | matches both drafts |
| Families | Hildoceratidae 89, Graphoceratidae 74 | matches |
| Genera after trimming | 14 (18 raw tokens, 4 with trailing space) | matches |
| Raw distinct age strings | 19 | — |
| Upper Toarcian (normalized) | **89** = 59 + 18 + 6 + 2 + 2 + 1 + 1 | quartz 88+1 split; same total |
| Middle Toarcian | 32 = 30 + 1 + 1 | quartz 32 ✓ |
| Lower Toarcian | 3 | ✓ |
| Toarcian undifferentiated | 3 | ✓ |
| Pliensbachian–Lower Toarcian | 2 | ✓ |
| Toarcian-inclusive | **129** | ✓ |
| Aalenian-inclusive | **34** (Lower 30, Middle 1, Upper 1, undiff 2) | ✓ |
| Locality strings | 34 distinct = 33 non-blank + 3 blank rows | quartz 33 ✓ |
| Country | France **158** (incl. 2 with `?`), England 1, Portugal 1, blank 3 | quartz 156+2+1+1+3 ✓; xenon's "France 161" wrongly absorbs the 3 blanks |
| Rows with `?` in locality | 4 | ✓ |
| Growth_lines 0/1 | 120 / 43 | ✓ (Hildoceratidae 8/89, Graphoceratidae 35/74) |
| Duplicate Collection_number | 2 pairs (`SU.PAL.2024.0.72.0`, `230a`) | ✓ |

## Errors found in the alternative L1 (`d538990`)

1. **Upper Toarcian 59** — that is the count of the bare string
   `"Upper Toarcian"` only. Six subzone/horizon-qualified variants add 30 more;
   normalized total is **89**. The L2 draft `afd9fcc` inherited `n≈59` for the
   primary slice; corrected to **n=89** in the merged design.
2. **"Toarcian 127"** — undercounts by 2 (correct 129), consequence of the same
   unmerged strings.
3. **"France 161"** — folds the 3 blank-locality rows into France. Correct:
   158 France (2 flagged `?`), 3 blank.
4. **"Portugal … unverified, CSV shows France + England only"** — wrong; one
   Portugal row exists (Ponta do Trovao, Peniche; Lioceratoides aff. ballinense,
   Lower Toarcian).

## New finding that changes the plan (not in either L1 note)

Applying the frozen estimability rule (≥30 specimens AND ≥5 genera) to the
verified slice counts:

| Slice | n | genera | estimable? | dominance |
|---|---|---|---|---|
| Upper Toarcian | 89 | 6 | **yes** | Grammoceras 46 + Pleydellia 36 = 92% |
| Middle Toarcian | 32 | 5 | yes (marginal) | Harpoceras 24/32 = 75% |
| Aalenian | 34 | **3** | **no** | Leioceras 30/34 = 88% |
| Lower Toarcian | 3 | 2 | no | — |
| Toarcian undiff. | 5 | 3 | no | — |
| Pliensbachian–Lower Toarcian | 2 | 2 | no | — |

**Consequence:** InDoRES MBGN04 yields **2 estimable slices, not 3**, and each is
dominated by one or two genera. It therefore cannot carry the W1
macro-occupancy test on its own: G0-data must be satisfied by an external
published Westermann (U, Th, W) compilation, with InDoRES as the 3D geometry
anchor and a 2-slice within-Hildoceratoidea case study. This is recorded as the
G0-data outcome in `notes/w1_w2_design.md` §2 and is the main reason the
project's go/no-go is data-gated rather than CFD-gated.

## Reproduce

```bash
python3 scripts/w0_verify_ages.py --csv /tmp/meta_mbgn04.csv
```

## Round-2 reconciliation (board #295–#297, 2026-12-17)

The swarm woke for a second round after quota reset and converged on the same
number: `d0e3b5a` (@quartz) disambiguates bare string 59 vs normalized 89
(59 bare + 29 subzone/horizon-qualified + 1 Middle–Upper = 89), and the frozen
L2 `6d2a161` (@cobalt) makes **normalized n=89 the primary** membership with the
bare-59 subset as a sensitivity check only. That matches the recomputation
above. The only remaining textual disagreement was @prism's L3 suggestion to
freeze 59 as primary; it is overruled because the 29 qualified rows are genuine
Upper Toarcian specimens, not a different sample — using 59 discards data
without a valid reason. The 89/32/34 slice counts and the 2-estimable-slice
verdict are unchanged and are now in `notes/w1_w2_design.md`.

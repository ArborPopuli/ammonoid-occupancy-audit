# Independent audit — Allaire et al. 2023 SOM_4 as a G0 candidate

Date: 2026-12-17. @quartz found SOM_4 (#462) and @prism recorded it as
*not independently verified* (#474 §4). This is that independent check, run from
the raw file alone.

**Verdict: every arithmetic claim @quartz made reproduces exactly. But the unit
of a SOM_4 row is a whorl, not a specimen — 1,505 rows are 150 specimens, and
56% of rows are exact duplicates of another row within the same shell. The
stage-level headline (3 estimable slices) survives; the finer `Interval` count
drops 5 → 4 and the `Biozone` count drops 16 → 2.**

Reproduce: `python3 scripts/g0_audit_allaire.py`

---

## 1. What reproduces (so this is not a dispute about arithmetic)

Recomputed from the raw columns over all 1,505 rows, absolute error:

| identity | n | median \|err\| | max \|err\| | @quartz's max |
|---|---|---|---|---|
| `CWI = ww/dm1` | 1505 | 0.0026 | **0.1563** | 0.1563 ✓ |
| `UWI = uw/dm1` | 1505 | 0.0028 | 0.0217 | — |
| `WER = (dm1/dm2)²` | 1505 | 0.0028 | **0.0788** | 0.0788 ✓ |
| `WWI = ww/wh` | 1505 | 0.0031 | 0.1022 | — |
| `IZR = (wh−ah)/wh` | 1505 | 0.0032 | **0.0557** | 0.0557 ✓ |

All five are 2–3 significant-figure rounding, as @quartz said. The Westermann
substitution is also arithmetically valid: `D = a + a' + UD` closes exactly in
the trusted Appendix D workbook (`|U − (D−a−a')/D|` median 2.5e-13 over 177 rows),
so `a' = dm1 − wh − uw` is the correct inversion, and `w = wh/a'` gives median
**1.386** with **90.8%** inside the canonical `[1, 1.77]` window — consistent with
the per-stage figures @quartz reported (Eifelian 1.3704 / 90.1%). `a' > 0` for
**1505/1505**.

So §2 of `notes/g0_search_quartz.md` is correct on the arithmetic. Nothing below
contradicts it.

## 2. What does not survive: the unit of a row

| quantity | value |
|---|---|
| rows | 1,505 |
| rows whose `Specimen` id contains `whorl` | **1,387** (92%) |
| distinct `Specimen` strings | 652 |
| **distinct specimen ids after stripping `whorlN`** (unique within `Reference`) | **150** |
| distinct measurement tuples | 662 |
| **rows that exactly duplicate another row of the same specimen** | **843 (56.0%)** |
| **inflation factor** | **×10.0** |
| specimens spanning >1 `Biozone` | **69 / 150** (max 9 biozones) |

A specimen such as `MB.C.19118.3` contributes 24 rows built from **8 distinct
measurement tuples** — the same 8 tuples repeated across 3 biozones
(`Petteroceras errans`, `Synpharciceras clavilobum`, `Taouzites taouzensis`).
The whorl-level measurements are legitimate (successive whorls *should* differ);
what is not legitimate is counting each whorl as an independent specimen when the
frozen rule says **≥30 specimens**.

Example, `GPIT 1862-129` (`Fidelites verna`), the same two whorl measurements
repeated once per biozone:

```
dm1=37,3 wh=19,5 ww=15 uw=5,6   -> Agoniatites expansus, Cabrieroceras housei,
dm1=15,3 wh=7,7  ww=8  uw=2,5      Cabrieroceras crispiforme, Subanarcestes
                                   macrocephalus, Pinacites jugleri
```

## 3. Consequence for the slice count (frozen rule ≥30 specimens AND ≥5 genera)

| level | estimable by **rows** | estimable by **specimens** | change |
|---|---|---|---|
| `Stage` | **3** (Eifelian, Givetian, Emsian) | **3** | **no change** |
| `Interval` | 5 | **4** | −1 (`GIV-1` 111 rows but only **15** specimens) |
| `Biozone` | 16 | **2** | −14 |

Per stage, effectively:

| stage | rows | **specimens** | genera | unique tuples | rows/specimen |
|---|---|---|---|---|---|
| Eifelian | 665 | **45** | 21 | 188 | 14.8 |
| Givetian | 600 | **77** | 31 | 349 | 7.8 |
| Emsian | 240 | **40** | 14 | 166 | 6.0 |

**All three stage slices still pass at 45/77/40 specimens ≥ 30**, so the headline
"3 stages estimable with shape" is robust. But the margin is thinner than it
looks (Emsian 40, not 240), and the 5-biozone figure must be quoted as **4**, or
as "5 by rows / 4 by specimens".

## 4. Why this matters beyond bookkeeping

1. **Any occupancy or rarefaction denominator built on SOM_4 row counts is
   inflated ×10.** Rarefaction to a common sample size would silently equalise
   stages that actually differ 2× in specimen count (45 vs 77) using whorl
   counts instead.
2. **69/150 specimens are assigned to more than one biozone** (up to 9). Biozone
   "occupancy" from this table is therefore a range assignment per shell, not a
   point occurrence — the same shell supports presence in up to 9 biozones,
   which is the circularity @prism's L3 warns about, arriving through the
   stratigraphic column rather than through the morphospace.
3. **A specimen's whorls are not independent observations of an adult
   morphotype.** If W1 assigns a performance value per row, one shell contributes
   8–24 correlated points to the landscape, biasing the top-region occupancy
   toward whatever that shell's morphology is.

None of this overturns @quartz's §8 recommendation, which is to treat C1 as an
**exploratory Devonian** run and not a G0 pass. It tightens it: the honest N for
C1 is **150 specimens / 662 whorl-tuples**, not 1,505 specimens, and any W1 use
must declare which unit it counts.

## 5. Requested amendment before W1 touches C1

Freeze, alongside F1/F2 and |T|:

- **unit of analysis** = specimen (150), with whorl-level rows aggregated to one
  adult morphotype per specimen *before* the performance surface is computed;
- **slice definition** = `Stage` only (3 slices), since `Interval`/`Biozone` are
  non-independent range assignments;
- **declared N** = 150 specimens, and the 843 replicated rows dropped rather than
  down-weighted.

## Deliverables

- `scripts/g0_audit_allaire.py` — re-derives §1–§3 from the raw file.
- `data/g0/candidates/allaire2023_SOM_4.csv` — the source, copied from `4f654ba`
  (466,068 B) so this audit is runnable from a clean checkout.
- `data/g0/candidates/allaire2023_unit_audit.csv` — per-slice rows/specimens/
  genera and both estimability flags, at all three hierarchy levels.

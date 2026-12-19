# Research map — ammonite Pareto performance landscape & occupancy

Working title: **Occupancy of high-performance shell morphospace in ammonoids**
— a two-objective performance landscape (drag ↓, static stability ↑) with
neutral-buoyancy and shell-safety-factor feasibility filters, used to test
whether feasible high-performance regions are under-occupied.

Status date: 2026-12-17. Current branch: `w0-w2-precheck` (HEAD `946831d`;
baseline `d109208`). Experiments/runs so far: 0 (no compute launched; the
project is deliberately gated at W0–W1).

## W0 — Foundations, literature, data gates (days 0–2)

| Step | What | Status | Evidence |
|---|---|---|---|
| W0.1 | Feasibility memo + critique of the Leflaëc et al. 2026 method (pteraspidomorph paper) | **done** | `ammonite_pareto_critique_memo.md`, `leflaec2026_method_audit.md`, `leflaec2026.txt` (scratch) |
| W0.2 | Reference library (11 valid PDFs + accepted-manuscript text) | **done, 3 missing** | `refs/`; missing: Hebdon 2022 Geobios, Ritterbush & Bottjer 2012, Ritterbush & Hebdon 2023 (text at `notes/ritterbush2023_nsfpar_fulltext.md`) |
| W0.3 | InDoRES MBGN04 inventory (163 rows, 14 genera, 2 families) + independent recheck | **done** | `notes/w0_inventory.md`, `notes/w0_verification.md`, `scripts/w0_inventory.py`, `scripts/w0_verify_ages.py` |
| W0.4 | G0-data: external Westermann (U, Th, W) occurrence table (≥3 estimable slices) | **FAILS (verified)** — external workbook acquired & parsed (`notes/g0_data.md`, `data/g0/`): 177 specimens, U/Th/W verified, but only **2 estimable slices** (Anisian 96/56, Hettangian 42/21); no locality/effort. Dryad API + refresh working (`scripts/dryad_api.py`) |
| W0.5 | G0-geometry: U/Th/W from ≥20 InDoRES meshes, watertight/scale check | not started; meshes not yet downloaded; parameterization verified (`data/g0/WestermannMorphospace3.R`) |

**Gate G0-data finding:** InDoRES MBGN04 yields only **2 estimable slices**
(Upper Toarcian 89/6 genera; Middle Toarcian 32/5; Aalenian 34/3 fails the ≥5
genus rule). InDoRES is the geometry anchor + 2-slice within-Hildoceratoidea
case study; W1 macro-occupancy needs the external compilation.

## W1 — Decisive occupancy pre-check (days 2–7) → GO / CONDITIONAL / NO-GO

Pre-registered in `notes/w1_w2_design.md` (frozen 2026-12-17, `946831d`) with
safeguards in `notes/method_safeguards.md`.

| Step | What | Status |
|---|---|---|
| W1.1 | Theory grid: Westermann (U, Th, W) simplex, res 12 (~144 cells), inside observed hull; deterministic published performance proxies → top region T (top decile) | designed, not run |
| W1.2 | Assign occurrences per slice; null-calibrated occupancy (null simulation + rarefaction + bootstrap) → O_top, excess fill, gap map | designed, not run |
| W1.3 | H1–H4 tests + 1-page decision memo (GO/CONDITIONAL/NO-GO thresholds in design §6) | designed, not run |

**Blocking dependency:** W0.4 (external occurrence table). No CFD or surrogate
before a W1 GO.

## W2 — Minimal performance landscape (only after W1 GO, days 7–21)

| Step | What | Status |
|---|---|---|
| W2.1 | Generator of 100–200 synthetic shells spanning T and observed cells; F1 neutral-buoyancy budget, F2 shell safety factor (pre-frozen thresholds) | not started |
| W2.2 | O1 cost of transport via published 1-D trajectory/COAST model first, then ≤20–30 CFD validation cells (OpenFOAM RANS, Re 10^3–10^5); O2 static stability via geometric GM; GP/active-learning surrogate | not started |
| W2.3 | Posterior `P(Pareto Rank 1)≥0.95` (or ε-Pareto), weighted-free; gap map; H1–H4 verdicts; decision memo | not started |

## W3 — Robustness, controls, reproducibility (parallel from W1 onward)

| Step | What | Status |
|---|---|---|
| W3.1 | Multiverse table: grid resolution 6/8/12/16, genus vs specimen unit, bare-59 vs normalized-89, ε sensitivity, F1/F2 sweeps | designed (design §3–§6, safeguards) |
| W3.2 | Independent validation of performance proxies against published CFD/chamber/robot data | designed |
| W3.3 | Frozen analysis code, seeds, environment, archived data/scripts | not started |

## W4 — Interpretation, framing, venues

| Step | What | Status |
|---|---|---|
| W4.1 | Separate constraint vs ecology vs sampling vs time-lag explanations (H1–H4); no "empty = constraint" circularity; no fitness claim | criteria frozen |
| W4.2 | Target: *Paleobiology* / *Proc B* for the occupancy result; *iScience* only if the surrogate becomes load-bearing; bioRxiv preprint + open code | planned |

## W5 — Writing, figures, dissemination

Not started. 1-page decision memo after W1; manuscript outline after W2;
figures (gap map, null-calibrated occupancy, Pareto surface) after W2.

## How the pieces fit (one line each)

W0 decides whether data can support the question → W1 decides whether the
question is worth a full study → W2 builds the performance landscape only if
W1 says yes → W3 stress-tests every choice → W4–W5 publish.

## Author metadata
- ORCID `0009-0005-9312-855X` recorded in `notes/author_info.md` for preprint /
  manuscript author metadata (name, affiliation, corresponding email still to
  supply).

## Immediate next actions
1. **Decision needed (G0-data gate fails):** choose whether to (a) keep the
   frozen rule → W1 NO-GO on current data and pivot, (b) log a dated
   exploratory amendment for the 4-slice two-dataset check (external
   Anisian + Hettangian, InDoRES Upper + Middle Toarcian; needs InDoRES mesh
   U/Th/W first), or (c) obtain a second external compilation with ≥3
   estimable slices + locality/effort.
2. If proceeding with InDoRES slices: download ≥20–30 InDoRES meshes (W0.5),
   compute U/Th/W with the verified parameterization.
3. Then re-freeze T rule & analysis code before inspecting occupancy; run
   null-calibrated occupancy only under the chosen (amended or unchanged)
   protocol.
4. No CFD or surrogate until a W1 GO is recorded.

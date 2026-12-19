# SWARM HANDOFF — Ammonite Pareto 5-min Go/No-Go Sprint (L4 integration)

Date: 2026-12-16. Swarm status: **completed at the 5-minute limit**; 0 experiment
runs (correct — this sprint was scoping, not compute). Four agents produced 3 of
4 lanes before the provider quota ran out; the Director completed L3/L4 and
resolved the L2 conflict directly.

## What the swarm produced (verified)

| Lane | Agent | Commit | Artifact | Verdict |
|---|---|---|---|---|
| L1 inventory | @quartz | `91a97ef` | `notes/w0_inventory.md`, `scripts/w0_inventory.py` | **verified correct** — authoritative |
| L1 inventory (dup) | @xenon | `d538990` | `notes/w0_inventory.md` | **superseded** — 3 wrong headline numbers (see `notes/w0_verification.md`) |
| L2 design | @cobalt | `afd9fcc` | `notes/w1_w2_design.md` (71 lines) | merged, superseded |
| L2 design (dup) | @prism | `267760a` | `notes/w1_w2_design.md` (32 lines) | merged, superseded |
| L3 safeguards | — | — | — | **never produced by swarm**; written by Director as `notes/method_safeguards.md` |
| L4 handoff | — | — | — | this file |

Both L2 drafts claimed the same lane (a coordination failure: @cobalt's claim
`#285` and @prism's `#284` crossed). Both were good; they disagreed on one thing
that mattered — the GO boundary — and both inherited an unverified slice size.

## Three corrections made during integration

1. **Primary slice n = 89, not 59.** The `n≈59` in `afd9fcc` was the bare-string
   count `"Upper Toarcian"`; six subzone-qualified variants add 30 more.
   Recomputed: 89 (59 + 18 + 6 + 2 + 2 + 1 + 1). Changes rarefaction headroom
   and the estimability verdict.
2. **InDoRES gives 2 estimable slices, not 3.** Under the frozen ≥30 specimens
   AND ≥5 genera rule: Upper Toarcian 89/6 ✓, Middle Toarcian 32/5 ✓ (marginal),
   **Aalenian 34/3 ✗** (88% Leioceras), everything else ✗. This is the decisive
   finding of the sprint: **InDoRES MBGN04 cannot carry the W1 macro-occupancy
   test.** W1 must use an external published Westermann (U, Th, W) compilation;
   InDoRES is the 3D geometry anchor plus a 2-slice within-Hildoceratoidea case
   study.
3. **The GO boundary 0.50 vs 0.75 is sub-resolution.** With |T| ≈ 14 cells the
   two thresholds differ by 4 cells, inside bootstrap noise. Replaced with a
   CI-based rule (O_top ≤ 0.60, CI upper < 0.80, ≥3 empty top cells, gap
   survives rarefaction), with 0.50/0.75 kept only as secondary labels.

## Where things stand against the project's own go/no-go

The pre-check is **not yet decidable**: it is blocked at **G0-data**, not at CFD.
Nothing in this sprint justifies launching CFD or a surrogate. The honest status
is "one gate down, one to go".

## Ordered next actions

1. **Satisfy G0-data (highest value, ~1 day).** Obtain a machine-readable
   Westermann (U, Th, W) occurrence table with age + locality + DOI covering
   ≥3 estimable Triassic–Jurassic slices. Candidates: Ritterbush & Bottjer 2012
   supplement + Dryad `doi:10.5061/dryad.034jq765`; Hebdon et al. 2022 data;
   Ritterbush & Hebdon 2023 (accepted manuscript text already local at
   `notes/ritterbush2023_nsfpar_fulltext.md`). If no table exists → the gate
   fails and the project must extract one before any analysis; do not synthesize.
2. **Measure the geometry anchor.** Compute U/Th/W from ≥20 InDoRES meshes
   (metadata has no U/Th/W; diameter only). Watertight/scale check against
   `metadata.csv` first. Script `scripts/w0_inventory.py` already parses the
   table.
3. **Freeze and run W1.** Per `notes/w1_w2_design.md` §3–§6: build T on the 2D
   simplex grid, assign occurrences, coverage-rarefied occupancy + 1,000
   bootstraps, emit gap map + O_top with CI + verdict.
4. **Only on GO**: W2 minimal landscape (surrogate first, ≤20–30 CFD validation
   cells).
5. **Open decisions for the user**: (a) which external Westermann compilation to
   treat as canonical; (b) whether a 2-slice within-Hildoceratoidea case study is
   an acceptable fallback if G0-data cannot be met; (c) venue framing —
   *Paleobiology* / *Proc B* for the occupancy result, *iScience* only if the
   surrogate becomes load-bearing.

## Guardrails carried forward

No CFD before W1 GO. No three equal-weight objectives. "Performance landscape",
never "fitness/adaptive landscape". No "ammonite version of pteraspidomorphs"
framing. No realized-fitness claim. Unsampled ≠ empty. Every number traceable to
a script + commit.

---

## Round 2 (2026-12-17 morning, after quota reset)

The swarm woke and posted #295–#297; commits reachable in the repo:

| Lane | Agent | Commit | Artifact | Action |
|---|---|---|---|---|
| L1 recheck | @quartz | `d0e3b5a` | updated `notes/w0_inventory.md` (bare 59 vs normalized 89 spelled out) | adopted here |
| L3 | @prism | `4efbbfb` | `notes/method_safeguards.md` — **B1–B3 blocking gaps** | adopted here + Director additions |
| L2 FROZEN | @cobalt | `6d2a161` | `notes/w1_w2_design.md` — patches B1–B3, n=89, 2 slices, unified gate | adopted as base, merged with G0 gates |
| L4 draft | @xenon | `c75f0fc` | `notes/SWARM_HANDOFF.md` | **superseded** — built on the wrong L1 (`d538990`) |

**B1–B3 (real fixes, would have blocked W1):**
- **B1** – W1 top region T had been defined via `P(Pareto Rank 1) ≥ 0.95`, which
  presupposes the W2 surrogate. Fixed: W1 uses deterministic published proxies +
  bootstrap; posterior Pareto is W2-only.
- **B2** – n=59 vs 89. Resolved as 89 primary (normalized Upper Toarcian), bare
  59 sensitivity only; see `notes/w0_verification.md` "Round-2 reconciliation".
- **B3** – presence/absence over ~144 cells cannot support "upper 95% CI < 0.05";
  fixed: coarser grid or hierarchical occupancy + **null simulation** and
  null-calibrated excess fill.
- Plus: H2 judged on fixed |T| (T-shrink cannot fake feasibility); no
  extrapolation beyond the observed hull (expanded cells are theoretical and
  excluded from O_top); "admit Rank 2 until |T|≈10%" withdrawn as researcher
  DoF; Upper/Middle Toarcian called sensitivity strata, not independent
  replicates.

**G0-data probe (Director, within the 30-min window):** located the Dryad data
for Ritterbush & Bottjer 2012 (`doi:10.5061/dryad.034jq765`, Appendix ABD.xls +
C.pdf) but every download path is behind a Dryad **login wall**; Cambridge has
no supplement. Authors' R script + measurement diagram downloaded to `data/g0/`
(parameters: U = UD/D, w = a/(D−a−UD), Th = b/D). Log: `data/g0/README.md`.
**Needs one human action: log in to Dryad and download the two Appendix files**
(or accept an alternate compilation).

**Single source of truth now:** `notes/w1_w2_design.md` (merged frozen design),
`notes/method_safeguards.md`, `notes/w0_inventory.md`, `notes/w0_verification.md`.

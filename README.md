# Ammonoid performance landscape and occupancy — audit, negative results, and a feasibility window

This repository is the working record of a project that set out to test a standard
programme in functional morphology on ammonoid shells, **failed to make it work, and
documents why in enough detail that the next person does not have to repeat the search.**

It is deliberately published with its retractions. Several results in `notes/` are
marked WITHDRAWN, including one of my own that survived only a few hours. That is the
point: the record is more useful than a clean story.

---

## The question

Functional morphology commonly projects fossil shape into a performance landscape,
overlays the shapes that actually evolved, and reads the unoccupied high-performance
region as evidence of constraint. The paradigm is Leflaëc et al. 2026 (*iScience* 29:117992).

We asked whether that programme is executable for ammonoids: two performance
objectives (drag down, static stability up), two binary feasibility filters (neutral
buoyancy F1, shell safety factor F2), in Westermann morphospace `(U, Th, w)`.

## What came out — short version

| # | Result | Status |
|---|---|---|
| 1 | The frozen occupancy statistic has **effective sample size \|T\| (cells), not n (specimens)**. At n=89 the minimum detectable shortfall is 81%. Refining the grid does not help. | verified |
| 2 | The converged design gives **0 valid rejections in 40 cells** (8 raw, 4 after the size screen, 0 after the clumped screen). | verified |
| 3 | **F2 is computable as a function of t/D** but **depends on shell diameter alone** — it cannot separate morphospace cells. | verified |
| 4 | A two-objective landscape built from **geometry only** (construction inefficiency × static stability) has a real trade-off, but the Pareto front collapses onto the **grid boundary** — a monotone objective cannot define a top region. | **withdrawn** |
| 5 | A pre-registered ontogenetic prediction was **contradicted** (contraction −4.9%, p=0.0056) and the specification that appeared to support expansion is an **unidentified estimator** (swings 3.63×). | verified |
| 6 | Accessibility test (phylogeny-free): ρ(age, distance-to-front) = −0.066, significant only because n=3,823; **bin medians are non-monotone**. | **unresolved** |

**The one thing the project can say with confidence is negative and transferable:**
with published data and published performance functions, an occupancy statistic on an
ammonoid performance landscape is **not identifiable**, and the reason is the statistic,
not the sample size.

---

## Repository map

```
paper.tex / paper.pdf               the methods paper (14 pp)
preprint_draft.tex / .pdf           restructured 6-page draft (2 figures)
notes/                              the working record, including retractions
scripts/                            every number is produced by one of these
results/                            JSON/CSV outputs referenced by the notes
figs/                               figure scripts and rendered figures
data/                               derived CSVs only (see below for sources)
```

Start with `notes/HANDOFF_2026-12-18.md`, then `notes/GAP_LIST_2026-12-19.md`,
then `notes/w1_inequality_checklist.md`.

---

## Rebuilding

```sh
pdflatex paper.tex && pdflatex paper.tex      # needs lmodern + T1 fontenc
python3 scripts/w1_converged_test_all_screens.py
python3 scripts/perf_landscape_v2.py           # corrected geometry
python3 scripts/cfd_lbm2d.py                   # local 2D LBM, pure numpy
```

Everything is CPU-only. No GPU, no CFD package, no commercial solver is required for
anything in this repository. `scripts/cfd_lbm2d.py` is a self-contained D2Q9
lattice-Boltzmann implementation (numpy only) that runs 11 flow cases in ~32 s.

---

## Data sources and links (large files are **not** in this repository)

| data | size | where to get it |
|---|---:|---|
| Peterman et al. 2025 ornamentation (Dataset S1, 186 rows) | 1.57 GB zip | Zenodo `10.5281/zenodo.15596736` |
| InDoRES MBGN04 (163 specimens; 167 `.ply`, 122 `.obj`, 4 `.stl`) | 43.8 GB | `doi:10.48579/PRO/MBGN04` |
| PBDB specimen measurements (74,870 records, 20,877 specimens) | ~22 MB JSON | `https://paleobiodb.org/data1.2/specs/measurements.json?base_name=Ammonoidea&all_records` |
| PBDB occurrences + collections | ~100 MB | `https://paleobiodb.org/data1.2/occs/list.json?base_name=Ammonoidea` and `colls/list.json` |
| Westermann Appendix D (177 specimens) | small | reproduced in `data/` |
| Allaire 2023 SOM_4 (1,505 whorl rows → 150 shells) | small | Acta Palaeontologica Polonica 68(2), supplementary |

The PBDB specimen-measurement service is **a different endpoint from the occurrence
service** and is the one that carries per-specimen diameter/width/height/inflation. It
took this project a full search cycle to find that; it is recorded here so nobody
repeats it.

---

## What is deliberately *not* here

- **Publisher PDFs of cited papers.** They are copyrighted. See the reference list in
  `paper.tex`; the open-access source we rely on most for shell mechanics is
  Lemanis, Zachow, Hoffmann & Weiss 2016, *PeerJ* 4:e2434 (CC BY).
- **The 1.57 GB ornament zip** and the **43.8 GB InDoRES archive** — links above.
- **Any claim about ammonite biology.** There is none, and the paper says so.

---

## A warning that cost this project a day

Three of the four retractions in `notes/` have the same shape: **a correct computation
read in the wrong frame.** A label carried two objects (`edge 48` → 267 cells on a
simplex, 1,641 on a rectangle), a statistic was quoted without its construction, a
geometric parameterisation inverted an axis. No arithmetic error was ever found; every
error was a definition error, and arithmetic checks caught none of them.

`notes/w1_inequality_checklist.md` is the checklist that came out of that, and its own
first page warns that **a guard is itself a statistic** and needs a worked counterexample
before it enters a frozen document.

---

## Licence

Text and figures: CC BY 4.0. Code: MIT. Derived data: as the upstream licence
(PBDB CC0, Zenodo CC BY 4.0, InDoRES CC BY 4.0).

## Author

Kevin Yang · ORCID 0009-0005-9312-855X · corvuxsapiens@outlook.com

# CFD task brief for the cloud Mira window (2026-12-19)

**Context:** the user wants a small, **validated, reusable** CFD module added to the
project: not a big simulation, but enough to (a) give the paper a third pillar
(methods + feasibility + a validated performance proxy), (b) leave behind a
module that future workers do not have to re-derive, and (c) **be validated
against published CFD numbers we already hold**.

**Who runs it:** the cloud Mira window (has compute). Local Mira's window may
not. **Do not spend the main machine's CPU** — it is at load ~5 with the swarm.

---

## 1. What we already have, and where it lives

### The validation target (this is the whole point)
**Hebdon, Ritterbush & Choi 2020**, *Palaeontologia Electronica* 23(2):2–20,
`data/cfc.../` no — file is `refs/hebdon2020_cfd_ammonoid_shells_pe.pdf`
(plain text `refs/text/hebdon2020_cfd_ammonoid_shells_pe.txt`).
- **Appendix 1**: drag values (dyne) for **11 shells × 11 water velocities**
  (1, 1.75, 2.5, 3.75, 5, 7.5, 10, 15, 20, 25, 50 cm/s).
- **Appendix 2**: Cd for the same 11 shells × 11 velocities, calculated with
  Jacobs (1992) equations.
- **Appendix 3**: hemisphere drag benchmarks per simulation scheme.
- The 11 shells: Cardioceras, Sphenodiscus, Nautilus lifesize, Nautilus 5cm,
  Oppelia, Sphereocone, Serpenticone, Center, Oxycone, Serplatycone,
  Extreme Serpenticone.
- **Known Cd at 25 cm/s** (Appendix 2), for a rank check:
  Cardioceras 0.271, Sphenodiscus 0.293, Oxycone 0.300, Serplatycone 0.310,
  Oppelia 0.319, Serpenticone 0.330, Center 0.343, Extreme Serpenticone 0.369,
  Nautilus lifesize 0.372, Nautilus 5 cm 0.410, Sphereocone 0.413.
- **The coordinates of those 11 shells are only in a figure** (Figure 2, a
  bitmap); there is no numeric table we could find. The text says they span a
  set of Westermann shapes but does not list U/Th/w.

### The test geometry
**InDoRES MBGN04**, `data/indores/record.json` + `data/indores/metadata.csv`
(163 rows, 14 genera). The record has **573 files**:
- **167 `.ply`**, **122 `.obj`**, **4 `.stl`** — 3D meshes (this is the geometry)
- 162 `.tif` (2D sections), 116 `.mtl`, 1 `.csv` (metadata), 1 `.jpg`
- download pattern (verified today, one file):
  `https://data.indores.fr/api/access/datafile/<dataFile id>` → 200, PLY
  binary little-endian "PLY model"; first file `230aa_Gpenestriatulum.ply`
  id 56909, 11,198,976 bytes (may arrive truncated at 6.5 MB under a slow
  connection — **verify byte size and md5** from the record's
  `dataFile.md5` before use).
- Data license: CC BY 4.0.
- **These are scans with texture; interior (septa, wall thickness) is not
  present.** The meshes give the outer shell shape only.

### Our own local probe (so you know what not to redo)
- `scripts/cfd_lbm_probe.py`: a pure-numpy D2Q9 LBM probe (no numba: llvmlite
  install times out here). It converges but has **no proper inlet/outlet** yet
  and is not a result.
- This machine: 18 cores (Apple M5 Max), 64 GB, **no OpenFOAM, no Docker,
  conda blocked**; `pip install` works for numpy/scipy/matplotlib.
- So the cloud Mira window should run the real thing (OpenFOAM/SU2 or a good
  LBM); local can do tiny sanity checks.

---

## 2. What to produce (in this order; stop and report if blocked)

**Deliverable A — validation-first 2D drag ranking (cheapest, start here).**
- Build **2D cross-sections** of a few of the 11 Hebdon shells (or of the
  InDoRES meshes' mid-plane sections) from the PLY/OBJ meshes you have.
- Run a steady low-Re (Re 10²–10⁴) 2D flow (LBM or any solver you have) and
  get a **drag coefficient per shape**.
- **Check**: Spearman rank correlation between your Cd ordering and Hebdon's
  Appendix 2 Cd ordering (n = number of shapes you can do).
- **Report the ρ, the n, and the solver/params.** If ρ is not positive and
  strong, say so — that is a result too (and would flag a failure).

**Deliverable B — the same for 3D, on a small set.**
- 3D flow around 2–4 of the InDoRES shell meshes at one velocity.
- Compare against the same ranking; note the 2D/3D offset.
- Keep it small: it must fit whatever compute you have.

**Deliverable C — the numbers the project actually lacks (J1/J2).**
- The paper's missing quantity is the set of **three quadratic surface
  coefficients** (coasting, diameter accretion, volume accretion) fitted to 19
  training shells by Hebdon et al. (2022). We could not recover them.
- With CFD you can **compute your own** surfaces: run your solver on a set of
  synthetic shells spanning Westermann space (U, Th, w), get drag/stability,
  and fit a 2D quadratic to each. Then state: *"these are our fitted
  surfaces, replacing the unrecovered published coefficients"*.
- This must be labelled clearly as **our own surrogate**, not the published
  J1/J2.

**Deliverable D — reuse pack.**
- Scripts + README + a CSV of geometry → Cd → source tag, so the next person
  does not re-do the search. Include the download recipe (URL pattern) and
  checksums.

---

## 3. Hard rules (same as the main project; do not break these)

- **No fabricated numbers.** Every number must come from a run you can
  reproduce, or a cited table. State the command.
- **No CFD claim without a check**: a drag ranking must be compared to
  Hebdon's Appendix 2 ranking; otherwise it is just a number.
- **Do not modify the main tree** (`.../chat_ae503c1e-.../`); write in
  `~/OpenResearch/ammonite-shell-strength-F2/out/` (or your cloud workdir).
- **Do not use the words "fitness landscape"**; this project uses "performance
  landscape + feasibility constraints", two objectives (drag ↓, stability ↑).
- **The two objectives + binary filters stay**: do not add a third equal-weight
  objective.
- Do not redo: OpenAlex/Semantic Scholar/Crossref searches for the Hebdon 2022
  coefficients (done, none); Bochum dissertation / par.nsf.gov (unreachable);
  Ritterbush & Bottjer 2012 (closed access).
- If something is impossible, write "impossible" and why — that is more useful
  than a plausible number.

---

## 4. First message to send (to the cloud Mira window)

> Read `~/OpenResearch/ammonite-shell-strength-F2/README.md` and
> `.../CFD_TASK_MIRA.md` (this file). You have compute; we need a small
> **validation-first** CFD module.
> Start with Deliverable A: 2D section drag ranking vs Hebdon 2020 Appendix 2
> Cd ordering (11 shells, `refs/text/hebdon2020_cfd_ammonoid_shells_pe.txt`).
> Report the Spearman ρ, n, solver and params. Do not build the full 3D set
> until A is reported.
> Geometry: InDoRES MBGN04 meshes (PLY/OBJ), download via
> `https://data.indores.fr/api/access/datafile/<id>` using `data/indores/record.json`;
> verify md5. No septa/interior in those meshes — outer shape only, say so.

---

## 5. Status of this file

Written 2026-12-19 14:40 by DSH (main project). It is a handoff; Mira executes.
The numbers in §1 were verified today by me (download test + reading Appendix 1–2).

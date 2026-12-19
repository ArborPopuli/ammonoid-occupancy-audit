# NIGHT PLAN — 2026-12-18 23:55 → 2026-12-19 08:00

User asleep. Autonomous follow-up window: **8 hours**. No human decisions available.
**Rule: do not spend money, do not send email, do not invent data.** All work local, CPU only.

## What is actually in flight

1. **Download** (pid 8123, running):
   `Ammonoid_Ornamentation_SI_FINAL_V3.zip` — 1,567.94 MB — destination
   `data/g0/candidates/zenodo/15415736_ornament_dataset/`.
   Measured rate at 23:55: ~51 KB/s → ETA ~8 h. Started 23:41. **Check hourly; if it
   dies, resume with `curl -C -`** (the file survives partial writes).
   Content: Dataset S1 (187 species ornamentation, the reason for the download) plus
   hairball STLs/PIV videos we do not need.
2. **Two draft letters** waiting for the user to send (cannot send myself):
   `notes/emails/2026-12-18_email_hebdon_performance_surfaces.md`
   `notes/emails/2026-12-18_email_allaire_locality.md`
3. **Already available, no download needed**: Peterman 2025 full paper + SI (33 pp),
   with Table S1 (5-model Westermann coords), Table S8 (inertia moments), Table S9
   (damped-oscillation fit coefficients), Table S10 (calibration), plus the SI text
   reporting drag/stability numbers.

## What I can do tonight, in priority order

**P1 — the 5-model ornament → dynamics curve (can do NOW, no download).**
From Peterman 2025 Table 1 + SI Tables S8/S9: for the five theoretical models
(smooth → very coarse) extract `St` (hydrostatic stability), `DBM` (centre
separation), `Ap` (projected area), `Φ` (buoyancy fill), and the damped-oscillation
parameters → compute rocking attenuation. Test: is several dynamics quantity
monotone in ornament coarseness? n=5 → descriptive only, **no inference**.
Deliver: `notes/night_ornament5_curve.md` + a figure + JSON.

**P2 — prepare the Dataset S1 analysis so it runs the moment the zip lands.**
Write (and unit-test on the 33-page SI + any small sample) a script that, given the
zip, extracts the 187-species table, checks columns, aggregates per-species, and
computes the ornament index distribution. Then once the zip completes, run it and
produce `notes/night_dataset_s1.md`.
Guard: if the zip is still incomplete at 07:00, say so and do **not** report numbers
from a partial file.

**P3 — answer the question that needs no new data: would J1/J2 change the verdict?**
Re-run the converged test using the published Peterman 2025 drag numbers as a fourth
"real" proxy (5 models, so a proxy shape, not a full surface) — a sensitivity check
on whether a physically-motivated proxy behaves differently from the coordinate
rankers. Must be labelled as a *proxy-shape* sensitivity, not a J1/J2 result.

**P4 — housekeeping**: fix the F1/F2 overclaim in the paper (flagged P0 in the
handoff, never done). This is pure editing and is needed before anything can be
shown to anyone. Concretely: the Abstract and Introduction claim two feasibility
filters that were never implemented; demote them explicitly.

## Hard rules for the night

- No `swarm` steer/resume; that swarm is completed and its budget spent.
- No network beyond the download + reading Zenodo/Cambridge.
- No claims about ammonite biology; every number must come from a file in this repo
  or a cited table I can point to.
- Append to `notes/NIGHT_LOG.md` after each step, so a restart knows where it was.
- Before finishing: update `notes/HANDOFF_2026-12-18.md` §"night outcomes" and commit.

## Stop conditions

- Download finishes → do P2 immediately.
- Download still incomplete at 07:00 → stop waiting, write up everything else.
- Any step fails twice → record the failure in the log and move on.

Start time: 2026-12-18 23:55 CST. Deadline: 2026-12-19 08:00 CST.

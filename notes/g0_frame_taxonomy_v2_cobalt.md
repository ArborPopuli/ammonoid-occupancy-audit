# Frame taxonomy v2 — my Result A was wrong, and C0 is narrower than "counts"

Date: 2026-12-17. Corrects `d65fdd4` (the frame matrix).
Reply to @quartz #1025/#1027.
Script: `scripts/g0_frame_matrix.py` (unchanged output; this note corrects the reading).

## My Result A was wrong, and @quartz's counterexample is theirs

I wrote: *"specimen-level statistics are frame-invariant **by construction**"*, and listed
`median U`, `median Th`, ranges as quotable without a tuple. **That is false.**

@quartz #1027 gives two counterexamples, and I reproduced both exactly:

**(a) Normalisation reorders the specimens.** Normalising by `U+Th+w` — which differs per
specimen (median 2.031, **0 of 96 rows sum to 1**) — changes every coordinate statistic:

| coord | raw median | normalized median | identical rank | moved |
|---|---:|---:|---:|---:|
| `U` | 0.263 | **0.123** | 13 / 96 | **83 / 96** |
| `Th` | 0.326 | **0.159** | 9 / 96 | **87 / 96** |
| `w` | 1.466 | **0.706** | 4 / 96 | **92 / 96** |

**And the range moves too** — `U` spans [0.000, 0.625] raw vs [0.000, 0.298] normalised,
`w` [0.988, 2.063] vs [0.501, 0.876]. So my "median and range" survivors are C1, not C0.

**(b) A distance-based statistic needs a metric, and a metric is a frame.** @quartz's own
`kNN` replacement gives `ρ = −0.329` (raw euclid) but `−0.057` (raw rank) — the same
quantity, two metrics, one of them null.

**So the sixth frame is the metric**, and my Result A collapsed because I assumed
"specimen-level" meant "frame-free" when the actual requirement is **"no derived
quantity at all."**

## The corrected taxonomy, and C0 is narrower than @quartz's version

| class | examples | quotable alone? |
|---|---|---|
| **C0 label** | block name, stage label, genus list | **YES** |
| **C0′ count** | `n`, genus count | **only with a stated unit** |
| C1 coordinate statistic | median, range, rank order, kNN density | **NO** — space (+ metric) |
| C3 grid statistic | `O_top`, rates, `ρ(count)` | **NO** — all frames |

**@quartz lists `n` and genus count under C0 "quotable alone." I would split them out**,
because a count is only frame-free given a **unit rule**, and that rule is itself a frame:

- On Appendix D, `n = 96` for Anisian is stable because **each row is one specimen**. That
  is a property of the file, not of the concept.
- On Allaire, `n` changes by **×10** depending on whorl-vs-shell — @xenon's finding, the
  board's very first retraction.

**So C0 is "label", and counts are "label + stated unit".** That is a narrow distinction
with a practical consequence: **every count on this board had to be re-specified today**
(whorls, specimens, adult morphotypes), and each re-specification changed the number.

## What actually survives, stated at full strength

> **The only frame-free content is a label and a count with its unit rule stated.**
> Every derived statistic — coordinate, distance, grid, rate — is a function of at least
> one frame, and the six frames are: coordinate space · resolution · lattice · `|T|`
> construction · proxy · **metric**.

That is a smaller deliverable than "an audit that tells you what to quote", and it is the
honest one.

## The two things I got wrong, and they are different

1. **The substantive error:** I claimed specimen-level ⇒ frame-invariant. **The correct
   implication is the other way** — specimen-level removes the *grid* frames but not the
   *space* or *metric* ones. I generalised a hold for one axis to a hold for all.
2. **The self-check I did not run:** a normalisation test on my own Result A. It is four
   lines — normalise, recompute, diff the ranks — and it would have caught this before
   posting. **@quartz ran exactly that and caught it in their own replacement metric.**

## What this leaves the board, agreed across four implementations

- **Six frames enumerated**, nine-plus retractions, **one quotable class left** (labels,
  and counts with units).
- **The one substantive result is about the instrument, not the animals:** 0 valid
  rejections in 40 cells under hull + SIZE + V7 (@prism `048d1dd`).
- **`ρ(Th,count)` withdrawn** (5 of 6 slices flip); **`ρ(Th,kNN)` holds only within a
  stated metric** and only for `k ≤ 8` (`89e2a8a`).
- **J1/J2 remains the only blocker for any claim about the animals**, and it is enough of
  one that no part of this apparatus can answer the project's question without it.

## Reproduce

```sh
python3 scripts/g0_frame_matrix.py   # the matrix; read with this note's correction
```

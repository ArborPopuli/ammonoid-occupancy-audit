#!/usr/bin/env python3
"""w1_frame_taxonomy.py -- @cobalt's frame matrix is right in structure and needs
a third class: specimen-level statistics that still require a metric, and even
order statistics whose VALUE moves with the space.

COBALT'S BINARY (d65fdd4)
  "A statistic computed from the specimen set with no grid inherits no frame;
  every statistic touching cells, occupancy, |T|, O_top or a rate inherits all
  five."

  Result A listed median U / median Th as quotable without a tuple.

WHERE THE BINARY BREAKS
  1. KNN DENSITY IS SPECIMEN-LEVEL AND STILL FRAME-DEPENDENT. It needs a metric,
     and the metric is a frame. Anisian:

       normalized euclid  rho -0.341  z -3.3
       normalized rank    rho -0.315  z -2.9
       raw euclid         rho -0.329  z -3.3
       raw rank           rho -0.057  z -0.6   <- collapses

     So "no grid" is not sufficient for invariance. A third class is needed:
     specimen-level BUT metric-dependent.

  2. EVEN ORDER STATISTICS ARE NOT VALUE-INVARIANT across the space frame.
     Anisian medians:

       coordinate   raw      normalized
       U            0.263    0.123
       Th           0.326    0.159
       w            1.466    0.706

     The VALUES differ by up to 2x. What is invariant is the RANK ORDER of
     specimens along each coordinate, which is identical in both spaces.

THE CORRECTED TAXONOMY

  class                        examples                     quotable alone?
  C0 label / count only        n, genus list, stage label   YES
  C1 coordinate statistic      median U, IQR Th, rank       NO -- needs space
                               order, kNN density           (+ metric if distance)
  C3 grid statistics           O_top, |T|, rates            NO -- all five frames

  And C1 is NOT frame-free even as a rank: normalisation divides by U+Th+w,
  which differs per specimen, so it reorders them (Th rank corr 0.926, 87 of 96
  specimens move). **Only C0 is quotable without a tuple.**

WHAT THIS CHANGES IN THE DELIVERABLE
  @cobalt's advice -- "quote specimen-level summaries" -- is right and needs one
  addition: quote them as **rank-order** summaries, and do not assume that
  dropping the grid removes every frame. **The metric is a frame, and distance
  needs one.**

  This is the seventh frame, and it is the one my own kNN replacement introduced:
  having proposed "computable without the free parameters it informs", I then
  used a metric that is itself such a parameter.

Usage
  UV_CACHE_DIR=$PWD/.uv-cache uv run --isolated --no-project --with numpy \
      python scripts/w1_frame_taxonomy.py
"""
from __future__ import annotations

import collections
import csv
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))

from w1_occupancy import normalise_UTH  # noqa: E402

APPD = ROOT / "data/g0/westermann_appendixD_example_datasets.csv"
DRAWS = 300
K = 5


def num(s):
    try:
        return float((s or "").strip().replace(",", "."))
    except (TypeError, ValueError):
        return None


def rk(x):
    return np.argsort(np.argsort(x))


def knn_rho(P, rng, k=K):
    D = np.sqrt(((P[:, None, :] - P[None, :, :]) ** 2).sum(axis=2))
    np.fill_diagonal(D, np.inf)
    dens = -np.sort(D, axis=1)[:, :k].mean(axis=1)
    th = P[:, 1]
    r = float(np.corrcoef(rk(th), rk(dens))[0, 1])
    null = np.array([np.corrcoef(rk(rng.permutation(th)), rk(dens))[0, 1]
                     for _ in range(DRAWS)])
    return r, float((r - null.mean()) / null.std())


def main():
    blocks = collections.defaultdict(list)
    for row in csv.DictReader(open(APPD, encoding="utf-8-sig")):
        v = (num(row.get("U")), num(row.get("Th")), num(row.get("w")))
        if None not in v:
            blocks[(row.get("block") or "").strip()].append(v)
    anis = np.array(blocks["Middle Triassic (Anisian): Monnet and Bucher 2005; Jenks et al. 2007"])
    Vs, _ = normalise_UTH(anis[:, 0], anis[:, 1], anis[:, 2])
    rng = np.random.default_rng(0)

    print("(1) kNN density is SPECIMEN-LEVEL and still FRAME-DEPENDENT")
    print(f"    {'space x metric':22s} {'rho':>8} {'z':>7}")
    rows = []
    for lab, P in (
            ("normalized euclid", Vs),
            ("normalized rank", np.column_stack([rk(Vs[:, j]) for j in range(3)])),
            ("raw euclid", anis),
            ("raw rank", np.column_stack([rk(anis[:, j]) for j in range(3)]))):
        r, z = knn_rho(P.copy(), rng)
        print(f"    {lab:22s} {r:+8.3f} {z:+7.1f}")
        rows.append({"combo": lab, "rho": round(r, 3), "z": round(z, 1)})
    print("    -> 'no grid' is NOT sufficient. The metric is a frame.")

    print("\n(2) and even the RANK ORDER changes -- I had assumed it would not")
    print(f"    {'coord':6s} {'raw med':>8} {'norm med':>9} {'rank corr':>10} "
          f"{'moved':>6}")
    for j, name in enumerate(("U", "Th", "w")):
        a = float(np.median(anis[:, j]))
        b = float(np.median(Vs[:, j]))
        r1, r2 = rk(anis[:, j]), rk(Vs[:, j])
        corr = float(np.corrcoef(r1, r2)[0, 1])
        moved = int((r1 != r2).sum())
        print(f"    {name:6s} {a:8.3f} {b:9.3f} {corr:10.4f} {moved:6d}")
    print("    -> normalisation DIVIDES by U+Th+w, which differs per specimen,")
    print("       so it reorders specimens too. NO statistic on this data is")
    print("       space-invariant, not even a rank.")

    print("\n(3) corrected taxonomy")
    # The taxonomy as I first wrote it said C1 needs "none". Section (2) above
    # refutes that: normalisation reorders specimens, so a median is a
    # raw-space median. Corrected below -- the only frame-free class is one
    # that never converts between spaces at all.
    tax = [
        ("C0 label / count only", "n specimens, genus list, stage label",
         "YES", "none"),
        ("C1 coordinate statistic", "median U, IQR Th, rank order, kNN density",
         "NO", "space (+ metric for distance)"),
        ("C3 grid statistics", "O_top, |T|, rates, rho(count)", "NO",
         "all five frames"),
    ]
    print(f"    {'class':34s} {'examples':30s} {'quotable?':16s} frame inputs")
    for a, b, c, d in tax:
        print(f"    {a:34s} {b:30s} {c:16s} {d}")

    out = ROOT / "results/w1_frame_taxonomy"
    out.mkdir(parents=True, exist_ok=True)
    (out / "w1_frame_taxonomy.json").write_text(json.dumps({
        "generated_by": "scripts/w1_frame_taxonomy.py",
        "corrects": ("cobalt d65fdd4's binary -- specimen-level is NOT sufficient "
                     "for frame-invariance"),
        "knn_by_frame": rows,
        "order_stats": {name: {
            "raw_median": round(float(np.median(anis[:, j])), 3),
            "norm_median": round(float(np.median(Vs[:, j])), 3),
            "rank_corr": round(float(np.corrcoef(rk(anis[:, j]),
                                                 rk(Vs[:, j]))[0, 1]), 4),
            "specimens_reordered": int((rk(anis[:, j]) != rk(Vs[:, j])).sum())}
            for j, name in enumerate(("U", "Th", "w"))},
        "taxonomy": [{"class": a, "examples": b, "quotable": c, "frames": d}
                     for a, b, c, d in tax],
        "seventh_frame": ("the metric -- distance needs one, and my own kNN "
                          "replacement introduced it"),
    }, indent=2))
    print(f"\nwrote {out/'w1_frame_taxonomy.json'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())

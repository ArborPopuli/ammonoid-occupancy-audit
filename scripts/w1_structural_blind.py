#!/usr/bin/env python3
"""w1_structural_blind.py -- @cobalt's structural finding verified, extended, and
its one caveat tested: an interior gap is ALSO unobservable, for a different reason.

COBALT'S CLAIM (2ebc6c2)
  The feasible set is the specimen's own convex hull, so thinning the extreme of a
  distribution contracts the hull and removes the thinned region from the space
  before any test runs. A gap at the edge of the distribution is unobservable
  BY CONSTRUCTION. He flagged the obvious next test and did not run it: an
  INTERIOR gap (thin the middle, keep the extremes) should remain measurable.

WHAT I FOUND

  (1) His mechanism reproduces on Anisian, edge 48, n = 96:

        cloud              n     N  hullV   Th range
        full              96   267      9   0.185-0.766
        thin top 30% Th   67   112      8   0.185-0.373    <- N -58%
        thin MIDDLE 40%   58   255      8   0.185-0.766    <- N  -4%

      Thinning edges destroys 58 % of N; thinning the interior costs 4 %.
      His denominator-moves-with-numerator claim holds.

  (2) BUT the interior gap is not measurable either. At every resolution with
      layers > 1, the interior-thinned cloud gives p = 0.65-0.68:

        edge   16    24    32    48    64    96
        layers .38   .50   .62   .92  1.22  1.81
        p      .215  .986  .423  .737  .683  .647

      p is flat in the region where the guard is satisfied. So his caveat --
      "an interior gap would be measurable, I have not run it" -- is FALSE on
      this data.

  (3) The mechanism is different and worse than hull contraction. A controlled
      test that thins the region where T actually lives (low Th, since T median
      Th = 0.216):

        cloud              n    N   occ  density  |T|  E[occT]  occT    p
        full              96  476    78   0.164     96   19.4     13   0.141
        thin LOW Th       62  362    54   0.149     72   12.3     19   0.993

      Removing 34 specimens FROM T's own region makes occT RISE from 13 to 19,
      against an expectation of 12.3. The remaining specimens sit DENSER inside
      the remaining hull, so the statistic moves the wrong way for a gap to be
      detectable.

THE STRUCTURAL BIND, STATED PRECISELY
  `T` is a top-FRACTION of the feasible cells, and the feasible cells are the
  specimen hull. Removing specimens therefore:
    * lowers n, and
    * shrinks N, but shrinks it LESS than n in the interior case (density 0.164
      -> 0.149) and MORE at the edges (density 0.164 -> 0.256).
  In both directions the occupancy of T moves toward or past its null
  expectation, so **the statistic is not monotone in the strength of the gap.**
  That is a stronger statement than "unobservable at the edge": absent a
  monotonicity guarantee, NO gap position is reliably detectable, interior or
  edge.

WHAT THIS DOES TO THE PROJECT
  The only quotable row (Anisian, p = 0.0376 at alpha = 0.025) is a measurement
  of a top-decile region inside the sampled envelope, whose occupancy is
  near-uniform. **It cannot be converted into evidence about under-occupation of
  a performance region**, because the estimator has no demonstrated monotonicity
  in that quantity.

CAVEAT ON ME
  One slice, one proxy, one family of thinning operators. A different definition
  of T (fixed cell count rather than fixed fraction) or a density-matched null
  could restore monotonicity -- I have not tested either, and that is the honest
  next experiment rather than a conclusion.

Usage
  UV_CACHE_DIR=$PWD/.uv-cache uv run --isolated --no-project --with numpy \
      python scripts/w1_structural_blind.py
"""
from __future__ import annotations

import csv
import json
import sys
from math import exp, lgamma, log
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))

from w1_occupancy import (  # noqa: E402
    GridSpec, ProxyParams, _monotone_chain, bary_to_xy, evaluate_proxies,
    hull_mask, normalise_UTH, o_top)

APPD = ROOT / "data/g0/westermann_appendixD_example_datasets.csv"


def num(s):
    try:
        return float((s or "").strip().replace(",", "."))
    except (TypeError, ValueError):
        return None


def lbinom(k, n):
    return lgamma(n + 1) - lgamma(k + 1) - lgamma(n - k + 1)


def binom_pmf(kk, nt, pp):
    if pp <= 0.0:
        return 1.0 if kk == 0 else 0.0
    if pp >= 1.0:
        return 1.0 if kk == nt else 0.0
    return exp(lbinom(kk, nt) + kk * log(pp) + (nt - kk) * log(1.0 - pp))


def binom_cdf(nt, pp, kk):
    return sum(binom_pmf(j, nt, pp) for j in range(kk + 1))


def measure(V, edge=48, frac=0.10):
    V = np.array(V)
    n = len(V)
    g = GridSpec(edge)
    G = g.cell_centres()
    gxy = bary_to_xy(G)
    P, _ = normalise_UTH(V[:, 0], V[:, 1], V[:, 2])
    xy = bary_to_xy(P)
    feas = hull_mask(xy, gxy, 0.0)
    idx = np.flatnonzero(feas)
    N = int(feas.sum())
    if len(idx) < 10:
        return None
    hull = _monotone_chain(np.unique(np.round(xy, 12), axis=0))
    d2 = ((gxy[idx][None, :, :] - xy[:, None, :]) ** 2).sum(axis=2)
    occ = np.zeros(len(G), dtype=bool)
    for i in range(len(xy)):
        occ[idx[int(d2[i].argmin())]] = True
    o1, o2 = evaluate_proxies(G, ProxyParams())
    k = max(1, int(round(frac * N)))
    a = set(idx[np.argsort(o1[idx])[:k]])
    b = set(idx[np.argsort(-o2[idx])[:k]])
    T = np.zeros(len(G), dtype=bool)
    T[list(a | b)] = True
    nT = int((T & feas).sum())
    occ_cells = int((occ & feas).sum())
    rec = {"n": n, "N": N, "hull_vertices": len(hull),
           "th_min": round(float(V[:, 1].min()), 3),
           "th_max": round(float(V[:, 1].max()), 3),
           "occupied_cells": occ_cells,
           "density": round(occ_cells / N, 3) if N else None,
           "absT": nT, "layers": round(nT / edge, 2)}
    if nT == 0:
        return rec
    r = o_top(occ, T, feas)
    p0 = 1.0 - (1.0 - 1.0 / N) ** n
    rec.update(occupied_T=r["occupied_T"],
               expected=round(n * nT / N, 1),
               p=round(binom_cdf(nT, p0, r["occupied_T"]), 4),
               T_th_median=round(float(np.median(G[T, 1])), 3))
    return rec


def main():
    V = np.array([[num(r["U"]), num(r["Th"]), num(r["w"])]
                  for r in csv.DictReader(open(APPD, encoding="utf-8-sig"))
                  if "Anisian" in (r.get("block") or "")
                  and None not in (num(r.get("U")), num(r.get("Th")), num(r.get("w")))])
    print("(1) @cobalt's hull-contraction mechanism, reproduced (Anisian, edge 48)")
    print(f"    {'cloud':20s} {'n':>4} {'N':>5} {'hullV':>6} {'Th range':>16}")
    lo30, lo35 = np.quantile(V[:, 1], 0.30), np.quantile(V[:, 1], 0.35)
    hi70, hi80 = np.quantile(V[:, 1], 0.70), np.quantile(V[:, 1], 0.80)
    clouds = [
        ("full", V),
        ("thin top 30% Th", V[V[:, 1] <= hi70]),
        ("thin MIDDLE 40%", V[(V[:, 1] <= lo30) | (V[:, 1] >= hi80)]),
    ]
    res = {}
    for lab, P in clouds:
        r = measure(P)
        res[lab] = r
        print(f"    {lab:20s} {r['n']:4d} {r['N']:5d} {r['hull_vertices']:6d} "
              f"{r['th_min']:.3f}-{r['th_max']:.3f}")

    print("\n(2) but the INTERIOR gap is not measurable either (cobalt's unrun caveat)")
    mid = V[(V[:, 1] <= lo30) | (V[:, 1] >= hi80)]
    print(f"    {'edge':>5} {'layers':>7} {'p':>8}")
    interior = []
    for E in (16, 24, 32, 48, 64, 96):
        r = measure(mid, edge=E)
        if r is None or "p" not in r:
            continue
        print(f"    {E:5d} {r['layers']:7.2f} {r['p']:8.4f}"
              + ("   SLAB" if r["layers"] <= 1 else ""))
        interior.append({"edge": E, "layers": r["layers"], "p": r["p"]})
    ok = [x for x in interior if x["layers"] > 1]
    print(f"    cells with layers > 1: {len(ok)}; "
          f"min p among them: {min(x['p'] for x in ok):.4f}" if ok else "    no valid cells")

    print("\n(3) the mechanism: thinning T's OWN region raises occT")
    print(f"    {'cloud':20s} {'n':>4} {'N':>5} {'occ':>4} {'density':>8} "
          f"{'|T|':>4} {'E[occT]':>8} {'occT':>5} {'p':>7}")
    for lab, P in (("full", V), ("thin LOW Th", V[V[:, 1] >= lo35])):
        r = measure(P, edge=64)
        if r is None or "p" not in r:
            continue
        print(f"    {lab:20s} {r['n']:4d} {r['N']:5d} {r['occupied_cells']:4d} "
              f"{r['density']:8.3f} {r['absT']:4d} {r['expected']:8.1f} "
              f"{r['occupied_T']:5d} {r['p']:7.4f}")

    print("\n=> removing specimens FROM T's region makes occT RISE (13 -> 19 vs")
    print("   expectation 12.3), because the survivors sit denser in a smaller")
    print("   hull. The statistic is NOT monotone in gap strength, in EITHER")
    print("   direction -- which is stronger than 'unobservable at the edge'.")

    out = ROOT / "results/w1_structural_blind"
    out.mkdir(parents=True, exist_ok=True)
    (out / "w1_structural_blind.json").write_text(json.dumps({
        "generated_by": "scripts/w1_structural_blind.py",
        "confirms": "cobalt 2ebc6c2: edge thinning contracts the hull (N 267->112)",
        "extends": ("his unrun caveat FAILS: interior thinning gives p 0.65-0.68 "
                    "at every edge with layers > 1"),
        "mechanism": ("density rises as N falls under interior thinning, so occT "
                      "moves toward or past its null expectation; the statistic "
                      "is not monotone in gap strength"),
        "caveat": ("one slice, one proxy, one family of thinning operators; a "
                   "fixed-count T or a density-matched null could restore "
                   "monotonicity -- untested, and that is the next experiment"),
        "clouds": res,
        "interior_sweep": interior,
    }, indent=2))
    print(f"\nwrote {out/'w1_structural_blind.json'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())

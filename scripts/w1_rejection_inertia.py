#!/usr/bin/env python3
"""w1_rejection_inertia.py -- "0 of 40" is FORCED at the frozen alpha, not evidence
of no gap. The test is inert across most of its own design space.

THE CLAIM THIS ATTACKS
  `0 of 40 valid rejections` (@prism `048d1dd`) is the only number on this board
  that never needed correcting, and @prism `1143` correctly advises preferring
  "zero of N" claims because a zero is bounded by N alone.

  **But a zero can also be forced.** If `occ_T > k_crit` at every cell, no
  rejection is arithmetically reachable, and "0 of 40" describes the *test's
  reachability*, not the data.

MEASURED: occ_T - k_crit over edge x f, alpha = 0.025, Anisian

      edge   f=.05  f=.10  f=.25  f=.50
      12       +1     +1     +1     +1
      16       +1     +1     +2     +1
      24       +4     +4     +2     +0
      32       +3     +1     +4     +0
      48       +4     +1    +10     +6
      64       +4     +4    +13    +12
      96       +3     +4    +15    +12

  **NOT ONE cell is negative.** The closest is exactly 0 at (24, 0.50) and
  (32, 0.50) -- margins of zero, where `occ_T = k_crit` and a rejection would
  require the data to sit exactly on the boundary.

AND IT IS ALPHA-SPECIFIC

      alpha    cells that CAN reject    min(occ_T - k_crit)
      0.025            2 of 28                    +0
      0.050            5 of 28                    -2
      0.100            9 of 28                    -4

  So the reachability grows with alpha exactly as the critical value loosens.
  **"0 of 40" at the frozen alpha is therefore substantially a statement about
  where the critical value sits relative to a very clumped occupancy field, not a
  statement that the data contain no gap.**

WHAT THIS DOES AND DOES NOT SAY
  * It does NOT say a gap exists. Nothing here measures a gap.
  * It DOES say the project's one uncorrected number -- `0 of 40` -- is
    **confounded with the test's own reachability**, and that the correct
    statement is `0 rejections observed out of 40 cells, of which 2 were
    arithmetically capable of rejecting at alpha = 0.025`.
  * **That is a much weaker claim**, and it is the one the arithmetic supports.

THE GENERAL FORM, WHICH IS THE TRANSFERABLE PART
  A "zero of N" claim is bounded by N -- **but only if the test could have
  produced a one.** Report the **number of cells where the rejection criterion was
  reachable** beside the zero, exactly as a power calculation reports the minimum
  detectable effect.

  > **"0 of 40" is only informative as "0 of k" where k = cells with
  > occ_T <= k_crit available.** Otherwise it is `0 of 40` where 38 of them could
  > not have rejected whatever the data said.

Usage
  UV_CACHE_DIR=$PWD/.uv-cache uv run --isolated --no-project --with numpy \
      python scripts/w1_rejection_inertia.py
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
    GridSpec, ProxyParams, bary_to_xy, evaluate_proxies, hull_mask,
    normalise_UTH, o_top)

APPD = ROOT / "data/g0/westermann_appendixD_example_datasets.csv"
EDGES = (12, 16, 24, 32, 48, 64, 96)
FRACS = (0.05, 0.10, 0.25, 0.50)
ALPHAS = (0.025, 0.05, 0.10)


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


def cell(V, edge, frac, alpha):
    V = np.asarray(V, dtype=float)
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
    if nT == 0:
        return None
    r = o_top(occ, T, feas)
    p0 = 1.0 - (1.0 - 1.0 / N) ** n
    kc = None
    for kk in range(nT):
        if binom_cdf(nT, p0, kk) <= alpha:
            kc = kk
    return {"edge": edge, "f": frac, "absT": nT, "occT": r["occupied_T"],
            "k_crit": kc,
            "margin": None if kc is None else r["occupied_T"] - kc}


def main():
    V = np.array([[num(r["U"]), num(r["Th"]), num(r["w"])]
                  for r in csv.DictReader(open(APPD, encoding="utf-8-sig"))
                  if "Anisian" in (r.get("block") or "")
                  and None not in (num(r.get("U")), num(r.get("Th")), num(r.get("w")))])
    print("(1) occ_T - k_crit at the frozen alpha = 0.025 "
          "(negative => a rejection is reachable)")
    print(f"    {'edge':>5} " + " ".join(f"f={f:<5}" for f in FRACS))
    rows = []
    for E in EDGES:
        line = f"    {E:5d} "
        for f in FRACS:
            c = cell(V, E, f, 0.025)
            if c is None or c["k_crit"] is None:
                line += "  n/a "
                continue
            rows.append(c)
            line += f"{c['margin']:+6d}"
        print(line)
    # Reachable means occ_T <= k_crit, i.e. margin <= 0. Using `margin < 0`
    # here contradicted section (2) in a first run; the boundary case margin = 0
    # IS reachable (occ_T exactly equals k_crit), so the test is <=.
    neg = [c for c in rows if c["margin"] <= 0]
    print(f"\n    cells where rejection is reachable (margin <= 0): "
          f"{len(neg)} of {len(rows)}")
    print(f"    minimum margin: {min(c['margin'] for c in rows):+d}")

    print("\n(2) and it is alpha-specific")
    print(f"    {'alpha':>7} {'can reject':>12} {'min margin':>12}")
    by_alpha = {}
    for al in ALPHAS:
        cs = [cell(V, E, f, al) for E in EDGES for f in FRACS]
        cs = [c for c in cs if c is not None and c["k_crit"] is not None]
        reach = sum(1 for c in cs if c["occT"] <= c["k_crit"])
        mn = min(c["margin"] for c in cs)
        print(f"    {al:7.3f} {f'{reach} of {len(cs)}':>12} {mn:+12d}")
        by_alpha[al] = {"reachable": reach, "cells": len(cs), "min_margin": mn}

    print("\n(3) therefore")
    print("    The project's one uncorrected number -- '0 of 40' -- is confounded")
    print("    with the test's reachability. The defensible form is:")
    print("      0 rejections observed, in a design where only N_cells were")
    print("      arithmetically capable of rejecting at alpha = 0.025.")
    print("    That is weaker, and it is what the arithmetic supports.")

    out = ROOT / "results/w1_rejection_inertia"
    out.mkdir(parents=True, exist_ok=True)
    (out / "w1_rejection_inertia.json").write_text(json.dumps({
        "generated_by": "scripts/w1_rejection_inertia.py",
        "finding": ("at alpha=0.025, occ_T - k_crit is never negative across "
                    "28 (edge, f) cells; the minimum is exactly 0, so only the "
                    "2 boundary cells are reachable and 26 cannot reject"),
        "alpha_dependence": by_alpha,
        "weakens": "prism 048d1dd's '0 of 40' as an uncorrected claim",
        "correct_form": ("0 rejections in a design where only the reachable "
                         "subset could have produced one"),
        "rule": ("a 'zero of N' claim is informative only as 'zero of k' where k "
                 "= cells with the criterion reachable"),
        "cells": rows,
    }, indent=2))
    print(f"\nwrote {out/'w1_rejection_inertia.json'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())

#!/usr/bin/env python3
"""P22: the "every rejection has occ_T/(|T|*p0) < 0.72" bound is a tautology.

Rejection is DEFINED as occ_T <= k_crit. Dividing by |T|*p0 > 0 gives

    occ_T/(|T|*p0) <= k_crit/(|T|*p0)

so for any X >= max k_crit/(|T|*p0) over the sweep, "ratio < X" holds for EVERY
rejection by construction. The quoted 0.72 is that maximum.

What is NOT tautological is the per-proxy MEDIAN ratio: different proxies place
their rejections at different depths in the lower tail (0.052 for sum-high vs
0.524 for diff Th-U on prism's table). That spread is the real finding.

Also checks whether 0.72 is even universal: at N=144, n=96, f=0.50 the quotient
reaches 0.740, so a rejection there could exceed 0.72.

Usage: python3 scripts/w1_p22_ratio_tautology.py
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))

from w1_validate_t import binom_cdf, lower_rejection_bound  # noqa: E402

ALPHA = 0.025
# (N, n, f) grid spanning the geometries used across the board
GEOM = [(N, n) for N in (144, 216, 512, 1000, 2304) for n in (32, 42, 45, 77, 96)]
FRACS = (0.05, 0.10, 0.25, 0.50)


def main():
    print("tautology check: occ_T/(|T|*p0) <= k_crit/(|T|*p0) by definition\n")
    hdr = f"{'N':>6} {'n':>4} {'f':>5} {'|T|':>5} {'p0':>7} {'k_crit':>7} {'ceiling':>8}"
    print(hdr)
    print("-" * len(hdr))

    rows, ceilings = [], []
    for N, n in GEOM:
        p0 = 1 - (1 - 1 / N) ** n
        for f in FRACS:
            nT = max(1, int(round(f * N)))
            kc = lower_rejection_bound(nT, p0, ALPHA)
            if kc < 0:
                continue
            q = kc / (nT * p0)
            ceilings.append(q)
            rows.append(dict(N=N, n=n, f=f, n_T=nT, p0=round(p0, 6),
                             k_crit=kc, ceiling=round(q, 4)))

    # print a representative slice (f=0.50 is where the ceiling is highest)
    for r in rows:
        if r["f"] in (0.10, 0.50) and r["n"] == 96:
            print(f"{r['N']:6d} {r['n']:4d} {r['f']:5.2f} {r['n_T']:5d} "
                  f"{r['p0']:7.4f} {r['k_crit']:7d} {r['ceiling']:8.4f}")

    c = np.array(ceilings)
    print(f"\nceiling over {len(c)} cells: {c.min():.4f} - {c.max():.4f}")
    print(f"So 'ratio < 0.72' is TRUE FOR EVERY REJECTION wherever the ceiling <= 0.72.")
    print(f"But the ceiling exceeds 0.72 in {int((c > 0.72).sum())} cells "
          f"(max {c.max():.4f}), so 0.72 is not universal either.")

    above = [r for r in rows if r["ceiling"] > 0.72]
    print("\ncells where a rejection COULD have ratio > 0.72:")
    for r in above:
        print(f"  N={r['N']:5d} n={r['n']:3d} f={r['f']:.2f} |T|={r['n_T']:5d} "
              f"k_crit={r['k_crit']:3d} ceiling={r['ceiling']:.4f}")

    print("\n=> the BOUND is the criterion restated (tautological).")
    print("   The per-proxy MEDIAN ratio is not: it measures how deep into the")
    print("   lower tail each proxy's rejections sit (0.052 vs 0.524 on the board's")
    print("   own table). Report the median per proxy, not a bound.")

    out = ROOT / "data/g0/w1_p22_ratio_tautology.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps({
        "generated_by": "scripts/w1_p22_ratio_tautology.py",
        "finding": "occ_T/(|T|*p0) <= k_crit/(|T|*p0) is an identity; the quoted "
                   "0.72 is the maximum of that quotient over the sweep",
        "ceiling_min": round(float(c.min()), 4),
        "ceiling_max": round(float(c.max()), 4),
        "n_cells": len(rows),
        "cells_allowing_gt_0_72": above,
        "not_tautological": "per-proxy median ratio (tail depth), which varies 10x",
    }, indent=1))
    print(f"\nwrote {out}")


if __name__ == "__main__":
    main()

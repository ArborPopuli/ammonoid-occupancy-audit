#!/usr/bin/env python3
"""P26: does a NULL cloud reject at ~alpha under the EMPIRICAL null?

Settles the disagreement in P25 section 5. cobalt (7c24e0b) reports a synthetic
NULL cloud rejecting at 6-13x alpha under a proxy his theory calls admissible,
and reads that as evidence the box-face account is incomplete. Xenon argued it is
the SAME p0 mis-specification: a cloud drawn uniformly over the simplex, then
tested on a hull-restricted lattice, has boundary cells under-filled.

The separating measurement: run a NULL cloud many times and measure the REJECTION
RATE under (a) the closed-form p0 and (b) the empirical hull-sampled null.

  (a) closed-form rate >> alpha and (b) empirical rate ~ alpha
      -> the p0 mis-specification fully explains it; box-face account intact
  (a) and (b) both >> alpha
      -> something further is acting, as cobalt suspects

Usage: python3 scripts/w1_p26_null_empirical.py
"""
from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))

from w1_occupancy import (  # noqa: E402
    GridSpec, ProxyParams, bary_to_xy, evaluate_proxies, hull_mask, normalise_UTH,
)
from w1_validate_t import binom_cdf, lower_rejection_bound  # noqa: E402

SRC = ROOT / "data/g0/westermann_appendixD_example_datasets.csv"
ALPHA = 0.025
TRIALS = 300
NULL_DRAWS = 300


def num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def cross(o, a, b):
    return (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])


def hull2(pts):
    pts = sorted(set(map(tuple, pts)))
    if len(pts) <= 2:
        return pts
    lo = []
    for p in pts:
        while len(lo) >= 2 and cross(lo[-2], lo[-1], p) <= 0:
            lo.pop()
        lo.append(p)
    up = []
    for p in reversed(pts):
        while len(up) >= 2 and cross(up[-2], up[-1], p) <= 0:
            up.pop()
        up.append(p)
    return lo[:-1] + up[:-1]


def inside(pt, h):
    if len(h) < 3:
        return False
    for i in range(len(h)):
        if cross(h[i], h[(i + 1) % len(h)], pt) < -1e-12:
            return False
    return True


def sample_in_hull(h, lo, hi, rng, n):
    out = []
    while len(out) < n:
        cand = rng.uniform(lo, hi, size=(n - len(out), 2))
        for p in cand:
            if inside(tuple(p), h):
                out.append(p)
                if len(out) >= n:
                    break
    return np.array(out[:n])


def occupied_of(pts, gxy, idx, N):
    d = ((gxy[idx][None, :, :] - pts[:, None, :]) ** 2).sum(axis=2)
    occ = np.zeros(N, dtype=bool)
    occ[np.unique(d.argmin(axis=1))] = True
    return occ


def main():
    V = []
    for r in csv.DictReader(open(SRC, encoding="utf-8-sig")):
        if "Anisian" not in (r.get("block") or ""):
            continue
        u, t, w = num(r.get("U")), num(r.get("Th")), num(r.get("w"))
        if None in (u, t, w):
            continue
        V.append((u, t, w))
    V = np.array(V)
    P, _ = normalise_UTH(V[:, 0], V[:, 1], V[:, 2])
    xy = bary_to_xy(P)
    h = hull2(list(map(tuple, xy)))
    rng = np.random.default_rng(21)

    print(f"Anisian hull, {TRIALS} NULL trials per cell, alpha={ALPHA}\n")
    hdr = (f"{'edge':>4} {'n':>4} {'N':>5} {'|T|':>4} {'closed p0':>10} "
           f"{'rate(closed)':>13} {'rate(empirical)':>16}")
    print(hdr)
    print("-" * len(hdr))

    rows = []
    for edge in (24, 48):
        g = GridSpec(edge)
        G = g.cell_centres()
        gxy = bary_to_xy(G)
        feas = hull_mask(xy, gxy, 0.0)
        N = int(feas.sum())
        idx = np.flatnonzero(feas)
        lo = gxy[idx].min(axis=0)
        hi = gxy[idx].max(axis=0)

        o1, o2 = evaluate_proxies(G, ProxyParams())
        k = min(len(idx), max(1, int(round(0.10 * N))))
        Tloc = np.unique(np.concatenate([np.argsort(o1[idx])[:k],
                                         np.argsort(-o2[idx])[:k]]))
        nT = len(Tloc)

        for n in (42, 96):
            p0 = 1 - (1 - 1 / N) ** n
            kc = lower_rejection_bound(nT, p0, ALPHA)

            # empirical null: occupancy of T under specimens uniform in the hull
            sims = []
            for _ in range(NULL_DRAWS):
                sp = sample_in_hull(h, lo, hi, rng, n)
                occ = occupied_of(sp, gxy, idx, N)
                sims.append(int(occ[Tloc].sum()))
            sims = np.array(sims)
            q025 = float(np.quantile(sims, 0.025))

            rej_closed = rej_emp = 0
            for _ in range(TRIALS):
                sp = sample_in_hull(h, lo, hi, rng, n)
                occ = occupied_of(sp, gxy, idx, N)
                occT = int(occ[Tloc].sum())
                if kc >= 0 and occT <= kc:
                    rej_closed += 1
                if occT <= q025:
                    rej_emp += 1
            rc, re_ = rej_closed / TRIALS, rej_emp / TRIALS
            rows.append(dict(edge=edge, n=n, N=N, n_T=nT, p0=round(p0, 5),
                             k_crit=kc, empirical_q025=q025,
                             rate_closed=round(rc, 4), rate_empirical=round(re_, 4)))
            print(f"{edge:4d} {n:4d} {N:5d} {nT:4d} {p0:10.4f} "
                  f"{rc:13.4f} {re_:16.4f}")

    print(f"\nalpha = {ALPHA}")
    worst_c = max(r["rate_closed"] for r in rows)
    worst_e = max(r["rate_empirical"] for r in rows)
    print(f"worst closed-form rate = {worst_c:.4f} ({worst_c/ALPHA:.1f}x alpha)")
    print(f"worst empirical  rate = {worst_e:.4f} ({worst_e/ALPHA:.1f}x alpha)")
    print()
    if worst_e <= 4 * ALPHA:
        print("=> the empirical null brings the NULL-cloud rate near alpha.")
        print("   The over-rejection is the p0 mis-specification, not a further")
        print("   defect: the box-face account is intact.")
    else:
        print("=> even the empirical null over-rejects. Something further is")
        print("   acting, consistent with cobalt's reading.")

    out = ROOT / "data/g0/w1_p26_null_empirical.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps({
        "generated_by": "scripts/w1_p26_null_empirical.py",
        "alpha": ALPHA, "trials": TRIALS, "null_draws": NULL_DRAWS,
        "rows": rows,
    }, indent=1))
    print(f"\nwrote {out}")


if __name__ == "__main__":
    main()

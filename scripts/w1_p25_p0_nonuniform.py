#!/usr/bin/env python3
"""P25: p0 = 1-(1-1/N)^n is wrong PER CELL on a hull-restricted lattice.

cobalt 7c24e0b: the closed form assumes every feasible cell is equally
occupiable. A cell whose CENTRE is inside the hull can be mostly outside it, so
its true occupancy is below 1/N -- systematically for boundary cells. T then
selects a biased subset of cells, and the closed-form null is wrong for exactly
those cells.

Measured here:
 [1] sample points uniformly INSIDE the hull polygon, assign to nearest feasible
     cell centre -> per-cell inclusion probabilities. Mean matches 1/N (so the
     closed form is right in aggregate) but individual cells span 0.16x-2.3x.
 [2] the frozen top-decile T is boundary-biased: its cells' mean inclusion is
     0.915x uniform on Anisian edge 48.
 [3] that shifts E[occ_T] by about -1.3 cells against a closed-form 16.3 (~8%).

Usage: python3 scripts/w1_p25_p0_nonuniform.py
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

SRC = ROOT / "data/g0/westermann_appendixD_example_datasets.csv"
FRAC = 0.10
N_SAMPLES = 40000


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


def sample_in_hull(h, lo, hi, rng, want):
    out = []
    while len(out) < want:
        cand = rng.uniform(lo, hi, size=(want, 2))
        for p in cand:
            if inside(tuple(p), h):
                out.append(p)
                if len(out) >= want:
                    break
    return np.array(out[:want])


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
    n = len(V)
    P, _ = normalise_UTH(V[:, 0], V[:, 1], V[:, 2])
    xy = bary_to_xy(P)
    h = hull2(list(map(tuple, xy)))
    rng = np.random.default_rng(11)

    print(f"Anisian n={n}   hull vertices={len(h)}\n")
    print("[1] per-cell occupiability (uniform points inside the hull)\n")
    hdr = (f"    {'edge':>4} {'N':>5} {'1/N':>8} {'emp mean':>9} {'min':>8} "
           f"{'max':>8} {'CV':>6} {'min/uni':>8}")
    print(hdr)
    print("    " + "-" * (len(hdr) - 4))

    rows = []
    for edge in (24, 48, 96):
        g = GridSpec(edge)
        G = g.cell_centres()
        gxy = bary_to_xy(G)
        feas = hull_mask(xy, gxy, 0.0)
        N = int(feas.sum())
        idx = np.flatnonzero(feas)
        lo = gxy[idx].min(axis=0)
        hi = gxy[idx].max(axis=0)
        pts = sample_in_hull(h, lo, hi, rng, N_SAMPLES)
        d2 = ((gxy[idx][None, :, :] - pts[:, None, :]) ** 2).sum(axis=2)
        emp = np.bincount(d2.argmin(axis=1), minlength=N) / len(pts)
        row = dict(edge=edge, N=N, uniform=round(1 / N, 6),
                   emp_mean=round(float(emp.mean()), 6),
                   emp_min=round(float(emp.min()), 6),
                   emp_max=round(float(emp.max()), 6),
                   cv=round(float(emp.std() / emp.mean()), 4),
                   min_over_uniform=round(float(emp.min() / (1 / N)), 3))
        rows.append(row)
        print(f"    {edge:4d} {N:5d} {1/N:8.4f} {emp.mean():9.4f} {emp.min():8.4f} "
              f"{emp.max():8.4f} {emp.std()/emp.mean():6.3f} "
              f"{emp.min()/(1/N):8.2f}")

        if edge == 48:
            o1, o2 = evaluate_proxies(G, ProxyParams())
            k = min(len(idx), max(1, int(round(FRAC * N))))
            T = np.zeros(len(G), dtype=bool)
            T[list(set(idx[np.argsort(o1[idx])[:k]])
                   | set(idx[np.argsort(-o2[idx])[:k]]))] = True
            localT = np.array([i for i, c in enumerate(idx) if T[c]])
            nT = len(localT)
            p0 = 1 - (1 - 1 / N) ** n
            exp_closed = nT * p0
            exp_emp = sum(1 - (1 - emp[i]) ** n for i in localT)
            t_row = dict(edge=edge, N=N, n_T=nT,
                         p0_closed=round(p0, 5),
                         T_inclusion_mean=round(float(emp[localT].mean()), 6),
                         uniform=round(1 / N, 6),
                         ratio_T_over_uniform=round(float(emp[localT].mean() / (1 / N)), 3),
                         T_inclusion_min=round(float(emp[localT].min()), 6),
                         T_inclusion_max=round(float(emp[localT].max()), 6),
                         E_occT_closed=round(exp_closed, 3),
                         E_occT_empirical=round(exp_emp, 3),
                         diff=round(exp_emp - exp_closed, 3))

    print("\n[2] is the frozen T a biased subset?  (Anisian, edge 48)")
    print(f"    N={t_row['N']} |T|={t_row['n_T']}")
    print(f"    closed-form p0                = {t_row['p0_closed']:.5f}")
    print(f"    T cells' emp inclusion (mean) = {t_row['T_inclusion_mean']:.5f}")
    print(f"    uniform 1/N                   = {t_row['uniform']:.5f}")
    print(f"    ratio                         = {t_row['ratio_T_over_uniform']:.3f}")
    print(f"    T inclusion range             = {t_row['T_inclusion_min']:.5f} "
          f"- {t_row['T_inclusion_max']:.5f}")

    print("\n[3] effect on the expectation the test compares against")
    print(f"    E[occ_T] closed-form = {t_row['E_occT_closed']:.2f}")
    print(f"    E[occ_T] empirical   = {t_row['E_occT_empirical']:.2f}")
    print(f"    difference           = {t_row['diff']:+.2f} cells")
    print("\n    => the closed form is right on average (mean = 1/N) and wrong")
    print("       per cell; T is boundary-biased, so the null overstates how")
    print("       many T cells should be filled. The fix is cobalt's: simulate")
    print("       the null INSIDE the hull polygon and use empirical per-cell")
    print("       inclusion probabilities.")

    out = ROOT / "data/g0/w1_p25_p0_nonuniform.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps({
        "generated_by": "scripts/w1_p25_p0_nonuniform.py",
        "finding": "p0 uniform is correct in aggregate and wrong per cell; T is "
                   "a boundary-biased subset, shifting E[occ_T] by ~-1.3 cells",
        "per_cell": rows,
        "T_bias": t_row,
        "note": "V4/V6/V7 consume p0 as a supplied constant; the fix changes "
                "what the test is, so it must land with a documented re-run",
    }, indent=1))
    print(f"\nwrote {out}")


if __name__ == "__main__":
    main()

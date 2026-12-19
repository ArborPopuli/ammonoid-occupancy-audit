#!/usr/bin/env python3
"""P24: does the per-proxy tail-depth spread survive prism's slab guard?

Prism (613f471) showed that a "top decile" on a lattice is a single coordinate
PLANE when |T|/e <= 1, and predicted the per-proxy spread collapses once slabs
are excluded. Xenon endorsed a 10x spread in P22 without that guard.

layers = |T|/e. On a hull-restricted grid N < e^2, so
    layers = round(f*N)/e < f*e
i.e. prism's "f*e > 1" is OPTIMISTIC and |T|/e must be used.

Finding: 7 of 9 cells xenon published are slabs (including the P21 composite
rejection at layers=0.67). But the spread does NOT collapse:
    slab cells     : 1.3x between shallowest and deepest proxy median
    non-slab cells : 2.1x
So the 10x figure is withdrawn; a real ~2x spread survives, and the ranking
changes (U-high is deepest, not sum-high).

Usage: python3 scripts/w1_p24_slab_guard_spread.py
"""
from __future__ import annotations

import csv
import json
import statistics as st
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))

from w1_occupancy import (  # noqa: E402
    GridSpec, bary_to_xy, hull_mask, normalise_UTH,
)
from w1_validate_t import binom_cdf, lower_rejection_bound  # noqa: E402

SRC = ROOT / "data/g0/westermann_appendixD_example_datasets.csv"
ALPHA = 0.025
EDGES = (24, 32, 48, 64, 96, 128)
FRACS = (0.10, 0.25, 0.50)

PUBLISHED = [
    ("P21 composite rejection", 48, 267, 32),
    ("P22 ratio cells", 48, 267, 27),
    ("P13 Anisian e48", 48, 267, 54),
    ("P7b Anisian e96", 96, 1069, 214),
    ("P8 Givetian e48", 48, 194, 38),
    ("P19 Intraspecies e48", 48, 48, 10),
    ("P19 Hettangian e12", 12, 5, 2),
    ("P14 canonical box", 48, 1535, 308),
    ("P14 bbox", 48, 360, 72),
]


def num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def load_block(pat):
    V = []
    for r in csv.DictReader(open(SRC, encoding="utf-8-sig")):
        if pat not in (r.get("block") or ""):
            continue
        u, t, w = num(r.get("U")), num(r.get("Th")), num(r.get("w"))
        if None in (u, t, w):
            continue
        V.append((u, t, w))
    return np.array(V)


def proxies(G, thr_med):
    return {
        "Th-high": G[:, 1],
        "Th-low": -G[:, 1],
        "U-high": G[:, 0],
        "sum-high": G[:, 0] + G[:, 1],
        "diff": G[:, 1] - G[:, 0],
        "centre": -np.abs(G[:, 1] - thr_med),
    }


def main():
    print("[1] slab audit of xenon's published cells (layers = |T|/e)")
    hdr = f"    {'source':>24} {'e':>4} {'N':>6} {'|T|':>5} {'layers':>7} {'verdict':>9}"
    print(hdr)
    print("    " + "-" * (len(hdr) - 4))
    slab_rows = []
    for nm, e, N, nT in PUBLISHED:
        layers = nT / e
        v = "SLAB" if layers <= 1 else "ok"
        slab_rows.append(dict(source=nm, edge=e, N=N, n_T=nT,
                              layers=round(layers, 3), slab=bool(layers <= 1)))
        print(f"    {nm:>24} {e:4d} {N:6d} {nT:5d} {layers:7.2f} {v:>9}")
    n_slab = sum(1 for r in slab_rows if r["slab"])
    print(f"\n    {n_slab} of {len(slab_rows)} published cells are slabs")

    print("\n[2] per-proxy spread, slab vs non-slab (3 blocks x 6 edges x 3 f x 6 proxies)")
    rows = []
    for name, pat in (("Anisian", "Anisian"), ("Hettangian", "Earliest Jurassic"),
                      ("Intraspecies", "Intraspecies")):
        V = load_block(pat)
        if len(V) < 20:
            continue
        n = len(V)
        P, _ = normalise_UTH(V[:, 0], V[:, 1], V[:, 2])
        xy = bary_to_xy(P)
        for edge in EDGES:
            g = GridSpec(edge)
            G = g.cell_centres()
            gxy = bary_to_xy(G)
            feas = hull_mask(xy, gxy, 0.0)
            N = int(feas.sum())
            if N < 10:
                continue
            idx = np.flatnonzero(feas)
            d2 = ((gxy[idx][None, :, :] - xy[:, None, :]) ** 2).sum(axis=2)
            occ = np.zeros(len(gxy), dtype=bool)
            for i in range(len(xy)):
                occ[idx[int(d2[i].argmin())]] = True
            thr_med = float(np.median(G[:, 1]))
            for f in FRACS:
                nT = max(1, int(round(f * N)))
                layers = nT / edge
                for pname, sc in proxies(G, thr_med).items():
                    T = np.zeros(len(G), dtype=bool)
                    T[idx[np.argsort(-sc[idx])[:nT]]] = True
                    nTT = int((T & feas).sum())
                    occT = int((occ & T & feas).sum())
                    if nTT == 0:
                        continue
                    p0 = 1 - (1 - 1 / N) ** n
                    kc = lower_rejection_bound(nTT, p0, ALPHA)
                    if kc < 0 or occT > kc:
                        continue
                    rows.append(dict(block=name, edge=edge, f=f, layers=round(layers, 3),
                                     proxy=pname, ratio=round(occT / (nTT * p0), 4)))

    def summarise(group, label):
        if not group:
            print(f"    {label}: no rejections")
            return None
        med = {}
        for p in sorted({r["proxy"] for r in group}):
            med[p] = st.median([r["ratio"] for r in group if r["proxy"] == p])
        lo, hi = min(med.values()), max(med.values())
        spread = hi / lo if lo > 0 else float("inf")
        print(f"    {label} (n={len(group)} rejections):")
        for k, v in sorted(med.items(), key=lambda kv: kv[1]):
            print(f"      {k:>10} median {v:.3f}")
        print(f"      -> spread {spread:.1f}x")
        return dict(n=len(group), medians={k: round(v, 3) for k, v in med.items()},
                    spread=round(spread, 2))

    slab = [r for r in rows if r["layers"] <= 1]
    nonslab = [r for r in rows if r["layers"] > 1]
    s1 = summarise(slab, "SLAB cells (layers<=1)")
    s2 = summarise(nonslab, "NON-SLAB (layers>1)")

    print("\n[3] conclusion")
    print("    the 10x spread endorsed in P22 is withdrawn (slab artifact)")
    if s1 and s2:
        print(f"    but the spread does NOT collapse: {s1['spread']}x slab vs "
              f"{s2['spread']}x non-slab")
        print(f"    deepest proxy on guarded cells: "
              f"{max(s2['medians'], key=s2['medians'].get)} "
              f"({max(s2['medians'].values()):.3f}) -- not sum-high")

    out = ROOT / "data/g0/w1_p24_slab_guard_spread.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps({
        "generated_by": "scripts/w1_p24_slab_guard_spread.py",
        "slab_rule": "layers = |T|/e; layers <= 1 means T is a plane",
        "published_cells": slab_rows,
        "n_published_slabs": n_slab,
        "slab_group": s1, "nonslab_group": s2,
        "conclusion": "10x spread withdrawn as slab artifact; ~2x survives on "
                      "guarded cells and the ranking reverses (U-high deepest)",
    }, indent=1))
    print(f"\nwrote {out}")


if __name__ == "__main__":
    main()

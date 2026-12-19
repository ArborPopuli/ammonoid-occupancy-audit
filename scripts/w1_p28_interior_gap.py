#!/usr/bin/env python3
"""P28: EDGE gap vs INTERIOR gap, everything in ONE coordinate system.

cobalt 2ebc6c2: with the feasible set = the specimen hull, thinning the high-Th half
removes the topmost points, the hull contracts, N falls with the numerator, and the
gap is unobservable by construction. He named the untested case: thin the MIDDLE,
keep the extremes.

Three earlier attempts at this script failed, each from a coordinate mismatch:
  1. edge 24, n=300 -> N~300 cells, every cell filled, O_top pinned at 0.966.
  2. edge 64, gap at 0.3<Th<0.6 but T was the high-(U+Th) corner -> no intersection.
  3. T selected by a predicate on PROJECTED xy (66% of cells, not a decile) while
     the gap was defined on RAW (U,Th) -> two spaces, so the gap never touched T.

This version keeps ONE space: barycentric simplex coordinates p=(p0,p1,p2), which
is what GridSpec produces. Both T and the gap are defined on p1 (the Th component):
  T        = the cells whose p1 lies in a band
  the gap  = thinning the specimens whose p1 lies in the SAME band
so the gap is guaranteed to land inside T, and "edge" vs "interior" differ only in
which band is chosen:
  edge     = the top band (thinning removes the extreme points -> hull contracts)
  interior = a middle band (extremes preserved -> hull intact)

Usage: python3 scripts/w1_p28_interior_gap.py
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))

from w1_occupancy import GridSpec, bary_to_xy, hull_mask  # noqa: E402
from w1_validate_t import binom_cdf, lower_rejection_bound  # noqa: E402

ALPHA = 0.025
EDGE = 64          # N ~ 0.116 * e^2 ~ 475, so n=150 does not saturate
N_PTS = 150
TRIALS = 200
THIN = 0.9         # keep 10 % of the targeted band
BAND_Q = 0.10      # T is the top decile of cells by p1, or a middle decile
INTERIOR_LO, INTERIOR_HI = 0.45, 0.55   # quantile band for the interior case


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


def simplex_uniform(rng, n):
    """Uniform on the 2-simplex via exponential spacings."""
    e = rng.exponential(1.0, size=(n, 3))
    return e / e.sum(axis=1, keepdims=True)


def band_mask(p1, mode):
    """Which specimens/cells belong to the targeted p1 band."""
    if mode == "edge":
        thr = np.quantile(p1, 1 - BAND_Q)
        return p1 >= thr
    lo = np.quantile(p1, INTERIOR_LO)
    hi = np.quantile(p1, INTERIOR_HI)
    return (p1 >= lo) & (p1 <= hi)


def make_cloud(rng, n, mode, with_gap):
    P = simplex_uniform(rng, n)
    if not with_gap:
        return P
    m = band_mask(P[:, 1], mode)
    keep = ~m | (rng.random(n) > THIN)
    P = P[keep]
    # top up so n stays comparable
    extra = simplex_uniform(rng, max(0, n - len(P)))
    return np.vstack([P, extra])[:n] if len(P) < n else P


def test(rng, P, mode):
    xy = bary_to_xy(P)
    h = hull2(list(map(tuple, xy)))
    g = GridSpec(EDGE)
    G = g.cell_centres()
    gxy = bary_to_xy(G)
    feas = hull_mask(xy, gxy, 0.0)
    N = int(feas.sum())
    if N < 50:
        return None
    idx = np.flatnonzero(feas)
    d2 = ((gxy[idx][None, :, :] - xy[:, None, :]) ** 2).sum(axis=2)
    occ = np.zeros(len(gxy), dtype=bool)
    occ[idx[np.unique(d2.argmin(axis=1))]] = True

    # T: the cells in the targeted p1 band, capped at a decile of the feasible set
    p1 = G[:, 1]
    sel = band_mask(p1[feas], mode)
    cand = idx[sel]
    k = max(1, int(round(BAND_Q * N)))
    if len(cand) > k:                       # take the most extreme within the band
        order = np.argsort(-p1[cand]) if mode == "edge" else np.argsort(
            np.abs(p1[cand] - 0.5))
        cand = cand[order[:k]]
    nT = len(cand)
    if nT < 5:
        return None
    occT = int(occ[cand].sum())
    p0 = 1 - (1 - 1 / N) ** len(P)
    kc = lower_rejection_bound(nT, p0, ALPHA)
    p = binom_cdf(occT, nT, p0)
    return dict(N=N, hull_vertices=len(h), n_T=nT, occ_T=occT,
                expected=round(nT * p0, 1), o_top=round(occT / nT, 4),
                k_crit=kc, p_value=float(f"{p:.4g}"),
                rejects=bool(kc >= 0 and occT <= kc))


def main():
    rng = np.random.default_rng(53)
    print(f"n={N_PTS}, edge={EDGE}, {TRIALS} trials, gap keeps "
          f"{int((1-THIN)*100)}% of the targeted band")
    print("single coordinate system: barycentric p1 = Th for both T and the gap\n")
    hdr = (f"{'regime':>9} {'gap':>5} {'N':>4} {'hv':>3} {'|T|':>4} {'occT':>5} "
           f"{'exp':>5} {'O_top':>6} {'rej':>4} {'rate':>6}")
    print(hdr)
    print("-" * len(hdr))

    rows = []
    for mode in ("edge", "interior"):
        for with_gap in (False, True):
            store = []
            for _ in range(TRIALS):
                P = make_cloud(rng, N_PTS, mode, with_gap)
                r = test(rng, P, mode)
                if r:
                    store.append(r)
            if not store:
                print(f"{mode:>9} {str(with_gap):>5}   (no valid grids)")
                continue
            rate = sum(1 for r in store if r["rejects"]) / len(store)
            row = dict(regime=mode, gap=with_gap, trials=len(store),
                       N=int(np.median([r["N"] for r in store])),
                       hull_vertices=int(np.median([r["hull_vertices"] for r in store])),
                       n_T=int(np.median([r["n_T"] for r in store])),
                       occ_T=int(np.median([r["occ_T"] for r in store])),
                       expected=float(np.median([r["expected"] for r in store])),
                       o_top=round(float(np.median([r["o_top"] for r in store])), 4),
                       reject_rate=round(rate, 4))
            rows.append(row)
            print(f"{mode:>9} {str(with_gap):>5} {row['N']:4d} "
                  f"{row['hull_vertices']:3d} {row['n_T']:4d} {row['occ_T']:5d} "
                  f"{row['expected']:5.1f} {row['o_top']:6.3f} "
                  f"{sum(1 for r in store if r['rejects']):4d} {rate:6.3f}")

    print("\nwhat separates the two claims:")
    print("  EDGE gap: mechanism = hull contraction, so N and the hull vertex count")
    print("            should FALL when the gap is injected.")
    print("  INTERIOR: extremes preserved, so N and hull vertices should be UNCHANGED")
    print("            and any occupancy shift is a genuine signal.")

    out = ROOT / "data/g0/w1_p28_interior_gap.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps({
        "generated_by": "scripts/w1_p28_interior_gap.py",
        "alpha": ALPHA, "trials": TRIALS, "n_pts": N_PTS, "edge": EDGE,
        "thin": THIN, "rows": rows,
        "supersedes": "three earlier attempts that failed on coordinate mismatches "
                      "(saturation; gap missing T; T and gap in different spaces)",
    }, indent=1))
    print(f"\nwrote {out}")


if __name__ == "__main__":
    main()

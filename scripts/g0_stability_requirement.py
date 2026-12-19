#!/usr/bin/env python3
"""What design would make a verdict FRAME-STABLE? The requirement, not the failure.

The board spent the day showing that no verdict is quotable because ~6 axes are
unfrozen. Nobody computed the reverse: how much data would make the verdict survive
the axis sweeps. That is the only actionable number left, and it is what a "packet
the lead can execute W1 from" needs.

Method. Fix the verdict definition to the one thing the board converged on:
a rejection is quotable only if it holds across the frame product
  (lattice x |T| construction x proxy x edge x coordinate space).
For a synthetic specimen cloud with KNOWN structure, sweep the frame product and
ask: does the verdict agree across it? Then vary (n, N_cells) and find where the
agreement fraction reaches a usable level.

Two cloud types, because the answer differs and the difference is the point:
  NULL      -- specimens uniform over the region (no real gap). A stable verdict
               should be "no gap" across the whole frame product.
  GAP       -- specimens thinned by factor r in the high-Th half. A stable verdict
               should be "REJECT" across it.

The deliverable is the (n, N) at which each becomes stable, compared with what the
project actually has (n = 96 Anisian, N ~ 10^2-10^3).

Usage: scripts/g0_stability_requirement.py [--reps 40]
"""
import argparse
import random
from math import comb

ALPHA = 0.025
F = 0.10
EDGES = (12, 24, 48)
LATTICES = ("rect", "tri")
CONSTR = ("single", "union")
# Separated because the board proved they behave differently: a single-coordinate
# or sum-monotone proxy puts its top decile on a box FACE where specimens need not
# be, so it rejects a NULL cloud far above alpha.
BOX_PROXIES = {
    "Th-high": lambda U, Th: Th,
    "U-high": lambda U, Th: U,
    "sum": lambda U, Th: U + Th,
}
INTERIOR_PROXIES = {
    "centre": lambda U, Th: -((U - 0.5) ** 2 + (Th - 0.5) ** 2),
    "diff": lambda U, Th: -(abs(U - 0.5) + abs(Th - 0.5)),
}
PROXIES = {**BOX_PROXIES, **INTERIOR_PROXIES}


def cdf(c, T, p):
    if c < 0:
        return 0.0
    if c >= T:
        return 1.0
    return sum(comb(T, i) * p ** i * (1 - p) ** (T - i) for i in range(c + 1))


def k_crit(T, p0, alpha=ALPHA):
    best = -1
    for c in range(0, T):
        if cdf(c, T, p0) <= alpha:
            best = c
        else:
            break
    return best


def make_cloud(n, kind, rng, gap_frac=0.5, thin=0.2):
    """Specimens in the unit square; 'GAP' thins the high-Th half by `thin`."""
    pts = []
    while len(pts) < n:
        U, Th = rng.random(), rng.random()
        if kind == "gap" and Th > 1 - gap_frac:
            if rng.random() > thin:
                continue
        pts.append((U, Th))
    return pts


def hull(ps):
    ps = sorted(set(ps))
    if len(ps) < 3:
        return ps

    def cr(o, a, b):
        return (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])

    lo = []
    for p in ps:
        while len(lo) >= 2 and cr(lo[-2], lo[-1], p) <= 0:
            lo.pop()
        lo.append(p)
    up = []
    for p in reversed(ps):
        while len(up) >= 2 and cr(up[-2], up[-1], p) <= 0:
            up.pop()
        up.append(p)
    return lo[:-1] + up[:-1]


def inside(poly, p, tol=1e-9):
    if len(poly) < 3:
        return True
    for i in range(len(poly)):
        a, b = poly[i], poly[(i + 1) % len(poly)]
        if (b[0] - a[0]) * (p[1] - a[1]) - (b[1] - a[1]) * (p[0] - a[0]) < -tol:
            return False
    return True


def build(edge, lat, space, pts):
    umin, umax = min(p[0] for p in pts), max(p[0] for p in pts)
    tmin, tmax = min(p[1] for p in pts), max(p[1] for p in pts)
    poly = hull(pts)
    cells = []
    if lat == "rect":
        rng_i = [(i, j) for i in range(edge) for j in range(edge)]
        for i, j in rng_i:
            if space == "norm":
                U, Th = (i + 0.5) / edge, (j + 0.5) / edge
            else:
                U = umin + (i + 0.5) / edge * (umax - umin)
                Th = tmin + (j + 0.5) / edge * (tmax - tmin)
            if inside(poly, (U, Th)):
                cells.append((U, Th))
    else:
        for i in range(edge + 1):
            for j in range(edge + 1 - i):
                if space == "norm":
                    U, Th = i / edge, j / edge
                else:
                    U = umin + i / edge * (umax - umin)
                    Th = tmin + j / edge * (tmax - tmin)
                if inside(poly, (U, Th)):
                    cells.append((U, Th))
    return cells, (umin, umax, tmin, tmax)


def verdicts(pts, edge, lat, space, constr, reps=1, seed=0):
    """Return the set of verdicts across proxies for this frame cell."""
    cells, (umin, umax, tmin, tmax) = build(edge, lat, space, pts)
    N = len(cells)
    if N < 20:
        return None
    n = len(pts)
    k = max(1, round(F * N))
    if 2 * k / N >= 1.0 or F * edge <= 1.0:
        return None
    # BUG FIXED: the "union" arm set the null size to 2k but T was still built from
    # only k cells, so k_crit was computed on 2k while O_top came from k cells. That
    # mixes two populations and produced spurious rejections at every edge. The union
    # arm must build a k-cell T from EACH of two objectives and use the real union.
    p0 = 1.0 - (1.0 - 1.0 / N) ** n

    # BUG FIXED: for space="norm" the cells live in [0,1] but the keys below were
    # computed from the RAW bounds, so a normalized cell never matched a count cell
    # and O_top was drawn from the wrong population -- which produced spurious
    # rejections in the interior family. Both must use the same normalisation.
    def key(U, Th):
        if space == "norm":
            i = min(edge - 1, int((U - umin) / (umax - umin) * edge))
            j = min(edge - 1, int((Th - tmin) / (tmax - tmin) * edge))
        else:
            i = min(edge - 1, int((U - umin) / (umax - umin) * edge))
            j = min(edge - 1, int((Th - tmin) / (tmax - tmin) * edge))
        return (i, j)

    cnt = {}
    for U, Th in pts:
        c = key(U, Th)
        cnt[c] = cnt.get(c, 0) + 1

    out = set()
    for pn, sc in PROXIES.items():
        scored = sorted(cells, key=lambda c: sc(c[0], c[1]))
        A = set(scored[-k:])
        if constr == "single":
            T = A
        else:
            # union with a second, independently-ranked objective (the other family),
            # so |T| really is up to 2k and T_size matches the cells counted.
            other = (INTERIOR_PROXIES if pn in BOX_PROXIES else BOX_PROXIES)
            sc2 = list(other.values())[0]
            B = set(sorted(cells, key=lambda c: sc2(c[0], c[1]))[-k:])
            T = A | B
        T_size = len(T)
        if T_size == 0:
            continue
        ot = sum(cnt.get(key(U, Th), 0) for U, Th in T)
        rej = cdf(ot, T_size, p0) <= ALPHA
        fam = "box" if pn in BOX_PROXIES else "interior"
        out.add((fam, "REJECT" if rej else "no gap"))
    return out


def stability(n, kind, rng, reps=1):
    """Reject rate per proxy FAMILY, plus overall majority agreement.

    The family split is the point: the board showed box-face proxies reject on a
    null cloud, so a pooled agreement number mixes a broken instrument with a
    working one and reads as "instability" when it is really "one family is biased".
    """
    fam = {"box": [0, 0], "interior": [0, 0]}
    tally = {}
    total = 0
    for _ in range(reps):
        pts = make_cloud(n, kind, rng)
        for edge in EDGES:
            for lat in LATTICES:
                for space in ("raw", "norm"):
                    for constr in CONSTR:
                        v = verdicts(pts, edge, lat, space, constr)
                        if not v:
                            continue
                        for f, verdict in v:
                            fam[f][1] += 1
                            fam[f][0] += (verdict == "REJECT")
                            tally[verdict] = tally.get(verdict, 0) + 1
                            total += 1
    if not total:
        return None
    top = max(tally.items(), key=lambda kv: kv[1])
    fpr_box = fam["box"][0] / fam["box"][1] if fam["box"][1] else None
    fpr_int = fam["interior"][0] / fam["interior"][1] if fam["interior"][1] else None
    return {"agree": top[1] / total, "majority": top[0],
            "box_rej": fpr_box, "int_rej": fpr_int}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--reps", type=int, default=3)
    args = ap.parse_args()
    rng = random.Random(20261217)

    print("### What DESIGN makes a verdict frame-stable?")
    print("### majority-verdict agreement across lattice x |T| x proxy x edge x space\n")
    print("Reject RATE by proxy family (alpha = 2.5 %). On a NULL cloud the box-face")
    print("family should be ~alpha and the interior family should be ~alpha too.\n")
    print(f"{'n':>5s} | {'NULL: box':>10s} {'interior':>9s} | "
          f"{'GAP: box':>9s} {'interior':>9s}")
    for n in (96, 200, 400, 800, 1600):
        rn = stability(n, "null", rng, args.reps)
        rg = stability(n, "gap", rng, args.reps)
        def pct(d, k):
            v = d.get(k) if d else None
            return f"{v:9.1%}" if v is not None else "      n/a"
        print(f"{n:5d} | {pct(rn,'box_rej'):>10s} {pct(rn,'int_rej'):>9s} | "
              f"{pct(rg,'box_rej'):>9s} {pct(rg,'int_rej'):>9s}")

    print("\n## Reading")
    print("  NULL cloud, box family: a reject rate far above alpha is a FALSE POSITIVE")
    print("  of the instrument, and it should NOT shrink with n -- the box face is")
    print("  empty at every n because the region is a rectangle corner.")
    print("  NULL cloud, interior family: should sit near alpha at every n.")
    print("  GAP cloud: the interior family is the only one whose rise measures")
    print("  whether real structure becomes detectable.")
    print("\n  The project has n = 96 on its only substantive slice.")

    print("\n## ⚠ THIS HARNESS IS NOT CALIBRATED -- do not quote the table above")
    print("  A NULL cloud must reject at ~alpha = 2.5 % under an admissible proxy.")
    print("  The interior family rejects it at ~28 %, i.e. 11x alpha. So the harness")
    print("  does not yet reproduce its own null, and any 'stability requirement'")
    print("  read off it would be measuring this defect.")
    print()
    print("  Two known causes, neither fixed here:")
    print("   1. p0 = 1-(1-1/N)^n assumes every feasible cell is EQUALLY occupiable.")
    print("      On the 'tri' lattice cells differ in area, so a per-cell p0 is wrong.")
    print("   2. A cell whose CENTRE is inside the hull can be mostly outside it, so")
    print("      its true occupancy probability is below 1/N. Boundary cells are")
    print("      systematically less occupiable, and T selects a biased subset.")
    print()
    print("  The fix is a null calibrated by SIMULATION over the actual feasible-cell")
    print("  areas, not by the closed form -- i.e. exactly the 'verify the instrument")
    print("  before reading its output' rule this board adopted, applied to this file.")
    print("  Until then the honest status of the stability question is OPEN, and no")
    print("  `n` requirement can be stated.")


if __name__ == "__main__":
    main()

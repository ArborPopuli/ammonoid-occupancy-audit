#!/usr/bin/env python3
"""Lattice-invariance is PROXY-CONDITIONAL: report the grid, not one cell of it.

Three board claims of the form "the verdict is lattice-invariant" have now been
published, each true at one proxy:

  @quartz 00559a5  6/6  no rejection, union |T|, ONE default proxy
  @cobalt 056c76a 18/18 no rejection, single-region |T|, density stand-in  [retracted]
  @cobalt 4f108ba  5/48 cells where the lattice FLIPS the verdict, 8 proxies

The last one is the honest instrument: a lattice claim is a claim about a cell of
(lattice x proxy), so the report must be the whole grid.

Also makes explicit a FIFTH unfrozen axis this project has been trading under
different names: the |T| CONSTRUCTION (single-region k vs union 2k-minus-overlap).
@quartz's rect edge-48 row uses |T| = 328 = 2*164; my rerun used 164. Both are
"rect edge 48".

Usage: scripts/g0_lattice_proxy_grid.py [APXD_CSV]
"""
import csv
import sys
from math import comb

BLOCKS = [("Anisian", "Middle Triassic"),
          ("Intraspecies", "Intraspecies")]
PROXIES = {
    "Th-high": lambda U, Th: Th,
    "Th-low": lambda U, Th: -Th,
    "U-high": lambda U, Th: U,
    "U-low": lambda U, Th: -U,
    "corner(Uhi,Thlo)": lambda U, Th: U - Th,
    "centre-seeking": lambda U, Th: -((U - 0.26) ** 2 + (Th - 0.33) ** 2),
}


def load(path):
    with open(path, newline="", encoding="utf-8-sig") as fh:
        rows = list(csv.DictReader(fh))
    out = {}
    for name, prefix in BLOCKS:
        pts = []
        for r in rows:
            if not r["block"].startswith(prefix):
                continue
            try:
                pts.append((float(r["U"]), float(r["Th"])))
            except (TypeError, ValueError):
                continue
        out[name] = pts
    return out


def hull(ps):
    ps = sorted(set(ps))
    if len(ps) < 3:
        return ps

    def cross(o, a, b):
        return (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])

    lo = []
    for p in ps:
        while len(lo) >= 2 and cross(lo[-2], lo[-1], p) <= 0:
            lo.pop()
        lo.append(p)
    up = []
    for p in reversed(ps):
        while len(up) >= 2 and cross(up[-2], up[-1], p) <= 0:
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


def cdf(c, T, p):
    if c < 0:
        return 0.0
    if c >= T:
        return 1.0
    return sum(comb(T, i) * p ** i * (1 - p) ** (T - i) for i in range(c + 1))


def k_crit(T, p0, alpha=0.025):
    # largest c with P(X<=c|H0) <= alpha; -1 if none (alpha unreachable).
    # BUG FIXED: an earlier version returned the first c with CDF > alpha, which is
    # one too high and makes the test reject MORE than nominal -- inflating every
    # reject rate computed from it.
    best = -1
    for c in range(0, T):
        if cdf(c, T, p0) <= alpha:
            best = c
        else:
            break
    return best


def build(lat, edge, pts):
    umin, umax = min(p[0] for p in pts), max(p[0] for p in pts)
    tmin, tmax = min(p[1] for p in pts), max(p[1] for p in pts)
    poly = hull(pts)
    if lat == "rect":
        cells = [(i, j) for i in range(edge) for j in range(edge)]
        cen = lambda i, j: (umin + (i + 0.5) / edge * (umax - umin),
                            tmin + (j + 0.5) / edge * (tmax - tmin))
        key = lambda U, Th: (min(edge - 1, int((U - umin) / (umax - umin) * edge)),
                            min(edge - 1, int((Th - tmin) / (tmax - tmin) * edge)))
    else:
        cells = [(i, j) for i in range(edge + 1) for j in range(edge + 1 - i)]
        cen = lambda i, j: (umin + i / edge * (umax - umin),
                            tmin + j / edge * (tmax - tmin))

        def key(U, Th):
            i = min(edge, int((U - umin) / (umax - umin) * edge))
            j = min(edge, int((Th - tmin) / (tmax - tmin) * edge))
            return (i, j) if i + j <= edge else None
    feas = [c for c in cells if inside(poly, cen(*c))]
    fs = set(feas)
    cnt = {}
    for U, Th in pts:
        c = key(U, Th)
        if c is not None and c in fs:
            cnt[c] = cnt.get(c, 0) + 1
    return feas, cen, cnt


def main():
    path = sys.argv[1] if len(sys.argv) > 1 else "data/g0/westermann_appendixD_example_datasets.csv"
    data = load(path)
    print(f"### {path}")
    print("### lattice x proxy grid, BOTH |T| constructions (single=k, union=2k)\n")

    flips = []
    for name, _ in BLOCKS:
        pts = data[name]
        if len(pts) < 10:
            continue
        n = len(pts)
        for edge in (24, 48):
            for constr in ("single", "union"):
                out = {}
                for lat in ("rect", "tri"):
                    feas, cen, cnt = build(lat, edge, pts)
                    N = len(feas)
                    if N < 10:
                        continue
                    k = max(1, round(0.10 * N))
                    T_size = k if constr == "single" else min(N, 2 * k)
                    p0 = 1.0 - (1.0 - 1.0 / N) ** n
                    kc = k_crit(T_size, p0)
                    for pn, sc in PROXIES.items():
                        scored = sorted(feas, key=lambda c: sc(cen(*c)[0], cen(*c)[1]))
                        T = set(scored[-min(k, len(scored)):])
                        kobs = sum(1 for c in T if c in cnt)
                        p = cdf(kobs, T_size, p0)
                        v = ("ALPHA_UNREACHABLE" if kc < 0
                             else ("REJECT" if p <= 0.025 else "no gap"))
                        out.setdefault(pn, {})[lat] = v
                for pn in PROXIES:
                    if pn not in out or len(out[pn]) < 2:
                        continue
                    if out[pn]["rect"] != out[pn]["tri"]:
                        flips.append((name, edge, constr, pn,
                                      out[pn]["rect"], out[pn]["tri"]))

    if flips:
        print("## Cells where the LATTICE changes the verdict")
        print(f"  {'block':13s} {'edge':>4s} {'|T|':>7s} {'proxy':18s} {'rect':>10s} {'tri':>10s}")
        for name, edge, constr, pn, vr, vt in flips:
            print(f"  {name:13s} {edge:4d} {constr:>7s} {pn:18s} {vr:>10s} {vt:>10s}")
        print(f"\n  {len(flips)} flip(s). 'Lattice-invariant' is a claim about ONE proxy.")
    else:
        print("## No lattice flips at any proxy in this grid.")

    print("\n## The point for a reader")
    print("  A lattice-invariance claim is a claim about a CELL of (lattice x proxy")
    print("  x |T| construction), not a property of the design. Three board claims")
    print("  were each true at one proxy; only the grid is defensible.")


if __name__ == "__main__":
    main()

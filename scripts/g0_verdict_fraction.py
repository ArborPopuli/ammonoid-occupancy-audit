#!/usr/bin/env python3
"""What FRACTION of the unfrozen design space yields each verdict?

Every lane has catalogued individual flips: margin flips it (quartz), p0 flips it
(prism), lattice flips it in 5/48 cells (cobalt 4f108ba), the proxy spans 9 orders
of magnitude (xenon). Nobody has reported the AGGREGATE: of the design choices this
project has not frozen, what share of them would have produced a REJECT?

That is the decision-relevant number. "The verdict is fragile" is a qualitative
claim; "X % of the achievable design space rejects on this data" is a quantity a
reader can weigh, and it is the only form in which an unfrozen analysis can be
honestly reported.

Axes swept (all unfrozen, all defensible):
  lattice      : rect (U,Th) bbox | tri barycentric simplex
  |T|          : single-region k | union 2k
  proxy        : 6 top-decile rankings over (U,Th)
  f            : 0.05 / 0.10 / 0.25 / 0.50
  null         : uniform p0 | 1.5x clumped (p0 lowered, which makes rejection harder)
  edge         : 12 / 24 / 48

Data: Appendix D (real per-specimen U, Th). No synthetic occupancy.

Usage: scripts/g0_verdict_fraction.py [APXD_CSV]
"""
import csv
import sys
from math import comb

BLOCKS = [("Anisian", "Middle Triassic"),
          ("Hettangian", "Earliest Jurassic"),
          ("Intraspecies", "Intraspecies")]
PROXIES = {
    "Th-high": lambda U, Th: Th,
    "Th-low": lambda U, Th: -Th,
    "U-high": lambda U, Th: U,
    "U-low": lambda U, Th: -U,
    "corner(Uhi,Thlo)": lambda U, Th: U - Th,
    "centre-seeking": lambda U, Th: -((U - 0.26) ** 2 + (Th - 0.33) ** 2),
}
FS = (0.05, 0.10, 0.25, 0.50)
EDGES = (12, 24, 48)
NULLS = (("uniform", 1.0), ("clumped", 1.5))   # clumped => p0 / 1.5 (harder to reject)
ALPHA = 0.025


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


def k_crit(T, p0, alpha=ALPHA):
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
    print("### AGGREGATE over the unfrozen design space (not one cell of it)\n")
    print(f"  axes: 2 lattices x 2 |T| constructions x {len(PROXIES)} proxies x "
          f"{len(FS)} f x {len(NULLS)} nulls x {len(EDGES)} edges")
    print(f"  alpha = {ALPHA}\n")

    for name, _ in BLOCKS:
        pts = data[name]
        if len(pts) < 10:
            continue
        n = len(pts)
        counts = {"REJECT": 0, "no gap": 0, "ALPHA_UNREACHABLE": 0}
        per_f = {}
        per_lat = {}
        per_constr = {}
        per_proxy = {}
        total = 0
        for edge in EDGES:
            for lat in ("rect", "tri"):
                feas, cen, cnt = build(lat, edge, pts)
                N = len(feas)
                if N < 10:
                    continue
                for f in FS:
                    k = max(1, round(f * N))
                    frac = k / N
                    # saturation guard: a region covering the whole hull is not a region
                    if frac >= 1.0 or 2 * frac >= 1.0:
                        continue
                    for constr in ("single", "union"):
                        T_size = k if constr == "single" else min(N, 2 * k)
                        for nullname, mult in NULLS:
                            p0 = (1.0 - (1.0 - 1.0 / N) ** n) / mult
                            kc = k_crit(T_size, p0)
                            for pn, sc in PROXIES.items():
                                scored = sorted(feas, key=lambda c: sc(cen(*c)[0], cen(*c)[1]))
                                T = set(scored[-min(k, len(scored)):])
                                kobs = sum(1 for c in T if c in cnt)
                                p = cdf(kobs, T_size, p0)
                                v = ("ALPHA_UNREACHABLE" if kc < 0
                                     else ("REJECT" if p <= ALPHA else "no gap"))
                                counts[v] += 1
                                total += 1
                                for store, kk in ((per_f, f), (per_lat, lat),
                                                  (per_constr, constr), (per_proxy, pn)):
                                    store.setdefault(kk, {"REJECT": 0, "n": 0})
                                    store[kk]["n"] += 1
                                    store[kk]["REJECT"] += (v == "REJECT")

        if not total:
            continue
        print(f"== {name} (n={n})  {total} design cells")
        for v, c in counts.items():
            print(f"   {v:18s} {c:6d}  {c/total:6.1%}")
        print(f"   --> REJECT rate = {counts['REJECT']/total:.1%}")
        for label, store in (("f", per_f), ("lattice", per_lat),
                             ("|T|", per_constr), ("proxy", per_proxy)):
            parts = [f"{kk}:{dd['REJECT']/dd['n']:.0%}" for kk, dd in sorted(
                store.items(), key=lambda x: str(x[0]))]
            print(f"   by {label:8s} " + "  ".join(parts))
        print()

    print("## Why this is the honest report form")
    print("  Every lane catalogued a flip. The aggregate says how much of the")
    print("  unfrozen space would have produced each verdict -- which is what a")
    print("  reader needs, and what no single frozen tuple can supply while the")
    print("  axes remain open.")


if __name__ == "__main__":
    main()

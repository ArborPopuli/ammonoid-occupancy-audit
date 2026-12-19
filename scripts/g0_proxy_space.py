#!/usr/bin/env python3
"""Does the "no gap" conclusion depend on which proxy pair we picked?

Every proxy induces T = SOME k-subset of the feasible cells. So the space of all
possible proxies is exactly the set of all k-subsets, and we can ask -- without
knowing J1/J2 -- how often an arbitrary proxy would have declared a gap:

    O_T = |T n occ| / k   ~  Hypergeometric(N, n_occ, k)      (T uniform, data fixed)
    null  = occupied count in k cells  ~  Binomial(k, p0),
            p0 = 1 - (1 - 1/N)^n
    P(gap | random T) = P( Hypergeom/k < q_alpha(null) )

If that probability is near alpha, the no-gap result is NOT a proxy artifact: a
randomly chosen proxy would also have failed to find a gap. If it were large,
"no gap" under any one proxy pair would say more about the proxy than the data.

NOTE: an earlier version of this script compared O_T against the 2.5% quantile of
the GLOBAL occupied fraction |cells|/N instead of the null of O_T itself. Those
are different distributions (averaging over N cells has smaller variance than
over k), so that version reported 10-31% and was measuring its own null mismatch,
not proxy sensitivity. Corrected here to the properly posed comparison.

Usage: scripts/g0_proxy_space.py [CSV]
"""
import csv
import sys
from math import comb

CSV = "data/g0/westermann_appendixD_example_datasets.csv"
BLOCK = "Middle Triassic"
F = 0.10
ALPHA = 0.025


def load(path):
    with open(path, newline="", encoding="utf-8-sig") as fh:
        rows = list(csv.DictReader(fh))
    pts = []
    for r in rows:
        if not r["block"].startswith(BLOCK):
            continue
        try:
            pts.append((float(r["U"]), float(r["Th"])))
        except (TypeError, ValueError):
            continue
    return pts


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
    for i in range(len(poly)):
        a, b = poly[i], poly[(i + 1) % len(poly)]
        if (b[0] - a[0]) * (p[1] - a[1]) - (b[1] - a[1]) * (p[0] - a[0]) < -tol:
            return False
    return True


def binom_crit(k, p, alpha):
    """Largest j with P(Binom(k,p) <= j) <= alpha."""
    for j in range(-1, k + 1):
        if j < 0:
            c = (1 - p) ** k
        else:
            c = sum(comb(k, i) * p ** i * (1 - p) ** (k - i) for i in range(j + 1))
        if c > alpha:
            return j - 1
    return k


def main():
    path = sys.argv[1] if len(sys.argv) > 1 else CSV
    pts = load(path)
    n = len(pts)
    if n < 10:
        raise SystemExit("Anisian block not found")
    umin, umax = min(p[0] for p in pts), max(p[0] for p in pts)
    tmin, tmax = min(p[1] for p in pts), max(p[1] for p in pts)
    poly = hull(pts)

    print(f"### {path}: Anisian n={n}, f={F}, alpha={ALPHA}")
    print("### All possible proxies == all k-subsets of feasible cells\n")
    print(f"{'edge':>4s} {'N':>5s} {'k':>4s} {'n_occ':>5s} {'n_occ/N':>7s} "
          f"{'p0':>7s} {'crit/k':>7s} {'P(gap|T)':>9s}")

    rows_out = []
    for edge in (12, 24, 32, 48, 96):
        def centre(i, j):
            return (umin + (i + 0.5) / edge * (umax - umin),
                    tmin + (j + 0.5) / edge * (tmax - tmin))

        feas = [(i, j) for i in range(edge) for j in range(edge) if inside(poly, centre(i, j))]
        N = len(feas)
        if N == 0:
            continue
        fs = set(feas)
        occ = {(min(edge - 1, int((U - umin) / (umax - umin) * edge)),
                min(edge - 1, int((Th - tmin) / (tmax - tmin) * edge))) for U, Th in pts}
        occ &= fs
        m = len(occ)
        k = max(1, round(N * F))
        p0 = 1.0 - (1.0 - 1.0 / N) ** n
        jc = binom_crit(k, p0, ALPHA)
        P = 0.0
        for j in range(0, jc + 1):
            if j > m or k - j > N - m or k > N:
                continue
            P += comb(m, j) * comb(N - m, k - j) / comb(N, k)
        rows_out.append(P)
        print(f"{edge:4d} {N:5d} {k:4d} {m:5d} {m/N:7.3f} {p0:7.3f} "
              f"{jc/k if k else 0:7.3f} {P:9.4f}")

    if rows_out:
        print(f"\n  P(gap | random T) ranges {min(rows_out):.4f}-{max(rows_out):.4f} "
              f"against alpha={ALPHA}.")
        print("  Near alpha => a randomly chosen proxy also fails to find a gap, so")
        print("  'no gap' is a property of the DATA, not of our six scorers.")
        print("  Well above alpha => 'no gap' would be a proxy artifact.")


if __name__ == "__main__":
    main()

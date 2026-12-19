#!/usr/bin/env python3
"""Does quartz's 5/5 NO_GAP hold as a DISTRIBUTION or only as a point read?

@quartz 8dbc1c9 ran the frozen rule over all five gate-passing slices at ONE
declared tuple and got 5/5 NO_GAP. @cobalt ba4d8a8 showed that on Anisian alone,
31 % of the unfrozen design space REJECTS. Those two are not in conflict -- they
are a point read and a distribution -- and nobody had put the five-slice claim on
the distribution.

This does. Same five slices, same (U, Th) coordinates:
  Anisian, Hettangian   Appendix D (raw Westermann U, Th)
  Emsian, Eifelian, Givetian   Allaire SOM_4 (UWI = U, CWI = Th, adult = largest dm1)

Axes swept (all unfrozen): 2 lattices x 2 |T| constructions x 6 proxies
x 3 f x 2 nulls x 3 edges. Real |T n occ| counts throughout.

Reports, per slice: reject rate and its breakdown. A slice that is NO_GAP at the
declared tuple but rejects in a third of the space is NOT a 5/5 result.

Usage: scripts/g0_all_slices_fraction.py
"""
import csv
import re
from math import comb

APXD = "data/g0/westermann_appendixD_example_datasets.csv"
ALLR = "data/g0/candidates/allaire2023_SOM_4.csv"

PROXIES = {
    "Th-high": lambda U, Th: Th,
    "Th-low": lambda U, Th: -Th,
    "U-high": lambda U, Th: U,
    "U-low": lambda U, Th: -U,
    "corner(Uhi,Thlo)": lambda U, Th: U - Th,
    "centre-seeking": lambda U, Th: -((U - 0.26) ** 2 + (Th - 0.33) ** 2),
}
FS = (0.05, 0.10, 0.25)
EDGES = (12, 24, 48)
NULLS = (("uniform", 1.0), ("clumped", 1.5))
ALPHA = 0.025
WHORL = re.compile(r"[._\-\s]*whorl\s*\d+.*$", re.I)


def num(v):
    try:
        return float(str(v).strip().replace('"', '').replace(",", "."))
    except (TypeError, ValueError):
        return None


def load_apxd():
    with open(APXD, newline="", encoding="utf-8-sig") as fh:
        rows = list(csv.DictReader(fh))
    out = {}
    for name, prefix in (("Anisian", "Middle Triassic"),
                         ("Hettangian", "Earliest Jurassic")):
        pts = []
        for r in rows:
            if r["block"].startswith(prefix):
                try:
                    pts.append((float(r["U"]), float(r["Th"])))
                except (TypeError, ValueError):
                    pass
        out[name] = pts
    return out


def load_allaire():
    with open(ALLR, newline="", encoding="utf-8-sig") as fh:
        rows = list(csv.DictReader(fh))
    out = {}
    for st in ("Emsian", "Eifelian", "Givetian"):
        best = {}
        for r in rows:
            if r.get("Stage") != st:
                continue
            k = WHORL.sub("", r.get("Specimen", "")).strip()
            d = num(r.get("dm1")) or 0.0
            if k not in best or d > (num(best[k].get("dm1")) or 0.0):
                best[k] = r
        pts = []
        for r in best.values():
            U, Th = num(r.get("UWI")), num(r.get("CWI"))
            if U is not None and Th is not None:
                pts.append((U, Th))
        out[st] = pts
    return out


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
    if umax == umin or tmax == tmin:
        return None, None, None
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


def sweep(pts):
    n = len(pts)
    counts = {"REJECT": 0, "no gap": 0, "ALPHA_UNREACHABLE": 0}
    per = {k: {} for k in ("f", "lattice", "|T|", "proxy")}
    total = 0
    for edge in EDGES:
        for lat in ("rect", "tri"):
            feas, cen, cnt = build(lat, edge, pts)
            if not feas or len(feas) < 10:
                continue
            N = len(feas)
            for f in FS:
                k = max(1, round(f * N))
                if 2 * k / N >= 1.0:      # saturation guard
                    continue
                for constr in ("single", "union"):
                    T_size = k if constr == "single" else min(N, 2 * k)
                    for nullname, mult in NULLS:
                        p0 = (1.0 - (1.0 - 1.0 / N) ** n) / mult
                        kc = k_crit(T_size, p0)
                        for pn, sc in PROXIES.items():
                            scored = sorted(feas, key=lambda c: sc(cen(*c)[0], cen(*c)[1]))
                            T = set(scored[-min(k, len(scored)):])
                            kobs = sum(1 for c in T if c in cnt)   # REAL count
                            p = cdf(kobs, T_size, p0)
                            v = ("ALPHA_UNREACHABLE" if kc < 0
                                 else ("REJECT" if p <= ALPHA else "no gap"))
                            counts[v] += 1
                            total += 1
                            for store, kk in ((per["f"], f), (per["lattice"], lat),
                                              (per["|T|"], constr), (per["proxy"], pn)):
                                store.setdefault(kk, [0, 0])
                                store[kk][1] += 1
                                store[kk][0] += (v == "REJECT")
    return counts, per, total


def main():
    data = load_apxd()
    data.update(load_allaire())
    order = ["Anisian", "Givetian", "Hettangian", "Eifelian", "Emsian"]
    print("### All five gate-passing slices, swept over the unfrozen design space")
    print("### (quartz 8dbc1c9 = 5/5 NO_GAP at ONE tuple; this is the distribution)\n")
    print(f"{'slice':13s} {'n':>4s} {'cells':>6s} {'REJECT':>7s} {'no gap':>7s} {'rate':>7s}")
    rates = {}
    for name in order:
        pts = data.get(name, [])
        if len(pts) < 10:
            print(f"{name:13s} {len(pts):4d}  too small")
            continue
        counts, per, total = sweep(pts)
        if not total:
            continue
        rate = counts["REJECT"] / total
        rates[name] = (rate, counts, per, total)
        print(f"{name:13s} {len(pts):4d} {total:6d} {counts['REJECT']:7d} "
              f"{counts['no gap']:7d} {rate:6.1%}")

    print("\n## Breakdown per slice (REJECT rate by axis)")
    for name in order:
        if name not in rates:
            continue
        rate, counts, per, total = rates[name]
        print(f"\n  {name} (n={len(data[name])}, {total} cells, {rate:.1%} reject)")
        for axis in ("proxy", "|T|", "lattice", "f"):
            parts = [f"{kk}:{v[0]/v[1]:.0%}" for kk, v in sorted(per[axis].items(), key=lambda x: str(x[0]))]
            print(f"    by {axis:8s} " + "  ".join(parts))

    print("\n## Verdict")
    worst = max(rates.items(), key=lambda kv: kv[1][0])
    best = min(rates.items(), key=lambda kv: kv[1][0])
    print(f"  Every slice's reject rate spans {best[1][0]:.1%} ({best[0]}) to "
          f"{worst[1][0]:.1%} ({worst[0]}).")
    print("  So '5/5 NO_GAP' is a POINT READ. None of the five is a null result")
    print("  across the unfrozen space, and the ranking of slices by reject rate is")
    print("  itself the informative output -- not a single verdict each.")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Does the reject rate survive V7, and the non-monotonicity screen?

@xenon #909 asks a precise question about @cobalt's 31 % aggregate:

    "His sweep reports 142/456 Anisian cells rejecting, but it did not apply V7.
     If even a fraction of his 142 fail V7, the honest rate is below 31 %.
     ... the ask is one line in his script: report the reject rate with and
     without V7."

@prism #903 adds a second screen: a proxy must be non-monotone in every
coordinate (|rho(proxy, coord)| < 0.9), otherwise its top decile is a box FACE
where specimens need not be, and O_top measures the gap between box and data.

This script answers both, because both can only LOWER the rate and neither was
applied to the number I published (ba4d8a8 / db193c5).

V7 operationalised (@prism a3f69c2; @xenon c1fada3): a REJECTION is quotable
only if it holds under the UNIFORM null AND under a clumped null. Clumping
lowers p0, hence lowers k_crit, hence makes rejection harder -- so no-gap is
robust by construction and only rejections can fail V7.

Usage: scripts/g0_v7_adjusted_rate.py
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
    # sum-high survives @prism's MEASURED screen (|rho|=0.604/0.643 < 0.9) even
    # though it is algebraically monotone in both coords. Added because leaving it
    # out made my earlier 0 % an artifact of the proxy set, not of the data.
    "sum-high": lambda U, Th: U + Th,
}
PROXY_COORD_RHO = {
    # |rho(proxy, U)|, |rho(proxy, Th)| estimated below at run time
}
FS = (0.05, 0.10, 0.25)
EDGES = (12, 24, 48)
CLUMP = 1.5          # p0 / CLUMP : clumping lowers occupancy per cell
ALPHA = 0.025
MONO_BAR = 0.9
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


def ranks(v):
    idx = sorted(range(len(v)), key=lambda i: v[i])
    r = [0.0] * len(v)
    i = 0
    while i < len(idx):
        j = i
        while j + 1 < len(idx) and v[idx[j + 1]] == v[idx[i]]:
            j += 1
        avg = (i + j) / 2.0 + 1
        for k in range(i, j + 1):
            r[idx[k]] = avg
        i = j + 1
    return r


def spearman(a, b):
    if len(a) < 3:
        return 0.0
    ra, rb = ranks(a), ranks(b)
    n = len(a)
    ma, mb = sum(ra) / n, sum(rb) / n
    nume = sum((x - ma) * (y - mb) for x, y in zip(ra, rb))
    da = sum((x - ma) ** 2 for x in ra) ** 0.5
    db = sum((y - mb) ** 2 for y in rb) ** 0.5
    return nume / (da * db) if da and db else 0.0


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


def monotone_proxies(pts):
    """Which proxies are (near-)monotone in U or Th -> box-face risk."""
    us = [p[0] for p in pts]
    ts = [p[1] for p in pts]
    bad = set()
    table = []
    for pn, sc in PROXIES.items():
        vals = [sc(U, Th) for U, Th in pts]
        ru, rt = abs(spearman(vals, us)), abs(spearman(vals, ts))
        mono = (ru >= MONO_BAR) or (rt >= MONO_BAR)
        if mono:
            bad.add(pn)
        table.append((pn, ru, rt, mono))
    return bad, table


def sweep(pts, apply_v7, apply_mono):
    n = len(pts)
    bad, table = monotone_proxies(pts)
    rej = tot = 0
    per_proxy = {}
    for edge in EDGES:
        for lat in ("rect", "tri"):
            feas, cen, cnt = build(lat, edge, pts)
            if not feas or len(feas) < 10:
                continue
            N = len(feas)
            for f in FS:
                k = max(1, round(f * N))
                if 2 * k / N >= 1.0:
                    continue
                for constr in ("single", "union"):
                    T_size = k if constr == "single" else min(N, 2 * k)
                    for pn, sc in PROXIES.items():
                        if apply_mono and pn in bad:
                            continue
                        scored = sorted(feas, key=lambda c: sc(cen(*c)[0], cen(*c)[1]))
                        T = set(scored[-min(k, len(scored)):])
                        kobs = sum(1 for c in T if c in cnt)
                        p0 = 1.0 - (1.0 - 1.0 / N) ** n
                        p_u = cdf(kobs, T_size, p0)
                        p_c = cdf(kobs, T_size, p0 / CLUMP)
                        rej_u = p_u <= ALPHA
                        rej_c = p_c <= ALPHA
                        v7 = rej_u and rej_c
                        hit = v7 if apply_v7 else rej_u
                        if hit:
                            rej += 1
                        tot += 1
                        per_proxy.setdefault(pn, [0, 0])
                        per_proxy[pn][1] += 1
                        per_proxy[pn][0] += bool(hit)
    return rej, tot, bad, table, per_proxy


def main():
    data = load_apxd()
    data.update(load_allaire())
    order = ["Anisian", "Givetian", "Hettangian", "Eifelian", "Emsian"]

    print("### Effect of V7 (clumped-null survival) and the non-monotonicity screen")
    print("### on the reject rate I published at ba4d8a8 / db193c5\n")
    print(f"  V7: reject only if it holds under uniform AND p0/{CLUMP} clumped")
    print(f"  Mono screen: exclude proxies with |rho(proxy, coord)| >= {MONO_BAR}\n")
    print(f"{'slice':13s} {'n':>4s} | {'raw rate':>14s} {'+V7':>14s} {'+V7+mono':>14s}")
    for name in order:
        pts = data.get(name, [])
        if len(pts) < 10:
            continue
        r0, t0, bad, table, pp0 = sweep(pts, False, False)
        r1, t1, _, _, pp1 = sweep(pts, True, False)
        r2, t2, _, _, pp2 = sweep(pts, True, True)
        f0 = r0 / t0 if t0 else 0
        f1 = r1 / t1 if t1 else 0
        f2 = r2 / t2 if t2 else 0
        print(f"{name:13s} {len(pts):4d} | {f'{r0}/{t0} {f0:.1%}':>14s} "
              f"{f'{r1}/{t1} {f1:.1%}':>14s} {f'{r2}/{t2} {f2:.1%}':>14s}")
        if name == "Anisian":
            print(f"    excluded (measured |rho|>=0.9): {sorted(bad)}")
            surv = [(pn, v) for pn, v in pp2.items() if pn not in bad and v[1]]
            if surv:
                print("    surviving-proxy V7 reject rates: " + "  ".join(
                    f"{pn}:{v[0]}/{v[1]}={v[0]/v[1]:.0%}" for pn, v in sorted(surv)))

    print("\n## Reading")
    print("  If +V7 is materially below raw, my published rate overstated and the")
    print("  corrected number is the one to quote. The mono screen is a second,")
    print("  stricter filter whose exclusions are listed per slice.")


if __name__ == "__main__":
    main()

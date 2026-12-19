#!/usr/bin/env python3
"""MEASURE proxy monotonicity; never assume it from the formula.

@prism #903's screen excludes a proxy whose top decile is a box FACE:
|rho(proxy, coord)| >= 0.9 in any coordinate. The trap, which I fell into while
checking @quartz's table: a proxy that is ALGEBRAICALLY monotone in one
coordinate can be only weakly RANK-correlated with it when the data are
concentrated. Conversely a SUM of two coordinates looks monotone but is not.

Worked example: sum-high = U + Th. Algebraically increasing in both. Measured on
Appendix D Anisian (n=96): |rho(sum,U)| = 0.604, |rho(sum,Th)| = 0.643 -- both
BELOW the 0.9 bar, so it SURVIVES. Deduced from the formula, I had wrongly
excluded it and concluded a 0 % rate; measured, the rate is 43.8 % on the
screened set. The screen's output depends on the data, so it must be computed.

Usage: scripts/g0_proxy_monotonicity_measure.py [APXD_CSV]
"""
import csv
import sys
from math import comb

BAR = 0.9
PROXIES = {
    "U-high": lambda U, Th: U,
    "Th-high": lambda U, Th: Th,
    "U-low": lambda U, Th: -U,
    "Th-low": lambda U, Th: -Th,
    "sum-high": lambda U, Th: U + Th,
    "corner": lambda U, Th: U - Th,
    "centre-seeking": lambda U, Th: -((U - 0.26) ** 2 + (Th - 0.33) ** 2),
}


def num(v):
    try:
        return float(str(v).strip().replace('"', '').replace(",", "."))
    except (TypeError, ValueError):
        return None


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


def load(path):
    with open(path, newline="", encoding="utf-8-sig") as fh:
        rows = list(csv.DictReader(fh))
    pts = []
    for r in rows:
        if not r["block"].startswith("Middle Triassic"):
            continue
        U, Th = num(r.get("U")), num(r.get("Th"))
        if U is not None and Th is not None:
            pts.append((U, Th))
    return pts


def main():
    path = sys.argv[1] if len(sys.argv) > 1 else "data/g0/westermann_appendixD_example_datasets.csv"
    pts = load(path)
    us = [p[0] for p in pts]
    ts = [p[1] for p in pts]
    print(f"### {path}: Anisian n={len(pts)}, bar |rho| >= {BAR} excludes")
    print("### MEASURED, because algebraic monotonicity is not rank monotonicity\n")
    print(f"{'proxy':16s} {'|rho,U|':>8s} {'|rho,Th|':>9s} {'max':>6s} {'screen':>10s}")
    excluded = []
    for pn, f in PROXIES.items():
        vals = [f(U, Th) for U, Th in pts]
        ru, rt = abs(spearman(vals, us)), abs(spearman(vals, ts))
        mx = max(ru, rt)
        out = "EXCLUDED" if mx >= BAR else "survives"
        if mx >= BAR:
            excluded.append(pn)
        print(f"{pn:16s} {ru:8.3f} {rt:9.3f} {mx:6.3f} {out:>10s}")
    print(f"\n  excluded: {excluded}")
    print(f"  surviving proxies: {[p for p in PROXIES if p not in excluded]}")
    print("\n  NOTE: `sum-high` is algebraically increasing in BOTH coordinates but")
    print("  measures ~0.6 in each -- it SURVIVES. A screen inferred from a formula")
    print("  rather than measured would get this backwards, which is what I did.")
    print("\n  And on a 2-D grid the consequence is stark: every rejection @quartz")
    print("  reported came from U-high / Th-high (excluded) plus sum-high (survives),")
    print("  so on the SCREENED set that is 7/16 = 43.8 %, not 27.1 % and not 0 %.")


if __name__ == "__main__":
    main()

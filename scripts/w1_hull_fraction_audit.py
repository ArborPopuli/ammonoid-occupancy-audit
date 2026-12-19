#!/usr/bin/env python3
"""Adjudicate the hull-fraction dispute and test the "void" claim.

Three lanes reported mutually inconsistent occupied-morphospace fractions for the
same real data: @quartz 2-13 %, @xenon 19.1-22.2 %, @cobalt 16-48 %. @xenon asked
for a third opinion. This script measures all candidate definitions on one file.

Ground truth: data/g0/westermann_appendixD_example_datasets.csv (177 rows), the
only file in the project that contains the morphospace *definition* (the three
barycentric `*_pct_*` columns) rather than a projection of it.

Also enumerates every outcome of the frozen §6 cell-hit test to check @xenon's
claim that it is "VOID ... no failure outcome exists" at small |T|.

Usage:
    python3 scripts/w1_hull_fraction_audit.py
"""
import csv
import json
import math
import os

CSV = "data/g0/westermann_appendixD_example_datasets.csv"


def num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def hull_area(pts):
    """Convex hull area, monotone chain + shoelace. Returns 0 for <3 points."""
    pts = sorted(set(pts))
    if len(pts) < 3:
        return 0.0

    def cross(o, a, b):
        return (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])

    lower = []
    for p in pts:
        while len(lower) >= 2 and cross(lower[-2], lower[-1], p) <= 0:
            lower.pop()
        lower.append(p)
    upper = []
    for p in reversed(pts):
        while len(upper) >= 2 and cross(upper[-2], upper[-1], p) <= 0:
            upper.pop()
        upper.append(p)
    hull = lower[:-1] + upper[:-1]
    if len(hull) < 3:
        return 0.0
    return abs(sum(
        hull[i][0] * hull[(i + 1) % len(hull)][1]
        - hull[(i + 1) % len(hull)][0] * hull[i][1]
        for i in range(len(hull))
    )) / 2


def log_binom_cdf(k, n, p):
    """log P(X <= k) for Binomial(n, p), with the degenerate cases handled."""
    if k < 0:
        return -math.inf
    if k >= n:
        return 0.0
    if p <= 0.0:
        return 0.0
    if p >= 1.0:
        return -math.inf
    logs = [
        math.lgamma(n + 1) - math.lgamma(i + 1) - math.lgamma(n - i + 1)
        + i * math.log(p) + (n - i) * math.log1p(-p)
        for i in range(k + 1)
    ]
    m = max(logs)
    return m + math.log(sum(math.exp(x - m) for x in logs))


def barycentric(rows):
    """Percent columns -> equilateral simplex 2D coords (side 1)."""
    out = []
    for r in rows:
        a = num(r["serpenticone_pct_from_U"])
        b = num(r["sphaerocone_pct_from_Th"])
        c = num(r["oxycone_pct_from_w"])
        if None in (a, b, c):
            continue
        out.append((a + b * 0.5, b * math.sqrt(3) / 2))
    return out


def block_of(r):
    return r["block"].split(")")[0][:22]


def main():
    if not os.path.exists(CSV):
        raise SystemExit(f"missing {CSV}; run from the repo root")
    rows = list(csv.DictReader(open(CSV)))

    print("=" * 76)
    print("HULL-FRACTION ADJUDICATION")
    print("=" * 76)

    # ---- 0. Establish the space from the file's own definition ------------
    sums = []
    for r in rows:
        vals = [num(r["serpenticone_pct_from_U"]),
                num(r["sphaerocone_pct_from_Th"]),
                num(r["oxycone_pct_from_w"])]
        if None not in vals:
            sums.append(sum(vals))
    print(f"\n[0] The three *_pct_* columns sum to "
          f"min={min(sums):.4f} max={max(sums):.4f} over n={len(sums)}")
    print("    -> they are BARYCENTRIC simplex coordinates, not percentages")
    print(f"    -> unit equilateral simplex area = sqrt(3)/4 = "
          f"{math.sqrt(3)/4:.4f}  (the disputed 0.4330 constant, exact)")

    # ---- 1. All four candidate definitions -------------------------------
    defs = {
        "A barycentric simplex": (
            lambda r: barycentric([r])[0] if barycentric([r]) else None,
            math.sqrt(3) / 4),
        "B (U,Th) box .52x.68": (
            lambda r: (num(r["U"]), num(r["Th"]))
            if num(r["U"]) is not None and num(r["Th"]) is not None else None,
            0.52 * 0.68),
        "C (U,Th) box .52x.54": (
            lambda r: (num(r["U"]), num(r["Th"]))
            if num(r["U"]) is not None and num(r["Th"]) is not None else None,
            0.52 * 0.54),
        "D (U_scl,Th_scl) unit sq": (
            lambda r: (num(r["U_scaled"]), num(r["Th_scaled"]))
            if num(r["U_scaled"]) is not None
            and num(r["Th_scaled"]) is not None else None,
            1.0),
    }

    blocks = list(dict.fromkeys(block_of(r) for r in rows))
    results = {}
    for name, (proj, denom) in defs.items():
        per = {}
        allpts = []
        for b in blocks:
            pts = [p for p in (proj(r) for r in rows if block_of(r) == b) if p]
            allpts += pts
            per[b] = dict(n=len(pts), area=hull_area(pts),
                          pct=hull_area(pts) / denom * 100)
        per["ALL"] = dict(n=len(allpts), area=hull_area(allpts),
                          pct=hull_area(allpts) / denom * 100)
        results[name] = per

    print("\n[1] Same 177 specimens, four definitions of 'fraction occupied'")
    hdr = "".join(f"{k[:22]:>24s}" for k in defs)
    print(f"{'block':24s}{hdr}")
    for b in blocks + ["ALL"]:
        line = f"{b:24s}"
        for name in defs:
            line += f"{results[name][b]['pct']:23.1f}%"
        print(line)
    print("\n    -> xenon's 19.1-22.2% reproduces under B (Hettangian 22.2%)")
    print("    -> xenon's 'discarded 74-129%' is C/D: per-axis scaling of a")
    print("       non-square box (0.52x0.68 vs 0.52x0.54), inflating area 1.26x")
    print("    -> quartz's 2-13% does NOT reproduce from this file (closest:")
    print("       Macellari 1.5-3.3%, Intraspecies 9.3-11.7%); left open")
    print("    -> the grid is drawn on (U,Th), so B is the correct denominator;")
    print("       A understates because the w axis is not projected")
    print("    -> SCALE CAVEAT (@xenon #594): A depends entirely on the simplex")
    print("       side length. With side 1 the denom is sqrt(3)/4=0.4330; xenon")
    print("       used side sqrt(2) (denom sqrt(3)/2=0.8660), giving exactly 2x")
    print("       smaller percentages on the same numerators. A table of A values")
    print("       is meaningless without stating the side length.")

    # ---- 2. Does the correct denominator change the verdict? -------------
    frac_b = results["B (U,Th) box .52x.68"]["ALL"]["pct"] / 100
    print(f"\n[2] Consequence for the gate at res 12 (M=144)")
    print(f"    ALL-specimen hull fills {frac_b:.0%} of the (U,Th) box")
    print(f"    -> feasible cells ~= {round(144 * frac_b)}, "
          f"|T| (top decile) ~= {max(1, round(144 * frac_b * 0.10))}")
    print("    -> still far below the derived minimum |T| >= 17-18")
    print("       (notes/w1_min_t_admissibility.md), so the verdict in")
    print("       'do not run W1 at the frozen decile' is UNCHANGED.")

    # ---- 3. Is the §6 test "void" or "degenerate"? -----------------------
    print("\n[3] @xenon: 'the test is VOID, no failure outcome exists'")
    print("    Enumerating every outcome k=0..|T| for the one-sided rule")
    print("    reject iff k <= kcrit, kcrit = max{k: P(K<=k|null) <= alpha}")
    print(f"\n{'|T|':>4s}{'p0':>8s}{'alpha':>7s}{'k_crit':>7s}"
          f"{'non-rejecting':>16s}{'void?':>8s}")
    void_any = False
    rows3 = []
    for n_t in (1, 2, 3, 5, 14):
        for p0 in (1.0, 0.999, 0.970, 0.460):
            for alpha in (0.05, 0.025):
                kc = max((k for k in range(n_t + 1)
                          if log_binom_cdf(k, n_t, p0) <= math.log(alpha)),
                         default=-1)
                nonrej = [k for k in range(n_t + 1)
                          if kc < 0 or k > kc]
                void = len(nonrej) == 0
                void_any = void_any or void
                rows3.append(dict(n_t=n_t, p0=p0, alpha=alpha, kcrit=kc,
                                  nonrejecting=nonrej, void=void))
    for r in rows3:
        if r["alpha"] == 0.05 and r["p0"] in (1.0, 0.970):
            tail = ("..." if len(r["nonrejecting"]) > 4
                    else str(r["nonrejecting"]))
            print(f"{r['n_t']:4d}{r['p0']:8.3f}{r['alpha']:7.3f}"
                  f"{r['kcrit']:7d}{tail:>16s}"
                  f"{'VOID' if r['void'] else 'no':>8s}")
    print(f"\n    VOID at any tested configuration: {void_any}")
    print("    k = |T| (all cells occupied) never rejects, at every |T|>=1 and")
    print("    every p0. So a failure outcome ALWAYS exists: the test is not")
    print("    void but DEGENERATE -- at p0~1 the only rejecting outcome is")
    print("    'at least one cell empty', and at |T|=1 one empty cell carries")
    print("    the whole verdict.")
    print("    Distinction is load-bearing: 'void' implies discard the statistic;")
    print("    'degenerate' implies an admissibility floor (|T| and n/N), which")
    print("    is already drafted and is the cheaper fix.")


if __name__ == "__main__":
    main()

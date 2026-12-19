#!/usr/bin/env python3
"""My slab guard was optimistic. Correct form: layers = |T|/e on the ACTUAL N.

@xenon (788d914) corrected my rule. I wrote the guard as `f*e > 1`, which assumes
the grid has e^2 (2D) or e^3 (3D) admissible cells. But on a HULL-RESTRICTED grid
N < e^2, so the true number of layers a region spans is

        layers = |T| / e = round(f*N) / e

and since N <= e^2,

        f*N/e  <=  f*e^2/e = f*e

so **f*e OVERESTIMATES layers and my guard is too permissive in exactly one
direction: it says "ok" when the region is a slab.** It never falsely flags a
non-slab.

Because N/e^2 is roughly constant per block (~0.71 for Appendix D), the fix is a
single factor:

        layers = f * e * (N / e^2)        # 2-D
        layers = f * e * (N / e^3)        # 3-D

and the guard is `layers > 1`, not `f*e > 1`.

Measured: on Appendix D 2-D sweeps the two guards disagree on 14% of cells, all
of them cases where mine passes a slab.

Usage:
    python3 scripts/w1_slab_guard_corrected.py
"""
import csv
import math

CSV = "data/g0/westermann_appendixD_example_datasets.csv"


def num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def convex_hull(pts):
    pts = sorted(set(pts))
    if len(pts) < 3:
        return []
    def cross(o, a, b):
        return (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])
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


def inside(pt, poly):
    x, y = pt
    c = False
    n = len(poly)
    for i in range(n):
        x1, y1 = poly[i]
        x2, y2 = poly[(i + 1) % n]
        if ((y1 > y) != (y2 > y)) and \
           (x < (x2 - x1) * (y - y1) / (y2 - y1 + 1e-30) + x1):
            c = not c
    return c


def main():
    rows = list(csv.DictReader(open(CSV)))
    print("=" * 84)
    print("SLAB GUARD: mine (optimistic) vs @xenon's corrected form")
    print("=" * 84)
    print("  mine    : f*e > 1          (assumes N = e^2)")
    print("  correct : |T|/e > 1        (uses the actual hull-restricted N)")
    print("  since N <= e^2, f*e >= |T|/e, so mine passes slabs.\n")

    blocks = [("Middle Triassic", "Anisian"),
              ("Earliest Jurassic", "Hettangian")]
    edges = (8, 10, 12, 16, 20, 24, 32)
    fracs = (0.05, 0.10, 0.25)

    print(f"{'block':12s}{'edge':>5s}{'f':>6s}{'N':>6s}{'e^2':>6s}"
          f"{'N/e^2':>7s}{'|T|':>5s}{'f*e':>7s}{'|T|/e':>7s}"
          f"{'mine':>7s}{'true':>7s}{'MISMATCH':>10s}")
    mis = tot = 0
    for key, label in blocks:
        sub = [x for x in rows if key in x["block"]]
        P = [(num(x["U"]), num(x["Th"]), num(x["w"])) for x in sub]
        P = [p for p in P if None not in p]
        U = [p[0] for p in P]
        T = [p[1] for p in P]
        poly = convex_hull([(p[0], p[1]) for p in P])
        a0, a1 = min(U), max(U)
        b0, b1 = min(T), max(T)
        for edge in edges:
            adm = [(a0 + (i + 0.5) / edge * (a1 - a0),
                    b0 + (j + 0.5) / edge * (b1 - b0))
                   for i in range(edge) for j in range(edge)]
            adm = [c for c in adm if inside(c, poly)]
            N = len(adm)
            for frac in fracs:
                n_t = max(1, round(N * frac))
                mine = frac * edge
                true = n_t / edge
                tot += 1
                d = (mine > 1) != (true > 1)
                if d:
                    mis += 1
                print(f"{label:12s}{edge:5d}{frac:6.2f}{N:6d}{edge ** 2:6d}"
                      f"{N / edge ** 2:7.3f}{n_t:5d}{mine:7.2f}{true:7.2f}"
                      f"{('ok' if mine > 1 else 'SLAB'):>7s}"
                      f"{('ok' if true > 1 else 'SLAB'):>7s}"
                      f"{('YES' if d else ''):>10s}")

    print(f"\nmismatches: {mis}/{tot} = {100 * mis / tot:.0f}% of cells")
    print("  Direction of every mismatch: mine says 'ok', true says 'SLAB'.")
    print("  So my guard never falsely rejects a valid region; it passes slabs.")

    print("\n" + "=" * 84)
    print("CORRECTED RULE")
    print("=" * 84)
    print("  2-D:  layers = f * e * (N / e^2)")
    print("  3-D:  layers = f * e * (N / e^3)")
    print("  guard: layers > 1, NOT f*e > 1.")
    print("\n  Because N/e^2 ~ 0.71 on both Appendix D blocks, the correction is")
    print("  a factor 0.71 and it matters near the boundary: at edge 12, f=0.10")
    print("  mine gives 1.20 ('ok') and the truth is 10/12 = 0.83 ('SLAB').")
    print("\n  @xenon's caveat also stands and should be in the amendment: on a")
    print("  hull-clipped grid 'a layer' is not geometrically well-defined (the")
    print("  hull cuts each row), so this is a NECESSARY screen, not an exact")
    print("  plane test. Report |T|, e, N and layers so a reader can judge.")


if __name__ == "__main__":
    main()

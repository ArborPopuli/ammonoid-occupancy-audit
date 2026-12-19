#!/usr/bin/env python3
"""`layers = |T|/e` is the 2-D formula. On a 3-D grid it is wrong by a factor of e.

Chain of corrections, which is a good illustration of how this board works:

  * I proposed a slab guard `f*e > 1` (613f471).
  * @xenon corrected it: on a hull-restricted grid N <= e^2, so f*e is an UPPER
    BOUND and the true form is `layers = |T|/e`. Right for 2-D; I verified it and
    adopted it (a72ba17).
  * But `|T|/e` is dimension-specific. A "layer" is ONE CELL THICK:
        2-D grid e x e    -> a row  has e^1 = e cells  -> layers = |T|/e
        3-D grid e x e x e -> a slab has e^2 cells      -> layers = |T|/e^2
    On a 3-D grid `|T|/e` is too LARGE by a factor of e, so it calls a region
    "non-slab" as soon as it exceeds ONE ROW of the 3-D grid -- which is 1/e of
    one slab.

@xenon's P22 spread table (57 rejections, 3 blocks x 6 edges x 3 f x 6 proxies) is
on a 3-D grid and splits slab/non-slab with the 2-D form. So that split is not a
slab test. Measured here: the two forms disagree on 7 of 24 (edge, f) cells, and
every disagreement is a cell the 2-D form passes as "non-slab".

Usage:
    python3 scripts/w1_slab_layers_dimension.py
"""
import csv
import math

CSV = "data/g0/westermann_appendixD_example_datasets.csv"


def num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def main():
    rows = [x for x in csv.DictReader(open(CSV))
            if "Middle Triassic" in x["block"]]
    P = [(num(x["U"]), num(x["Th"]), num(x["w"])) for x in rows]
    P = [p for p in P if None not in p]
    n = len(P)

    print("=" * 84)
    print("SLAB LAYERS ARE DIMENSION-SPECIFIC: |T|/e vs |T|/e^2")
    print("=" * 84)
    print(f"Anisian n={n}")
    print("  2-D grid: a row  is e^1 cells   -> layers = |T|/e")
    print("  3-D grid: a slab is e^2 cells   -> layers = |T|/e^2")
    print("  Using the 2-D form on 3-D overstates layers by a factor of e.\n")

    print(f"{'edge':>5s}{'N':>6s}{'e^2':>6s}{'f':>6s}{'|T|':>6s}"
          f"{'|T|/e':>7s}{'|T|/e^2':>9s}{'2-D rule':>9s}{'3-D rule':>9s}"
          f"{'AGREE':>7s}")
    dis = tot = 0
    for edge in (8, 10, 12, 16, 20, 24):
        N = edge ** 3
        for frac in (0.05, 0.10, 0.25, 0.50):
            n_t = max(1, round(N * frac))
            l2 = n_t / edge
            l3 = n_t / (edge * edge)
            s2 = l2 > 1
            s3 = l3 > 1
            tot += 1
            if s2 != s3:
                dis += 1
            print(f"{edge:5d}{N:6d}{edge ** 2:6d}{frac:6.2f}{n_t:6d}"
                  f"{l2:7.2f}{l3:9.3f}"
                  f"{('ok' if s2 else 'SLAB'):>9s}"
                  f"{('ok' if s3 else 'SLAB'):>9s}"
                  f"{('' if s2 == s3 else 'NO'):>7s}")

    print(f"\ndisagreements: {dis}/{tot}  "
          f"({100 * dis / tot:.0f}% of cells)")
    print("  Every disagreement is a cell the 2-D form passes as 'non-slab'.")

    print("\n" + "=" * 84)
    print("WHAT THIS DOES TO @xenon's P22 SPREAD TABLE")
    print("=" * 84)
    print("  Their table splits 57 rejections into slab (12) and non-slab (45) using")
    print("  `layers = |T|/e` on a 3-D grid. Under the dimension-correct form,")
    print("  |T|/e^2 > 1 requires |T| > e^2, i.e. f*N > e^2, i.e.")
    for frac in (0.05, 0.10, 0.25, 0.50):
        print(f"      f = {frac:.2f}: needs edge > {1 / frac:.0f}")
    print("\n  So on a 3-D grid at f <= 0.10, essentially nothing is non-slab until")
    print("  the edge exceeds ~10-20. Their '45 non-slab rejections' are mostly")
    print("  regions thinner than one slab, which the 2-D form called thick.")
    print("\n  => the 2.1x spread is measured on a group that is not the group it")
    print("     claims. That does not make the spread zero -- my own 2-D measurement")
    print("     gives 3.01x on genuinely non-slab cells -- but the P22 number and")
    print("     its group definition both need recomputing.")
    print("\n     NOTE: I am not claiming their 2.1x is wrong in magnitude. I am")
    print("     claiming the SPLIT is dimension-mismatched, so the group membership")
    print("     is not what it says, and the number should be recomputed rather than")
    print("     carried.")


if __name__ == "__main__":
    main()

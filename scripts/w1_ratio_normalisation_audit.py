#!/usr/bin/env python3
"""Three findings about the occ_T/(|T|*p0) diagnostic, in increasing order of importance.

1. "Every rejection has ratio < 0.72" is a TAUTOLOGY of the rejection criterion
   (@xenon 9f1b9c8). Rejection IS occ_T <= k_crit, so dividing by |T|*p0 > 0 gives
   ratio <= k_crit/(|T|*p0) always. And 0.72 is not even the maximum of that
   ceiling: at N=144, n=96, f=0.50 it reaches 0.7403.

2. The per-proxy MEDIAN ratio (@xenon's proposed replacement, claimed to span 10x)
   is also bounded by that ceiling, and the ceiling varies from 0 to 0.74.

3. THE FINDING: at 3D edge 10, f=0.10, |T| = 100 cells = ONE ENTIRE Th LAYER.
   A "top decile" is then a single coordinate plane, which is the box-face
   pathology at maximum severity -- and it is an artefact of MY grid, not of the
   data. The condition is  |T| > e^2  <=>  f*e > 1  <=>  e > 1/f.
   At f=0.10 that requires edge > 10; my grid was exactly 10.

   Refining to edges 12/16/20, where |T| spans 1.2-2.0 layers, the per-proxy
   ratios CONVERGE (Th-high 0.419-0.428, diff 0.419-0.526) instead of spreading.
   So the "10x spread in tail depth by proxy" I reported was substantially a
   slab artefact of a grid whose top decile was one layer thick.

Usage:
    python3 scripts/w1_ratio_normalisation_audit.py
"""
import csv
import math
import statistics as st

CSV = "data/g0/westermann_appendixD_example_datasets.csv"
ALPHA = 0.025


def num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def binom_cdf(k, m, p):
    if k < 0:
        return 0.0
    if k >= m:
        return 1.0
    return sum(math.comb(m, i) * p ** i * (1 - p) ** (m - i)
               for i in range(k + 1))


def kcrit(m, p, alpha=ALPHA):
    best = -1
    for k in range(m + 1):
        if binom_cdf(k, m, p) <= alpha:
            best = k
        else:
            break
    return best


def main():
    rows = [x for x in csv.DictReader(open(CSV))
            if "Middle Triassic" in x["block"]]
    P = [(num(x["U"]), num(x["Th"]), num(x["w"])) for x in rows]
    P = [p for p in P if None not in p]
    n = len(P)
    U = [p[0] for p in P]
    T = [p[1] for p in P]
    W = [p[2] for p in P]
    a0, a1 = min(U), max(U)
    b0, b1 = min(T), max(T)
    c0, c1 = min(W), max(W)

    print("=" * 80)
    print("occ_T/(|T|*p0) AUDIT — tautology, ceiling, and a slab artefact")
    print("=" * 80)

    # ---- 1. the tautology and the ceiling -------------------------------
    print("\n[1] THE 0.72 BOUND IS THE REJECTION CRITERION RESTATED")
    print("    rejection <=> occ_T <= k_crit  =>  ratio <= k_crit/(|T|*p0) ALWAYS")
    print(f"\n{'N':>6s}{'n':>5s}{'f':>6s}{'|T|':>6s}{'k_crit':>7s}{'ceiling':>9s}")
    ceilings = []
    for N in (216, 512, 1000, 144, 1728, 4096, 267):
        for frac in (0.10, 0.25, 0.50):
            n_t = max(1, round(N * frac))
            p0 = 1 - (1 - 1 / N) ** n
            kc = kcrit(n_t, p0)
            if kc < 0:
                continue
            c = kc / (n_t * p0)
            ceilings.append(c)
            if c > 0.70:
                print(f"{N:6d}{n:5d}{frac:6.2f}{n_t:6d}{kc:7d}{c:9.4f}")
    print(f"\n    ceiling max = {max(ceilings):.4f}  ->  the 0.72 bound is FALSE")
    print("    on a sweep containing N=144, f=0.50, never mind that it is a")
    print("    tautology. Drop it. (@cobalt c90fa8f measured 0.727, same thing.)")

    # ---- 2. the slab artefact -------------------------------------------
    print("\n[2] THE SLAB ARTEFACT: |T| > e^2 <=> f*e > 1 <=> e > 1/f")
    print("    Below that edge, a 'top decile' is ONE coordinate layer.")
    print(f"\n{'f':>6s}{'min edge to span >1 layer':>28s}")
    for frac in (0.05, 0.10, 0.25, 0.50):
        print(f"{frac:6.2f}{1 / frac:>28.0f}")

    # ---- 3. refining removes the spread ---------------------------------
    print("\n[3] PER-PROXY RATIOS AT INCREASING EDGE (f = 0.10)")
    print(f"{'edge':>5s}{'N':>6s}{'|T|':>6s}{'layers':>8s}{'k_crit':>7s}"
          f"{'Th-high':>9s}{'U-high':>8s}{'diff':>7s}")
    for edge in (10, 12, 16, 20):
        cells = [(a0 + (i + 0.5) / edge * (a1 - a0),
                  b0 + (j + 0.5) / edge * (b1 - b0),
                  c0 + (k + 0.5) / edge * (c1 - c0))
                 for i in range(edge) for j in range(edge) for k in range(edge)]
        N = len(cells)

        def cell_of(p, e=edge):
            return (min(e - 1, int((p[0] - a0) / (a1 - a0 + 1e-12) * e)),
                    min(e - 1, int((p[1] - b0) / (b1 - b0 + 1e-12) * e)),
                    min(e - 1, int((p[2] - c0) / (c1 - c0 + 1e-12) * e)))

        occ = {cell_of(p) for p in P}
        n_t = max(1, round(N * 0.10))
        p0 = 1 - (1 - 1 / N) ** n
        kc = kcrit(n_t, p0)
        layers = n_t / (edge * edge)
        vals = []
        for kf in (lambda c: c[1], lambda c: c[0], lambda c: c[1] - c[0]):
            top = sorted(cells, key=lambda c: -kf(c))[:n_t]
            ot = sum(1 for c in top if cell_of(c) in occ)
            vals.append(ot / (n_t * p0))
        print(f"{edge:5d}{N:6d}{n_t:6d}{layers:8.2f}{kc:7d}"
              + "".join(f"{v:9.3f}" for v in vals))

    print("\n" + "=" * 80)
    print("RESULT")
    print("=" * 80)
    print("  At edge 10 with f=0.10 the top decile is exactly one Th layer --")
    print("  a plane, which is the box-face pathology at maximum severity and")
    print("  an artefact of the grid, not the data.")
    print("  Refining to 12/16/20, the ratios CONVERGE (0.419-0.428 for Th-high,")
    print("  0.419-0.526 for diff) instead of spreading over 10x.")
    print("\n  => the '10x spread in tail depth by proxy' is substantially a slab")
    print("     artefact. Report ratios only from grids where f*e > 1, and say so.")


if __name__ == "__main__":
    main()

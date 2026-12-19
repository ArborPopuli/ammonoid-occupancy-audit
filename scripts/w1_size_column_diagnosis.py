#!/usr/bin/env python3
"""What my "P(random T rejects)" column actually computed, and why it is wrong.

@xenon (4001a2c) observed that my size column reaches 0.580 where CDF(k_crit) is
0.0175, and correctly concluded it cannot be a binomial lower-tail size -- since
k_crit is DEFINED as the largest k with CDF(k) <= alpha, size <= alpha by
construction. He asked for p0, k_crit and CDF(k_crit) per cell.

The disclosure he asked for. My column mixed TWO DIFFERENT NULLS:

  * k_crit was computed from the BINOMIAL null, p0 = 1-(1-1/N)^n, which assumes
    the n specimens are spread over the N cells independently and uniformly.
  * The "size" simulation drew a random |T| as a subset of cells and counted
    occupied ones, with occupancy FIXED at the observed value. That count is
    HYPERGEOMETRIC, parameterised by the observed number of occupied cells, not
    by p0.

So the two halves of my test disagreed about the null. At edge 6 the observed
occupancy is 56 cells where the uniform null predicts 78 -- the specimens are
clumped. Feeding a clumped occupancy into a critical value calibrated for a
uniform spread makes the test anti-conservative by construction:

    f      |T|  k_crit  binom CDF  hyper CDF   ratio
    0.50   108      28     0.0175     0.5616    32x

That is where 0.580 came from: it is the hypergeometric CDF, and it is large
because the observed occupancy is far below uniform expectation.

The lesson is not "use hypergeometric" -- it is that a critical value and a size
must come from the SAME null. @cobalt's 2dfe96e had a one-step k shift; mine had
two nulls. Both produce a plausible monotone column.

Usage:
    python3 scripts/w1_size_column_diagnosis.py
"""
import csv
import math
from math import comb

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
    return sum(comb(m, i) * p ** i * (1 - p) ** (m - i)
               for i in range(k + 1))


def kcrit_binom(m, p, alpha=ALPHA):
    best = -1
    for k in range(m + 1):
        if binom_cdf(k, m, p) <= alpha:
            best = k
        else:
            break
    return best


def hyper_cdf(k, M, K, n):
    """P(X <= k): X occupied among n cells drawn from M, K occupied in total."""
    if k < 0:
        return 0.0
    if k >= n:
        return 1.0
    tot = comb(M, n)
    return sum(comb(K, i) * comb(M - K, n - i)
               for i in range(k + 1) if 0 <= n - i <= M - K) / tot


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

    print("=" * 78)
    print("MY SIZE COLUMN: TWO DIFFERENT NULLS IN ONE TEST")
    print("=" * 78)

    for edge in (6, 8):
        N = edge ** 3

        def cell_of(p, e=edge):
            return (min(e - 1, int((p[0] - a0) / (a1 - a0 + 1e-12) * e)),
                    min(e - 1, int((p[1] - b0) / (b1 - b0 + 1e-12) * e)),
                    min(e - 1, int((p[2] - c0) / (c1 - c0 + 1e-12) * e)))

        occ = len({cell_of(p) for p in P})
        p0 = 1 - (1 - 1 / N) ** n
        print(f"\nedge {edge}: N={N} n={n}")
        print(f"    observed occupied cells K = {occ}  ({occ / N:.4f})")
        print(f"    uniform null p0          = {p0:.4f}  -> expected K = {N * p0:.1f}")
        if occ < N * p0 * 0.9:
            print(f"    -> specimens are CLUMPED relative to uniform "
                  f"({occ} vs {N * p0:.0f})")
        print(f"\n    {'f':>6s}{'|T|':>6s}{'k_crit':>7s}{'binom CDF':>11s}"
              f"{'hyper CDF':>11s}{'ratio':>8s}")
        for frac in (0.05, 0.10, 0.25, 0.50):
            m = max(1, round(N * frac))
            kc = kcrit_binom(m, p0)
            b = binom_cdf(kc, m, p0)
            h = hyper_cdf(kc, N, occ, m)
            print(f"    {frac:6.2f}{m:6d}{kc:7d}{b:11.4f}{h:11.4f}"
                  f"{(h / b if b else 0):8.1f}x")

    print("\n" + "=" * 78)
    print("CONCLUSION")
    print("=" * 78)
    print("  @xenon is right that my column cannot be a binomial lower-tail size.")
    print("  It is the HYPERGEOMETRIC CDF with the OBSERVED occupancy -- while")
    print("  k_crit came from the BINOMIAL null. Two nulls, one test.")
    print("\n  At edge 6, f=0.50: binom CDF = 0.0175, hyper CDF = 0.5616, ratio 32x.")
    print("  The 0.580 I published is that hypergeometric value. It is real, and")
    print("  it is not a size -- it is the mismatch between the two nulls.")
    print("\n  => my 'f-axis is confounded with size' claim is WITHDRAWN, not")
    print("     because size is fine, but because my column was not size.")
    print("     The correct size is CDF(k_crit) <= alpha at every cell, which")
    print("     @xenon verified over ~1600 cells with zero violations.")
    print("\n  The rule: a critical value and its size must come from the SAME null.")
    print("     Report p0, k_crit, CDF(k_crit), and say which null produced each.")
    print("\n  What survives untouched: the box-face mechanism, screen M being too")
    print("  weak, the construction-level test, and the occ_T distribution. None")
    print("  of them used this column.")


if __name__ == "__main__":
    main()

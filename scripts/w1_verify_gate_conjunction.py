#!/usr/bin/env python3
"""Verify @prism's null-calibration claim against the FULL frozen §6 gate.

@prism (#488, commit 66b8160) measured the absolute-threshold clause of the frozen
W1 gate and concluded "pure noise passes GO 98-100% of the time". That is a real
and important measurement, but it evaluates only the FIRST conjunct of §6 clause
(c). The frozen clause is a conjunction:

    (c) O_top <= 0.75 in both slices  AND  the gap is real versus the sampling null

and §6 defines "gap is real" as: its 95% null interval excludes zero after
rarefaction. Under a pure-noise null the gap is centred on zero BY CONSTRUCTION,
so the gap-realness conjunct should fail almost always, and the full gate should
pass at roughly the nominal one-sided false-positive rate instead of ~1.0.

This script measures both readings side by side on the same simulated data, so the
difference is a number rather than an argument. It uses the same closed form as
@prism's script (E[occ(T)] = 1 - (1 - 1/M)^n) and the same verdict thresholds,
and it re-checks itself against the analytic form before reporting.

Usage:
  scripts/w1_verify_gate_conjunction.py [--sims 20000]
"""
import argparse
import random
import statistics
from math import sqrt

# Frozen §6 constants, verbatim from notes/w1_w2_design.md.
GO_MAX = 0.75
NOGO_MIN = 0.90


def null_mean(m_cells, n_occ):
    return 1.0 - (1.0 - 1.0 / m_cells) ** n_occ


def null_sd(nt_cells, m_cells, n_occ):
    p = null_mean(m_cells, n_occ)
    return sqrt(p * (1.0 - p) / nt_cells)


def occ_sim(nt, m, n, sims, seed):
    """Occupied fraction of a fixed |T| region under uniform placement (per cell)."""
    rng = random.Random(seed)
    out = []
    for _ in range(sims):
        cells = {rng.randrange(m) for _ in range(n)}
        out.append(sum(1 for c in cells if c < nt) / nt)
    return out


def pct(sorted_vals, q):
    k = (len(sorted_vals) - 1) * q
    lo, hi = int(k), min(int(k) + 1, len(sorted_vals) - 1)
    return sorted_vals[lo] + (sorted_vals[hi] - sorted_vals[lo]) * (k - lo)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sims", type=int, default=20000)
    ap.add_argument("--seed", type=int, default=20261217)
    args = ap.parse_args()

    print("=" * 84)
    print("FULL §6 GATE vs THRESHOLD-ONLY READING — same noise, two verdicts")
    print("=" * 84)
    print(f"  §6 (c) is a CONJUNCTION: O_top <= {GO_MAX:.2f}  AND  gap is real")
    print("  'gap is real' = 95% null interval of gap excludes zero (§6 verbatim)")
    print(f"  simulations per cell: {args.sims}\n")

    rows = []
    print(f"{'edge':>4s} {'M':>5s} {'|T|':>4s} {'n':>4s} "
          f"{'null O_top':>10s} {'P(thr only)':>12s} {'P(full gate)':>13s} {'ratio':>7s}")
    for edge, n in ((6, 89), (12, 31), (12, 32), (12, 46), (12, 59), (12, 89), (12, 96), (16, 89)):
        m = edge * edge
        nt = max(1, round(m * 0.10))
        o = occ_sim(nt, m, n, args.sims, args.seed + edge * 1000 + n)
        o.sort()
        an = null_mean(m, n)

        # Harness self-check against the closed form.
        mc = statistics.fmean(o)
        assert abs(mc - an) < 0.02, f"harness drift at edge={edge} n={n}: {mc} vs {an}"

        # Reading 1 (@prism): absolute threshold only.
        p_thr = sum(1 for v in o if v <= GO_MAX) / len(o)

        # Reading 2 (frozen §6): threshold AND gap-realness.
        # gap = O_null - O_obs. Under noise O_obs is itself a null draw, so the
        # 95% null interval of gap is the null interval of O_obs mirrored. Requiring
        # that interval to exclude zero == O_obs below the 2.5% lower percentile.
        lower = pct(o, 0.025)
        p_full = sum(1 for v in o if v <= GO_MAX and v < lower) / len(o)

        rows.append(dict(edge=edge, m=m, nt=nt, n=n, null=an,
                         p_threshold_only=p_thr, p_full_gate=p_full,
                         lower_pct=lower))
        ratio = p_full / p_thr if p_thr else 0.0
        print(f"{edge:4d} {m:5d} {nt:4d} {n:4d} {an:10.4f} {p_thr:12.3f} "
              f"{p_full:13.4f} {ratio:7.3f}")

    print("\n[verdict]")
    worst_thr = max(r["p_threshold_only"] for r in rows)
    worst_full = max(r["p_full_gate"] for r in rows)
    print(f"  threshold-only reading : P(noise passes) up to {worst_thr:.3f}")
    print(f"  full frozen §6 gate   : P(noise passes) up to {worst_full:.4f}")
    print(f"  => the absolute-threshold critique is correct and severe, but it does")
    print(f"     NOT show the frozen gate passes on noise; the conjunction already")
    print(f"     filters it. The genuine defect is narrower: §6 states 0.75/0.90 as")
    print(f"     absolutes with no frozen resolution, while §4 says absolute O_top is")
    print(f"     'not comparable across grid resolutions'. That internal conflict is")
    print(f"     the thing to amend.")

    # Resolution sensitivity is unchanged and real.
    print("\n[resolution sensitivity — @prism's finding, reproduced]")
    for edge in (6, 8, 10, 12, 16):
        m = edge * edge
        nt = max(1, round(m * 0.10))
        print(f"  edge {edge:2d} (M={m:3d}): null O_top(n=89) = {null_mean(m, 89):.4f}")


if __name__ == "__main__":
    main()

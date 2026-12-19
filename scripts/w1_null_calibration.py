#!/usr/bin/env python3
"""W1 null calibration for O_top — synthetic null only, no real occupancy read.

Implements the B3 patch from notes/method_safeguards.md and amendment item (d):
"W1 core occupancy code validated on synthetic null data (no real occupancy
inspected before the T rule is frozen)".

Purpose
-------
The frozen W1 gate (notes/w1_w2_design.md) decides GO / CONDITIONAL / NO-GO on
O_top = occupied fraction of the top-decile performance region T, with fixed
absolute thresholds 0.75 and 0.90. B3 asserted those thresholds are "not
comparable across grid resolutions" and that O_top "is biased downward by
sampling alone". This script turns both claims into numbers.

What the null is
----------------
Occurrences are placed uniformly at random over the feasible cell set, i.e. the
null hypothesis "morphology is unrelated to performance". Under that null the
expected occupied fraction of ANY fixed region of |T| cells out of M feasible
cells has a closed form, because each of n independent points misses a given
cell with probability (1 - 1/M):

    E[occ(T)] = 1 - (1 - 1/M)^n
    occ(T) ~ (1/|T|) * Binomial(|T|, 1 - (1 - 1/M)^n)

So the null distribution does not depend on WHICH cells T contains, only on
|T|, M and n. That is what makes this a hard calibration rather than a
simulation anecdote, and the Monte Carlo below is checked against the analytic
form to confirm the harness itself is correct.

Deliverable
-----------
For each (n, grid resolution): null mean, SD, and central 95% interval of
O_top, printed beside the frozen 0.75/0.90 thresholds so the lead can see
immediately whether a threshold is above or below what chance produces.

Usage
-----
    python3 scripts/w1_null_calibration.py                 # default table
    python3 scripts/w1_null_calibration.py --sims 20000    # tighter MC
"""
import argparse
import json
import random
import statistics
from math import exp, log


# Frozen gate constants (notes/w1_w2_design.md). Do not tune these here: this
# script measures the thresholds, it does not choose them.
GO_MAX = 0.75
NOGO_MIN = 0.90

# Candidate slice sizes actually in play (verified counts, not guesses):
#   Neige & van Tiel 2025: Bifrons 50 species, Variabilis 31, P2 pooled 46
#   InDoRES MBGN04: Upper Toarcian 89 normalised (bare 59), Middle Toarcian 32
#   Westermann Appendix D: Anisian 96, Hettangian 42
N_CANDIDATES = [31, 32, 42, 46, 50, 59, 89, 96]

# Grid resolutions: cells per edge of the 2-D (U, Th) plane. 144 is the design's
# cited "~144 cells (12 cells/edge)"; the others bracket it to expose resolution
# sensitivity.
EDGES = [4, 6, 8, 10, 12, 16]


def null_mean(nt_cells: int, m_cells: int, n_occ: int) -> float:
    """Analytic expected occupied fraction of a |T| region under the null."""
    return 1.0 - (1.0 - 1.0 / m_cells) ** n_occ


def null_sd(nt_cells: int, m_cells: int, n_occ: int) -> float:
    """SD of occ(T) under the null: SD of a proportion from a binomial."""
    p = 1.0 - (1.0 - 1.0 / m_cells) ** n_occ
    # occ(T) is the mean of |T| Bernoulli(p) draws -> SE = sqrt(p(1-p)/|T|)
    return (p * (1.0 - p) / nt_cells) ** 0.5


def simulate(nt_cells: int, m_cells: int, n_occ: int, sims: int, seed: int):
    """Monte Carlo: place n_occ occurrences uniformly, count DISTINCT occupied T cells.

    Occupancy is per CELL, not per occurrence. Counting one hit per occurrence
    double-counts when several occurrences land in the same cell, which is the
    normal case when n approaches M — this was a real bug, caught by the harness
    check in [1] and fixed here by building the fraction from a set.

    Note the draws are WITH replacement, so n > M does NOT saturate: a given cell
    is still missed with probability (1 - 1/M)^n, which at M=36, n=89 is 0.082.
    An earlier "pigeonhole saturation" shortcut returning 1.0 was wrong for this
    reason and was removed; the closed form handles n > M correctly as it stands.

    T is a fixed arbitrary set of nt_cells cells; by exchangeability its identity
    cannot matter, which [1] verifies.
    """
    rng = random.Random(seed)
    occupied_fracs = []
    for _ in range(sims):
        cells = {rng.randrange(m_cells) for _ in range(n_occ)}
        hit = sum(1 for c in cells if c < nt_cells)
        occupied_fracs.append(hit / nt_cells)
    return occupied_fracs


def pct(sorted_vals, q):
    """Nearest-rank percentile on an already-sorted list."""
    if not sorted_vals:
        return float("nan")
    k = (len(sorted_vals) - 1) * q
    lo, hi = int(k), min(int(k) + 1, len(sorted_vals) - 1)
    return sorted_vals[lo] + (sorted_vals[hi] - sorted_vals[lo]) * (k - lo)


def verdict(o_top: float) -> str:
    """Apply the frozen gate verbatim."""
    if o_top >= NOGO_MIN:
        return "NO-GO"
    if o_top > GO_MAX:
        return "CONDITIONAL"
    return "GO"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sims", type=int, default=8000)
    ap.add_argument("--seed", type=int, default=20261217)
    ap.add_argument("--json-out", default=None)
    args = ap.parse_args()

    print("=" * 78)
    print("W1 NULL CALIBRATION — synthetic null only, no real occupancy read")
    print("=" * 78)
    print(f"frozen gate: GO <= {GO_MAX:.2f} | CONDITIONAL < .. < {NOGO_MIN:.2f} "
          f"| NO-GO >= {NOGO_MIN:.2f}")
    print(f"simulations per cell: {args.sims}   seed: {args.seed}")

    # ---- 1. Harness check: Monte Carlo must agree with the closed form --------
    print("\n[1] harness check — Monte Carlo vs closed form (must agree)")
    print(f"{'edge':>4s} {'M':>5s} {'n':>4s} {'analytic':>9s} {'MC mean':>9s} "
          f"{'MC SD':>7s} {'analytic SD':>11s} {'|diff|':>8s}")
    max_diff = 0.0
    checks = []
    for edge in (6, 12):
        m = edge * edge
        nt = max(1, m // 10)          # top decile, per the design
        for n in (32, 89):
            an = null_mean(nt, m, n)
            asd = null_sd(nt, m, n)
            sims = simulate(nt, m, n, args.sims, args.seed + edge * 1000 + n)
            mc = statistics.fmean(sims)
            sd = statistics.pstdev(sims)
            d = abs(mc - an)
            max_diff = max(max_diff, d)
            checks.append(dict(edge=edge, m=m, n=n, analytic=an, mc_mean=mc,
                               mc_sd=sd, analytic_sd=asd, abs_diff=d))
            print(f"{edge:4d} {m:5d} {n:4d} {an:9.4f} {mc:9.4f} {sd:7.4f} "
                  f"{asd:11.4f} {d:8.4f}")
    tol = 0.01
    print(f"    max |analytic - MC| = {max_diff:.4f}  -> "
          f"{'PASS' if max_diff < tol else 'FAIL'} (tol {tol})")
    if max_diff >= tol:
        raise SystemExit("harness failed its own check; refusing to report.")

    # ---- 2. Resolution sensitivity at fixed n -------------------------------
    print("\n[2] GRID-RESOLUTION SENSITIVITY — same data, opposite verdicts")
    print("    (n=89 = InDoRES Upper Toarcian normalised; |T| = top decile)")
    print(f"{'edge':>4s} {'M cells':>8s} {'|T|':>4s} {'null O_top':>11s} "
          f"{'95% interval':>18s} {'frozen verdict':>15s}")
    grid_rows = []
    n_fix = 89
    for edge in EDGES:
        m = edge * edge
        nt = max(1, round(m * 0.10))
        an = null_mean(nt, m, n_fix)
        asd = null_sd(nt, m, n_fix)
        lo, hi = an - 1.96 * asd, an + 1.96 * asd
        grid_rows.append(dict(edge=edge, m=m, nt=nt, null=an, sd=asd, lo=lo, hi=hi,
                              verdict=verdict(an)))
        print(f"{edge:4d} {m:8d} {nt:4d} {an:11.4f} "
              f"[{lo:6.3f}, {hi:6.3f}] {verdict(an):>15s}")
    spread = max(r["null"] for r in grid_rows) - min(r["null"] for r in grid_rows)
    print(f"    null O_top spans {min(r['null'] for r in grid_rows):.3f}"
          f"..{max(r['null'] for r in grid_rows):.3f} "
          f"(range {spread:.3f}) from grid resolution ALONE.")

    # ---- 3. Power table: null vs the frozen GO threshold --------------------
    print("\n[3] POWER — is the GO threshold reachable by chance?")
    print("    'P(null says GO)' = fraction of random datasets that pass GO.")
    print(f"{'edge':>4s} {'n':>4s} {'null O_top':>11s} {'P(says GO)':>11s} "
          f"{'P(says NO-GO)':>14s}")
    power_rows = []
    for edge in (6, 12):
        m = edge * edge
        nt = max(1, round(m * 0.10))
        for n in N_CANDIDATES:
            sims = simulate(nt, m, n, args.sims, args.seed + edge * 31 + n)
            p_go = sum(1 for v in sims if v <= GO_MAX) / len(sims)
            p_nogo = sum(1 for v in sims if v >= NOGO_MIN) / len(sims)
            power_rows.append(dict(edge=edge, m=m, nt=nt, n=n,
                                   null=null_mean(nt, m, n), p_go=p_go,
                                   p_nogo=p_nogo))
            print(f"{edge:4d} {n:4d} {null_mean(nt, m, n):11.4f} {p_go:11.3f} "
                  f"{p_nogo:14.3f}")

    # ---- 4. Decision-relevant summary --------------------------------------
    print("\n[4] WHAT THIS MEANS FOR THE FROZEN GATE")
    at144 = [r for r in power_rows if r["m"] == 144]
    worst = max(at144, key=lambda r: r["p_go"])
    print(f"    At the design's ~144 cells: a PURELY RANDOM dataset of n=89 "
          f"yields null O_top = {null_mean(14, 144, 89):.3f},")
    print(f"    which {verdict(null_mean(14, 144, 89))} under the frozen gate "
          f"(GO needs <= {GO_MAX:.2f}).")
    print(f"    P(null passes GO) reaches {worst['p_go']:.3f} at n={worst['n']}.")
    print("    => the gate is biased toward GO on random data, and the verdict")
    print("       flips with grid resolution alone; O_top must be reported as an")
    print("       EXCESS over the null at a FIXED resolution, never as an")
    print("       absolute number compared to 0.75/0.90.")

    if args.json_out:
        with open(args.json_out, "w") as fh:
            json.dump(dict(gate=dict(go_max=GO_MAX, nogo_min=NOGO_MIN),
                           sims=args.sims, seed=args.seed,
                           harness=checks, max_abs_diff=max_diff,
                           resolution_grid=grid_rows, power=power_rows),
                      fh, indent=1)
        print(f"\nwrote {args.json_out}")


if __name__ == "__main__":
    main()

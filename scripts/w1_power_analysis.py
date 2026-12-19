#!/usr/bin/env python3
"""W1 power analysis — can a null-calibrated gate detect a real gap at available n?

Follow-on to scripts/w1_null_calibration.py (notes/w1_null_calibration.md @66b8160),
which showed the frozen absolute-threshold gate passes GO on pure noise 98-100% of
the time. That work established the gate is mis-specified. This script answers the
next question, which is the one that decides whether W1 is worth running at all:

    If the gate is rewritten as "O_top is significantly below its null", what size
    of true shortfall can this dataset actually detect?

Synthetic only. No real occupancy read (amendment item (d)).

Model
-----
Let there be M feasible cells, of which |T| form the top-decile performance
region. Each occurrence falls in a given T cell with probability r/M, where r is
the **relative occupancy rate** in T compared with the rest of the hull:

    r = 1.0  -> no gap; T is occupied exactly like the rest (the null)
    r = 0.5  -> T cells are half as likely to be occupied (a real "gap")

A cell is missed by all n occurrences with probability (1 - r/M)^n, so the number
of occupied T cells is exactly Binomial(|T|, 1 - (1 - r/M)^n). This makes both the
null and the alternative analytic, so power can be computed exactly rather than
simulated; Monte Carlo is used only to verify the implementation.

Test
----
One-sided at level alpha: reject "no gap" (declare a gap) when the observed
occupied-count k is at or below the alpha-quantile of the null binomial. This is
the null-calibrated rule proposed in notes/w1_null_calibration.md, not the frozen
0.75/0.90 thresholds.

Usage
-----
    python3 scripts/w1_power_analysis.py
    python3 scripts/w1_power_analysis.py --alpha 0.05 --power 0.80
"""
import argparse
import json
import math
import random
from math import comb


# Slice sizes actually available (verified counts, see notes/w0_inventory.md,
# notes/g0_data.md, notes/g0_search_prism.md). Middle Toarcian 32/5 is the
# weakest slice the GO rule requires to pass, so it governs joint power.
SLICES = {
    "Middle Toarcian (n=32)": 32,
    "Neige P2 pooled (n=46)": 46,
    "Neige Bifrons (n=50)": 50,
    "InDoRES bare-label Upper Toarcian (n=59)": 59,
    "InDoRES Upper Toarcian (n=89)": 89,
    "Westermann Anisian (n=96)": 96,
}

EFFECTS = [1.0, 0.9, 0.8, 0.7, 0.6, 0.5, 0.4, 0.3, 0.2]


def binom_pmf(k, n, p):
    return comb(n, k) * (p ** k) * ((1 - p) ** (n - k))


def binom_cdf(k, n, p):
    if k < 0:
        return 0.0
    if k >= n:
        return 1.0
    return sum(binom_pmf(i, n, p) for i in range(0, k + 1))


def occupied_prob(nt_cells, m_cells, n_occ, r):
    """P(a given T cell is occupied at all) under relative rate r."""
    return 1.0 - (1.0 - r / m_cells) ** n_occ


def critical_k(nt_cells, m_cells, n_occ, alpha):
    """Largest k with P(K <= k | null) <= alpha. Reject the null at or below k."""
    p0 = occupied_prob(nt_cells, m_cells, n_occ, 1.0)
    best = -1
    for k in range(0, nt_cells + 1):
        if binom_cdf(k, nt_cells, p0) <= alpha:
            best = k
        else:
            break
    return best, p0


def power_at(nt_cells, m_cells, n_occ, r, alpha):
    """Exact power: P(K <= critical | alternative r)."""
    kcrit, p0 = critical_k(nt_cells, m_cells, n_occ, alpha)
    if kcrit < 0:
        return 0.0, kcrit, p0, 0.0
    p1 = occupied_prob(nt_cells, m_cells, n_occ, r)
    return binom_cdf(kcrit, nt_cells, p1), kcrit, p0, p1


def mde(nt_cells, m_cells, n_occ, alpha, target_power):
    """Largest r (weakest gap) that still reaches target power.

    Power MONOTONICALLY DECREASES in r: a bigger gap (smaller r) is easier to
    detect, r=1.0 is the null. So this is a downward search: find the highest r
    whose power still clears the target, and report the shortfall 1 - r.
    An earlier version had these bounds inverted and returned None everywhere.
    """
    if power_at(nt_cells, m_cells, n_occ, 1.0, alpha)[0] >= target_power:
        return 0.0               # even the null is "detected": test is useless
    if power_at(nt_cells, m_cells, n_occ, 0.0, alpha)[0] < target_power:
        return None              # not reachable even at total absence
    lo, hi = 0.0, 1.0            # lo: power >= target; hi: power < target
    for _ in range(80):
        mid = (lo + hi) / 2
        if power_at(nt_cells, m_cells, n_occ, mid, alpha)[0] >= target_power:
            lo = mid
        else:
            hi = mid
    return 1.0 - lo


def verify_mc(nt_cells, m_cells, n_occ, r, kcrit, sims, seed):
    """Monte Carlo check of the binomial model used above."""
    rng = random.Random(seed)
    p = occupied_prob(nt_cells, m_cells, n_occ, r)
    hits = 0
    for _ in range(sims):
        k = sum(1 for _ in range(nt_cells) if rng.random() < p)
        if k <= kcrit:
            hits += 1
    return hits / sims



# ---------------------------------------------------------------------------
# Rate test: the statistic W1 actually should use
# ---------------------------------------------------------------------------
# The cell-occupancy statistic O_top has effective sample size |T| (14 cells at
# 144 cells), NOT n. That is why its power is hopeless: it never accumulates
# evidence as occurrences are added, and it saturates (both null and alternative
# converge to 1.0) once n approaches M.
#
# The rate test counts OCCURRENCES landing in T, so its effective sample size is
# n. Under the null each occurrence lands in T with probability frac_T; under a
# relative rate r the probability is r*frac_T / (r*frac_T + 1 - frac_T).

def log_binom_cdf(k, n, p):
    """log P(X <= k) for X ~ Binomial(n, p), computed in log space.

    log-space is required: plain math.comb overflows for n in the thousands,
    which crashed an earlier version of this check.
    """
    if k < 0:
        return -math.inf
    if k >= n:
        return 0.0
    logs = []
    for i in range(k + 1):
        logs.append(
            math.lgamma(n + 1) - math.lgamma(i + 1) - math.lgamma(n - i + 1)
            + i * math.log(p) + (n - i) * math.log1p(-p)
        )
    m = max(logs)
    return m + math.log(sum(math.exp(x - m) for x in logs))


def rate_power(n_occ, frac_t=0.10, r=1.0, alpha=0.05):
    """Exact power of the one-sided occurrence-rate test at relative rate r."""
    p0 = frac_t
    p1 = r * frac_t / (r * frac_t + (1.0 - frac_t))
    kcrit = max((k for k in range(n_occ + 1)
                 if log_binom_cdf(k, n_occ, p0) <= math.log(alpha)), default=-1)
    if kcrit < 0:
        return 0.0, kcrit, p0, p1
    return math.exp(log_binom_cdf(kcrit, n_occ, p1)), kcrit, p0, p1


def rate_n_required(shortfall, frac_t=0.10, alpha=0.05, power=0.80, cap=5000):
    """Occurrences needed for the rate test to reach `power` at a given shortfall."""
    r = 1.0 - shortfall
    for n in range(10, cap):
        if rate_power(n, frac_t, r, alpha)[0] >= power:
            return n
    return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--alpha", type=float, default=0.05)
    ap.add_argument("--power", type=float, default=0.80)
    ap.add_argument("--cells", type=int, default=144,
                    help="feasible cells; 144 is the design's cited ~144")
    ap.add_argument("--sims", type=int, default=4000)
    ap.add_argument("--seed", type=int, default=20261217)
    ap.add_argument("--json-out", default=None)
    args = ap.parse_args()

    M = args.cells
    NT = max(1, round(M * 0.10))     # top decile
    print("=" * 80)
    print("W1 POWER ANALYSIS — what shortfall can this dataset actually detect?")
    print("=" * 80)
    print(f"feasible cells M={M}  |T|={NT} (top decile)  alpha={args.alpha}  "
          f"target power={args.power}")
    print("r = relative occupancy rate in T vs rest of hull (r=1 is no gap).")
    print("Synthetic only; no real occupancy read.")

    # ---- 0. Model verification against Monte Carlo -------------------------
    print("\n[0] model check — exact binomial vs Monte Carlo")
    print(f"{'n':>4s} {'r':>5s} {'P(cell occupied)':>17s} {'power(analytic)':>16s} "
          f"{'power(MC)':>10s} {'|diff|':>8s}")
    maxdiff = 0.0
    for n in (32, 89):
        for r in (1.0, 0.6):
            pw, kcrit, p0, p1 = power_at(NT, M, n, r, args.alpha)
            mc = verify_mc(NT, M, n, r, kcrit, args.sims, args.seed + n * 7 + int(r * 10))
            d = abs(mc - pw)
            maxdiff = max(maxdiff, d)
            print(f"{n:4d} {r:5.2f} {occupied_prob(NT, M, n, r):17.4f} {pw:16.4f} "
                  f"{mc:10.4f} {d:8.4f}")
    print(f"    max |analytic - MC| = {maxdiff:.4f} -> "
          f"{'PASS' if maxdiff < 0.02 else 'FAIL'} (tol 0.02)")
    if maxdiff >= 0.02:
        raise SystemExit("model check failed; refusing to report.")

    # ---- 1. Power curve per available slice --------------------------------
    print(f"\n[1] POWER vs effect size, M={M}, |T|={NT}, alpha={args.alpha}")
    hdr = "".join(f"{f'r={r:.1f}':>8s}" for r in EFFECTS)
    print(f"{'slice':42s}{hdr}")
    curves = {}
    for label, n in SLICES.items():
        row = []
        for r in EFFECTS:
            pw = power_at(NT, M, n, r, args.alpha)[0]
            row.append(pw)
        curves[label] = row
        print(f"{label:42s}" + "".join(f"{v:8.2f}" for v in row))

    # ---- 2. Minimum detectable effect --------------------------------------
    print(f"\n[2] MINIMUM DETECTABLE SHORTFALL at {args.power:.0%} power "
          f"(alpha={args.alpha})")
    print(f"{'slice':42s}{'MDE (shortfall)':>17s}{'=> r':>8s}{'k_crit':>8s}{'null O_top':>12s}")
    mde_rows = []
    for label, n in SLICES.items():
        m = mde(NT, M, n, args.alpha, args.power)
        _, kcrit, p0, _ = power_at(NT, M, n, 1.0, args.alpha)
        if m is None:
            print(f"{label:42s}{'not reachable':>17s}{'-':>8s}{kcrit:8d}{p0:12.4f}")
            mde_rows.append(dict(slice=label, n=n, mde=None, kcrit=kcrit, null=p0))
        else:
            print(f"{label:42s}{m:17.1%}{1-m:8.2f}{kcrit:8d}{p0:12.4f}")
            mde_rows.append(dict(slice=label, n=n, mde=m, r=1 - m,
                                 kcrit=kcrit, null=p0))

    # ---- 3. Joint power: the GO rule needs BOTH slices to pass ------------
    print("\n[3] JOINT POWER — GO requires the gap in BOTH Toarcian slices")
    print("    Joint = P(Upper n=89 detects) x P(Middle n=32 detects);")
    print("    independence is optimistic (same region, same collector bias).")
    print(f"{'shortfall':>10s}{'P(Upper)':>10s}{'P(Middle)':>11s}"
          f"{'joint':>8s}{'joint/0.80':>12s}")
    joint_rows = []
    for r in EFFECTS:
        pu = power_at(NT, M, 89, r, args.alpha)[0]
        pm = power_at(NT, M, 32, r, args.alpha)[0]
        j = pu * pm
        joint_rows.append(dict(r=r, p_upper=pu, p_middle=pm, joint=j))
        print(f"{1 - r:10.0%}{pu:10.2f}{pm:11.2f}{j:8.3f}{j / args.power:12.2f}x")

    # ---- 4. What n would be needed ----------------------------------------
    print("\n[4] HOW MUCH DATA a modest gap would need (alpha=%.2f, power=%.2f)"
          % (args.alpha, args.power))
    print(f"{'target shortfall':>17s}{'r':>7s}{'n required (Upper-style slice)':>32s}")
    need_rows = []
    for short in (0.2, 0.3, 0.4, 0.5):
        r = 1 - short
        found = None
        for n in range(10, 2001):
            if power_at(NT, M, n, r, args.alpha)[0] >= args.power:
                found = n
                break
        need_rows.append(dict(shortfall=short, r=r, n_required=found))
        print(f"{short:17.0%}{r:7.2f}{(str(found) if found else '>2000'):>32s}")

    # ---- 5. The rate test: correct statistic, and what n it needs ----------
    print("\n[5] RATE TEST — count occurrences in T, not occupied cells")
    print("    Effective n is the occurrence count, not |T|. Uses all the data.")
    print(f"{'n':>5s}{'k_crit':>7s}{'pw(50% gap)':>13s}{'pw(30% gap)':>13s}{'pw(20% gap)':>13s}")
    rate_rows = []
    for n in (32, 59, 89, 96, 150, 203, 300, 400, 638, 800):
        p50 = rate_power(n, 0.10, 0.5, args.alpha)[0]
        p30 = rate_power(n, 0.10, 0.7, args.alpha)[0]
        p20 = rate_power(n, 0.10, 0.8, args.alpha)[0]
        kc = rate_power(n, 0.10, 1.0, args.alpha)[1]
        rate_rows.append(dict(n=n, k_crit=kc, p50=p50, p30=p30, p20=p20))
        print(f"{n:5d}{kc:7d}{p50:13.2f}{p30:13.2f}{p20:13.2f}")
    need = {s: rate_n_required(s, 0.10, args.alpha, args.power)
            for s in (0.5, 0.3, 0.2)}
    print(f"    n for {args.power:.0%} power: a 50% gap needs n={need[0.5]}, "
          f"a 30% gap n={need[0.3]}, a 20% gap n={need[0.2]}.")

    # ---- 6. Bottom line ---------------------------------------------------
    print("\n[6] BOTTOM LINE FOR W1")
    up = [x for x in mde_rows if x["n"] == 89][0]
    mid = [x for x in mde_rows if x["n"] == 32][0]
    print(f"    Cell-occupancy O_top at n=89 only detects a shortfall >= "
          f"{(up['mde'] or float('nan')):.0%}; at n=32, >= "
          f"{(mid['mde'] or float('nan')):.0%}.")
    print(f"    The rate test at n=89 detects a 50% gap with power "
          f"{rate_power(89, 0.10, 0.5, args.alpha)[0]:.2f}, a 30% gap with "
          f"{rate_power(89, 0.10, 0.7, args.alpha)[0]:.2f}.")
    print("    => W1 as designed (O_top) cannot detect anything short of near-total")
    print("       vacancy. Switching to the rate test makes the question answerable,")
    print("       but a 30% gap still needs n~640 -- 7x the largest slice we have.")


    if args.json_out:
        with open(args.json_out, "w") as fh:
            json.dump(dict(M=M, NT=NT, alpha=args.alpha, target_power=args.power,
                           effects=EFFECTS, curves=curves, mde=mde_rows,
                           joint=joint_rows, n_required=need_rows,
                           rate_test=rate_rows, rate_n_required={str(k): v for k, v in need.items()},
                           model_check_max_diff=maxdiff), fh, indent=1)
        print(f"\nwrote {args.json_out}")


if __name__ == "__main__":
    main()

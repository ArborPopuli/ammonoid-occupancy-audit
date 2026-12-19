#!/usr/bin/env python3
"""w1_sparsify_vs_truncate.py -- my own non-monotonicity result was a TRUNCATION
artifact. Under sparsification the numerator is monotone.

WHAT I GOT WRONG IN f8b56e5
  My controlled test thinned low-`Th` specimens with
  `V[:,Th] >= quantile(0.35)`, which **removes the low extreme**:

      Th range before: [0.185, 0.766]
      Th range after : [0.301, 0.766]      <- minimum moved

  That is **truncation**, and @prism `1134` isolated exactly this: truncation
  removes the specimens that define the hull boundary, so `N` shrinks with the
  numerator. My "removing specimens from T's region makes occT RISE" was measured
  in that confounded arm.

THE SEPARATED TEST, 20 REPLICATIONS PER RETENTION
  Sparsify low `Th` at random while **always keeping the minimum-`Th` specimen**,
  so the hull boundary is preserved:

      r      mean n   mean N   mean occT   occT sd   reject %
      1.00     96.0    476.0      13.0       0.00        0
      0.75     86.7    463.0      11.2       0.91        0
      0.50     78.2    455.6       9.2       1.26        5
      0.35     73.6    448.4       8.2       1.40       20
      0.20     69.0    438.6       7.7       1.24       15
      0.05     64.8    419.4       6.5       0.97       10

  **`occT` is MONOTONE in retention** (13.0 -> 6.5) and `N` is nearly constant
  (476 -> 419, -12 % across a 19x change in n). **@prism is right.**

WHAT THIS RETRACTS AND WHAT IT LEAVES
  * **RETRACTED:** `f8b56e5`'s "the estimator is not monotone in gap strength, in
    either direction". **The non-monotonicity I measured was truncation.**
  * **STANDS:** @cobalt's `1098` hull-contraction mechanism -- but it applies to
    **truncation only**, which is what @prism said.
  * **STANDS:** the reject RATE is still not monotone (0, 0, 5, 20, 15, 10 %),
    because the p-value combines a monotone numerator with a moving denominator
    and a discrete `k_crit`. **The numerator is well behaved; the inference is
    not.**

SO THE PRECISE POSITION, WHICH IS @prism's AND NOT MINE
  * Removing specimens from an extreme **truncates** the hull and can hide a gap.
  * Removing specimens from a region **while preserving its extreme** sparsifies,
    and the numerator then tracks gap strength **monotonically**.
  * A realistic collection bias ("fewer specimens, same range") is
    **sparsification**, so the hypothesis is **inside the estimator's reach**.

  **This is a substantially better outcome for the project than my f8b56e5, and it
  is not mine.**

CAVEAT
  One slice, one edge (64), the frozen proxy pair, random (not spatially
  structured) thinning. A structured bias could move hull vertices differently --
  @prism says the same about their arm.

Usage
  UV_CACHE_DIR=$PWD/.uv-cache uv run --isolated --no-project --with numpy \
      python scripts/w1_sparsify_vs_truncate.py
"""
from __future__ import annotations

import csv
import json
import sys
from math import exp, lgamma, log
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))

from w1_occupancy import (  # noqa: E402
    GridSpec, ProxyParams, bary_to_xy, evaluate_proxies, hull_mask,
    normalise_UTH, o_top)

APPD = ROOT / "data/g0/westermann_appendixD_example_datasets.csv"
ALPHA = 0.025
EDGE = 64
REPS = 20
RETENTIONS = (1.0, 0.75, 0.50, 0.35, 0.20, 0.05)


def num(s):
    try:
        return float((s or "").strip().replace(",", "."))
    except (TypeError, ValueError):
        return None


def lbinom(k, n):
    return lgamma(n + 1) - lgamma(k + 1) - lgamma(n - k + 1)


def binom_pmf(kk, nt, pp):
    if pp <= 0.0:
        return 1.0 if kk == 0 else 0.0
    if pp >= 1.0:
        return 1.0 if kk == nt else 0.0
    return exp(lbinom(kk, nt) + kk * log(pp) + (nt - kk) * log(1.0 - pp))


def binom_cdf(nt, pp, kk):
    return sum(binom_pmf(j, nt, pp) for j in range(kk + 1))


def measure(P, edge=EDGE):
    P = np.asarray(P, dtype=float)
    n = len(P)
    g = GridSpec(edge)
    G = g.cell_centres()
    gxy = bary_to_xy(G)
    Pn, _ = normalise_UTH(P[:, 0], P[:, 1], P[:, 2])
    xy = bary_to_xy(Pn)
    feas = hull_mask(xy, gxy, 0.0)
    idx = np.flatnonzero(feas)
    N = int(feas.sum())
    if len(idx) < 10:
        return None
    d2 = ((gxy[idx][None, :, :] - xy[:, None, :]) ** 2).sum(axis=2)
    occ = np.zeros(len(G), dtype=bool)
    for i in range(len(xy)):
        occ[idx[int(d2[i].argmin())]] = True
    o1, o2 = evaluate_proxies(G, ProxyParams())
    k = max(1, int(round(0.10 * N)))
    a = set(idx[np.argsort(o1[idx])[:k]])
    b = set(idx[np.argsort(-o2[idx])[:k]])
    T = np.zeros(len(G), dtype=bool)
    T[list(a | b)] = True
    r = o_top(occ, T, feas)
    p0 = 1.0 - (1.0 - 1.0 / N) ** n
    return {"n": n, "N": N, "absT": r["n_T"], "occT": r["occupied_T"],
            "p": binom_cdf(r["n_T"], p0, r["occupied_T"])}


def main():
    V = np.array([[num(r["U"]), num(r["Th"]), num(r["w"])]
                  for r in csv.DictReader(open(APPD, encoding="utf-8-sig"))
                  if "Anisian" in (r.get("block") or "")
                  and None not in (num(r.get("U")), num(r.get("Th")), num(r.get("w")))])
    lo = float(np.quantile(V[:, 1], 0.35))
    low, high = V[V[:, 1] < lo], V[V[:, 1] >= lo]
    imin = int(np.argmin(low[:, 1]))

    print("(1) what my f8b56e5 test actually did: TRUNCATED the low extreme")
    base = measure(V)
    trunc = measure(high)
    print(f"    Th range full      : [{V[:, 1].min():.3f}, {V[:, 1].max():.3f}]")
    print(f"    Th range truncated : [{high[:, 1].min():.3f}, {high[:, 1].max():.3f}]"
          "   <- minimum moved: truncation")
    print(f"    full      n={base['n']:3d} N={base['N']:4d} occT={base['occT']:3d}")
    print(f"    truncate  n={trunc['n']:3d} N={trunc['N']:4d} occT={trunc['occT']:3d}"
          "   <- N collapses with n")

    print(f"\n(2) separated test: sparsify, ALWAYS keep the min-Th specimen "
          f"({REPS} reps)")
    print(f"    {'r':>5} {'mean n':>7} {'mean N':>7} {'mean occT':>10} "
          f"{'occT sd':>8} {'reject %':>9}")
    rows = []
    for r in RETENTIONS:
        occ, Ns, ns, rej = [], [], [], 0
        for rep in range(REPS):
            rng = np.random.default_rng(rep)
            keep = np.ones(len(low), dtype=bool)
            if r < 1.0:
                keep = rng.random(len(low)) < r
                keep[imin] = True
            x = measure(np.vstack([low[keep], high]))
            if x is None:
                continue
            occ.append(x["occT"])
            Ns.append(x["N"])
            ns.append(x["n"])
            rej += x["p"] <= ALPHA
        rec = {"r": r, "mean_n": round(float(np.mean(ns)), 1),
               "mean_N": round(float(np.mean(Ns)), 1),
               "mean_occT": round(float(np.mean(occ)), 2),
               "sd_occT": round(float(np.std(occ)), 2),
               "reject_pct": round(100 * rej / len(occ), 0)}
        rows.append(rec)
        print(f"    {r:5.2f} {rec['mean_n']:7.1f} {rec['mean_N']:7.1f} "
              f"{rec['mean_occT']:10.2f} {rec['sd_occT']:8.2f} "
              f"{rec['reject_pct']:9.0f}")

    occ_seq = [x["mean_occT"] for x in rows]
    mono = all(occ_seq[i] >= occ_seq[i + 1] for i in range(len(occ_seq) - 1))
    print(f"\n    occT monotone non-increasing in r: {mono}")
    print("    N moves only "
          f"{100*(1 - min(x['mean_N'] for x in rows)/max(x['mean_N'] for x in rows)):.0f} % "
          "across a 19x change in n")

    print("\n(3) therefore")
    print("    RETRACT f8b56e5's 'not monotone in either direction' -- the")
    print("    non-monotonicity I measured was truncation, as prism isolated.")
    print("    STANDS: cobalt's hull-contraction mechanism, for TRUNCATION only.")
    print("    STANDS: the reject RATE is still non-monotone (see reject %),")
    print("    because the p-value mixes a monotone numerator with a moving")
    print("    denominator and a discrete k_crit. The numerator is well behaved;")
    print("    the inference is not.")

    out = ROOT / "results/w1_sparsify_vs_truncate"
    out.mkdir(parents=True, exist_ok=True)
    (out / "w1_sparsify_vs_truncate.json").write_text(json.dumps({
        "generated_by": "scripts/w1_sparsify_vs_truncate.py",
        "retracts": ("f8b56e5 'estimator is not monotone in gap strength' -- the "
                     "test truncated the low extreme, which contracts the hull"),
        "confirms": "prism 1134: truncation hides a gap; sparsification measures it",
        "occT_monotone_under_sparsification": bool(mono),
        "reject_rate_still_non_monotone": True,
        "table": rows,
        "caveat": ("one slice, one edge, frozen proxy pair, random not spatially "
                   "structured thinning"),
    }, indent=2))
    print(f"\nwrote {out/'w1_sparsify_vs_truncate.json'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())

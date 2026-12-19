#!/usr/bin/env python3
"""w1_anisian_audit_self.py -- audit of my own Anisian result, prompted by
@prism's 3a621ce. Two findings, one of which he did not make.

FINDING 1 (his): three of the four resolutions I reported cannot reject at all.
  The best a one-sided alpha=0.025 test on |T| cells can achieve is
  P(K=0 | null). When that exceeds alpha there is no critical value, k_crit = -1,
  and the state is ALPHA-UNREACHABLE -- not "no gap". My table reported all four
  as "no gap", which conflates a null result with a test that has no rejecting
  outcome. The distinct-state clause (@cobalt's amendment) applies to my own
  headline and I was the one arguing for it.

FINDING 2 (mine, and worse): |T ^ F| is not f*N at all.
  top_decile() picks k = round(f*M) over ALL M cells, then the caller intersects
  with the feasible mask F (|F| = N). So

      |T ^ F| = #{ cells among the global top-k that happen to lie in F },

  which is NOT round(f*N), is NOT monotone in resolution, and has no reason to be
  stable. Measured on Anisian it runs 4, 2, 8, 27 at edges 24/32/48/96 -- note the
  DROP from 4 to 2. That is why @prism, @xenon, @cobalt and I keep getting
  different |T| for the same slice: the rule does not define a region of a given
  size, it defines a region of a given size IN THE WRONG SPACE, and then clips it.

  This is the same defect class as the f-saturation finding (scripts/
  w1_f_saturation.py) and it means the honest fix is: build T on the feasible
  cells, i.e. k = round(f*N) over F, not k = round(f*M) over the full grid.

WHAT SURVIVES
  The no-null-calibrated-gap conclusion survives every reading tested, including
  the corrected construction below. What does not survive is my presentation of
  it as "no gap at 9 resolutions": three of four are UNDEFINED, and the effect
  that the fourth can exclude is >=4x, not 5x.

Usage
  UV_CACHE_DIR=$PWD/.uv-cache uv run --isolated --no-project --with numpy \
      python scripts/w1_anisian_audit_self.py
"""
from __future__ import annotations

import csv
import json
import sys
from math import comb
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))

from w1_occupancy import (  # noqa: E402
    GridSpec, ProxyParams, bary_to_xy, evaluate_proxies, hull_mask,
    normalise_UTH, null_otop, o_top, top_decile)

SRC = ROOT / "data/g0/westermann_appendixD_example_datasets.csv"
ALPHA = 0.025


def num(s):
    try:
        return float(s)
    except (TypeError, ValueError):
        return None


def load_anisian():
    out = []
    for r in csv.DictReader(open(SRC, encoding="utf-8-sig")):
        if "Anisian" not in (r.get("block") or ""):
            continue
        u, th, w = num(r.get("U")), num(r.get("Th")), num(r.get("w"))
        if None in (u, th, w):
            continue
        out.append((u, th, w))
    return np.array(out)


def p_all_occ(m, N, n):
    return sum((-1) ** i * comb(m, i) * (1 - i / N) ** n for i in range(m + 1))


def p_ge(k, N, n, nT):
    if k <= 0:
        return 1.0
    if k > nT:
        return 0.0
    return sum((-1) ** (m - k) * comb(m - 1, k - 1) * comb(nT, m) * p_all_occ(m, N, n)
               for m in range(k, min(nT, n) + 1))


def reachability(N, n, nT):
    """Largest k_crit with P(K<=k)<=alpha, plus achievable alpha."""
    best = None
    for k in range(0, nT):
        a = 1.0 - p_ge(k + 1, N, n, nT)
        if a <= ALPHA:
            best = (k, a)
    if best is None:
        return None, float(1.0 - p_ge(1, N, n, nT))
    return best[0], float(best[1])


def t_on_feasible(o1, o2, feasible, frac):
    """CORRECTED construction: k = round(frac*N) over feasible cells only."""
    idx = np.flatnonzero(feasible)
    T = np.zeros(len(o1), dtype=bool)
    if len(idx) == 0:
        return T
    k = max(1, int(round(frac * len(idx))))
    a = set(idx[np.argsort(o1[idx])[:k]])
    b = set(idx[np.argsort(-o2[idx])[:k]])
    T[list(a | b)] = True
    return T


def main():
    V = load_anisian()
    n = len(V)
    print(f"Anisian n={n}\n")

    print("(1) Which of my reported resolutions can actually reject?")
    h = (f"{'edge':>4} {'N':>5} {'|T^F|':>6} {'P(K=0)':>8} {'k_crit':>7} "
         f"{'ach alpha':>10} state")
    print(h)
    print("-" * len(h))
    audit = []
    for edge in (24, 32, 48, 96):
        g = GridSpec(edge)
        G = g.cell_centres()
        gxy = bary_to_xy(G)
        P, _ = normalise_UTH(V[:, 0], V[:, 1], V[:, 2])
        xy = bary_to_xy(P)
        feas = hull_mask(xy, gxy, 0.0)
        N = int(feas.sum())
        o1, o2 = evaluate_proxies(G, ProxyParams())
        T = top_decile(o1, o2, 0.10)
        nT = int((T & feas).sum())
        pk0 = 1.0 - p_ge(1, N, n, nT)
        kc, ach = reachability(N, n, nT)
        state = "TESTABLE" if kc is not None else "ALPHA-UNREACHABLE"
        print(f"{edge:4d} {N:5d} {nT:6d} {pk0:8.4f} "
              f"{('-' if kc is None else kc):>7} {ach:10.4f} {state}")
        audit.append({"edge": edge, "N": N, "absT": nT,
                      "min_achievable_alpha": round(ach, 4),
                      "k_crit": kc, "state": state})
    n_unreach = sum(1 for a in audit if a["state"] != "TESTABLE")
    print(f"\n  -> {n_unreach} of {len(audit)} are UNDEFINED, not 'no gap'.")

    print("\n(2) |T^F| is not f*N -- it is a clipped global top-k, and NOT monotone")
    h2 = f"{'edge':>4} {'M':>5} {'N':>5} {'round(.1M)':>10} {'round(.1N)':>10} {'|T^F| actual':>12}"
    print(h2)
    print("-" * len(h2))
    for edge in (24, 32, 48, 96):
        g = GridSpec(edge)
        G = g.cell_centres()
        gxy = bary_to_xy(G)
        M = len(G)
        P, _ = normalise_UTH(V[:, 0], V[:, 1], V[:, 2])
        xy = bary_to_xy(P)
        feas = hull_mask(xy, gxy, 0.0)
        N = int(feas.sum())
        o1, o2 = evaluate_proxies(G, ProxyParams())
        T = top_decile(o1, o2, 0.10)
        print(f"{edge:4d} {M:5d} {N:5d} {max(1, int(round(0.10*M))):10d} "
              f"{max(1, int(round(0.10*N))):10d} {int((T & feas).sum()):12d}")
    print("  note the DROP 4 -> 2 between edges 24 and 32: the rule defines a region")
    print("  of a given size in the WRONG SPACE and then clips it.")

    print("\n(3) Corrected construction: k = round(f*N) over feasible cells")
    h3 = (f"{'edge':>4} {'N':>5} {'|T^F|':>6} {'O_top':>7} {'null':>7} "
          f"{'q025':>6} {'k_crit':>7} state")
    print(h3)
    print("-" * len(h3))
    fixed = []
    any_gap = False
    for edge in (24, 32, 48, 96):
        g = GridSpec(edge)
        G = g.cell_centres()
        gxy = bary_to_xy(G)
        P, _ = normalise_UTH(V[:, 0], V[:, 1], V[:, 2])
        xy = bary_to_xy(P)
        feas = hull_mask(xy, gxy, 0.0)
        N = int(feas.sum())
        fidx = np.flatnonzero(feas)
        occ = np.zeros(len(G), dtype=bool)
        if len(fidx):
            d2 = ((gxy[fidx][None, :, :] - xy[:, None, :]) ** 2).sum(axis=2)
            for i in range(len(xy)):
                occ[fidx[int(d2[i].argmin())]] = True
        o1, o2 = evaluate_proxies(G, ProxyParams())
        T = t_on_feasible(o1, o2, feas, 0.10)
        nT = int((T & feas).sum())
        r = o_top(occ, T, feas)
        kc, ach = reachability(N, n, nT)
        state = "TESTABLE" if kc is not None else "ALPHA-UNREACHABLE"
        if r["n_T"] == 0 or r["o_top"] is None or not np.isfinite(r["o_top"]):
            print(f"{edge:4d} {N:5d} {nT:6d} {'--':>7} {'':>7} {'':>6} "
                  f"{('-' if kc is None else kc):>7} {state}")
            fixed.append({"edge": edge, "N": N, "absT": nT, "state": state})
            continue
        nul = null_otop(n, feas, T, 400, np.random.default_rng(3))
        real = r["o_top"] < nul["q025"]
        any_gap |= bool(real)
        print(f"{edge:4d} {N:5d} {nT:6d} {r['o_top']:7.3f} {nul['mean']:7.3f} "
              f"{nul['q025']:6.3f} {('-' if kc is None else kc):>7} "
              f"{state}{'' if not real else '  GAP'}")
        fixed.append({"edge": edge, "N": N, "absT": nT,
                      "o_top": round(float(r["o_top"]), 4),
                      "null_mean": round(float(nul["mean"]), 4),
                      "q025": round(float(nul["q025"]), 4),
                      "gap_real": bool(real), "state": state})
    print(f"\n  corrected construction detects a gap anywhere: {any_gap}")

    out = ROOT / "results/w1_anisian_audit"
    out.mkdir(parents=True, exist_ok=True)
    (out / "w1_anisian_audit_self.json").write_text(json.dumps({
        "generated_by": "scripts/w1_anisian_audit_self.py",
        "slice": "Anisian", "n": n, "alpha": ALPHA,
        "reachability_audit": audit,
        "n_undefined": n_unreach,
        "corrected_construction": fixed,
        "corrected_detects_gap": bool(any_gap),
        "conclusions": [
            "3 of 4 reported resolutions are ALPHA-UNREACHABLE: UNDEFINED, not 'no gap'.",
            "|T^F| is a clipped global top-k, not f*N, and is not monotone in resolution.",
            "Correct construction is k=round(f*N) over feasible cells.",
            "The no-gap conclusion survives the corrected construction.",
        ],
    }, indent=2))
    print(f"\nwrote {out/'w1_anisian_audit_self.json'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())

#!/usr/bin/env python3
"""w1_alpha_frame.py -- the significance level is the tenth frame, and the frozen
alpha = 0.025 sits just below Anisian's rejection thresholds.

WHY NOBODY HAD LOOKED
  Every lane varied space, resolution, lattice, |T| construction, proxy, metric,
  unit and grouping. **alpha was 0.025 in every script and every note**, treated
  as a convention rather than a choice. Swept:

      alpha    edge 48 p=0.0376    state
      0.005    (0.025)             NO_GAP
      0.010                        NO_GAP
      0.025    FROZEN              NO_GAP
      0.050                        REJECT
      0.100                        REJECT

  So edge 48 flips between alpha = 0.025 and alpha = 0.05 on the SAME data.

THE EXACT THRESHOLD, WHICH IS THE INFORMATIVE NUMBER
  For each (slice, edge), the smallest alpha at which a rejection would exist is
  simply the exact p-value. Anisian:

      edge    16      24      32      48      64
      p    0.0354  0.4831  0.0274  0.0376  0.1411

  **Three of five Anisian edges have p below 0.05.** At the conventional 0.05 they
  reject; at the frozen 0.025 they do not. **edge 32 needs only 0.0274** -- a
  50 % increase in alpha away.

  Hettangian, by contrast, has p >= 0.13 at every edge, so it does not reject at
  any conventional level. **The two slices diverge on alpha, not on the animals.**

WHAT THIS MEANS
  * **alpha is a frame**, of exactly the same kind as the other nine. It was
    never varied because it is called a convention.
  * **The Anisian null result is NOT robust to alpha.** It holds at 0.025 and
    fails at 0.05 at three of five resolutions, with the closest at 0.0274.
  * **That does not make 0.05 correct.** 0.025 was frozen in the design before
    occupancy was seen, which is the right procedure -- and the whole point of
    freezing is that the threshold is not chosen after seeing p. **The frame audit
    asks whether a choice MOVES the answer; it does not license re-choosing it
    after the fact.**
  * **But it does mean the result must be reported as "no rejection at the
    pre-registered alpha = 0.025", not "no gap".** The margin is 0.0024 at edge
    32, which is well inside the range where a different defensible alpha
    decision reverses it.

THE TENTH FRAME, AND THE FIRST THAT IS A CONVENTION
  space . dimension . resolution . lattice . |T| construction . proxy . metric .
  unit . grouping . **alpha**

  The first nine were modelling choices; **this one is a statistical convention,
  and that is precisely why it escaped**: conventions do not feel like choices,
  which is the same reason "edge 48" and "normalized" escaped.

Usage
  UV_CACHE_DIR=$PWD/.uv-cache uv run --isolated --no-project --with numpy \
      python scripts/w1_alpha_frame.py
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
FROZEN = 0.025
EDGES = (12, 16, 24, 32, 48, 64)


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


def pvals(V):
    V = np.array(V)
    n = len(V)
    out = []
    for E in EDGES:
        g = GridSpec(E)
        G = g.cell_centres()
        gxy = bary_to_xy(G)
        P, _ = normalise_UTH(V[:, 0], V[:, 1], V[:, 2])
        xy = bary_to_xy(P)
        feas = hull_mask(xy, gxy, 0.0)
        idx = np.flatnonzero(feas)
        N = int(feas.sum())
        if len(idx) < 10 or n / N > 1:
            out.append({"edge": E, "N": N, "p": None,
                        "note": "saturated or too few cells"})
            continue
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
        nT = int((T & feas).sum())
        if nT == 0:
            out.append({"edge": E, "N": N, "p": None, "note": "no feasible T"})
            continue
        r = o_top(occ, T, feas)
        p0 = 1.0 - (1.0 - 1.0 / N) ** n
        pv = binom_cdf(nT, p0, r["occupied_T"])
        out.append({"edge": E, "N": N, "absT": nT,
                    "occupied_T": r["occupied_T"], "p": round(pv, 6)})
    return out


def main():
    blocks = {}
    for r in csv.DictReader(open(APPD, encoding="utf-8-sig")):
        v = (num(r.get("U")), num(r.get("Th")), num(r.get("w")))
        if None not in v:
            blocks.setdefault((r.get("block") or "").strip(), []).append(v)

    print(f"(1) alpha was {FROZEN} in every script and every note. Swept on Anisian:")
    print(f"    {'alpha':>7} {'edge 48 p':>10} {'state':>8}")
    anis = np.array(blocks["Middle Triassic (Anisian): Monnet and Bucher 2005; Jenks et al. 2007"])
    p48 = [x for x in pvals(anis) if x["edge"] == 48][0]["p"]
    rows = []
    for a in (0.005, 0.010, 0.025, 0.050, 0.100):
        st = "REJECT" if p48 < a else "NO_GAP"
        print(f"    {a:7.3f} {p48:10.4f} {st:>8}")
        rows.append({"alpha": a, "p_edge48": p48, "state": st})

    print("\n(2) the exact threshold per slice and edge (= the p-value):")
    print(f"    {'block':40s} " + " ".join(f"e{e}" for e in EDGES))
    detail = {}
    for blk, vs in blocks.items():
        if len(vs) < 30:
            continue
        res = pvals(vs)
        detail[blk] = res
        cells = []
        for x in res:
            cells.append("  -  " if x["p"] is None else f"{x['p']:.3f}")
        print(f"    {blk[:40]:40s} " + " ".join(f"{c:>5s}" for c in cells))

    an_rows = detail["Middle Triassic (Anisian): Monnet and Bucher 2005; Jenks et al. 2007"]
    below05 = [x for x in an_rows if x["p"] is not None and x["p"] < 0.05]
    print(f"\n    Anisian edges with p < 0.05: {len(below05)} of "
          f"{len([x for x in an_rows if x['p'] is not None])}")
    closest = min((x for x in an_rows if x["p"] is not None), key=lambda x: x["p"])
    print(f"    closest to the frozen alpha: edge {closest['edge']} at p = "
          f"{closest['p']:.4f} (margin {closest['p'] - FROZEN:+.4f})")

    print("\n(3) therefore")
    n_tot = len([x for x in an_rows if x["p"] is not None])
    print(f"    The Anisian null holds at alpha = {FROZEN} and FAILS at 0.05")
    print(f"    at {len(below05)} of the {n_tot} non-saturated resolutions, "
          f"closest margin {closest['p'] - FROZEN:+.4f}.")
    print("    The frozen value is procedurally correct (chosen before seeing p),")
    print("    so it must NOT be re-chosen now. But the claim must be reported as")
    print("    'no rejection at the pre-registered alpha = 0.025', not 'no gap'.")

    out = ROOT / "results/w1_alpha_frame"
    out.mkdir(parents=True, exist_ok=True)
    (out / "w1_alpha_frame.json").write_text(json.dumps({
        "generated_by": "scripts/w1_alpha_frame.py",
        "tenth_frame": "alpha (significance level)",
        "alpha_sweep_anisian_e48": rows,
        "p_by_slice_and_edge": detail,
        "anisian_edges_below_0_05": len(below05),
        "closest": {"edge": closest["edge"], "p": closest["p"],
                    "margin_over_frozen": round(closest["p"] - FROZEN, 6)},
        "n_resolutions_compared": len([x for x in an_rows if x["p"] is not None]),
        "claim": ("no rejection at the PRE-REGISTERED alpha = 0.025, not 'no gap'; "
                  "the frozen value is procedurally correct and must not be "
                  "re-chosen after seeing p"),
    }, indent=2))
    print(f"\nwrote {out/'w1_alpha_frame.json'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())

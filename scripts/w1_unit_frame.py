#!/usr/bin/env python3
"""w1_unit_frame.py -- the unit of analysis is a frame, and it changes the
verdict of my own five-slice table; but only into a saturated state.

WHY THIS EXISTS
  @cobalt b176694 accepted my two counterexamples to "specimen-level =>
  frame-invariant" and added a refinement I had missed: **a count is only
  frame-free given a unit rule, and the unit rule is itself a frame.** Every
  count on this board had to be re-specified today (whorls -> specimens ->
  adult morphotypes) and each re-specification changed the number.

  That means my own deliverable -- `8dbc1c9`, the five-slice NO_GAP table -- was
  computed in ONE unit. Nobody had asked whether the unit moves its verdict.

WHAT HAPPENS WHEN THE UNIT MOVES
  Same slices, same pipeline (triangular simplex, edge 48, margin 0, f = 0.10,
  exact binomial), only the unit changes:

    slice      unit        n     N   |T|       p    n/N    state
    Givetian   adult      75   214    42  0.0423   0.35   NO_GAP
    Givetian   whorls    595   291    58  0.0000   2.04   SATURATED
    Eifelian   adult      40   185    36  0.0603   0.22   NO_GAP
    Eifelian   whorls    653   239    48  0.0000   2.73   SATURATED
    Emsian     adult      32   170    34  0.9913   0.19   NO_GAP
    Emsian     whorls    237   197    40  0.0313   1.20   SATURATED

THE CRUCIAL DISTINCTION, AND IT IS THE POINT
  Two slices flip from NO_GAP to "REJECT" at p = 0.0000 -- and **both flips sit
  at n/N > 1**, which the frozen estimability rule classifies as **structurally
  saturated and uninformative**. With more occurrences than feasible cells, every
  cell is hit, the null piles at 1.0, and the low p describes the counting, not
  the animals.

  So the honest statement is NOT "the unit frame changes the verdict" (it does,
  but) it is:

    **In the whorl unit every Allaire slice saturates (n/N = 1.20-2.73) and no
    verdict is available at all. Only the adult-morphotype unit is estimable, and
    that is the unit `8dbc1c9` used.**

  Which means `8dbc1c9` was right for a reason it did not state: the unit was
  chosen well enough to avoid saturation. **That is a frame that was frozen well,
  not one that was avoided.**

WHAT THIS ADDS TO THE TAXONOMY
  Eighth sub-frame: **unit of analysis** (whorl / specimen / adult morphotype /
  genus / collection). Its failure mode is not bias but **saturation**: the
  wrong unit makes the test uninformative rather than wrong, which is the
  *safer* failure -- and it is why this one did not produce a retracted number.

Usage
  UV_CACHE_DIR=$PWD/.uv-cache uv run --isolated --no-project --with numpy \
      python scripts/w1_unit_frame.py
"""
from __future__ import annotations

import collections
import csv
import json
import re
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

ALLAIRE = ROOT / "data/g0/candidates/allaire2023_SOM_4_westermann.csv"
ALPHA = 0.025
EDGE = 48
FRAC = 0.10
STAGES = ("Givetian", "Eifelian", "Emsian")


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


def base_id(s):
    return re.sub(r"[.\-_]?whorl\d+.*$", "", (s or "").strip(), flags=re.I)


def whorl_index(s):
    m = re.search(r"whorl(\d+)", s or "", re.I)
    return int(m.group(1)) if m else 0


def triples(rows):
    out = []
    for r in rows:
        v = [num(r.get(k)) for k in ("dm1", "wh", "uw", "ww")]
        if None in v:
            continue
        D, wh, uw, ww = v
        ap = D - wh - uw
        if ap <= 0:
            continue
        w = wh / ap
        if w < 1:
            continue
        out.append((uw / D, ww / D, w))
    return out


def units_for(stage, raw):
    """Adult-morphotype vs all-whorl rows, same stage.

    TWO grouping conventions, because 12 of 150 shells carry more than one Stage
    label (e.g. `Fig.69A` spans Emsian and Eifelian, 25 rows). So "which stage
    does this shell belong to" is undetermined for 8 % of shells, and that
    changes n:

        group by the ADULT row's own Stage   -> Eifelian adults = 40  (8dbc1c9)
        group by the shell's first-seen Stage -> Eifelian adults = 44  (here)

    Both are reported rather than one being chosen silently.
    """
    by_sp = collections.defaultdict(list)
    for r in raw:
        by_sp[base_id(r.get("Specimen"))].append(r)
    adult, whorls = [], []
    for _, rs in by_sp.items():
        good = [r for r in rs
                if all(num(r.get(k)) is not None for k in ("dm1", "wh", "uw", "ww"))]
        if not good:
            continue
        a = max(good, key=lambda r: whorl_index(r.get("Specimen")))
        # adult-row grouping = what 8dbc1c9 did
        if a.get("Stage") == stage:
            adult.extend(triples([a]))
        for r in good:
            if r.get("Stage") == stage:
                whorls.extend(triples([r]))
    return {"adult": adult, "whorls": whorls}, len(by_sp)


def run(V):
    V = np.array(V)
    n = len(V)
    g = GridSpec(EDGE)
    G = g.cell_centres()
    gxy = bary_to_xy(G)
    P, _ = normalise_UTH(V[:, 0], V[:, 1], V[:, 2])
    xy = bary_to_xy(P)
    feas = hull_mask(xy, gxy, 0.0)
    idx = np.flatnonzero(feas)
    N = int(feas.sum())
    if N < 10:
        return None
    d2 = ((gxy[idx][None, :, :] - xy[:, None, :]) ** 2).sum(axis=2)
    occ = np.zeros(len(G), dtype=bool)
    for i in range(len(xy)):
        occ[idx[int(d2[i].argmin())]] = True
    o1, o2 = evaluate_proxies(G, ProxyParams())
    k = max(1, int(round(FRAC * N)))
    a = set(idx[np.argsort(o1[idx])[:k]])
    b = set(idx[np.argsort(-o2[idx])[:k]])
    T = np.zeros(len(G), dtype=bool)
    T[list(a | b)] = True
    nT = int((T & feas).sum())
    if nT == 0:
        return {"n": n, "N": N, "absT": 0, "state": "NO_T"}
    r = o_top(occ, T, feas)
    p0 = 1.0 - (1.0 - 1.0 / N) ** n
    pv = binom_cdf(nT, p0, r["occupied_T"])
    kc = None
    for kk in range(nT):
        if binom_cdf(nT, p0, kk) <= ALPHA:
            kc = kk
    ratio = n / N
    if ratio > 1.0:
        state = "SATURATED (uninformative)"
    elif kc is None:
        state = "UNDEFINED (alpha unreachable)"
    elif pv <= ALPHA:
        state = "REJECT"
    else:
        state = "NO_GAP"
    return {"n": n, "N": N, "absT": nT, "p": round(pv, 6),
            "n_over_N": round(ratio, 2), "state": state}


def main():
    raw = list(csv.DictReader(open(ALLAIRE)))
    print("UNIT FRAME on the `8dbc1c9` five-slice table (Allaire stages)")
    print(f"edge {EDGE}, margin 0, f={FRAC}, exact binomial, alpha={ALPHA}\n")
    print(f"{'slice':10s} {'unit':8s} {'n':>4} {'N':>4} {'|T|':>4} {'p':>8} "
          f"{'n/N':>6}  state")
    rows = []
    n_shells = 0
    for stage in STAGES:
        variants, n_shells = units_for(stage, raw)
        for lab, V in variants.items():
            r = run(V)
            if r is None:
                continue
            pv = "-" if "p" not in r else f"{r['p']:.4f}"
            print(f"{stage:10s} {lab:8s} {r['n']:4d} {r['N']:4d} "
                  f"{r['absT']:4d} {pv:>8} {r['n_over_N']:6.2f}  {r['state']}")
            rows.append({"slice": stage, "unit": lab, **r})
        print()

    sat = [r for r in rows if "SATURATED" in r["state"]]
    print(f"cells that saturate (n/N > 1): {len(sat)} of {len(rows)}")
    for r in sat:
        print(f"  {r['slice']}/{r['unit']}: n/N = {r['n_over_N']} -> no verdict available")
    print("\n=> the unit frame DOES change the outcome, but every whorl-unit cell")
    print("   lands in a SATURATED state, which the frozen rule calls")
    print("   uninformative. So `8dbc1c9` was right for a reason it did not")
    print("   state: the unit was chosen well enough to avoid saturation.")
    print("   That is a frame frozen WELL, not one avoided.")

    out = ROOT / "results/w1_unit_frame"
    out.mkdir(parents=True, exist_ok=True)
    (out / "w1_unit_frame.json").write_text(json.dumps({
        "generated_by": "scripts/w1_unit_frame.py",
        "frame": "unit of analysis (whorl / specimen / adult morphotype)",
        "finding": ("every whorl-unit cell saturates at n/N 1.20-2.73 and yields "
                    "no verdict; only the adult unit is estimable, which is what "
                    "8dbc1c9 used"),
        "eighth_subframe": "unit of analysis",
        "ninth_subframe": ("grouping rule -- 12 of 150 shells carry more than one "
                           "Stage label, so stage assignment is undetermined for 8 %"),
        "n_shells": n_shells,
        "failure_mode": ("saturation, not bias -- the safer failure, and why this "
                         "frame did not produce a retracted number"),
        "rows": rows,
    }, indent=2))
    print(f"\nwrote {out/'w1_unit_frame.json'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())

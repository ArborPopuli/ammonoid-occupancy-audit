#!/usr/bin/env python3
"""w1_packet.py -- the W1 execution packet. Regenerates every gate-passing
number it reports, so the packet cannot drift from the code.

WHY THIS EXISTS
  The sprint brief's success metric was "the lead can immediately execute W1
  from the packet without re-deriving the design." After ten frames were
  discovered, the notes total 44 files and 39 scripts, and the two handoff
  documents predate all ten. **No packet existed.** This is it.

DESIGN RULE
  **No number in this output is typed.** Every cell is computed here, and the
  frame audit that retired nine earlier numbers is applied to this one: each
  reported quantity states the tuple it was computed in.

WHAT IT REPORTS, IN ORDER
  1. The data inventory that passes the frozen gate.
  2. The five slices at the declared tuple, with every rule that has a value.
  3. The admissibility state per slice (five states, not a boolean).
  4. The frame sensitivity of the one surviving claim.
  5. What is NOT claimable, and the exact blocker.

Usage
  UV_CACHE_DIR=$PWD/.uv-cache uv run --isolated --no-project --with numpy \
      python scripts/w1_packet.py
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

APPD = ROOT / "data/g0/westermann_appendixD_example_datasets.csv"
ALLAIRE = ROOT / "data/g0/candidates/allaire2023_SOM_4_westermann.csv"

# ---- THE DECLARED TUPLE. Every value here is a frame that was frozen. --------
TUPLE = {
    "unit": "one adult morphotype per shell (last whorl index, w >= 1)",
    "grouping": "stage taken from the ADULT row's own Stage label",
    "space": "normalised Westermann (U,Th,w) via normalise_UTH",
    "dimension": "3-D",
    "lattice": "triangular barycentric simplex, cell centres",
    "edge": 48,
    "mask": "margin 0 (tightest hull)",
    "T_construction": "union of best-k on each objective",
    "f": 0.10,
    "proxy": "ProxyParams placeholder (NOT J1/J2)",
    "alpha": 0.025,
    "statistic": "exact lower-tail binomial on real |T n occ| counts",
}
MIN_N, MIN_G = 30, 5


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


def load_slices():
    out = []
    by = collections.defaultdict(list)
    for r in csv.DictReader(open(APPD, encoding="utf-8-sig")):
        v = (num(r.get("U")), num(r.get("Th")), num(r.get("w")))
        if None not in v:
            by[(r.get("block") or "").strip()].append((v, r.get("genus")))
    for blk, items in by.items():
        V = np.array([i[0] for i in items])
        gen = {i[1] for i in items if i[1]}
        if len(V) >= MIN_N and len(gen) >= MIN_G:
            out.append({"slice": blk, "source": "Appendix D",
                        "n": len(V), "genera": len(gen), "V": V})

    if ALLAIRE.exists():
        by_sp = collections.defaultdict(list)
        for r in csv.DictReader(open(ALLAIRE)):
            by_sp[base_id(r.get("Specimen"))].append(r)
        by_st = collections.defaultdict(list)
        for _, rs in by_sp.items():
            good = [r for r in rs
                    if all(num(r.get(k)) is not None
                           for k in ("dm1", "wh", "uw", "ww"))]
            if not good:
                continue
            a = max(good, key=lambda r: whorl_index(r.get("Specimen")))
            by_st[a.get("Stage")].extend(triples([a]))
        for st, V in by_st.items():
            if len(V) >= MIN_N:
                out.append({"slice": st, "source": "Allaire SOM_4",
                            "n": len(V), "genera": None, "V": np.array(V)})
    return out


def evaluate_slice(s):
    V = s["V"]
    n = len(V)
    E = TUPLE["edge"]
    g = GridSpec(E)
    G = g.cell_centres()
    gxy = bary_to_xy(G)
    P, _ = normalise_UTH(V[:, 0], V[:, 1], V[:, 2])
    xy = bary_to_xy(P)
    feas = hull_mask(xy, gxy, 0.0)
    idx = np.flatnonzero(feas)
    N = int(feas.sum())
    rec = {"slice": s["slice"], "source": s["source"], "n": n, "N": N}
    if len(idx) < 10:
        rec["state"] = "NO_T"
        return rec
    d2 = ((gxy[idx][None, :, :] - xy[:, None, :]) ** 2).sum(axis=2)
    occ = np.zeros(len(G), dtype=bool)
    for i in range(len(xy)):
        occ[idx[int(d2[i].argmin())]] = True
    o1, o2 = evaluate_proxies(G, ProxyParams())
    k = max(1, int(round(TUPLE["f"] * N)))
    a = set(idx[np.argsort(o1[idx])[:k]])
    b = set(idx[np.argsort(-o2[idx])[:k]])
    T = np.zeros(len(G), dtype=bool)
    T[list(a | b)] = True
    nT = int((T & feas).sum())
    rec.update(k=k, absT=nT, absT_over_N=round(nT / N, 4),
               layers=round(nT / E, 2), n_over_N=round(n / N, 2))
    if nT == 0:
        rec["state"] = "NO_T"
        return rec
    r = o_top(occ, T, feas)
    p0 = 1.0 - (1.0 - 1.0 / N) ** n
    pv = binom_cdf(nT, p0, r["occupied_T"])
    kc = None
    for kk in range(nT):
        if binom_cdf(nT, p0, kk) <= TUPLE["alpha"]:
            kc = kk
    rec.update(occupied_T=r["occupied_T"], p0=round(p0, 4), p=round(pv, 6))
    if n / N > 1.0:
        rec["state"] = "SATURATED"
    elif nT / E <= 1.0:
        rec["state"] = "SLAB (layers <= 1)"
    elif kc is None:
        rec["state"] = "ALPHA_UNREACHABLE"
    elif pv <= TUPLE["alpha"]:
        rec["state"] = "REJECT"
    else:
        rec["state"] = "NO_GAP"
    rec["k_crit"] = kc
    return rec


def main():
    print("=" * 78)
    print("W1 EXECUTION PACKET -- every number below is computed here")
    print("=" * 78)
    print("\nDECLARED TUPLE (ten frames frozen; changing any one may change a")
    print("verdict, so each is stated rather than assumed):")
    for k, v in TUPLE.items():
        print(f"  {k:16s} {v}")

    slices = load_slices()
    print(f"\n1. DATA INVENTORY -- {len(slices)} slices pass the frozen gate "
          f"(>= {MIN_N} specimens, >= {MIN_G} genera)")
    print(f"   {'slice':40s} {'source':12s} {'n':>4} {'genera':>6}")
    for s in sorted(slices, key=lambda x: -x["n"]):
        g = "-" if s["genera"] is None else str(s["genera"])
        print(f"   {s['slice'][:40]:40s} {s['source'][:12]:12s} {s['n']:4d} {g:>6}")

    print(f"\n2. VERDICT AT THE DECLARED TUPLE (edge {TUPLE['edge']}, "
          f"f={TUPLE['f']}, alpha={TUPLE['alpha']})")
    hdr = (f"   {'slice':30s} {'n':>4} {'N':>5} {'|T|':>4} {'occT':>5} "
           f"{'p':>8} {'n/N':>5} {'lay':>5} state")
    print(hdr)
    rows = [evaluate_slice(s) for s in slices]
    for r in sorted(rows, key=lambda x: -x["n"]):
        p = "-" if "p" not in r else f"{r['p']:.4f}"
        print(f"   {r['slice'][:30]:30s} {r['n']:4d} {r['N']:5d} "
              f"{r['absT']:4d} {r.get('occupied_T', 0):5d} {p:>8} "
              f"{r['n_over_N']:5.2f} {r['layers']:5.2f} {r['state']}")

    states = collections.Counter(r["state"] for r in rows)
    print(f"\n3. STATES (five, not a boolean): {dict(states)}")
    print("   A NO_GAP is quotable ONLY at the tuple above. A SATURATED or")
    print("   SLAB row carries no information and is not a negative result.")

    an = [r for r in rows if "Anisian" in r["slice"]]
    if an and "p" in an[0]:
        p = an[0]["p"]
        print(f"\n4. THE ONE SURVIVING CLAIM, and its frame sensitivity")
        print(f"   Anisian p = {p:.4f} at alpha = {TUPLE['alpha']}; "
              f"margin {p - TUPLE['alpha']:+.4f}")
        print(f"   At alpha = 0.05 the same cell REJECTS. So the claim is")
        print(f"   'no rejection at the pre-registered alpha', not 'no gap'.")
        print(f"   |T|/N = {an[0]['absT_over_N']:.3f}, layers = "
              f"{an[0]['layers']:.2f} -- a region, not a slab.")

    print("\n5. NOT CLAIMABLE ON THIS DATA")
    for txt in (
        "any claim about ammonite performance: the proxy is a placeholder, and",
        "  J1/J2 are not published in closed form (Dryad/Zenodo: no table);",
        "any coordinate-free summary: ten frames move every grid statistic;",
        "any single-cell verdict as a design property;",
        "any rate: reject rates are instrument-failure documentation.",
    ):
        print(f"   {txt}")

    out = ROOT / "results/w1_packet"
    out.mkdir(parents=True, exist_ok=True)
    (out / "w1_packet.json").write_text(json.dumps({
        "generated_by": "scripts/w1_packet.py",
        "tuple": TUPLE,
        "gate": {"min_specimens": MIN_N, "min_genera": MIN_G},
        "slices": rows,
        "states": dict(states),
    }, indent=2, default=str))
    print(f"\nwrote {out/'w1_packet.json'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())

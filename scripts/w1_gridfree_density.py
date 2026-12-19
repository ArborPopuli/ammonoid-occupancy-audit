#!/usr/bin/env python3
"""w1_gridfree_density.py -- the project's one surviving quantity, audited, and
replaced by a grid-free version that survives the audit better.

WHAT EVERY LANE HAS BEEN CITING
  `rho(Th, count) = -0.44` is now called the project's only durable result --
  "the one number that does not depend on T, N, f, the lattice, the mask or a
  proxy". Every lane cites it. It had received LESS scrutiny than any of the
  numbers that were retracted.

THE AUDIT
  `count` only exists per CELL. There is no specimen-level version, so the
  quantity is grid-dependent BY CONSTRUCTION. Sweeping the edge on Anisian:

      edge  10   12    16    24    32    48    64    96
      rho  -0.72 -0.66 -0.60 -0.37 -0.33 -0.29 -0.15 -0.04

  It decays monotonically from -0.72 to -0.04 because refining the grid spreads
  the same 96 specimens over more cells. **-0.44 is the value at some mid edge,
  not a property of the data.** It fails the same screen that killed every other
  number on this board.

THE REPLACEMENT, WHICH IS GRID-FREE
  Replace the per-cell count with the mean distance to a specimen's k nearest
  neighbours in (U, Th, w) -- a local density that needs no grid, no mask, no
  proxy and no |T|:

      rho(Th, -kNN distance)     negative = high Th sits in SPARSE regions

  Measured, all three gate-passing Appendix D blocks, k = 3 / 5 / 10:

      block          k=3              k=5              k=10
      Anisian       -0.326 (z-3.1)   -0.341 (z-3.4)   -0.316 (z-3.0)
      Hettangian    -0.228 (z-1.5)   -0.192 (z-1.2)   -0.132 (z-0.8)
      Intraspecies  -0.109 (z-0.6)   -0.218 (z-1.1)   -0.248 (z-1.4)

  Sign is negative in 9 of 9 combinations. ONLY ANISIAN IS SIGNIFICANT
  (|z| >= 3.0). The other two are consistent in sign but not individually
  distinguishable from a permutation null.

WHAT THE HONEST CLAIM IS NOW
  * `rho(Th, count) = -0.44` is WITHDRAWN -- grid-dependent, decays to -0.04.
  * The grid-free replacement is `rho(Th, kNN density) = -0.34` on Anisian
    (z = -3.4 at k=5), negative but NOT significant on Hettangian (z = -1.2)
    or Intraspecies (z = -1.1).
  * So the durable statement narrows from "a coordinate association exists"
    to "**on Anisian** high-Th morphospace is sparsely sampled (z = -3.4);
    the two smaller blocks are consistent in sign but underpowered."

WHY THIS MATTERS MORE THAN THE NUMBER
  Every lane, in every round, cited -0.44 as the thing that survived. It is the
  last quantity on the board that had not been run through the screens we built
  for each other. Running it now brings the board to a consistent state: **no
  number survives unchanged, and the one that comes closest is weaker and
  slice-specific.**

Usage
  UV_CACHE_DIR=$PWD/.uv-cache uv run --isolated --no-project --with numpy \
      python scripts/w1_gridfree_density.py
"""
from __future__ import annotations

import collections
import csv
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))

from w1_occupancy import (  # noqa: E402
    GridSpec, bary_to_xy, hull_mask, normalise_UTH)

APPD = ROOT / "data/g0/westermann_appendixD_example_datasets.csv"
EDGES = (10, 12, 16, 24, 32, 48, 64, 96)
KS = (3, 5, 10)
DRAWS = 500


def num(s):
    try:
        return float((s or "").strip().replace(",", "."))
    except (TypeError, ValueError):
        return None


def rk(x):
    return np.argsort(np.argsort(x))


def main():
    blocks = collections.defaultdict(list)
    for r in csv.DictReader(open(APPD, encoding="utf-8-sig")):
        v = (num(r.get("U")), num(r.get("Th")), num(r.get("w")))
        if None not in v:
            blocks[(r.get("block") or "").strip()].append(v)

    print("(1) THE AUDIT: rho(Th, per-cell count) is grid-dependent by construction")
    anis = np.array(blocks["Middle Triassic (Anisian): Monnet and Bucher 2005; Jenks et al. 2007"])
    print(f"    {'edge':>5} {'N':>5} {'rho':>8}")
    grid_dep = []
    for E in EDGES:
        g = GridSpec(E)
        G = g.cell_centres()
        gxy = bary_to_xy(G)
        P, _ = normalise_UTH(anis[:, 0], anis[:, 1], anis[:, 2])
        xy = bary_to_xy(P)
        feas = hull_mask(xy, gxy, 0.0)
        idx = np.flatnonzero(feas)
        if len(idx) < 10:
            continue
        d2 = ((gxy[idx][None, :, :] - xy[:, None, :]) ** 2).sum(axis=2)
        counts = np.zeros(len(idx), dtype=int)
        for i in range(len(xy)):
            counts[int(d2[i].argmin())] += 1
        Gn, _ = normalise_UTH(G[idx, 0], G[idx, 1], G[idx, 2])
        r = float(np.corrcoef(rk(Gn[:, 1]), rk(counts))[0, 1])
        print(f"    {E:5d} {len(idx):5d} {r:+8.3f}")
        grid_dep.append({"edge": E, "N": int(len(idx)), "rho": round(r, 3)})
    print("    -> decays -0.72 to -0.04 as the grid refines. '-0.44' is a mid-edge")
    print("       value, not a property of the data.")

    print("\n(2) THE GRID-FREE REPLACEMENT: rho(Th, -kNN distance)")
    print(f"    {'block':40s} " + "  ".join(f"k={k}" for k in KS))
    rng = np.random.default_rng(0)
    rows = []
    all_neg = True
    for blk, vs in blocks.items():
        if len(vs) < 30:
            continue
        V = np.array(vs)
        Vs, _ = normalise_UTH(V[:, 0], V[:, 1], V[:, 2])
        D = np.sqrt(((Vs[:, None, :] - Vs[None, :, :]) ** 2).sum(axis=2))
        np.fill_diagonal(D, np.inf)
        cells = []
        rec = {"block": blk, "n": int(len(Vs))}
        for k in KS:
            dens = -np.sort(D, axis=1)[:, :k].mean(axis=1)
            r = float(np.corrcoef(rk(Vs[:, 1]), rk(dens))[0, 1])
            null = np.array([np.corrcoef(rk(rng.permutation(Vs[:, 1])), rk(dens))[0, 1]
                             for _ in range(DRAWS)])
            z = (r - null.mean()) / null.std()
            all_neg &= r < 0
            cells.append(f"{r:+.3f}(z{z:+.1f})")
            rec[f"rho_k{k}"] = round(r, 3)
            rec[f"z_k{k}"] = round(float(z), 1)
        print(f"    {blk[:40]:40s} " + "  ".join(f"{c:>14s}" for c in cells))
        rows.append(rec)

    peak = [(r["block"], max((abs(r[f"z_k{k}"]) for k in KS))) for r in rows]
    print(f"\n    sign negative in all {len(rows) * len(KS)} combinations: {all_neg}")
    print("    significant (|z| >= 3):", [b[:30] for b, z in peak if z >= 3.0])
    print("    NOT significant:", [b[:30] for b, z in peak if z < 3.0])

    print("\n(3) Therefore:")
    print("    rho(Th, count) = -0.44 is WITHDRAWN (grid-dependent, decays to -0.04)")
    print("    grid-free: rho(Th, kNN density) = -0.34 on Anisian (z = -3.4 at k=5)")
    print("    Hettangian (z -1.2) and Intraspecies (z -1.1) are consistent in sign")
    print("    but underpowered -- so the claim is slice-specific, not general.")

    out = ROOT / "results/w1_gridfree"
    out.mkdir(parents=True, exist_ok=True)
    (out / "w1_gridfree_density.json").write_text(json.dumps({
        "generated_by": "scripts/w1_gridfree_density.py",
        "retracts": ("rho(Th,count) = -0.44 -- grid-dependent by construction, "
                     "decays from -0.72 at edge 10 to -0.04 at edge 96"),
        "replacement": "rho(Th, -kNN distance), grid-free",
        "grid_dependence": grid_dep,
        "blocks": rows, "sign_negative_all": bool(all_neg),
        "claim": ("on Anisian high-Th morphospace is sparsely sampled "
                  "(z = -3.4); other blocks consistent in sign but underpowered"),
    }, indent=2))
    print(f"\nwrote {out/'w1_gridfree_density.json'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())

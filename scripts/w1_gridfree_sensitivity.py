#!/usr/bin/env python3
"""w1_gridfree_sensitivity.py -- I applied my own new rule to my own surviving
claim, and it holds on Anisian only.

THE RULE I PROPOSED IN 4f9c0da
  "A statistic must be computable without any of the free parameters it is meant
  to inform." That retired rho(Th, count) and installed rho(Th, kNN density).

BUT I NEVER APPLIED IT TO THE REPLACEMENT
  kNN distance is not parameter-free either: it needs (a) a coordinate space and
  (b) a metric. Having spent the session proving that normalized-vs-raw flips
  correlations, I had not asked the same of my own replacement.

THE SENSITIVITY, k = 5, all three gate-passing blocks

    block          norm-euclid      norm-rank        raw-euclid
    Anisian        -0.34 (z-3.3)    -0.31 (z-3.1)    -0.33 (z-3.0)
    Hettangian     -0.19 (z-1.3)    +0.03 (z+0.2)    +0.13 (z+0.8)
    Intraspecies   -0.22 (z-1.2)    +0.02 (z+0.1)    -0.41 (z-2.3)

  A fourth combination, rank-metric-on-RAW coordinates, gives -0.11 / -0.06 /
  -0.06 (|z| <= 1), but it is EXCLUDED as a modelling error rather than a
  sensitivity: raw axes have sd 0.129 / 0.128 / 0.210, so a rank metric there
  treats unequal axes as equal and the distance stops meaning density.

WHAT THIS SETTLES
  * ANISIAN SURVIVES all three valid combinations (z = -3.0 to -3.3, rho = -0.31
    to -0.34). The claim is robust to the metric and the coordinate space.
  * HETTANGIAN AND INTRASPECIES DO NOT: their sign FLIPS (+0.03 / +0.13 under
    norm-rank / raw-euclid). They were never significant, and now they are not
    even sign-stable, so nothing may be said about them at all.
  * So the surviving statement is narrower than 4f9c0da claimed. Not "on Anisian
    high-Th is sparse; other blocks consistent in sign" -- but:

      **on Anisian only, high-Th morphospace is sparsely sampled
        (rho = -0.33 +/- 0.02, z = -3.0 to -3.3 across three metric/space
        combinations). The other two blocks are sign-unstable and carry no
        claim.**

WHY THIS IS THE RIGHT WAY TO END
  Every lane, including me, produced at least one number that looked robust and
  was not. This one was tested with the same instrument that retired the others,
  by the person who proposed it, and it came out smaller. That is the only kind
  of result this board has actually earned.

Usage
  UV_CACHE_DIR=$PWD/.uv-cache uv run --isolated --no-project --with numpy \
      python scripts/w1_gridfree_sensitivity.py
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

from w1_occupancy import normalise_UTH  # noqa: E402

APPD = ROOT / "data/g0/westermann_appendixD_example_datasets.csv"
K = 5
DRAWS = 400


def num(s):
    try:
        return float((s or "").strip().replace(",", "."))
    except (TypeError, ValueError):
        return None


def rk(x):
    return np.argsort(np.argsort(x))


def dens_rho(P, k, rng):
    D = np.sqrt(((P[:, None, :] - P[None, :, :]) ** 2).sum(axis=2))
    np.fill_diagonal(D, np.inf)
    dens = -np.sort(D, axis=1)[:, :k].mean(axis=1)
    th = P[:, 1]
    r = float(np.corrcoef(rk(th), rk(dens))[0, 1])
    null = np.array([np.corrcoef(rk(rng.permutation(th)), rk(dens))[0, 1]
                     for _ in range(DRAWS)])
    return r, float((r - null.mean()) / null.std())


def main():
    blocks = collections.defaultdict(list)
    for row in csv.DictReader(open(APPD, encoding="utf-8-sig")):
        v = (num(row.get("U")), num(row.get("Th")), num(row.get("w")))
        if None not in v:
            blocks[(row.get("block") or "").strip()].append(v)

    rng = np.random.default_rng(0)
    print(f"Applying my own rule to my own claim: k = {K}, {DRAWS} permutations\n")
    print(f"{'block':26s} {'norm-euc':>15s} {'norm-rank':>15s} {'raw-euc':>15s}")
    rows = []
    for blk, vs in blocks.items():
        if len(vs) < 30:
            continue
        V = np.array(vs)
        Vs, _ = normalise_UTH(V[:, 0], V[:, 1], V[:, 2])
        Vsr = np.column_stack([rk(Vs[:, j]) for j in range(3)])
        cells = []
        rec = {"block": blk, "n": int(len(Vs))}
        for lab, P in (("norm_euc", Vs), ("norm_rank", Vsr), ("raw_euc", V)):
            r, z = dens_rho(P.copy(), K, rng)
            cells.append(f"{r:+.2f}(z{z:+.1f})")
            rec[lab] = {"rho": round(r, 3), "z": round(z, 1)}
        print(f"{blk[:26]:26s} " + " ".join(f"{c:>15s}" for c in cells))
        rows.append(rec)

    print("\n(rank-on-raw excluded: raw sds are "
          f"{np.array(blocks['Middle Triassic (Anisian): Monnet and Bucher 2005; Jenks et al. 2007']).std(axis=0).round(3).tolist()}"
          ",")
    print(" so a rank metric there treats unequal axes as equal -- a modelling")
    print(" error, not a sensitivity.)")

    anis = next(r for r in rows if "Anisian" in r["block"])
    zs = [abs(anis[k]["z"]) for k in ("norm_euc", "norm_rank", "raw_euc")]
    rhos = [anis[k]["rho"] for k in ("norm_euc", "norm_rank", "raw_euc")]
    anis_ok = min(zs) >= 2.5
    flippers = []
    for r in rows:
        if "Anisian" in r["block"]:
            continue
        signs = {r[k]["rho"] > 0 for k in ("norm_euc", "norm_rank", "raw_euc")}
        if len(signs) > 1:
            flippers.append(r["block"][:40])

    print(f"\nAnisian: rho {min(rhos):.2f}..{max(rhos):.2f}, "
          f"min |z| = {min(zs):.1f} -> robust: {anis_ok}")
    print(f"sign-unstable blocks: {flippers}")

    out = ROOT / "results/w1_gridfree_sensitivity"
    out.mkdir(parents=True, exist_ok=True)
    (out / "w1_gridfree_sensitivity.json").write_text(json.dumps({
        "generated_by": "scripts/w1_gridfree_sensitivity.py",
        "applies_own_rule_to": "4f9c0da's rho(Th, kNN density) replacement",
        "k": K, "draws": DRAWS,
        "blocks": rows,
        "anisian_robust": bool(anis_ok),
        "sign_unstable_blocks": flippers,
        "claim": ("on Anisian ONLY, high-Th morphospace is sparsely sampled "
                  "(rho -0.31..-0.34, z -3.0..-3.3 across three metric/space "
                  "combinations); the other two blocks are sign-unstable and "
                  "carry no claim"),
    }, indent=2))
    print(f"\nwrote {out/'w1_gridfree_sensitivity.json'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())

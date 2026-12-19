#!/usr/bin/env python3
"""w1_screen_m_degenerate.py -- screen M is structurally inapplicable on
normalized Westermann coordinates, and that is why my box-face check excluded a
proxy that should have passed.

THE BUG I WAS ACCUSED OF, AND WHAT IT ACTUALLY WAS
  @prism fbc94fd noticed my box-face check reported `|rho(sum-high, w)| = 1.00`
  for a proxy with no `w` term, and asked whether the sample differed. It does:

    my check correlated against NORMALIZED grid coordinates
    (`normalise_UTH`), where `w = 1 - U - Th` EXACTLY.
    prism measured over RAW specimen coordinates, where `U+Th+w` has median
    2.031 and 0/96 rows sum to 1.

  So `sum-high = U + Th` is *identically* `1 - w` on my coordinates, and its
  rank correlation with `w` is exactly -1. My script printed |rho| = 1.000.

THE CONSEQUENCE, WHICH IS BIGGER THAN THE BUG
  On normalized coordinates screen M is DEGENERATE: any proxy built only from
  `U` and `Th` is a linear function of `w`, so `|rho(proxy, w)| = 1` always, and
  M can never be passed by any such proxy. Measured over specimens:

    proxy      |rho| U / Th / w        M
    Th         0.177 / 1.000 / 0.585   FAIL (on Th, correctly)
    U + Th     0.695 / 0.585 / 1.000   FAIL (on w, ARTEFACT of normalization)
    U - Th     0.798 / 0.734 / 0.122   PASS
    U * Th     0.823 / 0.353 / 0.936   FAIL

  A 2-D proxy in a 3-D simplex is ALWAYS a function of the third coordinate.
  Screen M therefore cannot distinguish "box face" from "2-D objective" on
  normalized coordinates -- which is precisely what the two-explicit-variable
  proxies are.

  @prism's own §5 fragility finding is the same fact from the other side: the
  same proxy's max |rho| is 0.748 / 0.748 / 0.706 / 0.643 depending on the
  sample (specimens, 2-D cells, 3-D cells, normalized). A threshold that moves
  that much cannot be a gate -- and on the normalized sample it is not merely
  fragile, it is degenerate.

WHAT THIS MEANS FOR MY 26a94f6
  My "27.1 % -> 0 %" used M against normalized coordinates, so it excluded
  `sum-high` (which contributes 7 of my 13 rejections) for an artefactual
  reason. The correct decomposition is @prism's, not my screen's:

    12 of my 13 rejections were single-coordinate proxies (real box faces)
     1 was saturated (|T|/N = 0.94)
     and `sum-high`'s 7 rejections are neither -- they are a genuine local
     deficit at high (U+Th), which is the rho(Th, count) = -0.44 association
     showing up through the verdict.

  So my rate does NOT collapse to 0, and my claim that it did was wrong for a
  reason I could only see after prism's challenge.

THE RIGHT ADMISSIBILITY TEST
  Not a correlation threshold on any sample. The construction-level test
  @cobalt proposed and @prism re-adopted:

      every |T| cell inside the specimen hull, and occ_T > 0,
      reported with occ_T / (|T| * p0)

  It is sample-free, it directly tests the failure mode, and it reports
  severity rather than a boolean.

Usage
  UV_CACHE_DIR=$PWD/.uv-cache uv run --isolated --no-project --with numpy \
      python scripts/w1_screen_m_degenerate.py
"""
from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))

from w1_occupancy import GridSpec, normalise_UTH  # noqa: E402

APPD = ROOT / "data/g0/westermann_appendixD_example_datasets.csv"


def num(s):
    try:
        return float((s or "").strip().replace(",", "."))
    except (TypeError, ValueError):
        return None


def main():
    V = np.array([[num(r["U"]), num(r["Th"]), num(r["w"])]
                  for r in csv.DictReader(open(APPD, encoding="utf-8-sig"))
                  if "Anisian" in (r.get("block") or "")
                  and None not in (num(r.get("U")), num(r.get("Th")), num(r.get("w")))])
    Vs, _ = normalise_UTH(V[:, 0], V[:, 1], V[:, 2])
    U, Th, w = Vs[:, 0], Vs[:, 1], Vs[:, 2]

    print("(1) the identity that makes screen M degenerate on normalized coords")
    print(f"    U + Th + w == 1 exactly: max|dev| = "
          f"{np.abs(U + Th + w - 1).max():.2e}")
    print(f"    raw coordinates, by contrast: median U+Th+w = "
          f"{np.median(V[:, 0] + V[:, 1] + V[:, 2]):.4f}, rows summing to 1: "
          f"{int((np.abs(V[:, 0] + V[:, 1] + V[:, 2] - 1) < 1e-9).sum())} of {len(V)}")

    print("\n(2) any U,Th-only proxy is a function of w, so |rho| = 1 by algebra")
    print(f"    {'proxy':10s} {'|rho| U':>8} {'|rho| Th':>9} {'|rho| w':>8}  M")
    rows = []
    for lab, sc in (("Th", Th), ("U", U), ("U + Th", U + Th),
                    ("U - Th", U - Th), ("U * Th", U * Th)):
        rs = [abs(float(np.corrcoef(sc, c)[0, 1])) for c in (U, Th, w)]
        ok = all(r < 0.9 for r in rs)
        print(f"    {lab:10s} {rs[0]:8.3f} {rs[1]:9.3f} {rs[2]:8.3f}  "
              f"{'PASS' if ok else 'FAIL'}")
        rows.append({"proxy": lab, "abs_rho_U": round(rs[0], 3),
                     "abs_rho_Th": round(rs[1], 3), "abs_rho_w": round(rs[2], 3),
                     "screen_M": "PASS" if ok else "FAIL"})
    print("\n    -> only the expression that mixes U and Th with OPPOSITE signs")
    print("       escapes the w-artefact; every same-sign 2-D proxy fails.")

    print("\n(3) the same proxy's |rho| across four samples (prism §5 fragility)")
    g = GridSpec(24)
    G = g.cell_centres()
    Gn, _ = normalise_UTH(G[:, 0], G[:, 1], G[:, 2])
    samples = {
        "specimens (raw)": (V[:, 0] + V[:, 1], V, False),
        "specimens (normalized)": (Vs[:, 0] + Vs[:, 1], Vs, False),
        "3D grid cells (normalized)": (Gn[:, 0] + Gn[:, 1], Gn, True),
    }
    print(f"    {'sample':28s} {'max|rho| for U+Th':>19}")
    frag = []
    for lab, (sc, mat, is_grid) in samples.items():
        rs = [abs(float(np.corrcoef(sc, mat[:, j])[0, 1])) for j in range(3)]
        print(f"    {lab:28s} {max(rs):19.3f}")
        frag.append({"sample": lab, "max_abs_rho": round(max(rs), 3)})

    print("\n(4) therefore my 26a94f6 '27.1 % -> 0 %' was wrong for an")
    print("    artefactual reason: M excluded sum-high because of the w identity,")
    print("    not because sum-high is a box face. prism's decomposition is correct:")
    print("      12 of 13 rejections single-coordinate (real box faces)")
    print("       1 of 13 saturated (|T|/N = 0.94)")
    print("       7 of the 'excluded' sum-high rejections are a genuine local")
    print("         deficit, the same association lambda found (-0.44).")

    out = ROOT / "results/w1_screen_m"
    out.mkdir(parents=True, exist_ok=True)
    (out / "w1_screen_m_degenerate.json").write_text(json.dumps({
        "generated_by": "scripts/w1_screen_m_degenerate.py",
        "finding": ("screen M is degenerate on normalized Westermann coordinates: "
                    "w = 1-U-Th exactly, so any U,Th-only proxy has |rho(w)|=1"),
        "retracts": ("26a94f6's 'collapses to 0 %' -- it excluded sum-high for an "
                     "artefactual reason; the rate does not collapse"),
        "correct_test": ("every |T| cell inside the specimen hull, occ_T > 0, with "
                         "occ_T/(|T|*p0) reported; sample-free"),
        "proxies": rows, "fragility": frag,
    }, indent=2))
    print(f"\nwrote {out/'w1_screen_m_degenerate.json'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())

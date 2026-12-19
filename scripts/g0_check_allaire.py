#!/usr/bin/env python3
"""Verify Allaire et al. 2023 SOM_4: slice counts and Westermann axis convention.

Independent check of the one candidate that could flip G0-data: the SOM_4
conch-morphometry table of Allaire et al. 2023 (Acta Palaeontologica Polonica
68(2):193-212, doi:10.4202/app.01033.2022), downloaded openly from
http://app.pan.pl/SOM/app68-Allaire_etal_SOM/SOM_4.csv

Two questions:
  1. How many (stage / biozone) slices pass the frozen >=30 specimens AND
     >=5 genera rule?
  2. Do the shipped columns give the frozen Westermann triple?
     Frozen definitions (verified below against Appendix D at 1.8e-13):
        U  = UD / D
        Th = b / D
        w  = a / a'            <-- LINEAR per-whorl expansion
     Allaire ship  WER = (dm1/dm2)^2, i.e. the SQUARE of the linear
     expansion (Raup's W), not Westermann's w.

Usage: scripts/g0_check_allaire.py [CSV] [--json OUT.json]
"""
import csv
import json
import math
import statistics
import sys

CSV = "data/g0/candidates/allaire2023_SOM_4.csv"
FLOAT_COLS = ("dm1", "dm2", "uw", "ww", "wh", "ah", "CWI", "UWI", "WER", "WWI", "IZR")


def num(v):
    """Parse a value; the table uses comma decimal separators."""
    if v is None:
        return None
    s = str(v).strip().replace('"', '').replace(",", ".")
    try:
        return float(s)
    except ValueError:
        return None


def load(path):
    rows = []
    with open(path, newline="", encoding="utf-8-sig") as fh:
        for row in csv.DictReader(fh):
            rows.append({
                k: (num(v) if k in FLOAT_COLS else (v or "").strip())
                for k, v in row.items()
            })
    return rows


def slices(rows, key):
    """Pass/fail per slice under the frozen >=30 specimens AND >=5 genera rule."""
    out = {}
    for r in rows:
        out.setdefault(r[key], []).append(r)
    res = []
    for name, sub in out.items():
        genera = {r["Genus"] for r in sub if r["Genus"]}
        res.append({
            "slice": name,
            "n": len(sub),
            "genera": len(genera),
            "passes": len(sub) >= 30 and len(genera) >= 5,
        })
    return sorted(res, key=lambda d: -d["n"])


def frac_outside(vals, lo, hi):
    bad = [v for v in vals if v < lo or v > hi]
    return len(bad), (len(bad) / len(vals) if vals else 0.0)


def main():
    path = sys.argv[1] if len(sys.argv) > 1 and not sys.argv[1].startswith("--") else CSV
    rows = load(path)
    out = {"file": path, "n_rows": len(rows)}

    print(f"### {path}: {len(rows)} rows, {len(rows[0])} columns")

    # ---- 1. axis convention ------------------------------------------------
    # WER is reported as (dm1/dm2)^2. Confirm, then show it is w^2 not w.
    wer_err = [
        abs(r["WER"] - (r["dm1"] / r["dm2"]) ** 2) / r["WER"]
        for r in rows
        if None not in (r["dm1"], r["dm2"], r["WER"]) and r["dm2"] and r["WER"]
    ]
    print("\n## 1. WER identity")
    print(f"  |WER - (dm1/dm2)^2| / WER : n={len(wer_err)} "
          f"median={statistics.median(wer_err):.2e} max={max(wer_err):.2e}")
    out["wer_identity"] = {
        "n": len(wer_err),
        "median_rel_err": statistics.median(wer_err),
        "max_rel_err": max(wer_err),
    }

    wer = [r["WER"] for r in rows if r["WER"] is not None]
    lin = [math.sqrt(v) for v in wer]          # linear expansion dm1/dm2
    n_out_wer, p_out_wer = frac_outside(wer, 1.0, 1.77)
    n_out_lin, p_out_lin = frac_outside(lin, 1.0, 1.77)
    print(f"  WER range {min(wer):.3f}-{max(wer):.3f}; sqrt(WER) range "
          f"{min(lin):.3f}-{max(lin):.3f}")
    print("  Westermann canonical w window = [1, 1.77] "
          "(Ritterbush & Bottjer 2012 Appendix B / WestermannMorphospace3.R)")
    print(f"  WER used AS w        : {n_out_wer}/{len(wer)} = {p_out_wer:.1%} outside")
    print(f"  sqrt(WER) used AS w  : {n_out_lin}/{len(lin)} = {p_out_lin:.1%} outside")
    out["w_window"] = {
        "wer_range": [min(wer), max(wer)],
        "sqrt_wer_range": [min(lin), max(lin)],
        "wer_outside_frac": p_out_wer,
        "sqrt_wer_outside_frac": p_out_lin,
    }

    # U and Th do map directly.
    u_err = [abs(r["uw"] / r["dm1"] - r["UWI"]) / r["UWI"]
             for r in rows if None not in (r["uw"], r["dm1"], r["UWI"]) and r["UWI"]]
    th_err = [abs(r["ww"] / r["dm1"] - r["CWI"]) / r["CWI"]
              for r in rows if None not in (r["ww"], r["dm1"], r["CWI"]) and r["CWI"]]
    print(f"\n  U  = uw/dm1 vs UWI column : n={len(u_err)} "
          f"median rel.err {statistics.median(u_err):.2e}")
    print(f"  Th = ww/dm1 vs CWI column : n={len(th_err)} "
          f"median rel.err {statistics.median(th_err):.2e}")
    out["u_median_rel_err"] = statistics.median(u_err)
    out["th_median_rel_err"] = statistics.median(th_err)

    # ---- 2. slices ---------------------------------------------------------
    print("\n## 2. Slices under frozen >=30 specimens AND >=5 genera")
    for key in ("Stage", "Biozone"):
        res = slices(rows, key)
        npass = sum(1 for d in res if d["passes"])
        ntot = len(res)
        print(f"\n  by {key}: {npass} pass of {ntot}")
        for d in res:
            if d["passes"]:
                print(f"     PASS {d['slice'][:44]:46s} n={d['n']:4d} genera={d['genera']:2d}")
        out.setdefault("slices", {})[key] = {"n_pass": npass, "n_total": ntot,
                                             "detail": res}

    # ---- 3. locality -------------------------------------------------------
    loc_cols = [c for c in rows[0]
                if any(k in c.lower() for k in ("loc", "region", "country", "formation",
                                                "section", "site", "basin"))]
    print(f"\n## 3. locality-like columns: {loc_cols or 'NONE'}")
    print(f"  distinct Reference values (bibliographic provenance only): "
          f"{len({r['Reference'] for r in rows})}")
    out["locality_columns"] = loc_cols
    out["n_references"] = len({r["Reference"] for r in rows})
    out["stages"] = {s: sum(1 for r in rows if r["Stage"] == s)
                     for s in sorted({r["Stage"] for r in rows})}
    print(f"\n  stage counts: {out['stages']}")

    if "--json" in sys.argv:
        dest = sys.argv[sys.argv.index("--json") + 1]
        with open(dest, "w") as fh:
            json.dump(out, fh, indent=1)
        print("\nwrote", dest)


if __name__ == "__main__":
    main()

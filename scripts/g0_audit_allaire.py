#!/usr/bin/env python3
"""Independent audit of Allaire et al. 2023 SOM_4 as a G0-data candidate.

@quartz found SOM_4 and @prism explicitly did not re-derive it, so this script
re-derives every load-bearing claim from the raw file alone. It answers:

  1. Do the five published ratio columns survive recomputation? (yes)
  2. Is the Westermann (U, w, Th) substitution arithmetically valid? (yes)
  3. **What is the unit of a row — a specimen, or a whorl of a specimen?**
     (a whorl: 1505 rows are 150 specimens, x10.0 inflation)
  4. How many slices stay estimable once the frozen rule counts *specimens*
     rather than rows? (stage 3, interval 5->4, biozone 16->2)

Usage:
  python3 scripts/g0_audit_allaire.py \
      --src data/g0/candidates/allaire2023_SOM_4.csv \
      --out data/g0/candidates/allaire2023_unit_audit.csv

Standard library only. Decimal commas in the source are normalised first.
"""

from __future__ import annotations

import argparse
import collections
import csv
import re
import statistics

MIN_SPECIMENS = 30
MIN_GENERA = 5
WHORL_RE = re.compile(r"[.\-_ ]*whorl\s*\d+.*$", re.I)
MEAS_COLS = ("dm1", "dm2", "uw", "ww", "wh", "ah")


def num(x):
    """SOM_4 stores decimals with a comma and quotes the field."""
    x = (x or "").strip().replace(",", ".")
    try:
        return float(x)
    except ValueError:
        return None


def specimen_base(specimen: str) -> str:
    """Strip a trailing whorl index so all whorls of one shell share an id.

    SOM_4 identifies growth stages as '<figure>.<whorlN>' (1,387 of 1,505 rows
    contain 'whorl'), so the row unit is a whorl and the specimen is the path.
    """
    s = (specimen or "").strip()
    return (WHORL_RE.sub("", s).strip() or s)


def specimen_key(row: dict) -> tuple:
    """A specimen is unique only inside its source reference."""
    return (row["Reference"], specimen_base(row["Specimen"]))


def meas_tuple(row: dict) -> tuple:
    return tuple(row[c] for c in MEAS_COLS)


def ratio_identities(rows: list) -> dict:
    """Recompute the five SOM_1 ratios from the raw columns."""
    checks = {
        "CWI = ww/dm1": lambda r: (num(r["ww"]) / num(r["dm1"])) if num(r["dm1"]) else None,
        "UWI = uw/dm1": lambda r: (num(r["uw"]) / num(r["dm1"])) if num(r["dm1"]) else None,
        "WER = (dm1/dm2)^2": lambda r: ((num(r["dm1"]) / num(r["dm2"])) ** 2) if num(r["dm2"]) else None,
        "WWI = ww/wh": lambda r: (num(r["ww"]) / num(r["wh"])) if num(r["wh"]) else None,
        "IZR = (wh-ah)/wh": lambda r: ((num(r["wh"]) - num(r["ah"])) / num(r["wh"])) if num(r["wh"]) else None,
    }
    out = {}
    for name, fn in checks.items():
        col = name.split("=")[0].strip()
        errs = []
        for r in rows:
            pred, got = fn(r), num(r[col])
            if pred is None or got is None:
                continue
            errs.append(abs(got - pred))
        if errs:
            out[name] = {
                "n": len(errs),
                "median_abs_err": round(statistics.median(errs), 6),
                "max_abs_err": round(max(errs), 6),
            }
    return out


def westermann(rows: list) -> dict:
    """U = uw/dm1, Th = ww/dm1, w = wh/(dm1 - wh - uw).

    w needs the second-to-last whorl height a' = D - a - UD; SOM_4 gives D (dm1),
    a (wh) and UD (uw), so a' closes arithmetically.
    """
    U, Th, w, aprime = [], [], [], []
    for r in rows:
        D, uw, ww, wh = (num(r[k]) for k in ("dm1", "uw", "ww", "wh"))
        if None in (D, uw, ww, wh) or D <= 0:
            continue
        ap = D - wh - uw
        U.append(uw / D)
        Th.append(ww / D)
        aprime.append(ap)
        if ap > 0:
            w.append(wh / ap)
    canon = {"U": (0.0, 0.52), "w": (1.0, 1.77), "Th": (0.14, 0.68)}
    return {
        "n": len(U),
        "U_median": round(statistics.median(U), 4),
        "U_in_canonical_pct": round(100 * sum(1 for x in U if canon["U"][0] <= x <= canon["U"][1]) / len(U), 1),
        "w_median": round(statistics.median(w), 4),
        "w_in_canonical_pct": round(100 * sum(1 for x in w if canon["w"][0] <= x <= canon["w"][1]) / len(w), 1),
        "Th_median": round(statistics.median(Th), 4),
        "Th_in_canonical_pct": round(100 * sum(1 for x in Th if canon["Th"][0] <= x <= canon["Th"][1]) / len(Th), 1),
        "a_prime_nonpositive": sum(1 for x in aprime if x <= 0),
    }


def unit_structure(rows: list) -> dict:
    """How many real specimens, and how much of the table is replication?"""
    by_spec = collections.defaultdict(list)
    for r in rows:
        by_spec[specimen_key(r)].append(r)
    replicated = 0
    for v in by_spec.values():
        tuples = collections.Counter(meas_tuple(r) for r in v)
        replicated += sum(c - 1 for c in tuples.values() if c > 1)
    whorl_rows = sum(1 for r in rows if WHORL_RE.search(r["Specimen"] or ""))
    biozones = collections.defaultdict(set)
    for r in rows:
        biozones[specimen_key(r)].add((r["Biozone"] or "").strip())
    return {
        "rows": len(rows),
        "distinct_specimen_ids": len(by_spec),
        "rows_with_whorl_in_id": whorl_rows,
        "distinct_measurement_tuples": len({meas_tuple(r) for r in rows}),
        "replicated_rows": replicated,
        "replicated_pct": round(100 * replicated / len(rows), 1),
        "inflation_factor": round(len(rows) / len(by_spec), 1),
        "specimens_in_gt1_biozone": sum(1 for v in biozones.values() if len(v) > 1),
        "max_biozones_per_specimen": max(len(v) for v in biozones.values()),
    }


def slices(rows: list, level: str) -> dict:
    """Estimability by row count vs by specimen count, at one hierarchy level."""
    per = collections.defaultdict(lambda: {"rows": 0, "spec": set(), "gen": set()})
    for r in rows:
        k = (r[level] or "").strip()
        p = per[k]
        p["rows"] += 1
        p["spec"].add(specimen_key(r))
        p["gen"].add((r["Genus"] or "").strip())
    out = {}
    for k, p in per.items():
        out[k] = {
            "rows": p["rows"],
            "specimens": len(p["spec"]),
            "genera": len(p["gen"]),
            "estimable_by_rows": p["rows"] >= MIN_SPECIMENS and len(p["gen"]) >= MIN_GENERA,
            "estimable_by_specimens": len(p["spec"]) >= MIN_SPECIMENS and len(p["gen"]) >= MIN_GENERA,
        }
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--src", default="data/g0/candidates/allaire2023_SOM_4.csv")
    ap.add_argument("--out", default="data/g0/candidates/allaire2023_unit_audit.csv")
    args = ap.parse_args()

    with open(args.src, encoding="utf-8-sig") as fh:
        rows = list(csv.DictReader(fh))

    ids = ratio_identities(rows)
    wes = westermann(rows)
    units = unit_structure(rows)

    print(f"rows {units['rows']}")
    print("\n1) published ratio columns, recomputed")
    for k, v in ids.items():
        print(f"   {k:22s} n={v['n']:5d} median_abs_err={v['median_abs_err']:.4f} max={v['max_abs_err']:.4f}")

    print("\n2) Westermann substitution (U=uw/dm1, Th=ww/dm1, w=wh/(dm1-wh-uw))")
    for k, v in wes.items():
        print(f"   {k:22s} {v}")

    print("\n3) unit of a row")
    for k, v in units.items():
        print(f"   {k:32s} {v}")

    print("\n4) estimability: rows vs specimens (frozen rule: >=30 specimens AND >=5 genera)")
    level_rows = []
    for level in ("Stage", "Interval", "Biozone"):
        s = slices(rows, level)
        n_rows = sum(1 for v in s.values() if v["estimable_by_rows"])
        n_spec = sum(1 for v in s.values() if v["estimable_by_specimens"])
        print(f"   {level:9s} estimable by rows={n_rows:2d}  by specimens={n_spec:2d}")
        for k, v in sorted(s.items(), key=lambda kv: -kv[1]["rows"]):
            level_rows.append({"level": level, "slice": k, **v})

    import os
    os.makedirs(os.path.dirname(args.out) or ".", exist_ok=True)
    with open(args.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(level_rows[0]))
        w.writeheader()
        w.writerows(level_rows)
    print(f"\nwrote {args.out}")


if __name__ == "__main__":
    main()

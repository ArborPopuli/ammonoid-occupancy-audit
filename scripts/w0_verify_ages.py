#!/usr/bin/env python3
"""Independent recheck of the InDoRES MBGN04 specimen table.

Recomputes every headline count in notes/w0_verification.md from
/tmp/meta_mbgn04.csv (or --csv). Standard library only, deterministic.

Usage:
    python3 scripts/w0_verify_ages.py --csv /tmp/meta_mbgn04.csv
"""
from __future__ import annotations

import argparse
import collections
import csv
import sys


def read_rows(path):
    with open(path, newline="", encoding="utf-8-sig") as fh:
        rows = list(csv.reader(fh))
    header = [h.strip() for h in rows[0]]
    data = [r for r in rows[1:] if any(c.strip() for c in r)]
    return header, data


def cell(row, idx, name):
    i = idx.get(name)
    if i is None or i >= len(row):
        return ""
    return row[i].strip()


def normalize_age(raw: str) -> str:
    """Collapse the 19 raw age strings into stage bins used by the design."""
    a = raw.lower()
    if not a:
        return "blank"
    if "aalenian" in a:
        return "Aalenian"
    has_t = "toarci" in a  # covers Toarcian / Toarcien
    has_p = "pliensbach" in a
    if has_t and has_p:
        return "Pliensbachian-Lower Toarcian"
    if has_t:
        if "upper" in a:
            return "Upper Toarcian"
        if "middle" in a:
            return "Middle Toarcian"
        if "lower" in a:
            return "Lower Toarcian"
        return "Toarcian undiff"
    return "other:" + raw[:40]


def normalize_country(loc: str) -> str:
    s = loc.lower()
    if not s:
        return "blank"
    if "france" in s:
        return "France"
    if "england" in s or "dorset" in s:
        return "England"
    if "portugal" in s:
        return "Portugal"
    return "other"


ESTIMABLE_MIN_SPECIMENS = 30
ESTIMABLE_MIN_GENERA = 5


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--csv", default="/tmp/meta_mbgn04.csv")
    args = ap.parse_args(argv)

    header, data = read_rows(args.csv)
    idx = {h: i for i, h in enumerate(header)}

    print(f"file: {args.csv}")
    print(f"columns: {len(header)}")
    print(f"data rows: {len(data)}")

    families = collections.Counter(cell(r, idx, "Family") for r in data)
    print(f"families: {dict(families)}")

    raw_genera = collections.Counter(cell(r, idx, "Genus") for r in data)
    genera = collections.Counter(g.strip() for g in raw_genera.elements())
    print(f"genera: {len(genera)} normalized (from {len(raw_genera)} raw tokens)")
    print(f"  {dict(genera.most_common())}")

    ages = collections.Counter(cell(r, idx, "Age") for r in data)
    print(f"\nraw age strings: {len(ages)}")
    for k, v in ages.most_common():
        print(f"  {v:4d}  {k!r}")

    bins = collections.Counter(normalize_age(cell(r, idx, "Age")) for r in data)
    print("\nnormalized age bins:")
    for k, v in bins.most_common():
        print(f"  {v:4d}  {k}")

    toarcian = sum(v for k, v in bins.items() if "Toarcian" in k)
    aalenian = sum(v for k, v in bins.items() if "Aalenian" in k)
    print(f"\nToarcian-inclusive: {toarcian}")
    print(f"Aalenian-inclusive: {aalenian}")

    locs = collections.Counter(cell(r, idx, "Locality") for r in data)
    non_blank = len([k for k in locs if k])
    print(f"\nlocality strings: {len(locs)} distinct, {non_blank} non-blank, "
          f"{locs.get('', 0)} blank rows")
    countries = collections.Counter(normalize_country(k) for k in locs.elements())
    print(f"countries: {dict(countries)}")
    print(f"rows with '?' in locality: "
          f"{sum(1 for r in data if '?' in cell(r, idx, 'Locality'))}")

    growth = collections.Counter(cell(r, idx, "Growth_lines") for r in data)
    print(f"growth_lines: {dict(growth)}")

    coll = collections.Counter(cell(r, idx, "Collection_number") for r in data)
    dups = {k: v for k, v in coll.items() if v > 1}
    print(f"duplicate collection numbers: {dups}")

    print("\nslice estimability (rule: >=%d specimens AND >=%d genera):"
          % (ESTIMABLE_MIN_SPECIMENS, ESTIMABLE_MIN_GENERA))
    per_slice = collections.defaultdict(list)
    for r in data:
        per_slice[normalize_age(cell(r, idx, "Age"))].append(r)
    for name, rows in sorted(per_slice.items(), key=lambda kv: -len(kv[1])):
        g = collections.Counter(cell(r, idx, "Genus") for r in rows)
        ok = len(rows) >= ESTIMABLE_MIN_SPECIMENS and len(g) >= ESTIMABLE_MIN_GENERA
        top = ", ".join(f"{k} {v}" for k, v in g.most_common(3))
        print(f"  {'YES' if ok else 'no ':3s}  {name:32s} n={len(rows):3d} "
              f"genera={len(g):2d}  [{top}]")
    return 0


if __name__ == "__main__":
    sys.exit(main())

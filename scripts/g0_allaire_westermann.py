#!/usr/bin/env python3
"""Convert Allaire et al. 2023 SOM4 conch morphometry to Westermann (U, w, Th).

Westermann coordinates follow the canonical definitions implemented in
data/g0/WestermannMorphospace3.R (Ritterbush & Bottjer 2012):
    U  = UD / D
    w  = a / (D - a - UD)
    Th = b / D
where a = whorl height of the last whorl, a' = D - a - UD (the height of the
second-to-last whorl exposed in the umbilicus), b = whorl width.

SOM4 provides dm1 (D), uw (UD), wh (a), ww (b), so a' is closed by geometry and
all three coordinates are computable without extra assumptions.

Input : data/g0/candidates/allaire2023_SOM_4.csv  (decimal comma, semicolon-free CSV)
Output: data/g0/candidates/allaire2023_SOM_4_westermann.csv
        data/g0/candidates/allaire2023_slice_summary.csv
"""
import collections
import csv
import os
import statistics as stats

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SRC = os.path.join(HERE, "data/g0/candidates/allaire2023_SOM_4.csv")
OUT = os.path.join(HERE, "data/g0/candidates/allaire2023_SOM_4_westermann.csv")
SUM = os.path.join(HERE, "data/g0/candidates/allaire2023_slice_summary.csv")

# canonical Westermann calibration window (Ritterbush & Bottjer 2012, App. B)
CANON = {"U": (0.0, 0.52), "w": (1.0, 1.77), "Th": (0.14, 0.68)}


def num(s):
    try:
        return float((s or "").strip().replace(",", "."))
    except ValueError:
        return None


def main():
    rows = list(csv.DictReader(open(SRC, encoding="utf-8-sig")))
    out = []
    skipped = collections.Counter()
    for r in rows:
        dm1, uw, ww, wh = (num(r[k]) for k in ("dm1", "uw", "ww", "wh"))
        if None in (dm1, uw, ww, wh):
            skipped["missing_measurement"] += 1
            continue
        if dm1 <= 0:
            skipped["nonpositive_dm1"] += 1
            continue
        a_prime = dm1 - wh - uw
        if a_prime <= 0:
            skipped["a_prime_nonpositive"] += 1
            continue
        rec = dict(r)
        rec.update({
            "U": round(uw / dm1, 6),
            "w": round(wh / a_prime, 6),
            "Th": round(ww / dm1, 6),
            "a_prime_mm": round(a_prime, 6),
        })
        out.append(rec)

    cols = list(rows[0].keys()) + ["U", "w", "Th", "a_prime_mm"]
    with open(OUT, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        w.writerows(out)

    by = collections.defaultdict(list)
    for rec in out:
        by[rec["Stage"]].append(rec)

    summ = []
    for stage in sorted(by, key=lambda s: -len(by[s])):
        recs = by[stage]
        genera = {r["Genus"] for r in recs if r["Genus"]}
        biozones = {r["Biozone"] for r in recs if r["Biozone"]}
        row = {
            "stage": stage,
            "n_specimens": len(recs),
            "n_genera": len(genera),
            "n_biozones": len(biozones),
            "estimable_ge30spp_ge5genus": int(len(recs) >= 30 and len(genera) >= 5),
        }
        for k, (lo, hi) in CANON.items():
            vals = [r[k] for r in recs]
            row[f"{k}_min"] = round(min(vals), 4)
            row[f"{k}_median"] = round(stats.median(vals), 4)
            row[f"{k}_max"] = round(max(vals), 4)
            row[f"{k}_in_canonical_pct"] = round(
                100 * sum(1 for v in vals if lo <= v <= hi) / len(vals), 1)
        summ.append(row)

    with open(SUM, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(summ[0].keys()))
        w.writeheader()
        w.writerows(summ)

    print(f"parsed {len(rows)} rows -> {len(out)} with U/w/Th")
    print("skipped:", dict(skipped) or "none")
    print(f"wrote {OUT}")
    print(f"wrote {SUM}")
    for row in summ:
        print(f"  {row['stage']:10s} n={row['n_specimens']:4d} genera={row['n_genera']:2d} "
              f"biozones={row['n_biozones']:2d} estimable={row['estimable_ge30spp_ge5genus']}")


if __name__ == "__main__":
    main()

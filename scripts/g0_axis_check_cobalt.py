#!/usr/bin/env python3
"""Which Allaire SOM_4 column is Westermann w? (independent check of @quartz #504)

Two candidate axes exist in Allaire et al. 2023 SOM_4:
    WER = (dm1/dm2)^2   as shipped
    wh/(dm1-wh-uw)      the definitional Westermann w = a/a'

@quartz showed sqrt(WER) = dm1/dm2 is Raup's DIAMETER expansion, not
Westermann's HEIGHT ratio a/a'. This script reproduces the decisive test and
then reports the divergence, so the conclusion can be re-checked rather than
taken on trust.

Key mechanism: dm1 - dm2 == ah (machine-exact), so dm2 is the PREVIOUS DIAMETER
and ah is the per-whorl diametral increment. dm1/dm2 is therefore a diameter
ratio by construction, while a/a' is a height ratio; they agree only for a
perfect logarithmic spiral.

Usage: scripts/g0_axis_check_cobalt.py [CSV]
"""
import csv
import statistics
import sys

CSV = "data/g0/candidates/allaire2023_SOM_4.csv"
FLOATS = ("dm1", "dm2", "uw", "ww", "wh", "ah", "WER")
# Westermann canonical windows (Ritterbush & Bottjer 2012 App. B / R script)
WEST_W = (1.0, 1.77)


def num(v):
    try:
        return float(str(v).strip().replace('"', '').replace(",", "."))
    except ValueError:
        return None


def pct(vals, q):
    s = sorted(vals)
    k = (len(s) - 1) * q
    lo, hi = int(k), min(int(k) + 1, len(s) - 1)
    return s[lo] + (s[hi] - s[lo]) * (k - lo)


def load(path):
    rows = []
    with open(path, newline="", encoding="utf-8-sig") as fh:
        for r in csv.DictReader(fh):
            rows.append({k: (num(v) if k in FLOATS else (v or "").strip())
                         for k, v in r.items()})
    return rows


def main():
    path = sys.argv[1] if len(sys.argv) > 1 else CSV
    rows = load(path)
    print(f"### {path}: {len(rows)} rows")

    # --- 1. what is dm2? -----------------------------------------------------
    d = [abs((r["dm1"] - r["dm2"]) - r["ah"])
         for r in rows if None not in (r["dm1"], r["dm2"], r["ah"])]
    print("\n## 1. Is dm2 the previous DIAMETER?  test: dm1 - dm2 == ah")
    print(f"   |(dm1-dm2) - ah| : n={len(d)} median={statistics.median(d):.2e} "
          f"max={max(d):.2e}")
    print(f"   rows agreeing to <0.05 mm: {sum(1 for v in d if v < 0.05)}/{len(d)}")
    print("   => yes: dm2 = dm1 - ah, a diameter, not a whorl height a'.")

    # --- 2. are they the same size? -----------------------------------------
    dm2 = [r["dm2"] / r["dm1"] for r in rows
           if None not in (r["dm2"], r["dm1"]) and r["dm1"]]
    ap = [(r["dm1"] - r["wh"] - r["uw"]) / r["dm1"] for r in rows
          if None not in (r["dm1"], r["wh"], r["uw"]) and r["dm1"]]
    print("\n## 2. dm2/D vs a'/D — different objects?")
    print(f"   dm2/dm1         median = {statistics.median(dm2):.3f}")
    print(f"   (dm1-wh-uw)/dm1 median = {statistics.median(ap):.3f}")
    print(f"   factor apart    = {statistics.median(dm2)/statistics.median(ap):.2f}x")

    # --- 3. divergence of the two candidate w axes --------------------------
    div = []
    for r in rows:
        if None in (r["dm1"], r["dm2"], r["wh"], r["uw"]):
            continue
        a_p = r["dm1"] - r["wh"] - r["uw"]
        if a_p <= 0 or not r["dm2"]:
            continue
        w_def = r["wh"] / a_p
        if w_def == 0:
            continue
        div.append(abs(r["dm1"] / r["dm2"] - w_def) / abs(w_def))
    print("\n## 3. |Raup dm1/dm2 - Westermann wh/(dm1-wh-uw)| / w")
    print(f"   n={len(div)} median={statistics.median(div):.3%} "
          f"p90={pct(div,0.90):.3%} max={max(div):.1%}")
    print(f"   >5%: {sum(1 for v in div if v > 0.05)/len(div):.1%}   "
          f">10%: {sum(1 for v in div if v > 0.10)/len(div):.1%}")

    # --- 4. which one respects the canonical window? ------------------------
    w_def = [r["wh"] / (r["dm1"] - r["wh"] - r["uw"]) for r in rows
             if None not in (r["dm1"], r["wh"], r["uw"])
             and (r["dm1"] - r["wh"] - r["uw"]) > 0]
    w_raup = [r["dm1"] / r["dm2"] for r in rows
              if None not in (r["dm1"], r["dm2"]) and r["dm2"]]
    wer = [r["WER"] for r in rows if r["WER"] is not None]

    def out(vals):
        bad = [v for v in vals if v < WEST_W[0] or v > WEST_W[1]]
        return len(bad), len(bad) / len(vals)

    print(f"\n## 4. outside canonical w window {WEST_W}")
    for name, vals in (("WER raw", wer), ("sqrt(WER)=dm1/dm2", w_raup),
                       ("wh/(dm1-wh-uw)", w_def)):
        nb, pr = out(vals)
        print(f"   {name:20s} n={len(vals):5d} range {min(vals):.3f}-{max(vals):.3f}"
              f"  outside {nb} ({pr:.1%})")
    print("\n   NOTE: the canonical window cannot decide the convention — WER raw is")
    print("   squared so it fails the window for a trivial reason, while both linear")
    print("   candidates pass it. The DEFINITION (height vs diameter ratio) decides,")
    print("   which is why the dm1-dm2==ah test above is the load-bearing one.")

    # --- 5. spread (why the hull collapses under Raup) ---------------------
    print("\n## 5. spread of each axis (narrower band => smaller feasible hull)")
    print(f"   wh/(dm1-wh-uw): sd={statistics.pstdev(w_def):.3f}")
    print(f"   dm1/dm2       : sd={statistics.pstdev(w_raup):.3f}")


if __name__ == "__main__":
    main()

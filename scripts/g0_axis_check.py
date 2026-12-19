#!/usr/bin/env python3
"""Adjudicate the third Westermann axis for the Allaire SOM_4 table.

Three candidate quantities appear in / around this table and they are NOT
interchangeable. This script demonstrates that from the data rather than from
convention, so the choice can be frozen once and cited.

  w_frozen  = wh / (dm1 - wh - uw)      Westermann w = a/a'
  W_raup    = dm1 / dm2                 Raup linear expansion = sqrt(WER)
  WER_raw   = (dm1/dm2)^2               the shipped column

Outputs a JSON summary; exits nonzero if the identity checks fail.
"""
import csv, json, sys
import numpy as np

SRC = "data/g0/candidates/allaire2023_SOM_4.csv"
REF = "data/g0/westermann_appendixD_example_datasets.csv"


def num(s):
    try:
        return float((s or "").strip().replace(",", "."))
    except (ValueError, AttributeError):
        return None


def load():
    D, Dm2, wh, uw, ww, wer = ([] for _ in range(6))
    for r in csv.DictReader(open(SRC, encoding="utf-8-sig")):
        v = [num(r[k]) for k in ("dm1", "dm2", "wh", "uw", "ww", "WER")]
        if None in v:
            continue
        D.append(v[0]); Dm2.append(v[1]); wh.append(v[2])
        uw.append(v[3]); ww.append(v[4]); wer.append(v[5])
    return tuple(np.array(x) for x in (D, Dm2, wh, uw, ww, wer))


def main():
    D, Dm2, wh, uw, ww, wer = load()
    ap = D - wh - uw
    ok = ap > 0
    D, Dm2, wh, uw, ww, wer, ap = D[ok], Dm2[ok], wh[ok], uw[ok], ww[ok], wer[ok], ap[ok]
    w_frozen = wh / ap
    W_raup = D / Dm2

    checks = {}
    # 1. WER really is (dm1/dm2)^2
    rel = np.abs(wer - W_raup ** 2) / W_raup ** 2
    checks["WER == (dm1/dm2)^2"] = {"median_rel_err": float(np.median(rel)),
                                    "max": float(rel.max()), "ok": bool(np.median(rel) < 1e-2)}
    # 2. sqrt(WER) is dm1/dm2, i.e. Raup, NOT Westermann w
    rel2 = np.abs(np.sqrt(wer) - W_raup) / W_raup
    checks["sqrt(WER) == dm1/dm2"] = {"median_rel_err": float(np.median(rel2)),
                                      "max": float(rel2.max()), "ok": bool(np.median(rel2) < 1e-2)}
    # 3. and it is materially different from w_frozen
    rel3 = np.abs(W_raup - w_frozen) / w_frozen
    checks["W_raup != w_frozen"] = {
        "median_rel_err": float(np.median(rel3)),
        "p90": float(np.quantile(rel3, 0.9)),
        "pct_over_5pct": float(100 * (rel3 > 0.05).mean()),
        "pct_over_10pct": float(100 * (rel3 > 0.10).mean()),
        "ok": bool(np.median(rel3) > 0.02)}
    # 4. dm2 is a DIAMETER (~76% of dm1); a' is a HEIGHT (~28% of D)
    checks["dm2 is not a_prime"] = {
        "median_dm2_over_D": float(np.median(Dm2 / D)),
        "median_a_prime_over_D": float(np.median(ap / D)),
        "ratio_of_medians": float(np.median(Dm2 / D) / np.median(ap / D)),
        "ok": bool(np.median(Dm2 / D) > 2 * np.median(ap / D))}
    # 5. reference behaviour of the explicit a' column
    ref_a, ref_ap = [], []
    for r in csv.DictReader(open(REF)):
        a, p = num(r.get("a_mm")), num(r.get("a_prime_mm"))
        if a and p:
            ref_a.append(a); ref_ap.append(p)
    ref_a, ref_ap = np.array(ref_a), np.array(ref_ap)
    checks["appendixD a_prime < a"] = {
        "median_a_prime_over_a": float(np.median(ref_ap / ref_a)),
        "pct_below_1": float(100 * (ref_ap < ref_a).mean()),
        "ok": bool((ref_ap < ref_a).mean() > 0.9)}

    windows = {}
    for lab, v in (("w_frozen", w_frozen), ("sqrt(WER)", np.sqrt(wer)), ("WER_raw", wer)):
        windows[lab] = {
            "median": float(np.median(v)),
            "min": float(v.min()), "max": float(v.max()),
            "pct_in_1_1.77": float(100 * ((v >= 1) & (v <= 1.77)).mean())}

    out = {"n_rows": int(len(D)), "checks": checks, "canonical_window": windows,
           "verdict": ("keep w = wh/(dm1-wh-uw); sqrt(WER) is Raup's W, a different axis")}
    print(json.dumps(out, indent=2))
    failed = [k for k, v in checks.items() if not v["ok"]]
    if failed:
        print("FAILED CHECKS:", failed, file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())

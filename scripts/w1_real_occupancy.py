#!/usr/bin/env python3
"""w1_real_occupancy.py -- FIRST REAL-DATA run of the frozen W1 estimator.

WHY THIS EXISTS
  scripts/w1_occupancy.py (lane @prism) implements and validates the frozen
  W1 occupancy machinery, but it has NO data path: it is only ever run against
  synthetic landscapes with known truth. Meanwhile the G0 sweep produced real
  speciment-level Westermann tables with >=3 estimable slices. Nobody has yet
  connected the two. This script does exactly that, and nothing more.

WHAT IT REPORTS
  For each real slice: n, genera, feasible cells N, |T|, observed O_top, the
  null expectation of O_top, the null-calibrated excess (gap), and whether the
  case is estimable at all under the frozen n/N thresholds.

  It then sweeps the proxy coefficients and reports how often the GO /
  CONDITIONAL / NO-GO verdict changes, because the frozen W1 top-region T is
  built from deterministic proxies whose exact coefficients are NOT published
  in closed form. A verdict that flips under coefficient jitter is not a
  verdict, and this script says so explicitly rather than picking a winner.

WHAT THIS IS NOT
  * The proxy pair here is NOT Hebdon et al. 2022 J1/J2. Those equations could
    not be extracted in closed form from the local reference texts, so
    ProxyParams remains the placeholder from the synthetic lane. Every number
    below is therefore PROVISIONAL ON THE PROXY and is never reported as a
    performance result.
  * No CFD, no GPU, no fitness/adaptive vocabulary. Geometry and a
    "performance landscape" only.
  * This does not relax the G0 gate. It quantifies what the gate is protecting.

DATA (verified, see notes/g0_search_quartz.md)
  C1  data/g0/candidates/allaire2023_SOM_4_westermann.csv
      1505 derived rows; U, w, Th computed from raw dm1/uw/ww/wh.
      Slices: Eifelian 665, Givetian 600, Emsian 240 -> 3 estimable.
  C0  data/g0/westermann_appendixD_example_datasets.csv
      177 rows, U/Th/w shipped by the authors, verified to 5e-13.
      Blocks: Anisian 96/56 genera, Hettangian 42/21 -> 2 estimable.

Usage
  UV_CACHE_DIR=$PWD/.uv-cache uv run --isolated --no-project --with numpy \
      python scripts/w1_real_occupancy.py --outdir results/w1_real
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
from dataclasses import asdict
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent

# --- import the frozen estimator unchanged (no edits to the frozen module) ---
sys.path.insert(0, str(HERE))
from w1_occupancy import (  # noqa: E402
    GridSpec,
    ProxyParams,
    bary_to_xy,
    estimability,
    evaluate_proxies,
    hull_mask,
    normalise_UTH,
    null_otop,
    o_top,
    top_decile,
)

MIN_SPECIMENS = 30
MIN_GENERA = 5
RESOLUTION = 12          # frozen primary; 6 and 8 are unusable at these n
VOTE = {"GO": 0.0, "CONDITIONAL": 0.75, "NOGO": 0.90}


def num(s):
    try:
        return float((s or "").strip().replace(",", "."))
    except (ValueError, AttributeError):
        return None


def load_allaire():
    """C1: derived Westermann table from Allaire et al. 2023 SOM_4."""
    path = ROOT / "data/g0/candidates/allaire2023_SOM_4_westermann.csv"
    if not path.exists():
        return {}
    out = {}
    for r in csv.DictReader(open(path)):
        u, th, w = num(r.get("U")), num(r.get("Th")), num(r.get("w"))
        if None in (u, th, w):
            continue
        stage = (r.get("Stage") or "").strip()
        if not stage:
            continue
        out.setdefault(stage, {"U": [], "Th": [], "w": [], "genus": set(),
                               "source": "allaire2023_SOM_4", "kind": "derived"})
        out[stage]["U"].append(u)
        out[stage]["Th"].append(th)
        out[stage]["w"].append(w)
        g = (r.get("Genus") or "").strip()
        if g:
            out[stage]["genus"].add(g)
    return out


def load_appendixD():
    """C0: Ritterbush & Bottjer 2012 Appendix D, U/Th/w as shipped."""
    path = ROOT / "data/g0/westermann_appendixD_example_datasets.csv"
    if not path.exists():
        return {}
    out = {}
    for r in csv.DictReader(open(path)):
        u, th, w = num(r.get("U")), num(r.get("Th")), num(r.get("w"))
        if None in (u, th, w):
            continue
        block = (r.get("block") or "").strip()
        if not block:
            continue
        out.setdefault(block, {"U": [], "Th": [], "w": [], "genus": set(),
                               "source": "westermann_appendixD", "kind": "shipped"})
        out[block]["U"].append(u)
        out[block]["Th"].append(th)
        out[block]["w"].append(w)
        g = (r.get("genus") or "").strip()
        if g:
            out[block]["genus"].add(g)
    return out


def run_slice(name, d, draws=1000, prm=ProxyParams(), seed=20261217):
    """Run the frozen estimator on one real slice. Returns a result dict."""
    U = np.asarray(d["U"], float)
    Th = np.asarray(d["Th"], float)
    w = np.asarray(d["w"], float)
    P_obs, _ = normalise_UTH(U, Th, w)
    n_occ = len(P_obs)
    n_gen = len(d["genus"])

    res = {
        "slice": name,
        "source": d["source"],
        "coordinate_kind": d["kind"],
        "n_specimens": n_occ,
        "n_genera": n_gen,
        "estimable_slice": bool(n_occ >= MIN_SPECIMENS and n_gen >= MIN_GENERA),
    }
    if not res["estimable_slice"] or n_occ == 0:
        res["skipped"] = "fails frozen >=30 specimens & >=5 genera rule"
        return res

    g = GridSpec(RESOLUTION)
    G = g.cell_centres()
    grid_xy = bary_to_xy(G)
    obs_xy = bary_to_xy(P_obs)
    feasible = hull_mask(obs_xy, grid_xy, margin=0.0)

    occupied = np.zeros(len(G), bool)
    for p in obs_xy:
        occupied[np.argmin(((grid_xy - p) ** 2).sum(axis=1))] = True

    o1, o2 = evaluate_proxies(G, prm)
    T = top_decile(o1, o2, frac=0.10)

    est = estimability(n_occ, int(feasible.sum()), int((T & feasible).sum()))
    obs = o_top(occupied, T, feasible)
    nul = null_otop(n_occ, feasible, T, draws, np.random.default_rng(seed))

    o_top_obs = obs["o_top"]
    null_mean = nul["mean"]
    gap = null_mean - o_top_obs if np.isfinite(o_top_obs) else np.nan
    real = bool(np.isfinite(gap) and gap > 0 and o_top_obs < nul["q025"])

    # frozen verdict, read on the null-calibrated excess (notes/w1_w2_design.md 4)
    if not est["estimable"]:
        verdict = "INSUFFICIENT"
    elif real and o_top_obs <= VOTE["GO"]:
        verdict = "GO"
    elif real:
        verdict = "CONDITIONAL"
    else:
        verdict = "NO_GO"

    res.update({
        "resolution": RESOLUTION,
        "n_feasible": int(feasible.sum()),
        "n_T_feasible": obs["n_T"],
        "o_top_observed": None if not np.isfinite(o_top_obs) else round(o_top_obs, 4),
        "o_top_null_expected": None if not np.isfinite(null_mean) else round(null_mean, 4),
        "null_q025": None if not np.isfinite(nul["q025"]) else round(nul["q025"], 4),
        "null_q95": None if not np.isfinite(nul["q95"]) else round(nul["q95"], 4),
        "gap": None if not np.isfinite(gap) else round(gap, 4),
        "gap_excludes_zero": real,
        "estimable": est["estimable"],
        "estimability": est,
        "verdict": verdict,
    })
    return res


def proxy_sweep(slices, configs, draws=300, seed=20261217):
    """Re-run every slice under jittered proxy coefficients; count verdict flips."""
    rows = []
    for label, prm in configs:
        for name, d in slices.items():
            r = run_slice(name, d, draws=draws, prm=prm, seed=seed)
            if r.get("skipped"):
                continue
            rows.append({"config": label, "slice": name,
                         "o_top": r["o_top_observed"], "gap": r["gap"],
                         "verdict": r["verdict"]})
    # verdict stability per slice
    stability = {}
    for name in {r["slice"] for r in rows}:
        vs = [r["verdict"] for r in rows if r["slice"] == name]
        counts = {v: vs.count(v) for v in set(vs)}
        majority = max(counts, key=counts.get)
        stability[name] = {
            "n_configs": len(vs),
            "counts": counts,
            "majority": majority,
            "stable": len(counts) == 1,
            "majority_fraction": round(counts[majority] / len(vs), 3),
        }
    return rows, stability


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", default="results/w1_real")
    ap.add_argument("--draws", type=int, default=1000)
    ap.add_argument("--seed", type=int, default=20261217)
    args = ap.parse_args()
    out = ROOT / args.outdir
    out.mkdir(parents=True, exist_ok=True)

    slices = {}
    slices.update(load_allaire())
    slices.update(load_appendixD())
    if not slices:
        print("FATAL: no input tables found", file=sys.stderr)
        return 2

    print(f"loaded {len(slices)} real slices\n")
    results = [run_slice(n, d, draws=args.draws, seed=args.seed)
               for n, d in slices.items()]

    hdr = f"{'slice':44s} {'n':>4} {'gen':>4} {'N':>4} {'|T|':>4} {'O_top':>6} {'null':>6} {'gap':>7}  verdict"
    print(hdr)
    print("-" * len(hdr))
    for r in results:
        if r.get("skipped"):
            print(f"{r['slice'][:44]:44s} {r['n_specimens']:4d} {r['n_genera']:4d}"
                  f"   -- skipped: {r['skipped']}")
            continue
        ot = "  n/a" if r["o_top_observed"] is None else f"{r['o_top_observed']:6.3f}"
        nl = "  n/a" if r["o_top_null_expected"] is None else f"{r['o_top_null_expected']:6.3f}"
        gp = "   n/a" if r["gap"] is None else f"{r['gap']:7.3f}"
        print(f"{r['slice'][:44]:44s} {r['n_specimens']:4d} {r['n_genera']:4d}"
              f" {r['n_feasible']:4d} {r['n_T_feasible']:4d} {ot} {nl} {gp}  {r['verdict']}")

    # ---- proxy sensitivity: the point of the exercise ----
    configs = [
        ("default", ProxyParams()),
        ("drag_Th_x2", ProxyParams(k_drag_Th=2.0)),
        ("drag_Th_x0.5", ProxyParams(k_drag_Th=0.5)),
        ("drag_w_x2", ProxyParams(k_drag_w=1.0)),
        ("stab_Th_x2", ProxyParams(k_stab_Th=2.0)),
        ("stab_w_x2", ProxyParams(k_stab_w=-0.5)),
        ("swap_weights", ProxyParams(k_drag_Th=0.5, k_stab_Th=2.0)),
    ]
    sweep_rows, stability = proxy_sweep(
        {k: v for k, v in slices.items()}, configs, draws=300, seed=args.seed)

    print("\n--- proxy sensitivity (frozen W1 T rule is proxy-built) ---")
    for name, s in stability.items():
        print(f"  {name[:40]:40s} stable={s['stable']!s:5s} "
              f"majority={s['majority']:12s} ({s['majority_fraction']:.0%} of {s['n_configs']} cfgs) "
              f"counts={s['counts']}")

    n_stable = sum(1 for s in stability.values() if s["stable"])
    report = {
        "generated_by": "scripts/w1_real_occupancy.py",
        "resolution": RESOLUTION,
        "draws": args.draws,
        "seed": args.seed,
        "min_specimens": MIN_SPECIMENS,
        "min_genera": MIN_GENERA,
        "proxy_is_published_J1_J2": False,
        "proxy_caveat": ("ProxyParams is the placeholder from the synthetic lane; "
                         "Hebdon 2022 J1/J2 could not be extracted in closed form "
                         "from local texts. All numbers are PROVISIONAL ON THE PROXY."),
        "n_slices_loaded": len(slices),
        "n_slices_estimable": sum(1 for r in results if r.get("estimable_slice")),
        "slices": results,
        "proxy_sensitivity": {
            "configs": [c[0] for c in configs],
            "stable_slices": n_stable,
            "total_slices": len(stability),
            "per_slice": stability,
        },
    }
    (out / "w1_real_report.json").write_text(json.dumps(report, indent=2))
    with open(out / "w1_real_slices.csv", "w", newline="") as fh:
        cols = ["slice", "source", "n_specimens", "n_genera", "estimable_slice",
                "n_feasible", "n_T_feasible", "o_top_observed",
                "o_top_null_expected", "gap", "gap_excludes_zero", "verdict"]
        w = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
        w.writeheader()
        for r in results:
            w.writerow(r)
    with open(out / "w1_real_proxy_sweep.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["config", "slice", "o_top", "gap", "verdict"])
        w.writeheader()
        w.writerows(sweep_rows)

    est = report["n_slices_estimable"]
    print(f"\nestimable real slices: {est} / {len(slices)}")
    print(f"verdict-stable slices under proxy jitter: {n_stable} / {len(stability)}")
    print(f"wrote {out/'w1_real_report.json'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())

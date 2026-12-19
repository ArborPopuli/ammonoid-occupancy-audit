#!/usr/bin/env python3
"""
Evaluate the frozen circularity prereg (notes/PREREG_circularity.md) ONCE.

The prereg froze: unit = both-halves peristome; inclusion = closed rings only;
min 4 closed stages; ordering by aperture size; K=2 primary window (K=1,3
sensitivity); statistic = isoperimetric ratio 4*pi*A/P^2 with the closing chord in
BOTH area and perimeter; paired within-specimen sign test + 10,000 label-shuffle
permutations, seed 20261217; and a hard sanity gate 0 <= iso <= 1.

This script exists because the published -0.0966 was 4.4-7.5x larger than four
other pipelines. The cause was found (area closed the ring, perimeter did not; iso
reached 1.91, which is impossible for a simple closed curve). The corrected
definition is frozen here and applied once.

Design rules honoured:
  - sanity gate aborts the run rather than reporting a number;
  - K=2 alone can carry a verdict; K=1/K=3 are printed as sensitivity;
  - no parameter is chosen after seeing the result.

Run:
  UV_CACHE_DIR=$PWD/.uv-cache uv run --isolated --no-project \
      --with rdata --with numpy python scripts/circularity_prereg.py
"""

import json
import sys
import warnings
from pathlib import Path

import numpy as np

warnings.filterwarnings("ignore")

import importlib.util

_spec = importlib.util.spec_from_file_location(
    "ont", str(Path(__file__).with_name("ontogeny_reachability.py"))
)
ont = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(ont)

# ---------------------------------------------------------------------------
# FROZEN PARAMETERS — do not edit after seeing any result
# ---------------------------------------------------------------------------
SEED = 20261217
MIN_CLOSED_STAGES = 4
K_PRIMARY = 2
WINDOW_SENSITIVITY = (1, 3)
N_PERM = 10000
MIN_SPECIMENS = 30
ALPHA = 0.01


# ---------------------------------------------------------------------------
# The frozen statistic
# ---------------------------------------------------------------------------
def isoperimetric(xy):
    """
    Isoperimetric ratio 4*pi*A/P^2 on a CLOSED polygon.

    Both A and P must describe the same closed curve. The published version
    closed the polygon for A (implicitly, via np.roll) but summed P over the open
    path, so the untraversed chord was missing from the denominator. That inflated
    the ratio by ~1.33x on average and, worse, by an amount that depends on how
    open the outline is -- so it did not cancel between windows.

    Raises if the value is outside [0, 1], which is impossible for a simple closed
    curve and was the tell that the original implementation missed.
    """
    x, y = xy[:, 0], xy[:, 1]
    area = 0.5 * abs(np.dot(x, np.roll(y, -1)) - np.dot(y, np.roll(x, -1)))
    closed = np.vstack([xy, xy[:1]])          # the chord IS part of the perimeter
    perim = np.linalg.norm(np.diff(closed, axis=0), axis=1).sum()
    if perim <= 0:
        return np.nan
    iso = 4.0 * np.pi * area / perim**2
    if iso < -1e-9 or iso > 1.0 + 1e-9:
        raise ValueError(
            f"isoperimetric ratio {iso:.6f} outside [0,1] — a simple closed curve "
            f"cannot exceed 1; geometry is inconsistent. Aborting (sanity gate)."
        )
    return float(min(iso, 1.0))


def closed_ring_series(trajectories):
    """Per specimen: closed-ring stages only, ordered by aperture size."""
    series = {}
    for sid, tr in trajectories.items():
        stages = [d for d in tr["stages"] if d["n_halves"] == 2]
        if len(stages) < MIN_CLOSED_STAGES:
            continue
        stages = sorted(stages, key=lambda d: d["rms_size"])
        vals = []
        for d in stages:
            iso = isoperimetric(d["xy"])
            if np.isfinite(iso):
                vals.append(iso)
        if len(vals) >= MIN_CLOSED_STAGES:
            series[sid] = {
                "iso": np.asarray(vals),
                "genus": tr["meta"].get("genus"),
            }
    return series


def window_delta(vals, k):
    """late mean minus early mean, windows of k stages at each end."""
    k = max(1, min(k, len(vals) // 2))
    return float(vals[-k:].mean() - vals[:k].mean()), k


def sign_test_two_sided(deltas):
    """Exact two-sided sign test (no distributional assumption)."""
    from math import comb
    d = np.asarray([x for x in deltas if np.isfinite(x) and x != 0])
    n = len(d)
    if n == 0:
        return np.nan, 0, 0
    pos = int(np.sum(d > 0))
    k = min(pos, n - pos)
    p = min(1.0, 2.0 * sum(comb(n, i) for i in range(k + 1)) / 2**n)
    return float(p), pos, n


def permutation_test(series, k, n_perm=N_PERM, seed=SEED):
    """
    One-sided null: does obs Δ fall below what within-specimen label shuffling gives?

    For each specimen its own stage labels are permuted, so every specimen keeps
    its own values, its own length and its own genus -- only the ontogenetic order
    is destroyed.
    """
    rng = np.random.default_rng(seed)
    obs = np.mean([window_delta(v["iso"], k)[0] for v in series.values()])
    null = np.empty(n_perm)
    for i in range(n_perm):
        deltas = []
        for v in series.values():
            vals = v["iso"]
            perm = rng.permutation(vals)
            deltas.append(window_delta(perm, k)[0])
        null[i] = np.mean(deltas)
    p = float((np.sum(null <= obs) + 1) / (n_perm + 1))
    return {
        "observed_mean_delta": float(obs),
        "p_one_sided": p,
        "null_mean": float(null.mean()),
        "null_sd": float(null.std(ddof=1)),
        "null_q05": float(np.quantile(null, 0.05)),
    }


def main():
    root = Path(".").resolve()
    spec_tab, landmarks, _ = ont.load_data(root)
    tr = ont.build_trajectories(landmarks, spec_tab, verbose=False)
    print(f"[load] {len(tr)} specimens with >= {ont.MIN_STAGES} stages (any halves)")

    series = closed_ring_series(tr)
    n_stages_total = sum(len(v["iso"]) for v in series.values())
    print(f"[unit] {len(series)} specimens, {n_stages_total} closed-ring stages")

    if len(series) < MIN_SPECIMENS:
        print(f"[INVALID] only {len(series)} specimens survive the frozen inclusion "
              f"(need >= {MIN_SPECIMENS}); nothing is reported.")
        return 2

    deltas = {sid: window_delta(v["iso"], K_PRIMARY)[0] for sid, v in series.items()}
    dvals = np.array(list(deltas.values()))
    p_sign, n_pos, n_tot = sign_test_two_sided(dvals)
    frac_dec = float(np.mean(dvals < 0))
    perm = permutation_test(series, K_PRIMARY)

    print("\n=== PRIMARY (frozen): K=2, closed rings only ===")
    print(f"  specimens            : {len(dvals)}")
    print(f"  mean delta iso       : {dvals.mean():+.4f}")
    print(f"  median delta iso     : {np.median(dvals):+.4f}")
    print(f"  fraction decreasing  : {frac_dec:.3f} ({int((dvals<0).sum())}/{len(dvals)})")
    print(f"  sign test (2-sided)  : p = {p_sign:.3g}")
    print(f"  permutation (1-sided): p = {perm['p_one_sided']:.3g} "
          f"(null mean {perm['null_mean']:+.4f}, q05 {perm['null_q05']:+.4f})")

    early = np.mean([v["iso"][:K_PRIMARY].mean() for v in series.values()])
    late = np.mean([v["iso"][-K_PRIMARY:].mean() for v in series.values()])
    print(f"  absolute iso scale   : early {early:.4f} -> late {late:.4f}")

    # ---- verdict, mechanically from the frozen rule -----------------------
    supported = (
        dvals.mean() < 0
        and p_sign < ALPHA
        and frac_dec >= 0.60
        and perm["p_one_sided"] < ALPHA
    )
    directional = dvals.mean() < 0 and (
        (ALPHA <= p_sign < 0.05) or (frac_dec >= 0.60 and perm["p_one_sided"] >= ALPHA)
    )
    verdict = ("SUPPORTED" if supported
               else "DIRECTIONAL ONLY" if directional
               else "NOT SUPPORTED")
    print(f"\n  VERDICT: {verdict}")

    # ---- sensitivity: disclosed, never used to pick a verdict --------------
    print("\n=== SENSITIVITY (not the headline) ===")
    sens = {}
    for k in WINDOW_SENSITIVITY:
        dk = np.array([window_delta(v["iso"], k)[0] for v in series.values()])
        pk, _, _ = sign_test_two_sided(dk)
        sens[f"K={k}"] = {"mean_delta": float(dk.mean()),
                          "frac_dec": float(np.mean(dk < 0)),
                          "sign_p": pk}
        print(f"  K={k}: mean {dk.mean():+.4f}  frac_dec {np.mean(dk<0):.3f}  "
              f"p={pk:.3g}")

    for floor in (4, 6):
        sub = {s: v for s, v in series.items() if len(v["iso"]) >= floor}
        if len(sub) < 10:
            continue
        ds = np.array([window_delta(v["iso"], K_PRIMARY)[0] for v in sub.values()])
        ps, _, _ = sign_test_two_sided(ds)
        sens[f"min_stages={floor}"] = {"n": len(sub), "mean_delta": float(ds.mean()),
                                       "frac_dec": float(np.mean(ds < 0)),
                                       "sign_p": ps}
        print(f"  min_stages>={floor}: n={len(sub)}  mean {ds.mean():+.4f}  "
              f"frac_dec {np.mean(ds<0):.3f}  p={ps:.3g}")

    # leave-one-genus-out: report the span, do not pick the best
    genera = sorted({v["genus"] for v in series.values() if v["genus"]})
    loo = {}
    for g in genera:
        sub = {s: v for s, v in series.items() if v["genus"] != g}
        if len(sub) < 10:
            continue
        ds = np.array([window_delta(v["iso"], K_PRIMARY)[0] for v in sub.values()])
        n_del = len(series) - len(sub)
        loo[g] = {"deleted_n": n_del, "mean_delta": float(ds.mean()),
                  "frac_dec": float(np.mean(ds < 0))}
    if loo:
        vals = [v["mean_delta"] for v in loo.values()]
        print(f"  leave-one-genus-out: span {min(vals):+.4f} .. {max(vals):+.4f} "
              f"across {len(loo)} genera")
        worst = max(loo.items(), key=lambda kv: abs(kv[1]["mean_delta"] - dvals.mean()))
        print(f"    most influential: {worst[0]} (deleted n={worst[1]['deleted_n']}, "
              f"delta {worst[1]['mean_delta']:+.4f})")

    out = {
        "prereg": "notes/PREREG_circularity.md",
        "frozen_parameters": {
            "SEED": SEED, "MIN_CLOSED_STAGES": MIN_CLOSED_STAGES,
            "K_PRIMARY": K_PRIMARY, "N_PERM": N_PERM,
            "MIN_SPECIMENS": MIN_SPECIMENS, "ALPHA": ALPHA,
            "unit": "both-halves peristome", "inclusion": "closed rings only",
            "statistic": "4*pi*A/P^2 with closing chord in both A and P",
        },
        "n_specimens": len(dvals),
        "n_closed_stages": n_stages_total,
        "mean_delta": float(dvals.mean()),
        "median_delta": float(np.median(dvals)),
        "frac_decreasing": frac_dec,
        "sign_test_p": p_sign,
        "permutation": perm,
        "absolute_iso_early": float(early),
        "absolute_iso_late": float(late),
        "verdict": verdict,
        "sensitivity": sens,
        "leave_one_genus_out": loo,
        "published_value_superseded": {
            "mean_delta": -0.0966,
            "status": "WITHDRAWN — computed with area closed but perimeter open; "
                      "iso reached 1.91, impossible for a simple closed curve",
        },
    }
    outp = root / "results" / "circularity_prereg.json"
    outp.parent.mkdir(exist_ok=True)
    outp.write_text(json.dumps(out, indent=2))
    print(f"\n[write] {outp}")
    return 0


if __name__ == "__main__":
    sys.exit(main())

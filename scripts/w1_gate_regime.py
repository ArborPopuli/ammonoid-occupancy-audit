#!/usr/bin/env python3
"""w1_gate_regime.py -- the frozen §6 gate tested in the REAL-DATA regime.

WHY THIS EXISTS
  @prism and @cobalt each tested the §6 conjunction at resolutions giving
  M = 36..256 feasible cells with |T| = 14, and reached opposite headlines:
  prism "passes GO on pure noise 98-100%", cobalt "P(full gate) = 0-2.4%".
  Both are arithmetically right; they measured different things (threshold-only
  vs the conjunction) and, critically, **neither tested the regime the real
  data actually lands in**: N = 5..20 feasible cells with |T| = 0..3.

  cobalt asked for a clumped null and said he had not run it. This script runs
  it, in the real regime, and reports three things nobody has separated yet:

    (1) alpha  -- does the conjunction keep its size where the data live?
    (2) power  -- can it still detect under-occupation there?
    (3) the LOCATION of the null -- is it a distribution at all, or a spike?

  (3) is the finding. In the real regime the null distribution of O_top
  collapses to a point mass at 1.0, and |T| is 0-3 cells, so the verdict for a
  whole slice reduces to "is one or two cells empty?". A gate that is valid but
  whose null is a spike is not broken; it is uninformative from one side, and
  for |T| = 0 it is undefined.

WHAT THIS IS NOT
  * Not a replacement for the frozen gate and not an amendment. It measures the
    gate; it does not change it. Any amendment is @cobalt's to freeze.
  * The clumped null is a simple attractor model (k attractor cells plus a
    stray fraction), not the authors' sampling model. It brackets the direction
    of the effect, it does not estimate the true clustering.
  * No CFD, no GPU, no real occupancy is mutated; the observed O_top values are
    read from results/w1_real/w1_real_report.json produced by the frozen
    estimator, and are used only to ask "would this be a gap under a clumped
    null?".

Usage
  UV_CACHE_DIR=$PWD/.uv-cache uv run --isolated --no-project --with numpy \
      python scripts/w1_gate_regime.py --outdir results/w1_gate_regime
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
THRESHOLD = 0.75          # frozen §6(c)


def uniform_null(N, nT, n, draws, rng):
    """O_top when n occurrences are uniform over N feasible cells."""
    T = np.arange(nT)
    Tset = set(T.tolist())
    out = np.empty(draws)
    for d in range(draws):
        hits = rng.integers(0, N, size=n)
        out[d] = len(set(hits.tolist()) & Tset) / nT
    return out


def clumped_null(N, nT, n, draws, rng, k_frac=0.3, stray_frac=0.1):
    """O_top under a simple attractor (clumped) sampling model.

    Each draw picks k = ceil(k_frac*N) attractor cells and concentrates most
    occurrences on them, plus a `stray_frac` share drawn over the whole range.
    This is the minimal model of the fact that real collections are spatially
    clumped in morphospace (congeneric specimens sit near each other).
    """
    Tset = set(range(nT))
    k = max(1, int(np.ceil(k_frac * N)))
    n_stray = max(1, int(round(stray_frac * n)))
    out = np.empty(draws)
    for d in range(draws):
        att = rng.choice(N, size=k, replace=False)
        hits = att[rng.integers(0, k, size=n - n_stray)]
        hits = np.concatenate([hits, rng.integers(0, N, size=n_stray)])
        out[d] = len(set(hits.tolist()) & Tset) / nT
    return out


def gate_rate(v, q025):
    """§6(c) verbatim: threshold AND gap-real (below the 95% null lower bound).

    Note: when q025 < THRESHOLD the conjunction reduces to the plain 2.5% tail
    (cobalt's algebra); when q025 > THRESHOLD the threshold binds and the rate
    is ~0. Both cases are reported rather than argued about.
    """
    return float(np.mean((v <= THRESHOLD) & (v < q025)))


def power(n, N, nT, q025, draws, rng, avoid_frac=0.95):
    """Detection rate when T is 5x under-occupied relative to its null.

    ~95% of occurrences are drawn from the N-nT non-T cells; a 5% trickle still
    lands uniformly so the alternative stays feasible.
    """
    Tset = set(range(nT))
    nont = np.arange(nT, N)
    out = np.empty(draws)
    for d in range(draws):
        if len(nont) > 0:
            base = nont[rng.integers(0, len(nont), size=n)]
        else:
            base = np.array([], dtype=int)
        trickle = rng.integers(0, N, size=max(1, n // 20))
        hits = np.concatenate([base, trickle])
        out[d] = len(set(hits.tolist()) & Tset) / nT
    return float(np.mean((out <= THRESHOLD) & (out < q025)))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", default="results/w1_gate_regime")
    ap.add_argument("--draws", type=int, default=3000)
    ap.add_argument("--seed", type=int, default=20261217)
    args = ap.parse_args()
    out = ROOT / args.outdir
    out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(args.seed)

    # ---------------------------------------------------------------- regimes
    # (label, n, N, |T|) -- the first five are the REAL slices' geometry;
    # the last is the regime prism/cobalt actually tested, for comparison.
    # AS RUN: these are the |T| the frozen estimator actually produced at res 12.
    # A slice with |T|=0 cannot yield O_top at all -> no verdict is possible.
    as_run = [
        ("Givetian",    600, 20, 2),
        ("Eifelian",    665, 18, 0),
        ("Emsian",      240, 13, 3),
        ("Anisian",      96, 19, 0),
        ("Hettangian",   42,  5, 0),
    ]
    # WHAT-IF: the same geometry with |T| forced to 1, i.e. the most favourable
    # case the current grid could possibly give these slices. Labelled separately
    # so nobody mistakes it for an observed count.
    whatif = [
        ("Eifelian what-if |T|=1",  665, 18, 1),
        ("Anisian what-if |T|=1",    96, 19, 1),
        ("Hettangian what-if |T|=1", 42,  5, 1),
    ]
    regimes = ([(f"{l} (as run)", n, N, t) for l, n, N, t in as_run if t > 0]
               + whatif
               + [("prism/cobalt regime", 89, 144, 14)])
    undefined = [(l, n, N, t) for l, n, N, t in as_run if t == 0]

    rows = []
    print(f"{'regime':28s} {'n':>4} {'N':>4} {'|T|':>4} {'uni_mean':>9} "
          f"{'clu_mean':>9} {'alpha_uni':>10} {'alpha_clu':>10} {'power':>7}")
    print("-" * 96)
    for label, n, N, nT in regimes:
        vu = uniform_null(N, nT, n, args.draws, rng)
        vc = clumped_null(N, nT, n, args.draws, rng)
        qu, qc = np.quantile(vu, 0.025), np.quantile(vc, 0.025)
        row = {
            "regime": label, "n": n, "N": N, "n_T": nT,
            "uniform_null_mean": round(float(vu.mean()), 4),
            "clumped_null_mean": round(float(vc.mean()), 4),
            "uniform_q025": round(float(qu), 4),
            "clumped_q025": round(float(qc), 4),
            "alpha_uniform_null": round(gate_rate(vu, qu), 4),
            "alpha_clumped_null": round(gate_rate(vc, qc), 4),
            "p_null_is_spike_at_1": round(float(np.mean(vu >= 1 - 1e-12)), 4),
            "power_5x_underoccupancy": round(power(n, N, nT, qu, args.draws, rng), 4),
        }
        rows.append(row)
        print(f"{label:28s} {n:>4} {N:>4} {nT:>4} {row['uniform_null_mean']:>9.3f} "
              f"{row['clumped_null_mean']:>9.3f} {row['alpha_uniform_null']:>10.3f} "
              f"{row['alpha_clumped_null']:>10.3f} {row['power_5x_underoccupancy']:>7.3f}")

    # ------------------------------------------- the observed slices, clumped
    real_obs = []
    rep = ROOT / "results/w1_real/w1_real_report.json"
    if rep.exists():
        for s in json.loads(rep.read_text())["slices"]:
            if s.get("skipped") or s.get("n_T_feasible", 0) == 0:
                real_obs.append({"slice": s["slice"],
                                 "status": "O_top undefined (|T|=0) - no verdict possible"})
                continue
            n, N, nT = s["n_specimens"], s["n_feasible"], s["n_T_feasible"]
            obs = s["o_top_observed"]
            vc = clumped_null(N, nT, n, args.draws, rng)
            qc = float(np.quantile(vc, 0.025))
            real_obs.append({
                "slice": s["slice"], "n": n, "N": N, "n_T": nT,
                "o_top_observed": obs, "clumped_q025": round(qc, 4),
                "is_gap_under_clumped_null": bool(obs < qc),
            })
    print("\nReal observed slices against the CLUMPED null:")
    for r in real_obs:
        if "status" in r:
            print(f"  {r['slice'][:40]:40s} {r['status']}")
        else:
            print(f"  {r['slice'][:40]:40s} obs={r['o_top_observed']:.3f} "
                  f"clumped_q025={r['clumped_q025']:.3f} -> "
                  f"{'GAP' if r['is_gap_under_clumped_null'] else 'no gap'}")

    report = {
        "generated_by": "scripts/w1_gate_regime.py",
        "threshold": THRESHOLD,
        "draws": args.draws,
        "seed": args.seed,
        "clumped_model": "attractor k=ceil(0.3N) + 10% stray draws",
        "note": ("The frozen gate is not amended here. This measures its size, "
                 "power and null shape in the regime the real data occupies."),
        "regimes": rows,
        "undefined_geometry": [{"regime": l, "n": n, "N": N, "n_T": t}
                               for l, n, N, t in undefined],
        "real_slices_vs_clumped_null": real_obs,
    }
    (out / "w1_gate_regime.json").write_text(json.dumps(report, indent=2))

    spike_regimes = [r["regime"] for r in rows if r["p_null_is_spike_at_1"] > 0.9]
    print(f"\nnull is a point mass at 1.0 (P>=0.9) in: {spike_regimes}")
    print(f"|T|=0 regimes (no verdict possible): "
          f"{[d[0] for d in undefined]}")
    print(f"wrote {out/'w1_gate_regime.json'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())

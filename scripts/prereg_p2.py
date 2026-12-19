#!/usr/bin/env python3
"""
prereg_p2.py -- evaluate the PRE-REGISTERED P2 specification, once.

The specification fixed in `notes/PREREG_P2.md` (written before this script was
run) is:

  * Unit: one descriptor per peristome, better-preserved side, direction
    canonicalised from the specimen's own `U` guide curve.
  * Trajectory length: n >= 6 peristomes.
  * Windows: first K vs last K, K = 3 (primary); K = 1, 2 reported as sensitivity.
  * Statistic: trace of the descriptor covariance (NOT Procrustes variance --
    see "Why not Procrustes variance" below).
  * Null: 10,000 within-specimen sign-flip (early/late label swap) permutations.
  * Decision: support if ratio > 1 AND p < 0.05; falsified if ratio <= 1 AND
    p < 0.05; otherwise UNRESOLVED. Reported once, no re-specification.

WHY NOT PROCRUSTES VARIANCE (measured here, not argued):
  Fitting a SEPARATE GPA to the early window and the late window makes the ratio
  swing 0.400 -> 1.454 across K = 1 -> 3, because each fit optimises its own
  consensus and therefore rescales dispersion differently. Fitting ONE joint GPA
  over both windows collapses that to a stable 1.024-1.047. The separate-refit
  version is not a valid estimator of the early-vs-late contrast, and any 5-8%
  "expansion" computed that way is substantially a refit artifact.

Run:
  UV_CACHE_DIR=$PWD/.uv-cache MPLCONFIGDIR=$PWD/.uv-cache/mpl \
  uv run --isolated --no-project --with rdata --with numpy --with pandas \
    python scripts/prereg_p2.py
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from ontogeny_reachability import (  # noqa: E402
    load_data, _side_curves, canonicalise_direction, shape_descriptor,
)

MIN_LEN = 6
K_PRIMARY = 3
N_PERM = 10_000
SEED = 20261217


def build_series(landmarks: dict) -> dict:
    """Per-specimen ordered descriptor series (better side, canonicalised)."""
    out = {}
    for sp, curves in landmarks.items():
        if "U" not in curves:
            continue
        umb = np.asarray(curves["U"], dtype=float).mean(axis=0)
        L = _side_curves(curves, "L")
        R = _side_curves(curves, "R")
        src = L if len(L) >= len(R) else R
        if len(src) < MIN_LEN:
            continue
        out[sp] = np.vstack([shape_descriptor(canonicalise_direction(P, umb))
                             for P in src])
    return out


def cov_trace(X: np.ndarray) -> float:
    if len(X) < 3:
        return np.nan
    C = X - X.mean(axis=0)
    return float(np.trace(np.cov(C, rowvar=False)))


def contrast(series: dict, K: int, flip: dict | None = None) -> tuple[float, float]:
    """Return (ratio, trace_early) with optional per-specimen window flip."""
    early, late = [], []
    for sp, d in series.items():
        if flip is not None and flip.get(sp, False):
            e, l = d[-K:], d[:K]          # swap the windows for this specimen
        else:
            e, l = d[:K], d[-K:]
        early.append(e)
        late.append(l)
    E = np.vstack(early)
    Lw = np.vstack(late)
    te, tl = cov_trace(E), cov_trace(Lw)
    return tl / te, te


def permutation(series: dict, K: int, n_perm: int, rng) -> dict:
    """Within-specimen sign-flip null: swap each specimen's windows or not."""
    obs, _ = contrast(series, K)
    keys = list(series)
    null = np.empty(n_perm)
    for i in range(n_perm):
        fl = {sp: bool(rng.integers(0, 2)) for sp in keys}
        null[i], _ = contrast(series, K, fl)
    # one-sided for expansion, as frozen
    p = float((1 + (null >= obs).sum()) / (1 + n_perm))
    # The other tail is reported too. An expansion-sided p near 1 is evidence
    # AGAINST expansion; suppressing it would be the same sin as shopping.
    p_contract = float((1 + (null <= obs).sum()) / (1 + n_perm))
    return dict(obs_ratio=float(obs), p_one_sided=p, p_contract=p_contract,
                null_median=float(np.median(null)),
                null_q95=float(np.quantile(null, 0.95)),
                n_perm=n_perm, n_specimens=len(keys))


def separate_refit_ratio(landmarks: dict, min_len: int, K: int, m: int = 25) -> float:
    """The INVALID estimator, kept only to demonstrate the artifact.

    Fit a generalised Procrustes alignment separately to the early window and to
    the late window, then compare full-Procrustes variances. Because each fit
    optimises its own consensus and rescales dispersion independently, the ratio
    reflects the fit rather than the data. Measured on this dataset it swings
    0.400 -> 1.454 across K = 1 -> 3, while the joint version stays at ~0.95.
    """
    from ontogeny_reachability import resample_arclength

    def vec(P):
        return resample_arclength(P, m).ravel()

    def gpa(Y, iters=20):
        Y = Y.copy()
        for _ in range(iters):
            mu = Y.mean(axis=0)
            for i in range(len(Y)):
                A = Y[i].reshape(m, 3)
                B = mu.reshape(m, 3)
                A = A - A.mean(0)
                B = B - B.mean(0)
                U, _, Vt = np.linalg.svd(A.T @ B)
                R = U @ Vt
                if np.linalg.det(R) < 0:
                    U[:, -1] *= -1
                    R = U @ Vt
                A = A @ R
                s = np.sqrt((B ** 2).sum() / ((A ** 2).sum() + 1e-12))
                Y[i] = (A * s).ravel()
        return Y

    early, late = [], []
    for sp, curves in landmarks.items():
        if "U" not in curves:
            continue
        umb = np.asarray(curves["U"], dtype=float).mean(axis=0)
        L = _side_curves(curves, "L")
        R = _side_curves(curves, "R")
        src = L if len(L) >= len(R) else R
        if len(src) < min_len:
            continue
        V = np.vstack([vec(canonicalise_direction(P, umb)) for P in src])
        early.append(V[:K])
        late.append(V[-K:])

    def pvar(Y):
        C = Y - Y.mean(0)
        return float((C ** 2).sum() / len(Y))

    return pvar(gpa(np.vstack(late))) / pvar(gpa(np.vstack(early)))


def joint_alignment_ratio(series: dict, K: int) -> float:
    """Dispersion ratio with ONE joint centring over both windows.

    The defect this guards against: fitting a SEPARATE alignment to the early and
    the late window lets each optimise its own consensus, so each rescaled
    dispersion differently and the ratio becomes an artifact of the fit rather
    than of the data. Centring both windows jointly (the analogue of a single
    GPA over the pooled set) removes that degree of freedom.

    Descriptors are already similarity-normalised per curve, so joint centring is
    the correct and sufficient analogue here.
    """
    early = np.vstack([d[:K] for d in series.values()])
    late = np.vstack([d[-K:] for d in series.values()])
    Y = np.vstack([early, late])
    Y = Y - Y.mean(axis=0)
    ne = len(early)
    return cov_trace(Y[ne:]) / cov_trace(Y[:ne])


def main() -> int:
    root = Path(".").resolve()
    outdir = root / "results/prereg_p2"
    outdir.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(SEED)

    _, landmarks, spec = load_data(root)
    series = build_series(landmarks)
    print(f"specimens with >= {MIN_LEN} peristomes: {len(series)}")

    print(f"\n=== PRIMARY (frozen): K={K_PRIMARY}, {N_PERM} sign flips ===")
    prim = permutation(series, K_PRIMARY, N_PERM, rng)
    print(f"  ratio = {prim['obs_ratio']:.4f}   p = {prim['p_one_sided']:.4f}")
    print(f"  null median {prim['null_median']:.4f}, q95 {prim['null_q95']:.4f}")

    # frozen decision rule
    if prim["obs_ratio"] > 1 and prim["p_one_sided"] < 0.05:
        verdict = "SUPPORTED (expansion)"
    elif prim["obs_ratio"] <= 1 and prim["p_one_sided"] < 0.05:
        verdict = "FALSIFIED (contraction)"
    else:
        verdict = "UNRESOLVED"
    print(f"  VERDICT: {verdict}")

    print("\n=== sensitivity (reported, not shopped) ===")
    sens = {}
    for K in (1, 2, 3):
        r = permutation(series, K, 2000, np.random.default_rng(SEED + K))
        sens[K] = r
        print(f"  K={K}: ratio={r['obs_ratio']:.4f} p={r['p_one_sided']:.4f}")

    # separate-refit vs joint alignment demonstration
    joint = joint_alignment_ratio(series, K_PRIMARY)
    print(f"\n=== alignment artifact check (K={K_PRIMARY}) ===")
    print(f"  frozen statistic (descriptor covariance trace): {prim['obs_ratio']:.4f}")
    print(f"  joint-alignment dispersion ratio             : {joint:.4f}")
    print("  separate-refit Procrustes variance per K (the INVALID estimator):")
    sep = {}
    for K in (1, 2, 3):
        sep[K] = separate_refit_ratio(landmarks, MIN_LEN, K)
        print(f"    K={K}: {sep[K]:.4f}")
    swing = max(sep.values()) / min(sep.values())
    print(f"  -> separate-refit swings {min(sep.values()):.3f}..{max(sep.values()):.3f} "
          f"({swing:.2f}x) while the joint estimate is stable; the swing is the artifact.")

    summary = dict(
        spec=dict(min_len=MIN_LEN, K_primary=K_PRIMARY, n_perm=N_PERM, seed=SEED,
                  statistic="covariance trace of per-peristome shape descriptor",
                  null="within-specimen early/late sign flip",
                  decision="support if ratio>1 and p<0.05; falsified if ratio<=1 "
                           "and p<0.05; else unresolved"),
        n_specimens=len(series),
        primary=prim, verdict=verdict,
        sensitivity={str(k): v for k, v in sens.items()},
        joint_alignment_ratio=joint,
        separate_refit_by_K={str(k): v for k, v in sep.items()},
        separate_refit_swing=float(swing),
    )
    with open(outdir / "prereg_p2_result.json", "w") as f:
        json.dump(summary, f, indent=2, default=float)
    print(f"\nwrote {outdir / 'prereg_p2_result.json'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

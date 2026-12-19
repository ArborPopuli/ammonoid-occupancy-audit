#!/usr/bin/env python3
"""
p2_statistic_dependence.py -- attribution correction + statistic-dependence test.

TWO FINDINGS, both of which change the P2 record.

1. ATTRIBUTION CORRECTION (Director #486, verified here).
   My `notes/PREREG_P2.md` attributed a "3.63x GPA-refit artifact" to the
   Director's pipeline via a 0.400 / 0.973 / 1.454 table. That was WRONG. The
   Director's pipeline fits GPA ONCE globally, before any window is formed.
   Running all three estimators on the same data:

       K   (a) separate refit   (b) global fit   (c) descriptor cov trace
       1            0.3977          1.0237               0.9232
       2            0.9611          1.0471               0.9466
       3            1.4422          1.0323               0.9513

   The 3.63x swing belongs to (a) -- a *separate-refit* implementation, which is
   NOT what the Director ran. Their global-fit numbers (1.050/1.057/1.074) and
   their own separate-refit numbers (1.050/1.037/1.032) are both stable, so the
   instability was mine. The attribution is corrected in the prereg.

2. THE VERDICT IS STATISTIC-DEPENDENT (the more important result).
   Holding the data, the unit, the direction fix, the windows (K=3) and the null
   fixed, and changing ONLY the dispersion statistic:

       statistic                     ratio    expansion p   contraction p
       descriptor covariance trace   0.9513      0.9947         0.0057
       global-GPA Procrustes variance 1.0323      0.1395         0.8638

   Both are stable across K. They disagree in sign. The covariance trace gives a
   significant contraction; the global-GPA statistic gives a non-significant
   mild expansion. Neither is an artifact -- they measure different things
   (dispersion of a similarity-normalised outline descriptor vs Procrustes
   variance of the aligned coordinates).

   Consequence: "P2 not supported" survives, because the expansion is not
   significant under EITHER statistic. But "weak evidence of contraction" is
   true ONLY under the covariance-trace statistic and must be labelled as such.
   The Director's #486 wording ("weak evidence in the opposite direction") is
   correct for the prereg's frozen statistic and overstated as a general claim.

Run:
  UV_CACHE_DIR=$PWD/.uv-cache MPLCONFIGDIR=$PWD/.uv-cache/mpl \
  uv run --isolated --no-project --with rdata --with numpy --with pandas \
    python scripts/p2_statistic_dependence.py
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from ontogeny_reachability import (  # noqa: E402
    load_data, _side_curves, canonicalise_direction, resample_arclength,
    shape_descriptor,
)

M = 25
MINLEN = 6
NPERM = 3000
NGPA = 300
SEED = 20261217


def raw_vec(P, m=M):
    return resample_arclength(P, m).ravel()


def gpa(Y, m=M, iters=30):
    Y = Y.copy()
    for _ in range(iters):
        mu = Y.mean(axis=0).reshape(m, 3)
        mu = mu - mu.mean(0)
        for i in range(len(Y)):
            A = Y[i].reshape(m, 3)
            A = A - A.mean(0)
            U, _, Vt = np.linalg.svd(A.T @ mu)
            R = U @ Vt
            if np.linalg.det(R) < 0:
                U[:, -1] *= -1
                R = U @ Vt
            A = A @ R
            s = np.sqrt((mu ** 2).sum() / ((A ** 2).sum() + 1e-12))
            Y[i] = (A * s).ravel()
    return Y


def pvar(Y):
    C = Y - Y.mean(0)
    return float((C ** 2).sum() / len(Y))


def cov_trace(X):
    C = X - X.mean(0)
    return float(np.trace(np.cov(C, rowvar=False)))


def build(landmarks):
    raw, desc = {}, {}
    for sp, curves in landmarks.items():
        if "U" not in curves:
            continue
        umb = np.asarray(curves["U"], dtype=float).mean(axis=0)
        L = _side_curves(curves, "L")
        R = _side_curves(curves, "R")
        src = L if len(L) >= len(R) else R
        if len(src) < MINLEN:
            continue
        C = [canonicalise_direction(P, umb) for P in src]
        raw[sp] = np.vstack([raw_vec(P) for P in C])
        desc[sp] = np.vstack([shape_descriptor(P) for P in C])
    return raw, desc


def ratio_three(raw, desc, K):
    """(a) separate refit, (b) one global fit, (c) covariance trace."""
    keys = list(raw)
    E = np.vstack([raw[s][:K] for s in keys])
    Lw = np.vstack([raw[s][-K:] for s in keys])
    a = pvar(gpa(Lw)) / pvar(gpa(E))

    stack, spans, off = [], {}, 0
    for s in keys:
        d = raw[s]
        spans[s] = (off, off + len(d), len(d))
        stack.append(d)
        off += len(d)
    Y = gpa(np.vstack(stack))
    ie, il = [], []
    for s in keys:
        st, en, ln = spans[s]
        ie.extend(range(st, st + K))
        il.extend(range(en - K, en))
    b = pvar(Y[il]) / pvar(Y[ie])

    Ed = np.vstack([desc[s][:K] for s in keys])
    Ld = np.vstack([desc[s][-K:] for s in keys])
    c = cov_trace(Ld) / cov_trace(Ed)
    return a, b, c


def main() -> int:
    outdir = Path("results/p2_statistic_dependence")
    outdir.mkdir(parents=True, exist_ok=True)
    _, landmarks, _ = load_data(Path(".").resolve())
    raw, desc = build(landmarks)
    keys = list(raw)
    print(f"specimens: {len(keys)}")

    print("\n{:>3s} {:>16s} {:>16s} {:>16s}".format(
        "K", "(a) sep-refit", "(b) global fit", "(c) cov trace"))
    table = {}
    for K in (1, 2, 3):
        a, b, c = ratio_three(raw, desc, K)
        table[K] = dict(sep_refit=a, global_fit=b, cov_trace=c)
        print(f"{K:3d} {a:16.4f} {b:16.4f} {c:16.4f}")
    swing_a = max(table[k]["sep_refit"] for k in table) / min(
        table[k]["sep_refit"] for k in table)
    swing_b = max(table[k]["global_fit"] for k in table) / min(
        table[k]["global_fit"] for k in table)
    print(f"\nswing (a) separate refit = {swing_a:.2f}x   "
          f"(b) global fit = {swing_b:.2f}x")
    print("-> the instability is (a)'s, i.e. a separate-refit implementation.")
    print("-> the Director's pipeline uses (b) and is NOT the source.")

    K = 3
    print(f"\n=== sign test at K={K}, same data, same null, different statistic ===")
    rng = np.random.default_rng(SEED)
    obs_c = ratio_three(raw, desc, K)[2]
    null_c = np.empty(NPERM)
    for i in range(NPERM):
        fl = {s: bool(rng.integers(0, 2)) for s in keys}
        E = np.vstack([(desc[s][-K:] if fl[s] else desc[s][:K]) for s in keys])
        Lw = np.vstack([(desc[s][:K] if fl[s] else desc[s][-K:]) for s in keys])
        null_c[i] = cov_trace(Lw) / cov_trace(E)
    p_exp_c = (1 + (null_c >= obs_c).sum()) / (1 + NPERM)
    p_con_c = (1 + (null_c <= obs_c).sum()) / (1 + NPERM)
    print(f"cov-trace      ratio {obs_c:.4f}  expansion p={p_exp_c:.4f}  "
          f"contraction p={p_con_c:.4f}")

    obs_g = ratio_three(raw, desc, K)[1]
    gb = np.empty(NGPA)
    rng2 = np.random.default_rng(SEED + 1)
    for i in range(NGPA):
        fl = {s: bool(rng2.integers(0, 2)) for s in keys}
        stack, spans, off = [], {}, 0
        for s in keys:
            d = raw[s]
            if fl[s]:
                d = np.vstack([d[-K:], d[K:len(d) - K], d[:K]])
            spans[s] = (off, off + len(d))
            stack.append(d)
            off += len(d)
        Y = gpa(np.vstack(stack))
        ie, il = [], []
        for s in keys:
            st, en = spans[s]
            ie.extend(range(st, st + K))
            il.extend(range(en - K, en))
        gb[i] = pvar(Y[il]) / pvar(Y[ie])
    p_exp_g = (1 + (gb >= obs_g).sum()) / (1 + NGPA)
    p_con_g = (1 + (gb <= obs_g).sum()) / (1 + NGPA)
    print(f"global-GPA     ratio {obs_g:.4f}  expansion p={p_exp_g:.4f}  "
          f"contraction p={p_con_g:.4f}  ({NGPA} perms)")

    concl = ("expansion not significant under either statistic; contraction "
             "significant only under the covariance-trace statistic")
    print(f"\nCONCLUSION: {concl}")

    with open(outdir / "p2_statistic_dependence.json", "w") as f:
        json.dump(dict(n_specimens=len(keys), table={str(k): v for k, v in table.items()},
                       swing_sep_refit=swing_a, swing_global_fit=swing_b,
                       cov_trace=dict(ratio=obs_c, p_expansion=p_exp_c,
                                      p_contraction=p_con_c),
                       global_gpa=dict(ratio=obs_g, p_expansion=p_exp_g,
                                       p_contraction=p_con_g, n_perm=NGPA),
                       conclusion=concl, seed=SEED), f, indent=2, default=float)
    print(f"wrote {outdir / 'p2_statistic_dependence.json'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

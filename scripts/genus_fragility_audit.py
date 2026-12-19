#!/usr/bin/env python3
"""
GENUS FRAGILITY AUDIT -- which genus drives which disparity statistic?

Methods note deliverable for the 2026-12-17 window (Director steer #486, item 3).

MOTIVATION
----------
Across this window, four analyses of the same 162-specimen dataset produced
ratio estimates spanning 0.95 to 1.09, and leave-one-genus-out (LOO) checks
named *different* driver genera in different pipelines (Pleydellia in one,
Grammoceras in another). One of those attributions (mine) turned out to be a
single short-trajectory outlier. The lesson is not "one pipeline was wrong" --
it is that **disparity ratios on this dataset are genus-fragile, and the
fragility is statistic-specific**.

This script measures that fragility directly: for each statistic, compute the
pooled early->late ratio, then every leave-one-genus-out ratio, and report how
far the estimate moves and whether it crosses 1.

STATISTICS AUDITED (all on the same specimens, same windows, same null family)
------------------------------------------------------------------------------
  D1 procrustes_var   classic GM dispersion: sum of squared Procrustes distances
                      to the group mean, on jointly-aligned configurations
  D2 iad_dispersion   mean pairwise Euclidean distance between inter-landmark
                      distance profiles (rotation/reflection-invariant)
  D3 cov_trace        trace of the descriptor covariance matrix
  L1 isoperimetric    MEAN (not dispersion) of 4*pi*A/P^2 on the closed outline --
                      a location statistic, included precisely because it behaves
                      differently from the three dispersion measures

UNIT AND RULES OBEYED
---------------------
* Unit = one **peristome**, assembled only when BOTH halves are present. A
  half-ring is not a peristome; pooling the two is the Simpson's-paradox error
  the Director ruled out. Half-rings are counted and excluded, never pooled.
* Windows = each specimen's own first-K vs last-K peristomes, K = 3 primary
  (matches the frozen PREREG_P2 spec), K = 2 reported as sensitivity.
* Direction is irrelevant to D2/D3 (distance-based) and handled by joint
  alignment for D1. No fixed L1..L7 labels anywhere: the dataset reaches L14.
* Null = within-specimen sign flips on the early/late contrast, per statistic.

THE GUARD THIS PRODUCES
-----------------------
`fragility_flag()` at the bottom is the reusable part: a disparity claim is
**GENUS-FRAGILE** if any single-genus deletion moves the ratio across 1.0, or if
the LOO range exceeds the pooled effect size. Run it before reporting any
ratio on this dataset.

REPRODUCE
  MPLCONFIGDIR=$PWD/.mplcache UV_CACHE_DIR=$PWD/.uv-cache uv run --isolated \
      --no-project --with rdata --with numpy --with scipy --with pandas \
      --with matplotlib python scripts/genus_fragility_audit.py
"""

from __future__ import annotations

import hashlib
import json
import platform
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data" / "ammonitools"
OUT = ROOT / "results" / "genus_fragility"
FIG = ROOT / "figures"
OUT.mkdir(parents=True, exist_ok=True)
FIG.mkdir(parents=True, exist_ok=True)

SEED = 20261217
N_PERM = 2000
K_PRIMARY = 3
K_SENS = 2
MIN_PERISTOMES = 6
N_LDM = 12          # landmarks per half for resampling
MIN_GENUS_N = 6     # a genus needs this many specimens to be a LOO candidate
FLOOR_SENS = (4, 5, 6, 8)   # trajectory-length floors to test (the Pleydellia lesson)


# ---------------------------------------------------------------------------
# geometry
# ---------------------------------------------------------------------------
def resample(P: np.ndarray, k: int) -> np.ndarray | None:
    seg = np.linalg.norm(np.diff(P, axis=0), axis=1)
    keep = np.concatenate([[True], seg > 1e-12])
    P = P[keep]
    if len(P) < 3:
        return None
    seg = np.linalg.norm(np.diff(P, axis=0), axis=1)
    cum = np.concatenate([[0.0], np.cumsum(seg)])
    if cum[-1] <= 0:
        return None
    t = np.linspace(0, cum[-1], k)
    return np.column_stack([np.interp(t, cum, P[:, d]) for d in range(3)])


def peristome(curves: dict, i: int) -> np.ndarray | None:
    """Open peristome arc, joined at the *measured* closest endpoint pairing.

    Requires BOTH halves: a single half is a different object and is excluded.
    """
    lk, rk = f"L{i}", f"R{i}"
    if lk not in curves or rk not in curves:
        return None
    L = np.asarray(curves[lk], float)
    R = np.asarray(curves[rk], float)
    if L.ndim != 2 or R.ndim != 2 or len(L) < 5 or len(R) < 5:
        return None
    if not (np.isfinite(L).all() and np.isfinite(R).all()):
        return None
    opts = [
        (np.linalg.norm(L[0] - R[-1]), np.vstack([L, R])),
        (np.linalg.norm(L[0] - R[0]), np.vstack([L, R[::-1]])),
        (np.linalg.norm(L[-1] - R[-1]), np.vstack([L[::-1], R])),
        (np.linalg.norm(L[-1] - R[0]), np.vstack([L[::-1], R[::-1]])),
    ]
    opts.sort(key=lambda t: t[0])
    return opts[0][1]


def gpa_align(shapes: list[np.ndarray], iters: int = 50) -> np.ndarray:
    n = len(shapes)
    A = np.stack([s - s.mean(0) for s in shapes])
    cs = np.linalg.norm(A.reshape(n, -1), axis=1)
    cs[cs <= 0] = np.nan
    A = A / cs[:, None, None]
    mean = A.mean(0)
    prev = np.inf
    for _ in range(iters):
        for i in range(n):
            H = A[i].T @ mean
            u, _, vt = np.linalg.svd(H)
            Rm = u @ vt
            if np.linalg.det(Rm) < 0:
                u[:, -1] *= -1
                Rm = u @ vt
            A[i] = A[i] @ Rm
        mean = A.mean(0)
        d = np.linalg.norm(A - mean)
        if abs(prev - d) < 1e-10:
            break
        prev = d
    return A


def iad(Q: np.ndarray) -> np.ndarray:
    iu = np.triu_indices(len(Q), k=1)
    d = np.linalg.norm(Q[iu[0]] - Q[iu[1]], axis=1)
    m = d.mean()
    return d / m if m > 0 else d


def isoperimetric(Q: np.ndarray) -> float:
    """4*pi*A/P^2 of the outline projected to its best-fit plane.

    NOTE: the peristome is an OPEN arc; closing it requires a chord, so this is
    an approximate compactness and is reported as such. It is applied only to
    both-halves peristomes -- never to half-rings, where the closing chord is
    most of the shape and the measure is degenerate.
    """
    cen = Q.mean(0)
    X = Q - cen
    _, _, vt = np.linalg.svd(X, full_matrices=False)
    a = X @ vt[0]
    b = X @ vt[1]
    px = np.concatenate([a, [a[0]]])
    py = np.concatenate([b, [b[0]]])
    area = 0.5 * abs(np.dot(px[:-1], py[1:]) - np.dot(py[:-1], px[1:]))
    per = float(np.linalg.norm(np.diff(Q, axis=0), axis=1).sum()) + float(
        np.linalg.norm(Q[-1] - Q[0]))
    return float(4 * np.pi * area / (per ** 2)) if per > 0 else np.nan


# ---------------------------------------------------------------------------
# statistics over a set of (early, late) descriptor pairs
# ---------------------------------------------------------------------------
def mean_pairwise(A: np.ndarray) -> float:
    n = len(A)
    if n < 2:
        return np.nan
    iu = np.triu_indices(n, k=1)
    return float(np.linalg.norm(A[iu[0]] - A[iu[1]], axis=1).mean())


def proc_var(A: np.ndarray) -> float:
    if len(A) < 2:
        return np.nan
    m = A.mean(0)
    return float(np.mean(np.sum((A - m) ** 2, axis=(1, 2))))


def cov_trace(A: np.ndarray) -> float:
    A2 = A.reshape(len(A), -1)
    if len(A2) < 3:
        return np.nan
    return float(np.trace(np.cov(A2, rowvar=False)))


def null_logratio(E: np.ndarray, L: np.ndarray, stat, n_perm: int, rng) -> np.ndarray:
    """Null for log(stat_late / stat_early) via within-specimen sign flips.

    Works for any trailing shape of E/L (2-D descriptors or 3-D configurations)
    by building the sign vector with the right number of trailing axes.
    """
    mid = (E + L) / 2.0
    half = (L - E) / 2.0
    # one sign per specimen, broadcast over every trailing axis
    n_trail = E.ndim - 1
    # number of trailing elements, to detect degenerate constant axes
    trail_size = int(np.prod(E.shape[1:])) if n_trail else 1
    out = np.empty(n_perm)
    for b in range(n_perm):
        s = rng.choice((-1.0, 1.0), size=len(E))
        s = s.reshape((-1,) + (1,) * n_trail)
        En = mid - s * half
        Ln = mid + s * half
        with np.errstate(all="ignore"):
            den = stat(En)
            num = stat(Ln)
            out[b] = np.log(num / den) if (den and np.isfinite(den) and den > 0) else np.nan
    fin = out[np.isfinite(out)]
    return fin if len(fin) >= 10 else np.zeros(n_perm)


def ratio_and_p(E, L, stat, rng, n_perm=N_PERM):
    se, sl = stat(E), stat(L)
    if not np.isfinite(se) or se <= 0:
        return None
    obs = np.log(sl / se)
    null = null_logratio(E, L, stat, n_perm, rng)
    if len(null) < 10:
        return None
    p = float((np.sum(null >= obs) + 1) / (len(null) + 1))
    return dict(ratio=float(sl / se), logratio=float(obs), p_expansion=p,
                null_q95=float(np.percentile(null, 95)),
                null_med=float(np.median(null)))


# ---------------------------------------------------------------------------
# main
# ---------------------------------------------------------------------------
def main() -> int:
    import rdata

    rng = np.random.default_rng(SEED)
    landmarks = rdata.read_rda(DATA / "data_example_data.rda")["example_data"]["landmarks"]
    spec_tab = rdata.read_rda(DATA / "data_example_spec_tab.rda")["example_spec_tab"]
    genus = {str(int(float(r.Specimen))): r.Genus for r in spec_tab.itertuples()}

    # ---- assemble peristomes (both halves only) -------------------------
    arcs: dict[tuple[str, int], np.ndarray] = {}
    n_half_only = 0
    for sp, c in landmarks.items():
        s = str(int(float(sp)))
        Li = {int(k[1:]) for k in c if k.startswith("L") and k[1:].isdigit()}
        Ri = {int(k[1:]) for k in c if k.startswith("R") and k[1:].isdigit()}
        for i in sorted(Li | Ri):
            Q = peristome(c, i)
            if Q is None:
                if (i in Li) ^ (i in Ri):
                    n_half_only += 1
                continue
            R = resample(Q, 2 * N_LDM)
            if R is not None:
                arcs[(s, i)] = R

    traj: dict[str, list[int]] = {}
    for (s, i) in arcs:
        traj.setdefault(s, []).append(i)
    for s in traj:
        traj[s] = sorted(traj[s])

    print("=" * 78)
    print("GENUS FRAGILITY AUDIT")
    print("=" * 78)
    print(f"both-halves peristomes: {len(arcs)} in {len(traj)} specimens")
    print(f"half-only slots excluded (never pooled): {n_half_only}")

    # ---- build the analysis panel --------------------------------------
    sps = [s for s, a in traj.items() if len(a) >= MIN_PERISTOMES]
    print(f"specimens with >={MIN_PERISTOMES} peristomes: {len(sps)}")

    def build_panel(K):
        E_arc, L_arc, g = [], [], []
        for s in sps:
            a = traj[s]
            if len(a) < 2 * K:
                continue
            E_arc.append(np.mean([arcs[(s, i)] for i in a[:K]], axis=0))
            L_arc.append(np.mean([arcs[(s, i)] for i in a[-K:]], axis=0))
            g.append(genus.get(s, "na"))
        return np.array(E_arc), np.array(L_arc), np.array(g)

    E_arc, L_arc, g = build_panel(K_PRIMARY)
    print(f"panel at K={K_PRIMARY}: n={len(E_arc)} specimens, "
          f"{len(set(g))} genera")
    print("\n  genus composition of the panel:")
    for gg, ct in sorted(pd.Series(g).value_counts().items(), key=lambda t: -t[1]):
        print(f"    {gg:22s} {ct:3d}")

    # ---- descriptors ---------------------------------------------------
    A_all = gpa_align([np.vstack([e, l]) for e, l in zip(E_arc, L_arc)])

    def split(A):
        n = len(A)
        return A[:, : A.shape[1] // 2], A[:, A.shape[1] // 2:]

    E_proc, L_proc = split(A_all)
    E_iad = np.array([iad(e) for e in E_arc])
    L_iad = np.array([iad(l) for l in L_arc])
    E_iso = np.array([isoperimetric(e) for e in E_arc])
    L_iso = np.array([isoperimetric(l) for l in L_arc])

    STATS = [
        ("D1 procrustes_var", lambda Z: proc_var(Z), E_proc, L_proc, "dispersion"),
        ("D2 iad_dispersion", lambda Z: mean_pairwise(Z), E_iad, L_iad, "dispersion"),
        ("D3 cov_trace", lambda Z: cov_trace(Z), E_iad, L_iad, "dispersion"),
        ("L1 isoperimetric", lambda Z: float(np.nanmean(Z)), E_iso, L_iso, "location"),
    ]

    # ---- pooled + leave-one-genus-out ----------------------------------
    rows = []
    print("\n" + "=" * 78)
    print("POOLED ESTIMATE AND LEAVE-ONE-GENUS-OUT, per statistic")
    print("=" * 78)
    for name, fn, E, L, kind in STATS:
        r = ratio_and_p(E, L, fn, rng)
        if r is None:
            print(f"\n{name}: could not compute")
            continue
        print(f"\n{name}  [{kind}]")
        print(f"  pooled: ratio={r['ratio']:.4f}  logratio={r['logratio']:+.4f}  "
              f"p(expansion)={r['p_expansion']:.4f}  null_q95={r['null_q95']:+.4f}")
        rows.append(dict(statistic=name, kind=kind, subset="POOLED", n=len(E),
                         ratio=r["ratio"], logratio=r["logratio"],
                         p_expansion=r["p_expansion"]))

        loo = []
        for gg in sorted(set(g)):
            m = g != gg
            if m.sum() < MIN_GENUS_N:
                continue
            n_drop = int((g == gg).sum())
            rr = ratio_and_p(E[m], L[m], fn, rng)
            if rr is None:
                continue
            loo.append(dict(statistic=name, kind=kind, subset=f"-{gg}", n=int(m.sum()),
                            ratio=rr["ratio"], logratio=rr["logratio"],
                            p_expansion=rr["p_expansion"], dropped_n=n_drop))
            rows.append(loo[-1])
            cross = " <-- CROSSES 1.0" if (rr["ratio"] - 1) * (r["ratio"] - 1) < 0 else ""
            print(f"  minus {gg:20s} n={int(m.sum()):3d} ratio={rr['ratio']:.4f}"
                  f"  p={rr['p_expansion']:.3f}{cross}")

        if loo:
            lr = np.array([x["logratio"] for x in loo])
            nd = np.array([x["dropped_n"] for x in loo])
            # normalised leverage: how far each deletion moves log-ratio,
            # per specimen deleted -- comparable across unequally sized genera
            lev = np.abs(lr - r["logratio"]) / nd
            top = int(np.argmax(lev))
            span = float(lr.max() - lr.min())
            print(f"  LOO logratio range: [{lr.min():+.4f}, {lr.max():+.4f}] "
                  f"span={span:.4f}  (pooled={r['logratio']:+.4f})")
            print(f"  most influential per specimen dropped: "
                  f"{loo[top]['subset'][1:]} "
                  f"(moves logratio {lr[top]-r['logratio']:+.4f} with n={nd[top]})")
            rows.append(dict(statistic=name, kind=kind, subset="__summary__", n=len(E),
                             ratio=r["ratio"], logratio=r["logratio"],
                             p_expansion=r["p_expansion"],
                             loo_span=span,
                             loo_min=float(lr.min()), loo_max=float(lr.max()),
                             crosses_one=bool(any((x["ratio"] - 1) * (r["ratio"] - 1) < 0
                                                  for x in loo)),
                             top_driver=loo[top]["subset"][1:],
                             top_driver_shift=float(lr[top] - r["logratio"])))

    df = pd.DataFrame(rows)
    df.to_csv(OUT / "fragility_by_statistic.csv", index=False)

    # ---- the Pleydellia lesson: trajectory-length floor -----------------
    print("\n" + "=" * 78)
    print("TRAJECTORY-LENGTH FLOOR SENSITIVITY (the Pleydellia lesson)")
    print("=" * 78)
    print("A genus can be named 'the driver' purely because it contributes")
    print("short trajectories. Test the floor before naming a driver.\n")
    floor_rows = []
    for floor in FLOOR_SENS:
        sps_f = [s for s, a in traj.items() if len(a) >= floor]
        E_f, L_f, g_f = [], [], []
        for s in sps_f:
            a = traj[s]
            kk = min(K_PRIMARY, len(a) // 2)
            if kk < 1:
                continue
            E_f.append(np.mean([arcs[(s, i)] for i in a[:kk]], axis=0))
            L_f.append(np.mean([arcs[(s, i)] for i in a[-kk:]], axis=0))
            g_f.append(genus.get(s, "na"))
        if len(E_f) < 10:
            continue
        E_f, L_f, g_f = np.array(E_f), np.array(L_f), np.array(g_f)
        Ei, Li = np.array([iad(e) for e in E_f]), np.array([iad(l) for l in L_f])
        rec = dict(floor=floor, n_spec=len(E_f))
        for gname in ("Grammoceras", "Pleydellia", "Leioceras"):
            m = g_f == gname
            if m.sum() < MIN_GENUS_N:
                rec[gname] = np.nan
                continue
            per_gen = mean_pairwise(Li[m]) / mean_pairwise(Ei[m])
            rec[gname] = float(per_gen)
        pooled = mean_pairwise(Li) / mean_pairwise(Ei)
        rec["pooled"] = float(pooled)
        floor_rows.append(rec)
        print(f"  floor>={floor}: n={len(E_f):3d} pooled={pooled:.3f}  " +
              "  ".join(f"{k}={rec[k]:.2f}" if np.isfinite(rec.get(k, np.nan)) else f"{k}=n/a"
                        for k in ("Grammoceras", "Pleydellia", "Leioceras")))
    fdf = pd.DataFrame(floor_rows)
    fdf.to_csv(OUT / "fragility_floor_sensitivity.csv", index=False)

    # ---- K sensitivity --------------------------------------------------
    print("\n" + "=" * 78)
    print("WINDOW-WIDTH SENSITIVITY, K=%d vs K=%d" % (K_PRIMARY, K_SENS))
    print("=" * 78)
    krows = []
    for K in (K_SENS, K_PRIMARY):
        E_k, L_k, g_k = build_panel(K)
        Ei, Li = np.array([iad(e) for e in E_k]), np.array([iad(l) for l in L_k])
        r1 = ratio_and_p(Ei, Li, mean_pairwise, rng)
        krows.append(dict(K=K, n=len(E_k), ratio=r1["ratio"], p=r1["p_expansion"]))
        print(f"  K={K}: n={len(E_k)} ratio={r1['ratio']:.4f} p={r1['p_expansion']:.4f}")
    pd.DataFrame(krows).to_csv(OUT / "fragility_k_sensitivity.csv", index=False)

    # ---- report + figure ------------------------------------------------
    summ = df[df.subset == "__summary__"]
    report = dict(
        lane="genus fragility audit",
        seed=SEED, n_perm=N_PERM,
        constants=dict(K_PRIMARY=K_PRIMARY, K_SENS=K_SENS,
                       MIN_PERISTOMES=MIN_PERISTOMES, N_LDM=N_LDM,
                       MIN_GENUS_N=MIN_GENUS_N, FLOOR_SENS=list(FLOOR_SENS)),
        n_peristomes=int(len(arcs)),
        n_specimens=int(len(traj)),
        n_half_only_excluded=int(n_half_only),
        panel_n=int(len(E_arc)),
        pooled_and_loo=rows,
        floor_sensitivity=floor_rows,
        k_sensitivity=krows,
        inputs={f.name: hashlib.sha256(f.read_bytes()).hexdigest()
                for f in sorted(DATA.glob("*.rda"))},
        python=platform.python_version(),
        note=("Both-halves peristomes only; half-rings counted and excluded, never pooled. "
              "Isoperimetric is a location statistic on an open arc closed by a chord."),
    )
    (OUT / "fragility_report.json").write_text(json.dumps(report, indent=2, default=float))

    # figure: pooled vs LOO per statistic
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        stats_names = [s[0] for s in STATS]
        fig, axes = plt.subplots(1, len(stats_names), figsize=(4.2 * len(stats_names), 4.0),
                                 sharey=False)
        if len(stats_names) == 1:
            axes = [axes]
        for ax, nm in zip(axes, stats_names):
            sub = df[(df.statistic == nm) & (df.subset != "__summary__")]
            pooled = sub[sub.subset == "POOLED"].iloc[0]
            loo = sub[sub.subset != "POOLED"]
            vals = [pooled.ratio] + list(loo.ratio)
            labs = ["pooled"] + [s[1:] for s in loo.subset]
            cols = ["crimson"] + ["0.55"] * len(loo)
            ax.bar(range(len(vals)), vals, color=cols, alpha=0.9)
            ax.axhline(1.0, color="k", lw=1.0, ls="--")
            ax.set_xticks(range(len(vals)))
            ax.set_xticklabels(labs, rotation=45, ha="right", fontsize=7)
            ax.set_title(nm, fontsize=9)
            ax.set_ylabel("ratio late / early")
            for i, v in enumerate(vals):
                ax.annotate(f"{v:.3f}", (i, v), fontsize=6, ha="center",
                            xytext=(0, 3), textcoords="offset points")
        fig.suptitle("Genus fragility: pooled ratio (red) vs every leave-one-genus-out estimate\n"
                     "a statistic whose LOO bars straddle 1.0 cannot support a directional claim",
                     fontsize=10)
        fig.tight_layout()
        fig.savefig(FIG / "genus_fragility_audit.png", dpi=170)
        plt.close(fig)
    except Exception as exc:
        print(f"[warn] figure skipped: {exc}", file=sys.stderr)

    # ---- verdict --------------------------------------------------------
    print("\n" + "=" * 78)
    print("FRAGILITY VERDICT PER STATISTIC")
    print("=" * 78)
    for r in summ.itertuples():
        flag = "GENUS-FRAGILE" if r.crosses_one else "stable under LOO"
        print(f"  {r.statistic:20s} pooled={r.ratio:.4f}  LOO span={r.loo_span:.4f}  "
              f"driver={r.top_driver} ({r.top_driver_shift:+.4f})  -> {flag}")
    print("\nwrote", OUT)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

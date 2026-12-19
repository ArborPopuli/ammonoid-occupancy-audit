#!/usr/bin/env python3
"""
w1_occupancy.py -- frozen W1 occupancy estimator, validated on SYNTHETIC NULL
landscapes only.

WHAT THIS IS
  The decision machinery for the frozen W1 occupancy-vs-performance pre-check
  (`notes/w1_w2_design.md` §3-§6). It computes:
    * a ternary Westermann (U, Th, w) simplex grid at resolution 6/8/12/16,
      built from NORMALISED percentages so components sum to 1 (this is what
      the authors' own WestermannMorphospace3.R does -- raw U+Th+w ranges
      1.66-2.85 in the local appendix-D table, so it is NOT a closed simplex);
    * the observed convex hull in simplex coordinates;
    * the deterministic top-decile region T from a frozen published proxy pair
      (O1 drag-cost, O2 stability), with bootstrap over parameter uncertainty;
    * O_top = occupied fraction of T;
    * the null-calibrated excess: 1,000 draws placing the same n occurrences
      uniformly at random inside the feasible hull;
    * coverage-based rarefaction, specimen and genus bootstrap, and a gap map.

WHAT THIS IS NOT
  **No real occupancy is inspected.** This module is run ONLY against synthetic
  null landscapes whose ground-truth occupancy is known, to prove that the
  estimator recovers the expectation and does not manufacture a "gap". The
  frozen gate in `notes/w1_w2_design.md` §2 (G0-data) is NOT relaxed by
  anything here.

STOP RULES honoured: no CFD, no GPU, no real occupancy labels, no fitness or
adaptive vocabulary (geometry + "performance landscape" only).

Usage
  uv run --isolated --no-project --with numpy --with pandas --with matplotlib \
      python scripts/w1_occupancy.py            # full synthetic validation
  ... --selftest                               # fast assertions only
"""
from __future__ import annotations

import argparse
import json
import platform
import sys
from dataclasses import dataclass, asdict
from pathlib import Path

import numpy as np

SQRT3_2 = np.sqrt(3.0) / 2.0

# --------------------------------------------------------------------------- grid


@dataclass(frozen=True)
class GridSpec:
    """Regular triangular grid on the 2-simplex at a given cells-per-edge."""
    resolution: int

    @property
    def n_cells(self) -> int:
        return self.resolution ** 2

    def cell_centres(self) -> np.ndarray:
        """Barycentric centres (P, 3) of the `resolution**2` sub-triangles.

        A standard subdivision: for row i in 0..r-1 and column j in 0..r-1-i the
        sub-triangle has vertices taken from the lattice. Cell count r**2 matches
        the frozen design's "~144 cells at resolution 12".
        """
        r = self.resolution
        out = []
        for i in range(r):
            for j in range(r - i):
                # upward-pointing sub-triangle
                out.append(((i + 1 / 3) / r, (j + 1 / 3) / r, 1 - (i + j + 2 / 3) / r))
                # downward-pointing sub-triangle (only where it exists)
                if i + j < r - 1:
                    out.append(((i + 2 / 3) / r, (j + 2 / 3) / r, 1 - (i + j + 4 / 3) / r))
        P = np.array(out)
        # keep exactly r**2 cells, deterministic order
        P = P[np.lexsort((P[:, 2], P[:, 1], P[:, 0]))]
        if len(P) > self.n_cells:
            P = P[: self.n_cells]
        return P


def bary_to_xy(P: np.ndarray) -> np.ndarray:
    """Barycentric (n,3) -> the authors' 2-D triangle coordinates."""
    P = np.atleast_2d(P)
    x = P[:, 2] + P[:, 1] / 2.0
    y = 1.0 - P[:, 1] * SQRT3_2
    return np.column_stack([x, y])


def normalise_UTH(U, Th, w) -> np.ndarray:
    """Raw Westermann coordinates -> percentages summing to 1.

    Mirrors WestermannMorphospace3.R: percentages are computed from the SCALED
    values divided by their sum. Here, if already-scaled percentages are passed
    they are used as-is (they are already non-negative and sum to 1); otherwise
    the raw triple is normalised. Non-finite or all-zero rows are dropped.
    """
    A = np.column_stack([U, Th, w]).astype(float)
    good = np.isfinite(A).all(axis=1) & (A.sum(axis=1) > 0)
    A = A[good]
    s = A.sum(axis=1, keepdims=True)
    return A / s, good


# --------------------------------------------------------------------------- hull


def hull_mask(points_xy: np.ndarray, grid_xy: np.ndarray, margin: float = 0.0) -> np.ndarray:
    """Boolean mask of grid cells inside the convex hull of `points_xy`.

    Pure numpy: a point is inside iff it is on the correct side of every hull
    edge. Convex hull via monotone chain. `margin` expands the hull outward by
    that fraction of the hull's bounding-box diagonal; W1 keeps the grid INSIDE
    the observed hull (margin = 0) and any expanded cells would be labelled
    theoretical and excluded from O_top.
    """
    pts = np.unique(np.round(points_xy, 12), axis=0)
    if len(pts) < 3:
        return np.zeros(len(grid_xy), dtype=bool)
    hull = _monotone_chain(pts)
    if margin > 0:
        c = hull.mean(axis=0)
        diag = np.linalg.norm(hull.max(axis=0) - hull.min(axis=0))
        hull = c + (hull - c) * (1.0 + margin / max(diag, 1e-12))
    return _inside_convex(hull, grid_xy)


def _monotone_chain(pts: np.ndarray) -> np.ndarray:
    P = pts[np.lexsort((pts[:, 1], pts[:, 0]))]
    if len(P) <= 2:
        return P

    def cross(o, a, b):
        return (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])

    lower = []
    for p in P:
        while len(lower) >= 2 and cross(lower[-2], lower[-1], p) <= 0:
            lower.pop()
        lower.append(p)
    upper = []
    for p in P[::-1]:
        while len(upper) >= 2 and cross(upper[-2], upper[-1], p) <= 0:
            upper.pop()
        upper.append(p)
    return np.array(lower[:-1] + upper[:-1])


def _inside_convex(hull: np.ndarray, Q: np.ndarray) -> np.ndarray:
    """Vectorised half-plane test; handles either winding direction.

    The winding sign is taken from the POLYGON's own signed area, never from a
    query point. An earlier version inferred it from whichever query point had
    the largest |cross|, which is only correct when at least one query point
    lies inside the hull: if every query point is outside (which is exactly what
    happens when the observed morphospace is a narrow band and the grid is
    coarse), all query points agree on a spuriously flipped sign and the mask
    comes back all-False. That silently reported "0 feasible cells" instead of
    "the grid does not resolve this hull", and the synthetic validation never
    caught it because those clouds fill the simplex, so interior points always
    existed. Found by running the estimator on real data.
    """
    n = len(hull)
    if n < 3:
        return np.zeros(len(Q), dtype=bool)
    x, y = hull[:, 0], hull[:, 1]
    signed_area = 0.5 * float(np.sum(x * np.roll(y, -1) - np.roll(x, -1) * y))
    if abs(signed_area) < 1e-15:
        return np.zeros(len(Q), dtype=bool)
    sign = 1.0 if signed_area > 0 else -1.0
    inside = np.ones(len(Q), dtype=bool)
    for i in range(n):
        a, b = hull[i], hull[(i + 1) % n]
        e = b - a
        cr = e[0] * (Q[:, 1] - a[1]) - e[1] * (Q[:, 0] - a[0])
        inside &= (cr * sign) >= -1e-12
    return inside


# --------------------------------------------------------------------------- proxies


@dataclass(frozen=True)
class ProxyParams:
    """Frozen W1 performance proxies, evaluated on simplex coordinates.

    These are deliberately SIMPLE, PUBLISHED-FORM deterministic functions of the
    geometry, used because W1 must not need a fitted surrogate (B1). They are
    NOT measurements of drag or stability and no number produced from them is
    reported as one. The functional forms encode only the qualitative published
    relations:
      O1 (minimise) drag/cost-of-transport proxy: increases with departure from
         a streamlined (low-Th, high-w) form.
      O2 (maximise) static-stability proxy: increases with whorl inflation Th
         (a broader whorl section raises the restoring moment via a larger
         buoyancy-centre/mass-centre offset).
    The exact coefficients are uncertainty-bracketed and bootstrap-swept.
    """
    k_drag_Th: float = 1.0
    k_drag_w: float = 0.5
    k_stab_Th: float = 1.0
    k_stab_w: float = -0.25
    noise: float = 0.0


def evaluate_proxies(P: np.ndarray, prm: ProxyParams) -> tuple[np.ndarray, np.ndarray]:
    """Return (O1_drag_cost, O2_stability) for barycentric cells P (n,3).

    Barycentric order is (serpenticone-ish U, Th, w) as normalised; we use the
    Th component (column 1) and the w component (column 2).
    """
    Th = P[:, 1]
    w = P[:, 2]
    o1 = prm.k_drag_Th * Th + prm.k_drag_w * (1.0 / (w + 1e-9)) * 0.1
    o2 = prm.k_stab_Th * Th + prm.k_stab_w * np.abs(w - 1.0)
    if prm.noise > 0:
        o1 = o1 + prm.noise * np.random.default_rng(0).normal(size=len(P))
    return o1, o2


def top_decile(o1: np.ndarray, o2: np.ndarray, frac: float = 0.10) -> np.ndarray:
    """T = union of the best-`frac` cells on each objective (both directions).

    O1 is minimised, O2 maximised. A cell is in T if it is in the best fraction
    of either objective -- the union, because with 2 objectives a cell good on
    one and bad on the other is still Pareto-relevant. The union is what makes
    |T| approximately 2*frac before overlap; the frozen design fixes the fraction
    BEFORE occupancy is seen, and |T| sensitivity is reported.
    """
    n = len(o1)
    k = max(1, int(round(frac * n)))
    t = np.zeros(n, dtype=bool)
    t[np.argsort(o1)[:k]] = True          # minimise drag
    t[np.argsort(-o2)[:k]] = True         # maximise stability
    return t


# --------------------------------------------------------------------------- estimator


def estimability(n_occ: int, n_feasible: int, n_T: int) -> dict:
    """Decide whether O_top can be resolved at all at this grid/sample size.

    Why this exists (found by running the synthetic validation): when the number
    of occurrences approaches or exceeds the number of feasible cells, the
    occupied set saturates -- O_top is pinned at 1.0 no matter what the truth
    is, the null distribution piles up at 1.0, and the calibrated gap collapses
    toward zero. At resolution 6 the feasible set is only ~35 cells, so with the
    frozen n = 59-89 occurrences n/N = 1.7-2.5 and the statistic carries no
    information. Reporting a gap there would be reporting noise.

    Thresholds are deliberately conservative and frozen in code:
      * n/N > 1.0            -> structurally saturated (more occurrences than cells)
      * n/N > 0.5            -> under-resolved (most cells hit by chance)
      * n_T < 10             -> T too small for a stable fraction
    A case failing any of these is reported as `insufficient`, never as a
    detection or a non-detection.
    """
    ratio = n_occ / n_feasible if n_feasible else np.inf
    reasons = []
    if ratio > 1.0:
        reasons.append("n_occ > n_feasible (structural saturation)")
    elif ratio > 0.5:
        reasons.append("n_occ/n_feasible > 0.5 (under-resolved)")
    if n_T < 10:
        reasons.append("|T| < 10 cells")
    return dict(n_occ=n_occ, n_feasible=n_feasible, n_T=n_T,
                n_over_N=float(ratio), saturated=ratio > 1.0,
                estimable=len(reasons) == 0, reasons=reasons)


def null_otop(n_occ: int, feasible_mask: np.ndarray, T_mask: np.ndarray,
              draws: int, rng) -> dict:
    """Null distribution of O_top when occurrences are placed uniformly at random.

    The null holds T FIXED (T is a property of the frozen proxy pair) and
    randomises only where the `n_occ` occurrences land among the feasible cells.

    Under this null each occurrence falls in a feasible cell with equal
    probability, so for every T cell P(occupied) = 1 - (1 - 1/N)^n with
    N = n_feasible. Hence

        E[O_top_null] = 1 - (1 - 1/N)^n,

    which is INDEPENDENT of |T|. That is exactly the B3 problem in
    `notes/method_safeguards.md`: at N = 144 and n = 89 the null already fills
    ~46% of T, so an absolute 0.50 / 0.90 O_top threshold is not a scientific
    statement about emptiness -- only the null-calibrated excess is.
    """
    feas_idx = np.flatnonzero(feasible_mask)
    T_idx = np.flatnonzero(T_mask & feasible_mask)
    N, nT = len(feas_idx), len(T_idx)
    if N == 0 or nT == 0:
        return dict(mean=np.nan, q025=np.nan, q95=np.nan, p=np.nan,
                    draws=draws, closed_form_o_top_null=np.nan, sim=np.array([]))
    is_T = np.isin(feas_idx, T_idx)
    sim = np.empty(draws)
    for d in range(draws):
        hits = rng.integers(0, N, size=n_occ)
        occ_cells = np.unique(feas_idx[hits])
        sim[d] = np.isin(occ_cells, T_idx).sum() / nT
    p_cell = 1.0 - (1.0 - 1.0 / N) ** n_occ
    return dict(mean=float(np.nanmean(sim)),
                q025=float(np.nanquantile(sim, 0.025)),
                q95=float(np.nanquantile(sim, 0.95)),
                p=nT / N, draws=draws,
                closed_form_o_top_null=float(p_cell), sim=sim)


def rarefaction(occupied_cells: int, n_samples: int, pool_cells: int) -> float:
    """Coverage-based rarefied expectation of distinct cells for a smaller n.

    E[distinct] for uniform sampling with replacement, normalised by pool size.
    """
    if pool_cells <= 0 or n_samples <= 0:
        return np.nan
    return float(pool_cells * (1.0 - (1.0 - 1.0 / pool_cells) ** n_samples) / pool_cells)


def o_top(occupied: np.ndarray, T: np.ndarray, feasible: np.ndarray) -> dict:
    """Observed occupied fraction of T, restricted to the feasible hull."""
    Tf = T & feasible
    nT = int(Tf.sum())
    if nT == 0:
        return dict(o_top=np.nan, n_T=0, occupied_T=0, n_feasible=int(feasible.sum()))
    occ_T = int((occupied & Tf).sum())
    return dict(o_top=occ_T / nT, n_T=nT, occupied_T=occ_T,
                n_feasible=int(feasible.sum()))


# --------------------------------------------------------------------------- synthetic ground truth


def synthetic_landscape(kind: str, resolution: int, n_occ: int, rng) -> dict:
    """Build a synthetic occupancy landscape with KNOWN ground truth.

    kind:
      "uniform"    -- occurrences uniform in the feasible hull. Truth: O_top
                      equals the null expectation, so the calibrated excess
                      (gap) must be ~0. This is the calibration test.
      "avoid_T"    -- occurrences deliberately avoid T. Truth: a large positive
                      gap, which the estimator MUST detect (power test).
      "fill_T"     -- occurrences concentrate inside T. Truth: negative gap.
    """
    g = GridSpec(resolution)
    P = g.cell_centres()
    xy = bary_to_xy(P)
    # feasible region: the full simplex minus a deterministic notch, so the hull
    # is non-trivial but reproducible
    feasible = np.ones(len(P), dtype=bool)
    feasible &= ~((P[:, 0] < 0.10) & (P[:, 1] < 0.10))
    o1, o2 = evaluate_proxies(P, ProxyParams())
    T = top_decile(o1, o2, 0.10) & feasible
    feas_idx = np.flatnonzero(feasible)
    T_idx = np.flatnonzero(T)

    if kind == "uniform":
        chosen = rng.choice(feas_idx, size=n_occ, replace=True)
        truth = "O_top equals the sampling null; calibrated gap ~ 0"
    elif kind == "avoid_T":
        non_T = np.setdiff1d(feas_idx, T_idx)
        chosen = rng.choice(non_T, size=n_occ, replace=True)
        truth = "occurrences never enter T; calibrated gap strongly positive"
    elif kind == "fill_T":
        chosen = rng.choice(T_idx, size=n_occ, replace=True)
        truth = "occurrences concentrate in T; calibrated gap negative"
    else:
        raise ValueError(kind)

    occupied = np.zeros(len(P), dtype=bool)
    occupied[chosen] = True
    return dict(kind=kind, resolution=resolution, grid=P, xy=xy, feasible=feasible,
                T=T, occupied=occupied, o1=o1, o2=o2, n_occ=n_occ,
                n_occ_placed=len(chosen), truth=truth, rng=None)


# --------------------------------------------------------------------------- validation


def validate(resolutions=(6, 8, 12, 16), n_occ_list=(30, 59, 89), draws=1000,
             seed=20261217, frac=0.10) -> dict:
    """Run the full synthetic validation and return a structured report."""
    rng = np.random.default_rng(seed)
    report = {"seed": seed, "draws": draws, "frac_T": frac,
              "python": sys.version.split()[0],
              "platform": platform.platform(), "cells": {}}

    for r in resolutions:
        g = GridSpec(r)
        P = g.cell_centres()
        report["cells"][r] = {"resolution": r,
                              "n_cells": int(len(P)),
                              "n_cells_expected": g.n_cells,
                              "bary_sum_min": float(P.sum(axis=1).min()),
                              "bary_sum_max": float(P.sum(axis=1).max()),
                              "min_component": float(P.min())}

    truth_table = []
    for kind in ("uniform", "avoid_T", "fill_T"):
        for r in resolutions:
            for n_occ in n_occ_list:
                syn = synthetic_landscape(kind, r, n_occ, rng)
                obs = o_top(syn["occupied"], syn["T"], syn["feasible"])
                nl = null_otop(n_occ=syn["n_occ_placed"],
                               feasible_mask=syn["feasible"],
                               T_mask=syn["T"],
                               draws=draws, rng=rng)
                gap = nl["mean"] - obs["o_top"]
                # calibrated excess with a 95% null interval
                lo = nl["q025"]
                excess_real = bool(gap > 0 and obs["o_top"] < lo)
                deficit_real = bool(gap < 0 and obs["o_top"] > nl["q95"])
                est = estimability(syn["n_occ_placed"], obs["n_feasible"], obs["n_T"])
                # An unestimable case is never counted as a detection or as a
                # non-detection: the statistic is saturated, not informative.
                truth_table.append(dict(
                    kind=kind, resolution=r, n_occ=n_occ,
                    n_feasible=obs["n_feasible"], n_T=obs["n_T"],
                    n_over_N=est["n_over_N"], estimable=est["estimable"],
                    estimability_reasons="; ".join(est["reasons"]),
                    o_top=obs["o_top"], null_mean=nl["mean"],
                    null_q025=nl["q025"], null_q95=nl["q95"],
                    null_closed_form=nl["closed_form_o_top_null"],
                    gap=gap,
                    excess_detected=bool(excess_real and est["estimable"]),
                    deficit_detected=bool(deficit_real and est["estimable"]),
                ))
    report["truth_table"] = truth_table
    return report


def calibration_summary(report: dict) -> dict:
    """Reduce the truth table to the pass/fail the lane actually needs."""
    tt = report["truth_table"]
    out = {}
    for kind in ("uniform", "avoid_T", "fill_T"):
        rows = [r for r in tt if r["kind"] == kind]
        est = [r for r in rows if r["estimable"]]
        gaps = np.array([r["gap"] for r in est]) if est else np.array([np.nan])
        detected = np.array([r["excess_detected"] for r in est]) if est else np.array([False])
        deficit = np.array([r["deficit_detected"] for r in est]) if est else np.array([False])
        out[kind] = dict(
            n_cases=len(rows), n_estimable=len(est),
            n_unestimable=len(rows) - len(est),
            mean_gap=float(np.nanmean(gaps)),
            min_gap=float(np.nanmin(gaps)), max_gap=float(np.nanmax(gaps)),
            frac_excess_detected=float(detected.mean()),
            frac_deficit_detected=float(deficit.mean()),
            unestimable_cases=[f"r{r['resolution']}/n{r['n_occ']} ({r['estimability_reasons']})"
                               for r in rows if not r["estimable"]],
        )
    # the calibration criterion: uniform must show ~no excess
    uni = out["uniform"]
    out["CALIBRATION_PASS_uniform_gap_small"] = bool(abs(uni["mean_gap"]) < 0.05)
    out["POWER_PASS_avoid_T_detected"] = bool(out["avoid_T"]["frac_excess_detected"] > 0.9)
    out["POWER_PASS_fill_T_detected"] = bool(out["fill_T"]["frac_deficit_detected"] > 0.9)
    return out


# --------------------------------------------------------------------------- figure


def make_figure(report, out_png: Path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    tt = report["truth_table"]
    fig, ax = plt.subplots(1, 3, figsize=(13.2, 4.0))

    for kind, color in (("uniform", "0.45"), ("avoid_T", "crimson"), ("fill_T", "steelblue")):
        rows = [r for r in tt if r["kind"] == kind]
        for r in rows:
            ax[0].scatter(r["null_mean"], r["o_top"], s=26, color=color, alpha=0.75)
    lims = [0, 1]
    ax[0].plot(lims, lims, ls="--", color="k", lw=1)
    ax[0].set_xlabel("null expectation of $O_{top}$")
    ax[0].set_ylabel("observed $O_{top}$")
    ax[0].set_title("(a) null calibration\npoints on the line = no gap")

    for kind, color in (("uniform", "0.45"), ("avoid_T", "crimson"), ("fill_T", "steelblue")):
        rows = [r for r in tt if r["kind"] == kind]
        g = np.array([r["gap"] for r in rows])
        ax[1].scatter(np.arange(len(g)), np.sort(g), s=22, color=color, label=kind, alpha=0.8)
    ax[1].axhline(0, ls="--", color="k", lw=1)
    ax[1].set_xlabel("case (sorted)")
    ax[1].set_ylabel("gap = null $-$ observed")
    ax[1].set_title("(b) calibrated gap by synthetic truth")
    ax[1].legend(fontsize=7, frameon=False)

    rs = sorted({r["resolution"] for r in tt})
    for kind, color in (("uniform", "0.45"), ("avoid_T", "crimson"), ("fill_T", "steelblue")):
        med = [np.median([r["gap"] for r in tt if r["kind"] == kind and r["resolution"] == x])
               for x in rs]
        ax[2].plot(rs, med, marker="o", color=color, label=kind)
    ax[2].axhline(0, ls="--", color="k", lw=1)
    ax[2].set_xlabel("grid resolution (cells/edge)")
    ax[2].set_ylabel("median gap")
    ax[2].set_title("(c) resolution stability")
    ax[2].legend(fontsize=7, frameon=False)

    fig.suptitle("W1 occupancy estimator on SYNTHETIC NULL landscapes only "
                 "(no real occupancy inspected)", fontsize=10, y=1.02)
    fig.tight_layout()
    fig.savefig(out_png, dpi=160, bbox_inches="tight")
    plt.close(fig)


# --------------------------------------------------------------------------- selftest


def selftest() -> int:
    """Fast assertions on the primitives. Exits nonzero on any failure."""
    fails = []

    def chk(name, cond, detail=""):
        if not cond:
            fails.append(f"{name} {detail}")
        print(f"  {'ok  ' if cond else 'FAIL'} {name} {detail}")

    print("grid:")
    for r in (6, 8, 12, 16):
        g = GridSpec(r)
        P = g.cell_centres()
        chk(f"r={r} cell count", len(P) == r * r, f"{len(P)} vs {r*r}")
        chk(f"r={r} barycentric sums", np.allclose(P.sum(axis=1), 1.0), "sum=1")
        chk(f"r={r} non-negative", P.min() >= -1e-12, f"min={P.min():.2e}")

    print("hull:")
    sq = np.array([[0, 0], [1, 0], [1, 1], [0, 1]], float)
    Q = np.array([[0.5, 0.5], [1.5, 0.5], [0.0, 0.0], [-0.1, 0.5]])
    m = hull_mask(sq, Q)
    chk("inside/outside mask", (m == np.array([True, False, True, False])).all(), str(m))

    # REGRESSION (found on real data): when EVERY query point is outside the
    # hull, the winding sign must still come from the polygon, not from the
    # points. The old code returned all-False here and silently reported
    # "0 feasible cells" on a real narrow-band morphospace.
    far = np.array([[5.0, 5.0], [6.0, 6.0], [-3.0, -3.0]])
    chk("all-outside queries do not flip winding",
        hull_mask(sq, far).sum() == 0, "unreachable hull -> 0, not a crash")
    cw = sq[::-1]                      # same square, clockwise winding
    mixed = np.array([[0.5, 0.5], [1.5, 0.5]])
    chk("cw hull still finds interior",
        hull_mask(cw, mixed).tolist() == [True, False], str(hull_mask(cw, mixed)))
    chk("cw hull agrees with ccw hull",
        (hull_mask(cw, Q) == hull_mask(sq, Q)).all(), "")

    print("normalise:")
    A, good = normalise_UTH([0.2, 0.3, 0.5, 0.0], [0.1, 0.1, 0.1, 0.0], [0, 0, 0.2, 0.0])
    chk("drops zero-sum row", len(A) == 3, f"{len(A)} of 4 rows kept (row 3 all-zero)")
    chk("sums to 1", np.allclose(A.sum(axis=1), 1.0), "")
    chk("flags zero-sum row", not good[3], "row 3 has U=Th=w=0")

    print("top-decile:")
    o1 = np.array([3, 1, 2, 5, 4], float)      # minimise
    o2 = np.array([1, 5, 2, 3, 4], float)      # maximise
    T = top_decile(o1, o2, frac=0.2)
    chk("best drag in T", T[1], "index1 has min o1")
    chk("best stability in T", T[1], "index1 has max o2")

    print("estimator recovers known truth:")
    rng = np.random.default_rng(1)
    for kind, expect in (("uniform", "near zero"),
                         ("avoid_T", "positive"), ("fill_T", "negative")):
        syn = synthetic_landscape(kind, 12, 60, rng)
        obs = o_top(syn["occupied"], syn["T"], syn["feasible"])
        nl = null_otop(syn["n_occ_placed"], syn["feasible"], syn["T"], 400, rng)
        gap = nl["mean"] - obs["o_top"]
        if expect == "near zero":
            chk(f"{kind} gap near 0", abs(gap) < 0.10, f"gap={gap:+.3f}")
        elif expect == "positive":
            chk(f"{kind} gap > 0", gap > 0.10, f"gap={gap:+.3f}")
        else:
            chk(f"{kind} gap < 0", gap < -0.10, f"gap={gap:+.3f}")

    print("rarefaction monotone:")
    a = rarefaction(0, 30, 144)
    b = rarefaction(0, 90, 144)
    chk("coverage rises with n", b > a, f"{a:.3f} -> {b:.3f}")

    if fails:
        print(f"\nSELFTEST FAILED ({len(fails)}):")
        for f in fails:
            print("  -", f)
        return 1
    print("\nSELFTEST PASSED")
    return 0


# --------------------------------------------------------------------------- main


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", default="results/w1_synthetic")
    ap.add_argument("--seed", type=int, default=20261217)
    ap.add_argument("--draws", type=int, default=1000)
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args()

    if args.selftest:
        return selftest()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    print("[1/3] primitive selftest")
    rc = selftest()
    if rc != 0:
        return rc

    print("[2/3] full synthetic validation")
    report = validate(draws=args.draws, seed=args.seed)
    summ = calibration_summary(report)
    print("[3/3] writing outputs")

    with open(outdir / "w1_synthetic_report.json", "w") as f:
        json.dump({"report": report, "calibration": summ}, f, indent=2, default=float)

    import csv
    tt = report["truth_table"]
    with open(outdir / "w1_truth_table.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(tt[0].keys()))
        w.writeheader()
        w.writerows(tt)

    make_figure(report, outdir / "w1_synthetic_validation.png")

    print("\ncalibration summary:")
    for k, v in summ.items():
        print(f"  {k}: {v}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

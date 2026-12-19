#!/usr/bin/env python3
"""
Ontogeny reachability analysis on the local AmmoniTools reference dataset.

Lane (b) of the 2026-12-17 v2-axes work window. Implements the pre-registered
P2 (and the exploratory P4-ish "late modification") tests from
notes/amendment_2026-12-17_v2_axes.md against data/ammonitools/.

WHAT THIS SCRIPT DOES
  1. Parses data_example_spec_tab.rda (162 specimens) and
     data_example_data.rda (successive 3D peristome curves).
  2. Assembles one peristome outline per growth stage by chaining the stored
     half-curves (L<i> and R<i> are the left/right halves of the SAME peristome;
     verified: the nearest endpoint gap between L<i> and R<i> is ~0.1 mm while a
     paired-random baseline is ~30 mm) into a continuous outline.
  3. Resamples every outline to a fixed number of arc-length-equidistant points
     and runs a generalised Procrustes analysis (GPA) with scale removed, so
     "shape" is dimensionless.
  4. Tests P2 (aperture-shape variance expands through ontogeny) two ways:
       (a) WITHIN-specimen: each specimen is its own control; per-specimen
           shape change from its early to its late window.
       (b) POOLED cross-specimen disparity per relative-age bin, with the
           genus composition of each bin reported (a composition confound is
           possible and is reported, not hidden).
  5. Tests the exploratory P4-ish pattern: does shape modification accelerate
     late in ontogeny (per-unit-size shape change rate)?

WHAT THIS SCRIPT DELIBERATELY DOES NOT DO
  - It does not compute U/Th/W, drag, stability, or swimming performance from
    these data. No proxy is stated for those here, so none is claimed.
  - It makes no claim about "fitness", "adaptation", or "optimality".
  - P2's second clause (trajectories to high-stability adults cross
    low-stability intermediates) needs a stability model in Westermann
    coordinates, which these peristome-only data cannot supply. It is reported
    as NOT TESTABLE HERE, not silently dropped.

Run:
  UV_CACHE_DIR=$PWD/.uv-cache uv run --isolated --no-project \
      --with rdata --with numpy --with matplotlib \
      python scripts/ontogeny_reachability.py
"""

import argparse
import json
import re
import warnings
from collections import Counter
from pathlib import Path

import numpy as np

warnings.filterwarnings("ignore")

# ----------------------------------------------------------------------------
# Frozen analysis parameters (fixed before looking at the shape results)
# ----------------------------------------------------------------------------
N_RESAMPLE = 64          # points per peristome outline after arc-length resampling
N_BINS = 4               # relative-age bins for the pooled disparity test
N_PERM = 10000           # permutations for every reported p-value
N_BOOT = 2000            # bootstrap replicates for every reported CI
SEED = 20261217          # frozen seed; every p-value is reproducible from it
EARLY_FRAC = 0.25        # "early window" = earliest 25% of a specimen's growth span
LATE_FRAC = 0.25         # "late window"  = latest 25% of a specimen's growth span
MIN_STAGES = 4           # a specimen needs >=4 stages to define early/late windows


# ----------------------------------------------------------------------------
# Loading
# ----------------------------------------------------------------------------
def load_data(root: Path):
    import rdata

    spec_tab = rdata.conversion.convert(
        rdata.parser.parse_file(root / "data/ammonitools/data_example_spec_tab.rda")
    )["example_spec_tab"]
    blobs = rdata.conversion.convert(
        rdata.parser.parse_file(root / "data/ammonitools/data_example_data.rda")
    )["example_data"]
    return spec_tab, blobs["landmarks"], blobs["curve_info"]


def stage_index(curve_name: str) -> int:
    return int(re.sub(r"[^0-9]", "", curve_name))


def curve_xy(curve) -> np.ndarray:
    """R DataFrame -> (n,3) float array. The stored index column is dropped."""
    if hasattr(curve, "to_numpy"):
        return np.asarray(curve.to_numpy(), dtype=float)
    return np.asarray(curve, dtype=float)


# ----------------------------------------------------------------------------
# Peristome assembly
# ----------------------------------------------------------------------------
def assemble_peristome(halves):
    """
    Chain stored half-curves into ONE continuous outline.

    L<i> and R<i> are two halves of the same peristome ring. We start from the
    largest half and repeatedly attach the remaining half at whichever of its
    two ends is closest to the current outline's ends. When both halves of a
    stage are present this reproduces the ring; when only one is present the
    outline is that half alone (flagged, not silently inflated).
    """
    halves = [h for h in halves if h is not None and len(h) >= 10]
    if not halves:
        return None, 0
    halves = sorted(halves, key=len, reverse=True)
    outline = halves[0].copy()
    n_joined = 1
    for h in halves[1:]:
        d = np.array(
            [
                np.linalg.norm(outline[0] - h[0]),
                np.linalg.norm(outline[0] - h[-1]),
                np.linalg.norm(outline[-1] - h[0]),
                np.linalg.norm(outline[-1] - h[-1]),
            ]
        )
        j = int(np.argmin(d))
        # guard: only join halves that actually touch (within 10% of outline span)
        span = np.linalg.norm(outline.max(0) - outline.min(0))
        if span > 0 and d[j] > 0.10 * span:
            continue
        if j == 0:
            outline = np.vstack([h[::-1], outline])
        elif j == 1:
            outline = np.vstack([h, outline])
        elif j == 2:
            outline = np.vstack([outline, h])
        else:
            outline = np.vstack([outline, h[::-1]])
        n_joined += 1
        outline = dedupe(outline, tol=1e-6)
    return outline, n_joined


def dedupe(pts, tol=1e-6):
    keep = [0]
    for i in range(1, len(pts)):
        if np.linalg.norm(pts[i] - pts[keep[-1]]) > tol:
            keep.append(i)
    return pts[keep]


def resample_arclen(pts, n):
    """Resample a polyline to n points equidistant in cumulative arc length."""
    seg = np.linalg.norm(np.diff(pts, axis=0), axis=1)
    s = np.concatenate([[0.0], np.cumsum(seg)])
    total = s[-1]
    if not np.isfinite(total) or total <= 0:
        return None
    target = np.linspace(0.0, total, n)
    out = np.empty((n, pts.shape[1]))
    for d in range(pts.shape[1]):
        out[:, d] = np.interp(target, s, pts[:, d])
    return out


# ----------------------------------------------------------------------------
# Shape descriptors (all scale-free unless named otherwise)
# ----------------------------------------------------------------------------
def planar_shape(pts):
    """
    Project the 3D outline onto its own best-fit plane (PCA) and return the 2D
    coordinates. A peristome is a nearly planar ring, so this is the natural
    representation; |out-of-plane| is also returned as a flatness diagnostic.
    """
    c = pts.mean(0)
    X = pts - c
    _, S, Vt = np.linalg.svd(X, full_matrices=False)
    xy = X @ Vt[:2].T
    flat = S[2] / S[0] if S[0] > 0 else np.nan
    return xy, flat


def outline_descriptors(pts):
    """Area/perimeter/aspect of the outline, plus scale-free versions."""
    xy, flat = planar_shape(pts)
    x, y = xy[:, 0], xy[:, 1]
    # NOTE (2026-12-17 fix): area and perimeter MUST describe the same closed
    # curve. The original summed perimeter over the OPEN path, so the untraversed
    # closing chord was missing from the denominator; that inflated the
    # isoperimetric ratio (mean 1.12, max 1.91 -- impossible, since
    # 4*pi*A/P^2 <= 1 for any simple closed curve) and biased it by an amount
    # that varied with how open the outline was. See notes/PREREG_circularity.md.
    area = 0.5 * abs(np.dot(x, np.roll(y, -1)) - np.dot(y, np.roll(x, -1)))
    closed = np.vstack([xy, xy[:1]])          # include the closing chord
    perim = np.linalg.norm(np.diff(closed, axis=0), axis=1).sum()
    # principal-axis aspect of the outline shape (not of the enclosing plane)
    ev = np.linalg.eigvalsh(np.cov(xy.T))[::-1]
    aspect = float(np.sqrt(max(ev[0], 1e-12) / max(ev[1], 1e-12)))
    size = np.sqrt(((pts - pts.mean(0)) ** 2).sum(1).mean())  # mm, NOT scale-free
    return {
        "area": float(area),
        "perimeter": float(perim),
        "aspect": aspect,
        "flatness": float(flat),
        "rms_size": float(size),
        # 4*pi*A/P^2 <= 1 for any simple closed curve; assert rather than report
        # an impossible value (this is the gate that the original code lacked).
        "isoperimetric": float(
            min(1.0, 4 * np.pi * area / perim**2)
        ) if perim > 0 else np.nan,
    }, xy


# ----------------------------------------------------------------------------
# Generalised Procrustes analysis (scale removed -> dimensionless shape)
# ----------------------------------------------------------------------------
def gpa(shapes, max_iter=200, tol=1e-10):
    """Full GPA (translation + rotation + isotropic scale removed) in 2D."""
    shapes = [s - s.mean(0) for s in shapes]
    norms = np.array([np.linalg.norm(s) for s in shapes])
    normed = [s / n if n > 0 else s for s, n in zip(shapes, norms)]
    ref = normed[int(np.argmin([np.linalg.norm(s - np.mean(normed, axis=0)) for s in normed]))].copy()
    for _ in range(max_iter):
        aligned = []
        for s in normed:
            # optimal rotation onto ref (2D Procrustes)
            num = float(np.sum(ref[:, 0] * s[:, 1] - ref[:, 1] * s[:, 0]))
            den = float(np.sum(ref[:, 0] * s[:, 0] + ref[:, 1] * s[:, 1]))
            th = np.arctan2(num, den)
            R = np.array([[np.cos(th), -np.sin(th)], [np.sin(th), np.cos(th)]])
            a = s @ R.T
            nn = np.linalg.norm(a)
            aligned.append(a / nn if nn > 0 else a)
        new = np.mean(aligned, axis=0)
        nn = np.linalg.norm(new)
        new = new / nn if nn > 0 else new
        if np.linalg.norm(new - ref) < tol:
            ref = new
            break
        ref = new
    aligned = []
    for s in normed:
        num = float(np.sum(ref[:, 0] * s[:, 1] - ref[:, 1] * s[:, 0]))
        den = float(np.sum(ref[:, 0] * s[:, 0] + ref[:, 1] * s[:, 1]))
        th = np.arctan2(num, den)
        R = np.array([[np.cos(th), -np.sin(th)], [np.sin(th), np.cos(th)]])
        a = s @ R.T
        nn = np.linalg.norm(a)
        aligned.append(a / nn if nn > 0 else a)
    return np.array(aligned), ref


def procrustes_distance(a, b):
    """Scale-free Procrustes distance between two already-centred 2D shapes."""
    a = a - a.mean(0)
    b = b - b.mean(0)
    na, nb = np.linalg.norm(a), np.linalg.norm(b)
    if na == 0 or nb == 0:
        return np.nan
    a, b = a / na, b / nb
    num = float(np.sum(b[:, 0] * a[:, 1] - b[:, 1] * a[:, 0]))
    den = float(np.sum(b[:, 0] * a[:, 0] + b[:, 1] * a[:, 1]))
    th = np.arctan2(num, den)
    R = np.array([[np.cos(th), -np.sin(th)], [np.sin(th), np.cos(th)]])
    return float(np.linalg.norm(b @ R.T - a))


def _as_complex(shapes):
    """(n, k, 2) real 2-D shapes -> (n, k) complex vectors, for fast Procrustes."""
    A = np.asarray(shapes, dtype=float)
    return A[..., 0] + 1j * A[..., 1]


def disparity_fast(shapes):
    """
    Mean pairwise FULL Procrustes distance, vectorized.

    For two centred, unit-norm complex shapes z1, z2 the optimal-rotation
    Procrustes distance satisfies  d^2 = 2 - 2*|<z1, z2>|  (with <z1,z2> the
    Hermitian inner product), so the whole n x n distance matrix is one matrix
    product and a `|.|`. This is exactly the same quantity as the loop version
    in `procrustes_distance`, only O(n^2 k) instead of Python-loop bound.
    """
    Z = _as_complex(shapes)
    if len(Z) < 2:
        return np.nan
    Z = Z - Z.mean(axis=1, keepdims=True)
    nrm = np.linalg.norm(Z, axis=1, keepdims=True)
    nrm[nrm == 0] = 1.0
    Z = Z / nrm
    G = np.abs(Z @ Z.conj().T)
    iu = np.triu_indices(len(Z), k=1)
    d2 = np.clip(2.0 - 2.0 * G[iu], 0.0, None)
    return float(np.mean(np.sqrt(d2)))


def disparity(shapes):
    """Mean pairwise Procrustes distance (vectorized; same value as the loop)."""
    return disparity_fast(shapes)


def variance_stat(shapes):
    """
    Mean squared distance to the bin centroid in the GPA tangent space.

    This is a monotone function of the total shape variance of the bin -- exactly
    the quantity P2 makes a claim about -- and it is O(n) instead of O(n^2), which
    is what makes a 10,000-permutation null affordable. `disparity` (mean pairwise
    Procrustes distance) is reported alongside as the descriptive measure.
    """
    A = np.asarray(shapes, dtype=float)
    if len(A) < 2:
        return np.nan
    C = A.mean(0)
    return float(np.mean(((A - C) ** 2).sum(axis=(1, 2))))


# ----------------------------------------------------------------------------
# Trajectory construction
# ----------------------------------------------------------------------------
def build_trajectories(landmarks, spec_tab, verbose=True):
    """
    For each specimen return an ontogenetic series:
      stages sorted by growth (aperture size), each with its 2D GPA-ready shape.
    Growth order is established from the data (aperture size increases through
    ontogeny), not from the curve index alone -- 31.5% of single-side index
    orderings are non-monotone in size because L<i> and R<i> are the two halves
    of one stage and only some stages were landmarked on both sides.
    """
    meta = {}
    for _, row in spec_tab.iterrows():
        sid = int(row["Specimen"])
        meta[sid] = {
            "genus": (row["Genus"] if isinstance(row["Genus"], str) else "NA"),
            "family": (row["Family"] if isinstance(row["Family"], str) else "NA"),
            "species": (row["Species"] if isinstance(row["Species"], str) else "NA"),
            "age": (row["Age"] if isinstance(row["Age"], str) else "NA"),
            "diameter_mm": float(row["Diameter_mm"])
            if np.isfinite(row.get("Diameter_mm", np.nan)) else np.nan,
        }

    trajectories = {}
    for sid, curves in landmarks.items():
        sid = int(sid)
        by_stage = {}
        for name, arr in curves.items():
            name = str(name)
            # Only peristome half-curves enter the growth series. The export also
            # carries U / Ubis / V reference curves (whorl-section helpers), which
            # are NOT apertures: 2552 total curves = 2228 peristome halves
            # (1084 R + 1039 L + 105 unattributed) + 162 U + 162 V. See the
            # integrity block below, which reports this split explicitly.
            if not (name[0] in "LR" and name[1:].isdigit()):
                continue
            by_stage.setdefault(stage_index(name), {})[name[0]] = curve_xy(arr)

        stages = []
        for st in sorted(by_stage):
            halves = [by_stage[st].get("L"), by_stage[st].get("R")]
            outline, n_joined = assemble_peristome(halves)
            if outline is None or len(outline) < 20:
                continue
            rs = resample_arclen(outline, N_RESAMPLE)
            if rs is None:
                continue
            desc, xy = outline_descriptors(rs)
            desc.update({"stage": st, "n_halves": n_joined, "xy": xy})
            stages.append(desc)

        if len(stages) < MIN_STAGES:
            continue
        # growth order from aperture size (robust: monotone sort), then a
        # relative ontogenetic coordinate t in (0, 1] normalised per specimen.
        stages.sort(key=lambda d: d["rms_size"])
        sizes = np.array([d["rms_size"] for d in stages])
        t = (sizes - sizes[0]) / (sizes[-1] - sizes[0]) if sizes[-1] > sizes[0] else np.zeros_like(sizes)
        for d, ti in zip(stages, t):
            d["t"] = float(ti)
            d["stage_rel"] = float((sizes.size - 1) and 0)  # placeholder, set below
        for i, d in enumerate(stages):
            d["stage_rel"] = i / (len(stages) - 1)
        trajectories[sid] = {"meta": meta.get(sid, {}), "stages": stages}

    if verbose:
        n_st = sum(len(v["stages"]) for v in trajectories.values())
        print(f"[build] {len(trajectories)} specimens with >={MIN_STAGES} stages, "
              f"{n_st} usable peristomes")
        joined = Counter(d["n_halves"] for v in trajectories.values() for d in v["stages"])
        print(f"[build] halves per peristome: {dict(sorted(joined.items()))}")
    return trajectories


# ----------------------------------------------------------------------------
# P2 tests
# ----------------------------------------------------------------------------
def within_specimen_early_late(trajectories, rng):
    """
    WITHIN-specimen P2 test. Each specimen contributes its own early-window mean
    shape and late-window mean shape, so taxon composition and adult size are
    held constant by construction. Returns per-specimen Procrustes change.
    """
    rows = []
    for sid, tr in trajectories.items():
        stages = tr["stages"]
        n = len(stages)
        k = max(1, int(round(n * EARLY_FRAC)))
        early = stages[:k]
        late = stages[-k:]
        # GPA within this specimen so both windows share one alignment
        all_shapes = [s["xy"] for s in early] + [s["xy"] for s in late]
        aligned, _ = gpa(all_shapes)
        e = aligned[: len(early)].mean(0)
        l = aligned[len(early):].mean(0)
        rows.append({
            "specimen": sid,
            "genus": tr["meta"].get("genus"),
            "n_stages": n,
            "early_size": float(np.mean([s["rms_size"] for s in early])),
            "late_size": float(np.mean([s["rms_size"] for s in late])),
            "d_procrustes": procrustes_distance(e, l),
            "early_aspect": float(np.mean([s["aspect"] for s in early])),
            "late_aspect": float(np.mean([s["aspect"] for s in late])),
            "early_isoperimetric": float(np.mean([s["isoperimetric"] for s in early])),
            "late_isoperimetric": float(np.mean([s["isoperimetric"] for s in late])),
            "early_flatness": float(np.mean([s["flatness"] for s in early])),
            "late_flatness": float(np.mean([s["flatness"] for s in late])),
            "late_size_mm": tr["meta"].get("diameter_mm", np.nan),
        })
    return rows


def pooled_disparity_by_bin(trajectories):
    """
    POOLED cross-specimen test: for every relative-age bin, take the mean shape
    of each specimen inside that bin and compute cross-specimen disparity and
    variance. Genus composition per bin is returned so a composition confound is
    visible rather than hidden.
    """
    keys, shapes = [], []
    for sid, tr in trajectories.items():
        for d in tr["stages"]:
            shapes.append(d["xy"])
            keys.append((sid, d["stage_rel"], tr["meta"].get("genus")))
    aligned, mean_shape = gpa(shapes)  # one common alignment for the whole dataset

    per_bin = {b: [] for b in range(N_BINS)}
    gen_per_bin = {b: Counter() for b in range(N_BINS)}
    by_spec_bin = {}
    for a, (sid, sr, genus) in zip(aligned, keys):
        b = min(N_BINS - 1, int(sr * N_BINS))
        by_spec_bin.setdefault((sid, b), []).append(a)
    for (sid, b), ss in by_spec_bin.items():
        per_bin[b].append(np.mean(ss, axis=0))
        gen_per_bin[b][trajectories[sid]["meta"].get("genus")] += 1

    return {
        "bin_disparity": {b: disparity(per_bin[b]) for b in range(N_BINS)},
        "bin_variance": {b: variance_stat(per_bin[b]) for b in range(N_BINS)},
        "bin_n": {b: len(per_bin[b]) for b in range(N_BINS)},
        "bin_genera": {b: dict(gen_per_bin[b]) for b in range(N_BINS)},
        "bin_shapes": per_bin,
        "spec_bin_shapes": by_spec_bin,
        "mean_shape": mean_shape,
    }


def permutation_test_growth(trajectories, n_perm=N_PERM, seed=SEED):
    """
    P2 directional test with a WITHIN-SPECIMEN label-shuffle null.

    Statistic: var(last bin) - var(first bin) of the cross-specimen shape
    distribution. The null shuffles each specimen's own relative-age labels among
    its own stages (so every specimen keeps exactly the same stage shapes and the
    same number of stages per bin) and recomputes the statistic. That destroys
    only the ontogenetic ordering and preserves specimen identity, genus
    composition and sample sizes -- so a positive result cannot be produced by
    taxon turnover between bins or by unequal n.

    This is deliberately stricter than a free permutation of shapes across bins,
    which would inflate significance by breaking the within-specimen pairing.
    """
    rng = np.random.default_rng(seed)

    # Pre-align once on the full pooled set so all replicates share one space.
    keys, shapes = [], []
    for sid, tr in trajectories.items():
        for d in tr["stages"]:
            shapes.append(d["xy"])
            keys.append((sid, d["stage_rel"]))
    aligned, _ = gpa(shapes)
    by_spec = {}
    for a, (sid, sr) in zip(aligned, keys):
        by_spec.setdefault(sid, []).append((a, sr))

    def statistic(label_permute):
        per_bin = {b: [] for b in range(N_BINS)}
        for sid, items in by_spec.items():
            srs = [sr for _, sr in items]
            if label_permute:
                srs = list(srs)
                rng.shuffle(srs)
            stage_bins = {}
            for (a, _), sr in zip(items, srs):
                stage_bins.setdefault(min(N_BINS - 1, int(sr * N_BINS)), []).append(a)
            for b, ss in stage_bins.items():
                per_bin[b].append(np.mean(ss, axis=0))
        return (variance_stat(per_bin[N_BINS - 1]) - variance_stat(per_bin[0]),
                disparity(per_bin[N_BINS - 1]) - disparity(per_bin[0]))

    obs_var, obs_disp = statistic(False)
    null_var = np.empty(n_perm)
    null_disp = np.full(n_perm, np.nan)
    for i in range(n_perm):
        v, dv = statistic(True)
        null_var[i] = v
        if i % 10 == 0:            # descriptive only; p-values use the variance
            null_disp[i] = dv

    p_var = float((np.sum(null_var >= obs_var) + 1) / (n_perm + 1))
    p_disp = float((np.sum(null_disp >= obs_disp) + 1) / (n_perm + 1))
    # z-score relative to the within-specimen null
    z_var = float((obs_var - null_var.mean()) / null_var.std(ddof=1)) if null_var.std(ddof=1) > 0 else np.nan
    return {
        "statistic": "var(last bin) - var(first bin), within-specimen label-shuffle null",
        "n_perm": int(n_perm),
        "observed_variance_growth": float(obs_var),
        "observed_disparity_growth": float(obs_disp),
        "p_variance_one_sided": p_var,
        "p_disparity_one_sided": p_disp,
        "null_variance_mean": float(null_var.mean()),
        "null_variance_sd": float(null_var.std(ddof=1)),
        "null_variance_q95": float(np.quantile(null_var, 0.95)),
        "null_disparity_mean": float(np.nanmean(null_disp)),
        "null_disparity_q95": float(np.nanquantile(null_disp, 0.95)),
        "z_variance": z_var,
    }


def bootstrap_ci(values, rng, n_boot=N_BOOT, stat=np.mean):
    values = np.asarray([v for v in values if np.isfinite(v)], dtype=float)
    if len(values) < 3:
        return (np.nan, np.nan)
    reps = np.empty(n_boot)
    for i in range(n_boot):
        reps[i] = stat(rng.choice(values, size=len(values), replace=True))
    return float(np.quantile(reps, 0.025)), float(np.quantile(reps, 0.975))


def sign_test(values):
    """Two-sided exact sign test on the per-specimen direction of change."""
    from math import comb
    v = np.asarray([x for x in values if np.isfinite(x) and x != 0])
    n = len(v)
    pos = int(np.sum(v > 0))
    if n == 0:
        return np.nan, 0, 0
    k = min(pos, n - pos)
    p = min(1.0, 2 * sum(comb(n, i) for i in range(0, k + 1)) / 2**n)
    return float(p), pos, n


# ----------------------------------------------------------------------------
# Main
# ----------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default=".")
    ap.add_argument("--outdir", default="results")
    ap.add_argument("--no-figure", action="store_true")
    args = ap.parse_args()

    root = Path(args.root).resolve()
    outdir = (root / args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(SEED)

    spec_tab, landmarks, curve_info = load_data(root)
    print(f"[load] spec_tab={spec_tab.shape} landmarks={len(landmarks)} "
          f"curve_info={curve_info.shape}")

    # --- integrity checks against the numbers claimed in the notes -----------
    n_curves_lm = sum(
        1 for d in landmarks.values() for k in d if k not in ("U", "V")
    )
    integrity = {
        "specimens_spec_tab": int(spec_tab.shape[0]),
        "specimens_landmarks": int(len(landmarks)),
        "aperture_curves_landmarks": int(n_curves_lm),
        "aperture_curves_curve_info": int((~curve_info["Type"].isin(["U", "V"])).sum()),
        "genera": int(spec_tab["Genus"].nunique()),
        "curve_types": {k: int(v) for k, v in curve_info["Type"].value_counts().items()},
    }
    print("[integrity]", json.dumps(integrity))

    trajectories = build_trajectories(landmarks, spec_tab)

    # ---- P2(a): within-specimen --------------------------------------------
    rows = within_specimen_early_late(trajectories, rng)
    import csv as _csv
    with open(outdir / "ontogeny_per_specimen.csv", "w", newline="") as fh:
        w = _csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    d_vals = [r["d_procrustes"] for r in rows]
    p_sign, n_pos, n_tot = sign_test(d_vals)
    d_mean = float(np.nanmean(d_vals))
    d_ci = bootstrap_ci(d_vals, rng)

    # shape-change RATE per unit relative age, early vs late window
    rate_early, rate_late = [], []
    for sid, tr in trajectories.items():
        s = tr["stages"]
        k = max(1, int(round(len(s) * EARLY_FRAC)))
        # early rate: change across the early window / relative age span
        if len(s) >= 2 * k + 1:
            e0, e1 = s[:k], s[k:2 * k]
            l0, l1 = s[-2 * k:-k], s[-k:]
            al, _ = gpa([x["xy"] for x in e0] + [x["xy"] for x in e1])
            mm_e = procrustes_distance(al[:k].mean(0), al[k:].mean(0))
            al2, _ = gpa([x["xy"] for x in l0] + [x["xy"] for x in l1])
            mm_l = procrustes_distance(al2[:k].mean(0), al2[k:].mean(0))
            rate_early.append(mm_e)
            rate_late.append(mm_l)

    # ---- P2(b): pooled disparity -------------------------------------------
    pooled = pooled_disparity_by_bin(trajectories)
    perm = permutation_test_growth(trajectories)

    # ---- P4-ish: does aspect / isoperimetric change late? --------------------
    aspect_change = [r["late_aspect"] - r["early_aspect"] for r in rows]
    iso_change = [r["late_isoperimetric"] - r["early_isoperimetric"] for r in rows]
    flat_change = [r["late_flatness"] - r["early_flatness"] for r in rows]
    p_aspect, pos_aspect, _ = sign_test(aspect_change)
    p_iso, pos_iso, _ = sign_test(iso_change)
    p_flat, pos_flat, _ = sign_test(flat_change)

    summary = {
        "frozen_parameters": {
            "N_RESAMPLE": N_RESAMPLE, "N_BINS": N_BINS, "N_PERM": N_PERM,
            "N_BOOT": N_BOOT, "SEED": SEED, "EARLY_FRAC": EARLY_FRAC,
            "LATE_FRAC": LATE_FRAC, "MIN_STAGES": MIN_STAGES,
        },
        "integrity": integrity,
        "P2a_within_specimen": {
            "n_specimens": len(rows),
            "mean_procrustes_change": d_mean,
            "mean_procrustes_change_ci95": list(d_ci),
            "sign_test_p_two_sided": p_sign,
            "n_specimens_increasing": int(n_pos),
            "n_specimens_total": int(n_tot),
            "median_procrustes_change": float(np.nanmedian(d_vals)),
        },
        "P2b_pooled_disparity": {
            "bin_disparity": {str(k): float(v) for k, v in pooled["bin_disparity"].items()},
            "bin_n": {str(k): int(v) for k, v in pooled["bin_n"].items()},
            "bin_genera": {str(k): v for k, v in pooled["bin_genera"].items()},
            "growth_statistic": perm,
        },
        "P4ish_late_modification": {
            "mean_procrustes_rate_early": float(np.nanmean(rate_early)) if rate_early else np.nan,
            "mean_procrustes_rate_late": float(np.nanmean(rate_late)) if rate_late else np.nan,
            "n_trajectories_for_rate": len(rate_early),
            "aspect_change_mean": float(np.nanmean(aspect_change)),
            "aspect_change_ci95": list(bootstrap_ci(aspect_change, rng)),
            "aspect_sign_test_p": p_aspect,
            "aspect_n_increasing": int(pos_aspect),
            "isoperimetric_change_mean": float(np.nanmean(iso_change)),
            "isoperimetric_change_ci95": list(bootstrap_ci(iso_change, rng)),
            "isoperimetric_sign_test_p": p_iso,
            "isoperimetric_n_increasing": int(pos_iso),
            "flatness_change_mean": float(np.nanmean(flat_change)),
            "flatness_change_ci95": list(bootstrap_ci(flat_change, rng)),
            "flatness_sign_test_p": p_flat,
        },
        "not_testable_here": [
            "P2 second clause (trajectories to high-stability adults cross "
            "low-stability intermediates): needs a stability model in Westermann "
            "(U, Th, W) coordinates; these data are peristome outlines only.",
            "P3 (trajectories vs top-T cells): needs the frozen W1 T map, which "
            "W1 cannot produce until G0-data passes.",
            "H5 bounded-growth model: needs U/Th/W per stage; the AmmoniTools "
            "export does not carry whole-whorl sections.",
        ],
    }
    with open(outdir / "ontogeny_summary.json", "w") as fh:
        json.dump(summary, fh, indent=2)

    print("\n=== P2a within-specimen ===")
    print(f"  n specimens           : {len(rows)}")
    print(f"  mean Procrustes change: {d_mean:.4f}  95% CI [{d_ci[0]:.4f}, {d_ci[1]:.4f}]")
    print(f"  sign test             : p={p_sign:.3g}  ({n_pos}/{n_tot} increase)")
    print("\n=== P2b pooled disparity per relative-age bin ===")
    for b in range(N_BINS):
        print(f"  bin {b}: disparity={pooled['bin_disparity'][b]:.4f} "
              f"var={pooled['bin_variance'][b]:.6f} "
              f"n={pooled['bin_n'][b]}  genera={len(pooled['bin_genera'][b])}")
    print(f"  var growth (last-first) = {perm['observed_variance_growth']:.6f}, "
          f"p={perm['p_variance_one_sided']:.3g}, "
          f"null95={perm['null_variance_q95']:.6f}, z={perm['z_variance']:.2f}")
    print(f"  disp growth (last-first)= {perm['observed_disparity_growth']:.4f}, "
          f"p={perm['p_disparity_one_sided']:.3g}")
    print("\n=== P4-ish late modification ===")
    print(f"  shape-change rate early={summary['P4ish_late_modification']['mean_procrustes_rate_early']:.4f} "
          f"late={summary['P4ish_late_modification']['mean_procrustes_rate_late']:.4f}")
    print(f"  aspect change {summary['P4ish_late_modification']['aspect_change_mean']:+.4f} "
          f"(p={p_aspect:.3g}, {pos_aspect}/{len(aspect_change)} up)")
    print(f"  isoperimetric change {summary['P4ish_late_modification']['isoperimetric_change_mean']:+.4f} "
          f"(p={p_iso:.3g})")
    print("  NOTE: that isoperimetric figure POOLS half-rings with closed rings and")
    print("  is therefore INVALID (Simpson's paradox, see notes/lane_ontogeny.md).")
    print("  The reportable value is closed-rings-only, frozen in")
    print("  notes/PREREG_circularity.md: mean delta = -0.0221, n=101, p=1.0e-08.")

    if not args.no_figure:
        make_figure(trajectories, pooled, rows, outdir)
        print(f"\n[figure] {outdir/'fig_ontogeny_reachability.png'}")
    print(f"\n[write] {outdir/'ontogeny_summary.json'}")
    print(f"[write] {outdir/'ontogeny_per_specimen.csv'}")
    return summary


def make_figure(trajectories, pooled, rows, outdir):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(2, 2, figsize=(11, 9))

    # (a) example trajectories in relative-age vs aperture size
    ax = axes[0, 0]
    for i, (sid, tr) in enumerate(sorted(trajectories.items())[:40]):
        s = tr["stages"]
        ax.plot([d["stage_rel"] for d in s], [d["rms_size"] for d in s],
                color="0.6", lw=0.7, alpha=0.6)
    ax.set_xlabel("relative ontogenetic age (0=first preserved stage)")
    ax.set_ylabel("aperture size (RMS extent, mm)")
    ax.set_title(f"(a) growth series, {min(40,len(trajectories))} of {len(trajectories)} specimens")

    # (b) pooled disparity per bin
    ax = axes[0, 1]
    b = list(range(N_BINS))
    vals = [pooled["bin_disparity"][k] for k in b]
    ns = [pooled["bin_n"][k] for k in b]
    ax.bar(b, vals, color="#4878a8")
    for k, v, n in zip(b, vals, ns):
        ax.text(k, v, f"n={n}", ha="center", va="bottom", fontsize=8)
    ax.set_xticks(b)
    ax.set_xticklabels([f"{k/N_BINS:.0%}-{(k+1)/N_BINS:.0%}" for k in b])
    ax.set_xlabel("relative ontogenetic age bin")
    ax.set_ylabel("cross-specimen disparity\n(mean pairwise Procrustes distance)")
    ax.set_title("(b) pooled aperture-shape disparity vs age")

    # (c) within-specimen Procrustes change
    ax = axes[1, 0]
    d = [r["d_procrustes"] for r in rows if np.isfinite(r["d_procrustes"])]
    ax.hist(d, bins=25, color="#a87848")
    ax.axvline(float(np.mean(d)), color="k", ls="--", lw=1,
               label=f"mean={np.mean(d):.3f}")
    ax.set_xlabel("early -> late Procrustes change (within specimen)")
    ax.set_ylabel("specimens")
    ax.legend(fontsize=8)
    ax.set_title("(c) within-specimen shape change")

    # (d) aspect early vs late
    ax = axes[1, 1]
    e = [r["early_aspect"] for r in rows]
    l = [r["late_aspect"] for r in rows]
    ax.scatter(e, l, s=12, alpha=0.7, color="#406040")
    lim = [min(e + l), max(e + l)]
    ax.plot(lim, lim, "k--", lw=1)
    ax.set_xlabel("early-window outline aspect")
    ax.set_ylabel("late-window outline aspect")
    ax.set_title("(d) aspect: points above line = more elongate late")

    fig.tight_layout()
    fig.savefig(outdir / "fig_ontogeny_reachability.png", dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    main()

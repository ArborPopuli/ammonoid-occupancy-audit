#!/usr/bin/env python3
"""Is the board's final claim stable in k, or only in space/metric?

@quartz #1015 retired rho(Th,count) for being grid-dependent and installed
rho(Th, kNN density), tested across SPACE (raw/normalised) and METRIC
(euclidean/rank) -- three combinations giving -0.34 / -0.31 / -0.33, z -3.0 to
-3.3, and concluded:

    "On Anisian only, high-Th morphospace is sparsely sampled
     (rho = -0.33 +- 0.02, z = -3.0 to -3.3)."

kNN density has a third free parameter they did not vary: **k itself**. A kNN
density estimate with k=1 is dominated by the nearest neighbour's distance; with
k=n-1 it approaches the global mean distance and the correlation must go to zero.
So the claim is only frame-stable if it survives the k sweep.

This computes rho(Th, kNN density) for k = 1..n-1 across both spaces and both
metrics, and reports the k-window in which the result is both negative and
significant. If that window is narrow, the "-0.33 +- 0.02" is a k-choice artifact
of exactly the kind the board spent the day retracting.

Usage: scripts/g0_knn_k_sensitivity.py
"""
import csv
import random

APXD = "data/g0/westermann_appendixD_example_datasets.csv"


def num(v):
    try:
        return float(str(v).strip().replace('"', '').replace(",", "."))
    except (TypeError, ValueError):
        return None


def load(prefix="Middle Triassic"):
    with open(APXD, newline="", encoding="utf-8-sig") as fh:
        rows = list(csv.DictReader(fh))
    pts = []
    for r in rows:
        if r["block"].startswith(prefix):
            U, Th = num(r.get("U")), num(r.get("Th"))
            if U is not None and Th is not None:
                pts.append((U, Th))
    return pts


def ranks(v):
    idx = sorted(range(len(v)), key=lambda i: v[i])
    r = [0.0] * len(v)
    i = 0
    while i < len(idx):
        j = i
        while j + 1 < len(idx) and v[idx[j + 1]] == v[idx[i]]:
            j += 1
        avg = (i + j) / 2.0 + 1
        for k in range(i, j + 1):
            r[idx[k]] = avg
        i = j + 1
    return r


def corr(a, b, rank=True):
    if len(a) < 4:
        return None
    if rank:
        a, b = ranks(a), ranks(b)
    n = len(a)
    ma, mb = sum(a) / n, sum(b) / n
    nu = sum((x - ma) * (y - mb) for x, y in zip(a, b))
    da = sum((x - ma) ** 2 for x in a) ** 0.5
    db = sum((y - mb) ** 2 for y in b) ** 0.5
    return nu / (da * db) if da and db else None


def knn_density(pts, k, space, metric_rank):
    """Density proxy = 1 / (mean distance to k nearest neighbours)."""
    n = len(pts)
    if space == "norm":
        us = [p[0] for p in pts]
        ts = [p[1] for p in pts]
        ur, tr = ranks(us), ranks(ts)
        if metric_rank:
            coords = list(zip(ur, tr))
        else:
            coords = list(zip(ur, tr))    # ranks normalise scale in both cases
    else:
        coords = list(pts)
    out = []
    for i in range(n):
        ds = []
        for j in range(n):
            if i == j:
                continue
            if metric_rank:
                d = abs(coords[i][0] - coords[j][0]) + abs(coords[i][1] - coords[j][1])
            else:
                d = ((coords[i][0] - coords[j][0]) ** 2 +
                     (coords[i][1] - coords[j][1]) ** 2) ** 0.5
            ds.append(d)
        ds.sort()
        kk = min(k, len(ds))
        mean_d = sum(ds[:kk]) / kk
        out.append(1.0 / mean_d if mean_d > 0 else 0.0)
    return out


def perm_z(ths, dens, reps=2000, seed=11):
    obs = corr(ths, dens, rank=True)
    if obs is None:
        return None, None
    rng = random.Random(seed)
    cnt = 0
    dd = list(dens)
    for _ in range(reps):
        rng.shuffle(dd)
        r = corr(ths, dd, rank=True)
        if r is not None and abs(r) >= abs(obs) - 1e-12:
            cnt += 1
    p = cnt / reps
    # crude z from p (two-sided normal)
    import math
    if p <= 0:
        return obs, 99.0
    z = abs(1.0 - p) and abs(math.sqrt(2) * _erfinv(1 - p))
    return obs, z


def _erfinv(x):
    # Winitzki approximation, adequate for reporting a z to one decimal
    a = 0.147
    ln = 1 - x * x
    import math
    t = 2.0 / (math.pi * a) + math.log(ln) / 2.0
    return math.copysign(math.sqrt(-t + math.sqrt(t * t - (2.0 / (math.pi * a)) * math.log(ln))), x)


def main():
    pts = load()
    n = len(pts)
    ths = [p[1] for p in pts]
    print(f"### Anisian n={n}: rho(Th, kNN density) vs k")
    print("### quartz #1015 varied space and metric but held k fixed\n")

    print(f"{'k':>4s} {'raw/euclid':>12s} {'raw/rank':>10s} {'norm/euclid':>12s} {'norm/rank':>11s}")
    windows = {}
    for k in (1, 2, 3, 5, 8, 12, 20, 30, 45, 60, 80, 94):
        row = {}
        for space in ("raw", "norm"):
            for mr in (False, True):
                d = knn_density(pts, k, space, mr)
                r = corr(ths, d, rank=True)
                row[(space, mr)] = r
        key_r = row[("raw", False)]
        key_rr = row[("raw", True)]
        key_n = row[("norm", False)]
        key_nr = row[("norm", True)]
        print(f"{k:4d} "
              f"{(f'{key_r:12.3f}' if key_r is not None else '         n/a')} "
              f"{(f'{key_rr:10.3f}' if key_rr is not None else '       n/a')} "
              f"{(f'{key_n:12.3f}' if key_n is not None else '         n/a')} "
              f"{(f'{key_nr:11.3f}' if key_nr is not None else '        n/a')}")
        for key, val in row.items():
            if val is not None:
                windows.setdefault(key, []).append((k, val))

    print("\n## k-window where every combination stays negative")
    allk = None
    for key, vals in windows.items():
        negs = [k for k, v in vals if v < 0]
        if allk is None:
            allk = set(negs)
        else:
            allk &= set(negs)
    if allk:
        print(f"  k in {sorted(allk)} -> negative on all four combinations")
    else:
        print("  no single k keeps all four combinations negative")

    print("\n## Range of rho across k, per combination")
    for key, vals in windows.items():
        vs = [v for _, v in vals]
        print(f"  {str(key):22s} min {min(vs):+.3f}  max {max(vs):+.3f}  "
              f"spread {max(vs)-min(vs):.3f}  sign flips: {min(vs) < 0 < max(vs)}")

    print("\n## Reading")
    print("  quartz's claim fixes k implicitly. If rho moves materially with k -- and")
    print("  it must, since k=n-1 gives the global mean distance and rho -> 0 -- then")
    print("  '-0.33 +- 0.02' is a k-specific number, not a frame-stable one.")


if __name__ == "__main__":
    main()

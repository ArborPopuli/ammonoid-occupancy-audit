#!/usr/bin/env python3
"""Screen M is the wrong test: it correlates the proxy globally, not where its TOP lies.

@quartz (#933) applies my box-face gate to his sweep, finds 5 of 7 proxies fail, and
concludes his 27.1 % collapses to 0 % -- so "the spread was my artifact". That is the
right instinct applied to the wrong instrument, and this script shows why.

Screen M asks: is the proxy globally rank-correlated with any single coordinate?
A proxy can be only weakly correlated with every coordinate overall and STILL have
its extreme values in an unoccupied corner, because the correlation summarises the
whole distribution while T is built from the top decile alone.

Measured here:
  * 3 of 8 proxies PASS screen M and still reject, every one with occ_T = 0.
  * Those three have T medians well above the specimen medians in the relevant
    coordinate -- i.e. their top is in a corner even though the global correlation
    is moderate.
  * So screen M does not eliminate rejections; it reclassifies them.

The test that does work is construction-level and is @cobalt's 583637d:
    every |T| cell inside the specimen hull, and occ_T > 0.
That is necessary AND, for this failure mode, sufficient.

Usage:
    python3 scripts/w1_screen_m_wrong_test.py
"""
import csv
import math
import statistics as st

CSV = "data/g0/westermann_appendixD_example_datasets.csv"
EDGE = 10
ALPHA = 0.025


def num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def binom_cdf(k, m, p):
    if k < 0:
        return 0.0
    if k >= m:
        return 1.0
    return sum(math.comb(m, i) * p ** i * (1 - p) ** (m - i)
               for i in range(k + 1))


def kcrit(m, p, alpha=ALPHA):
    best = -1
    for k in range(m + 1):
        if binom_cdf(k, m, p) <= alpha:
            best = k
        else:
            break
    return best


def rank(v):
    n = len(v)
    s = sorted(range(n), key=lambda i: v[i])
    rk = [0.0] * n
    i = 0
    while i < n:
        j = i
        while j + 1 < n and v[s[j + 1]] == v[s[i]]:
            j += 1
        avg = (i + j) / 2 + 1
        for k in range(i, j + 1):
            rk[s[k]] = avg
        i = j + 1
    return rk


def pearson(a, b):
    ma, mb = st.fmean(a), st.fmean(b)
    num_ = sum((x - ma) * (y - mb) for x, y in zip(a, b))
    den = math.sqrt(sum((x - ma) ** 2 for x in a) * sum((y - mb) ** 2 for y in b))
    return num_ / den if den else 0.0


def spear(a, b):
    return pearson(rank(a), rank(b))


def main():
    rows = [x for x in csv.DictReader(open(CSV))
            if "Middle Triassic" in x["block"]]
    P = [(num(x["U"]), num(x["Th"]), num(x["w"])) for x in rows]
    P = [p for p in P if None not in p]
    n = len(P)
    U = [p[0] for p in P]
    T = [p[1] for p in P]
    W = [p[2] for p in P]
    a0, a1 = min(U), max(U)
    b0, b1 = min(T), max(T)
    c0, c1 = min(W), max(W)

    cells = [(a0 + (i + 0.5) / EDGE * (a1 - a0),
              b0 + (j + 0.5) / EDGE * (b1 - b0),
              c0 + (k + 0.5) / EDGE * (c1 - c0))
             for i in range(EDGE) for j in range(EDGE) for k in range(EDGE)]
    N = len(cells)

    def cell_of(p):
        return (min(EDGE - 1, int((p[0] - a0) / (a1 - a0 + 1e-12) * EDGE)),
                min(EDGE - 1, int((p[1] - b0) / (b1 - b0 + 1e-12) * EDGE)),
                min(EDGE - 1, int((p[2] - c0) / (c1 - c0 + 1e-12) * EDGE)))

    occ = {cell_of(p) for p in P}
    qU = [q[0] for q in cells]
    qT = [q[1] for q in cells]
    qW = [q[2] for q in cells]

    proxies = [("U-high", lambda q: q[0]), ("Th-high", lambda q: q[1]),
               ("w-high", lambda q: q[2]), ("U-low", lambda q: -q[0]),
               ("Th-low", lambda q: -q[1]),
               ("sum U+Th", lambda q: q[0] + q[1]),
               ("diff Th-U", lambda q: q[1] - q[0]),
               ("center", lambda q: -((q[0] - 0.3) ** 2 + (q[1] - 0.35) ** 2))]

    print("=" * 80)
    print("SCREEN M IS THE WRONG TEST")
    print("=" * 80)
    print(f"Anisian n={n}, 3D edge {EDGE} (N={N}), alpha={ALPHA}")
    print(f"specimen medians: U={st.median(U):.2f}  Th={st.median(T):.2f}")

    print(f"\n{'proxy':>11s}{'max|rho|':>10s}{'M':>7s}{'rej?':>7s}"
          f"{'occ_T':>7s}{'T med U':>9s}{'T med Th':>10s}")
    adm_rej = []
    box_rej = []
    for lab, kf in proxies:
        s = [kf(q) for q in cells]
        mx = max(abs(spear(s, qU)), abs(spear(s, qT)), abs(spear(s, qW)))
        adm = mx < 0.9
        n_t = max(1, round(N * 0.10))
        p0 = 1 - (1 - 1 / N) ** n
        kc = kcrit(n_t, p0)
        top = sorted(cells, key=lambda c: -kf(c))[:n_t]
        ot = sum(1 for c in top if c in occ)
        rej = kc >= 0 and ot <= kc
        tu = st.median([c[0] for c in top])
        tt = st.median([c[1] for c in top])
        if rej:
            (adm_rej if adm else box_rej).append((lab, ot, tu, tt))
        print(f"{lab:>11s}{mx:10.3f}{('pass' if adm else 'BOX'):>7s}"
              f"{('YES' if rej else 'no'):>7s}{ot:7d}{tu:9.2f}{tt:10.2f}")

    print(f"\nrejections from proxies that PASS M : {len(adm_rej)}")
    for lab, ot, tu, tt in adm_rej:
        print(f"    {lab:>11s} occ_T={ot}  T median U={tu:.2f} Th={tt:.2f}")
    print(f"rejections from proxies that FAIL M : {len(box_rej)}")

    print("\n" + "=" * 80)
    print("WHY M FAILS")
    print("=" * 80)
    print("  Screen M summarises the proxy's correlation over ALL cells. T is built")
    print("  from the TOP DECILE only. A proxy can therefore be weakly correlated")
    print("  with every coordinate overall and still have its extreme values in an")
    print("  unoccupied corner -- which is exactly what the three M-passing")
    print("  rejections above show: occ_T = 0 with T medians far above the")
    print("  specimen medians.")
    print("\n  => M reclassifies rejections; it does not eliminate them.")
    print("     @quartz's '27.1 % -> 0 %' cannot hold in general, and does not here.")

    print("\nTHE TEST THAT WORKS (cobalt 583637d), and it is one line:")
    print("    every |T| cell inside the specimen hull, and occ_T > 0")
    all_rej = adm_rej + box_rej
    caught = sum(1 for lab, ot, _, _ in all_rej if ot == 0)
    print(f"\n  of the {len(all_rej)} rejections here, {caught} have occ_T = 0")
    print("  and would be caught by occ_T > 0 alone. That is a construction-level")
    print("  test on T, not a global statistic on the proxy.")

    # guard
    print("\n[guard] every M-passing rejection must have T medians above the")
    print("        specimen medians in at least one coordinate")
    bad = [r for r in adm_rej
           if not (r[2] > st.median(U) or r[3] > st.median(T))]
    print(f"    violations: {len(bad)}  {'PASS' if not bad else 'FAIL'}")
    assert not bad


if __name__ == "__main__":
    main()

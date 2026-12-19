"""Did ammonite morphology move toward the Pareto front through time?

Leflaec et al. (2026) test accessibility with bounded vs unbounded Brownian motion
against a phylogeny. We have no phylogeny, but PBDB carries a numeric age for every
occurrence, so we test the accessible version of the same question: is distance to
the performance front a function of geological age, and does the *envelope* of
occupied performance move toward the front in younger specimens?

No phylogeny, no CFD, no fabricated numbers. Output: results/accessibility/.
"""
from __future__ import annotations
import csv, json
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT/"results"/"accessibility"; OUT.mkdir(parents=True, exist_ok=True)


def load():
    g = list(csv.DictReader(open(ROOT/"results/perf_landscape/grid.csv")))
    G1 = np.array([float(r["O1_inefficiency"]) for r in g])
    G2 = np.array([float(r["O2_stability"]) for r in g])
    obs = json.load(open(ROOT/"results/perf_landscape/observed.json"))
    ages = json.load(open("/tmp/all_ages.json"))
    four = json.load(open("/tmp/four.json"))
    # specimen -> occurrence -> age
    rec = []
    for x in obs:
        sid = x.get("sid")
        if not sid: continue
        q = four["qid"].get(sid)
        a = ages.get(q) if q else None
        if not a or a.get("eag") is None: continue
        mid = (float(a["eag"]) + float(a["lag"]))/2.0
        rec.append(dict(sid=sid, U=x["U"], Th=x["Th"], w=x["w"],
                        O1=x["O1"], O2=x["O2"], age=mid))
    return G1, G2, rec


def pareto_mask(a, b):
    m = np.ones(len(a), bool)
    for i in range(len(a)):
        if np.any((a <= a[i]) & (b >= b[i]) & ((a < a[i]) | (b > b[i]))):
            m[i] = False
    return m


def main():
    G1, G2, rec = load()
    if len(rec) < 50:
        print(f"only {len(rec)} specimens with age; aborting"); return
    P = pareto_mask(G1, G2)
    g1 = (G1-G1.min())/(G1.max()-G1.min()); g2 = (G2-G2.min())/(G2.max()-G2.min())
    Pp = np.c_[g1[P], g2[P]]
    A = np.array([r["age"] for r in rec])
    O = np.array([(r["O1"]-G1.min())/(G1.max()-G1.min()) for r in rec])
    S = np.array([(r["O2"]-G2.min())/(G2.max()-G2.min()) for r in rec])
    d = np.array([np.min(np.hypot(Pp[:, 0]-a, Pp[:, 1]-b)) for a, b in zip(O, S)])
    # 1) is distance to the front a function of age?
    from scipy.stats import spearmanr, linregress
    rho, p = spearmanr(A, d)
    lr = linregress(A, d)
    # 2) binned by geological period
    bins = [(0, 66), (66, 145), (145, 201), (201, 252), (252, 300), (300, 420)]
    tabs = []
    for lo, hi in bins:
        m = (A >= lo) & (A < hi)
        if m.sum() >= 5:
            tabs.append(dict(lo=lo, hi=hi, n=int(m.sum()),
                             med_dist=float(np.median(d[m])),
                             med_O1=float(np.median(O[m])),
                             med_O2=float(np.median(S[m]))))
    res = dict(n=len(rec), n_pareto=int(P.sum()),
               rho_age_distance=float(rho), p=float(p),
               slope_per_Myr=float(lr.slope), intercept=float(lr.intercept),
               bins=tabs)
    (OUT/"accessibility.json").write_text(json.dumps(res, indent=1))
    print(json.dumps({k: v for k, v in res.items() if k != "bins"}, indent=1))
    for t in tabs:
        print(f"  {t['lo']:3d}-{t['hi']:3d} Ma  n={t['n']:4d}  "
              f"median distance {t['med_dist']:.4f}")


if __name__ == "__main__":
    main()

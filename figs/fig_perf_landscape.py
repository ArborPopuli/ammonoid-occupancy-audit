"""The two-objective landscape and where real ammonites sit."""
import sys, json, csv
from pathlib import Path
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
HERE = Path(__file__).resolve().parent; ROOT = HERE.parent
sys.path.insert(0, str(HERE))
from orx_figstyle import COLUMN, PALETTE, panel_labels, save, use_style

g = list(csv.DictReader(open(ROOT/"results/perf_landscape/grid.csv")))
G1 = np.array([float(r["O1_inefficiency"]) for r in g])
G2 = np.array([float(r["O2_stability"]) for r in g])
GU = np.array([float(r["U"]) for r in g]); GT = np.array([float(r["Th"]) for r in g])
o = json.load(open(ROOT/"results/perf_landscape/observed.json"))
O1 = np.array([x["O1"] for x in o]); O2 = np.array([x["O2"] for x in o])

def pm(a, b):
    m = np.ones(len(a), bool)
    for i in range(len(a)):
        if np.any((a <= a[i]) & (b >= b[i]) & ((a < a[i]) | (b > b[i]))):
            m[i] = False
    return m
P = pm(G1, G2)

use_style("sans")
fig, axes = plt.subplots(1, 2, figsize=(6.75, 2.7))

ax = axes[0]
sc = ax.scatter(G1, G2, c=GT, s=9, lw=0, cmap="viridis", alpha=0.75)
ax.scatter(G1[P], G2[P], s=26, facecolors="none", edgecolors=PALETTE["red"],
           lw=0.9, label="Pareto front")
ax.set_xlabel("construction inefficiency  $\\sqrt{A}/\\sqrt[3]{V}$  (lower better)")
ax.set_ylabel("static stability  $|B-M|/\\sqrt[3]{V}$")
ax.legend(frameon=False, fontsize=6)
cb = fig.colorbar(sc, ax=ax, fraction=0.045, pad=0.02)
cb.set_label("$Th$", fontsize=6); cb.ax.tick_params(labelsize=5)

ax = axes[1]
ax.scatter(G1, G2, s=6, lw=0, color="0.82", zorder=0)
ax.scatter(O1[::6], O2[::6], s=3, lw=0, color=PALETTE["blue"], alpha=0.30,
           label=f"observed (n={len(O1)})")
ax.scatter(G1[P], G2[P], s=30, facecolors="none", edgecolors=PALETTE["red"],
           lw=0.9, label="Pareto front")
ax.set_xlabel("construction inefficiency")
ax.set_ylabel("static stability")
ax.legend(frameon=False, fontsize=6, loc="upper left")

for a in axes:
    a.spines[["top", "right"]].set_visible(False)
panel_labels(axes)
fig.tight_layout(pad=0.3)
save(fig, HERE/"fig_perf_landscape")

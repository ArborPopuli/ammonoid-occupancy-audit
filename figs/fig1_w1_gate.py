#!/usr/bin/env python3
"""Figure 1 — why the frozen W1 gate cannot answer its own question.

Two panels, both computed from committed JSON, no synthetic data:
  (a) null O_top as a function of grid resolution: on data with *zero*
      performance signal, the frozen GO/NO-GO verdicts flip across the whole
      decision range. Source: data/g0/w1_null_calibration.json
  (b) minimum detectable shortfall (80% power, alpha=0.05) against the slice
      sizes this project actually has. Source: data/g0/w1_power_analysis.json

Run:
  UV_CACHE_DIR=$PWD/.uv-cache MPLCONFIGDIR=$PWD/.mplcache MPLBACKEND=Agg \
    uv run --isolated --no-project --with matplotlib --with numpy \
    python figs/fig1_w1_gate.py
"""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
import numpy as np

from orx_figstyle import (BASELINE, COLUMN, PALETTE, figure, save,
                          use_style)

ROOT = Path(__file__).resolve().parent.parent
NULL_JSON = ROOT / "data/g0/w1_null_calibration.json"
POWER_JSON = ROOT / "data/g0/w1_power_analysis.json"

use_style()

null = json.loads(NULL_JSON.read_text())
power = json.loads(POWER_JSON.read_text())

# ---------------------------------------------------------------- panel (a)
grid = null["resolution_grid"]
edges = [g["edge"] for g in grid]
mean = np.array([g["null"] for g in grid], float)
lo = np.array([g["lo"] for g in grid], float)
hi = np.array([g["hi"] for g in grid], float)
go_max = null["gate"]["go_max"]
nogo_min = null["gate"]["nogo_min"]

fig, (ax_a, ax_b) = __import__("orx_figstyle").figure_grid(
    nrows=2, ncols=1, width=COLUMN, ratio=1.55)

ax_a.axhspan(nogo_min, 1.02, color=PALETTE["red"], alpha=0.07, lw=0, zorder=0)
ax_a.axhspan(0.0, go_max, color=PALETTE["blue"], alpha=0.07, lw=0, zorder=0)
ax_a.axhline(go_max, color=BASELINE, lw=0.8, ls="--", zorder=1)
ax_a.axhline(nogo_min, color=BASELINE, lw=0.8, ls="--", zorder=1)

ax_a.fill_between(edges, lo, hi, color=PALETTE["black"], alpha=0.13,
                  linewidth=0, zorder=2)
ax_a.plot(edges, mean, color=PALETTE["black"], lw=1.4, marker="o", ms=3.2,
          zorder=3, label="null $O_{top}$ (no signal)")

ax_a.set_xticks(edges)
ax_a.set_xlabel(r"grid resolution (cells per simplex edge)")
ax_a.set_ylabel(r"occupied fraction of $T$ under the null")
ax_a.set_ylim(0.0, 1.02)
ax_a.set_xlim(min(edges) - 0.4, max(edges) + 0.4)

ax_a.text(min(edges) - 0.1, nogo_min + 0.02, "NO-GO", fontsize=6.5,
          color=PALETTE["red"], va="bottom", ha="left")
ax_a.text(min(edges) - 0.1, go_max - 0.03, "GO", fontsize=6.5,
          color=PALETTE["blue"], va="top", ha="left")
ax_a.text(0.98, 0.955,
          "same zero-signal data,\nall six resolutions",
          transform=ax_a.transAxes, fontsize=6.2, ha="right", va="top",
          color=BASELINE)

# ---------------------------------------------------------------- panel (b)
mde = power["mde"]
names = [m["slice"] for m in mde]
ns = np.array([m["n"] for m in mde], float)
eff = 1.0 - np.array([m["mde"] for m in mde], float)  # shortfall fraction

order = np.argsort(ns)
ns, eff = ns[order], eff[order]
labels = [names[i] for i in order]

# Horizontal bars: six slices named in one clustered n-range would overprint as
# point labels, and the message is ordinal ("all of them need >70%"), not a trend.
short = []
for lab in labels:
    t = lab.split("(")[0].strip()
    t = t.replace("InDoRES bare-label ", "InDoRES bare ")
    t = t.replace("Westermann ", "")
    t = t.replace("Neige P2 pooled", "Neige pooled")
    short.append(t)

y = np.arange(len(ns))[::-1]
ax_b.barh(y, eff * 100.0, height=0.62, color=PALETTE["blue"], alpha=0.85,
          linewidth=0, zorder=2)
ax_b.axvline(50, color=PALETTE["red"], lw=0.9, ls=":", zorder=3)
ax_b.text(51, y.max() + 0.55, "50% shortfall", fontsize=6.0,
          color=PALETTE["red"], va="bottom")
# Labels go *outside* the bar: MDE runs 5-93%, so inside-label placement
# collides at the short end.
for yi, xi, ni in zip(y, eff * 100.0, ns.astype(int)):
    ax_b.text(xi + 1.5, yi, f"{xi:.0f}%", fontsize=6.0, color=PALETTE["black"],
              va="center", ha="left", zorder=4)
    ax_b.text(99, yi, f"n={ni}", fontsize=5.8, color=BASELINE,
              va="center", ha="right", zorder=4)
ax_b.set_yticks(y)
ax_b.set_yticklabels(short, fontsize=6.2)
ax_b.set_xlim(0, 100)
ax_b.set_ylim(-0.65, y.max() + 0.9)
ax_b.set_xlabel("minimum detectable shortfall (%)\n(80% power, $\\alpha$=0.05)")
ax_b.tick_params(axis="y", length=0)

save(fig, str(ROOT / "figs" / "fig1_w1_gate"))
print("wrote figs/fig1_w1_gate.pdf / .svg")

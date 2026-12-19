"""Figure for the preprint: F2 safety factor vs t/D, two failure modes."""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))
from orx_figstyle import COLUMN, PALETTE, panel_labels, save, use_style  # noqa: E402

df = pd.read_csv(ROOT / "results/f2_mira/F2_table.csv")
# one pressure slice only: p=2 MPa, one row per t/D
d = df[df["p_MPa"] == 2.0].sort_values("t_over_D")
x = d["t_over_D"].values

use_style("sans")
fig, axes = plt.subplots(1, 2, figsize=(6.75, 2.6))

ax = axes[0]
ax.plot(x, d["SF_proxy_130"].values, "o-", color=PALETTE["orange"], lw=1.2, ms=3.5,
        label=r"stress  SF $=\sigma_{\rm fail}/\sigma_{\rm hoop}$")
ax.plot(x, d["SF_buck_wt_L5"].values, "s--", color=PALETTE["green"], lw=1.2, ms=3.5,
        label="buckling, septa as 5 mm rings")
ax.plot(x, d["SF_buck_longcyl"].values, "^:", color=PALETTE["red"], lw=1.2, ms=3.5,
        label="buckling, no septa")
ax.axhline(1.0, color="0.35", lw=0.8, ls="-")
ax.axvspan(0.004, 0.015, color="0.85", alpha=0.6, lw=0,
           label=r"ammonite $t/D$ bound")
ax.set_xscale("log")
ax.set_yscale("log")
ax.set_xlabel(r"shell-wall thickness ratio $t/D$")
ax.set_ylabel(r"safety factor, 2 MPa")
ax.legend(frameon=False, fontsize=5.6, loc="upper left")
ax.set_ylim(1e-3, 1e3)
ax.xaxis.set_minor_formatter(plt.NullFormatter())

ax = axes[1]
ax.plot(x, d["sigma_hoop_MPa"].values, "o-", color=PALETTE["blue"], lw=1.2, ms=3.5)
ax.axvspan(0.004, 0.015, color="0.85", alpha=0.6, lw=0)
ax.set_xscale("log")
ax.set_yscale("log")
ax.set_xlabel(r"shell-wall thickness ratio $t/D$")
ax.set_ylabel(r"$\sigma_{\rm hoop}$ (MPa), 2 MPa load")
for t in [0.005, 0.015, 0.027]:
    ax.axvline(t, color="0.6", lw=0.6, ls=":")
ax.xaxis.set_minor_formatter(plt.NullFormatter())

for a in axes:
    a.spines[["top", "right"]].set_visible(False)
panel_labels(axes)
fig.tight_layout(pad=0.3)
save(fig, HERE / "fig_preprint_f2")

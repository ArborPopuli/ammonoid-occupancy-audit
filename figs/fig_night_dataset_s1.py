"""Figure: ornament coarseness across Westermann space (Dataset S1, 186 rows)."""
import sys
from pathlib import Path
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from orx_figstyle import figure, save, use_style, panel_labels  # noqa: E402

ROOT = HERE.parent
df = pd.read_csv(ROOT / "results/night_dataset_s1/dataset_s1_clean.csv")
df = df.rename(columns={"Ave Spacing \n(degrees)": "Spacing",
                        "Coarseness Index": "CI", "Ave AMP/Wh": "AMP"})
smooth = df.CI <= 1e-6


def main():
    use_style("sans")
    fig, axes = figure(6.75, ratio=0.34, ncols=3)

    ax = axes[0]
    ax.scatter(df.loc[~smooth, "U%"], df.loc[~smooth, "W%"],
               c=np.log10(df.loc[~smooth, "CI"]), s=11, lw=0,
               cmap="viridis", vmin=-4, vmax=-1.6,
               label="ornamented (n=156)")
    ax.scatter(df.loc[smooth, "U%"], df.loc[smooth, "W%"], s=13, lw=0.6,
               facecolors="none", edgecolors="#C0392B",
               label="smooth, CI = 0 (n=30)")
    ax.set_xlabel("umbilical exposure  $U$")
    ax.set_ylabel("whorl expansion  $W$")
    ax.legend(frameon=False, fontsize=5.8, loc="upper right")

    ax = axes[1]
    q = pd.qcut(df["W%"], 4, labels=["Q1", "Q2", "Q3", "Q4"])
    fr = [100 * (df.loc[q == k, "CI"] <= 1e-6).mean() for k in ["Q1", "Q2", "Q3", "Q4"]]
    ax.bar(range(4), fr, color="#3B6EA5", width=0.62)
    ax.set_xticks(range(4))
    ax.set_xticklabels(["Q1\nlow $W$", "Q2", "Q3", "Q4\nhigh $W$"], fontsize=6.2)
    ax.set_ylabel("% smooth conchs")
    ax.set_ylim(0, 52)
    for i, v in enumerate(fr):
        ax.text(i, v + 1.5, f"{v:.0f}%", ha="center", fontsize=6.4)

    ax = axes[2]
    bins = np.linspace(-4.1, -1.4, 15)
    ax.hist(np.log10(df.loc[(df.Period == "Jurassic") & ~smooth, "CI"]), bins=bins,
            color="#DD8452", alpha=0.9, label="Jurassic  n=99")
    ax.hist(np.log10(df.loc[(df.Period == "Cretaceous") & ~smooth, "CI"]), bins=bins,
            color="#55A868", alpha=0.75, label="Cretaceous  n=85")
    ax.set_xlabel("log$_{10}$ coarseness index")
    ax.set_ylabel("species")
    ax.legend(frameon=False, fontsize=5.8)

    for a in axes:
        a.spines[["top", "right"]].set_visible(False)
    panel_labels(axes)
    fig.tight_layout(pad=0.3)
    save(fig, HERE / "fig_night_dataset_s1")


if __name__ == "__main__":
    main()

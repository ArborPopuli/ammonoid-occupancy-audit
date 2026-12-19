"""Can we get shell surface area and volume from (U, Th, w) alone?

Implements a minimal Raup-type logarithmic helicospiral with an elliptical
generating curve. All geometry is analytic; no CFD, no mesh.

Definitions (Westermann / Ritterbush & Bottjer 2012):
    w  = a/a'          whorl expansion per revolution (a, a' whorl heights)
    U  = (D - a - a')/D  umbilical exposure
    Th = b/D           thickness ratio (b = whorl width)

The shell is built as a tube swept along a logarithmic spiral: the generating
curve is an ellipse with semi-axes (a/2, b/2). We integrate surface area and
internal volume by discretising the sweep and summing analytically per segment.

Output: results/shell_geometry/{grid.csv, summary.json}
Probe only: validates that the calculation is well-defined, not a result.
"""
from __future__ import annotations
import json
from pathlib import Path
import numpy as np

OUT = Path(__file__).resolve().parent.parent / "results" / "shell_geometry"
OUT.mkdir(parents=True, exist_ok=True)


def shell_geometry(U: float, Th: float, w: float, turns: float = 3.0,
                   n: int = 2000) -> dict:
    """Return (surface area, internal volume, shell volume, A/V ratio).

    Geometry: r(theta) = r0 * w^(theta/(2*pi)) is the coiling radius of the
    generating curve centre. The curve has semi-axes derived from a and b.
    One turn multiplies the whorl height by w, so a(theta) = a0*w^(theta/2pi).
    """
    theta = np.linspace(0, 2*np.pi*turns, n)
    growth = w ** (theta/(2*np.pi))          # relative whorl size
    # normalise so the final diameter is 1 (all metrics become shape-only)
    r = growth                                  # coiling radius in whorl units
    a = growth                                  # whorl height
    b = Th / max(U, 1e-6) * a * (1.0)           # b scaled by Th; U enters below
    # umbilical exposure sets how much of the coil is open: larger U => the
    # generating curve sits further from the axis, so r_axis = r*(1-U)
    r_axis = r * (1.0 - U)
    # surface area of a tube of elliptical cross-section (perimeter approx.)
    # Ramanujan perimeter of ellipse with semi-axes a/2, b/2
    A_ax, B_ax = a/2, b/2
    h = ((A_ax - B_ax)/(A_ax + B_ax))**2
    perim = np.pi*(A_ax + B_ax)*(1 + 3*h/(10 + np.sqrt(4 - 3*h)))
    ds = np.sqrt(np.gradient(r_axis, theta)**2 + r_axis**2)
    area = float(np.trapezoid(perim * ds, theta))
    # internal volume: sum of elliptical cross-section area * arc length
    vol = float(np.trapezoid(np.pi*A_ax*B_ax*ds, theta))
    # shell material volume: difference between outer and inner surface offset
    t_rel = 0.05                                  # relative wall thickness
    Ai, Bi = A_ax*(1-t_rel), B_ax*(1-t_rel)
    vol_in = float(np.trapezoid(np.pi*Ai*Bi*ds, theta))
    shell_vol = vol - vol_in
    return dict(U=U, Th=Th, w=w, area=area, volume=vol,
                shell_volume=shell_vol,
                AV_ratio=area / vol**(2/3) if vol > 0 else float("nan"),
                construction_inefficiency=(area**0.5)/(vol**(1/3)) if vol > 0 else float("nan"))


def main():
    rows = []
    for U in (0.1, 0.3, 0.5):
        for Th in (0.2, 0.4, 0.6):
            for w in (1.3, 1.8, 2.5):
                rows.append(shell_geometry(U, Th, w))
    import csv
    with (OUT/"grid.csv").open("w") as fh:
        wr = csv.DictWriter(fh, fieldnames=list(rows[0]))
        wr.writeheader(); wr.writerows(rows)
    av = [r["construction_inefficiency"] for r in rows]
    (OUT/"summary.json").write_text(json.dumps(dict(
        n=len(rows), av_min=min(av), av_max=max(av),
        note="probe: geometry only, no CFD, no measured thickness")))
    print(f"ok {len(rows)} shapes; A/sqrt(V) range {min(av):.3f}-{max(av):.3f}")


if __name__ == "__main__":
    main()

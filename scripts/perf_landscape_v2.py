"""Two-objective landscape, corrected geometry (v2).

Corrected after Mira's independent review (2026-12-19). Three of my mappings
were wrong, and whorl overlap was not handled:

  (a) U enters as U = u/D with D = u + a + a'  =>  r/a = (1+U)/(2(1-U)).
      My earlier r_axis = r(1-U) implied U_real = (1-2U)/(3-2U) -- the axis was
      inverted (set 0.1 -> real 0.286; set 0.5 -> real 0.000).
  (b) Th = b/D  =>  b/a = Th(1+1/w)/(1-U).  My earlier b = Th/U*a was wrong.
  (c) w is a/a' at 180 deg (Whalen 2020); a full turn multiplies by w^2.
      So r(theta) = r0 * w^(2*theta/(2*pi)) = r0 * w^(theta/pi).
  (d) whorl overlap: the next whorl hides part of the previous one when U < 1/w^2.
      Visible area and union volume must drop the hidden fraction.

Both objectives are geometric; no CFD, no unrecovered coefficients.
"""
from __future__ import annotations
import csv, json
from pathlib import Path
import numpy as np

OUT = Path(__file__).resolve().parent.parent / "results" / "perf_landscape_v2"
OUT.mkdir(parents=True, exist_ok=True)
RHO_SHELL, RHO_SOFT = 2.70, 1.065


def geom(U, Th, w, turns=3.0, n=1600):
    """Correct spiral: a full turn multiplies the whorl by w**2."""
    k = np.log(w) / np.pi                      # growth per radian (180deg -> x w)
    th = np.linspace(0.0, 2*np.pi*turns, n)
    g = np.exp(k*th)
    r = g * (1.0+U)/(2.0*(1.0-U))              # r/a from U = u/D
    a = g
    b = g * Th*(1.0+1.0/w)/(1.0-U)             # b/a from Th = b/D
    A, B = a/2.0, b/2.0
    h = ((A-B)/(A+B))**2
    perim = np.pi*(A+B)*(1.0 + 3*h/(10+np.sqrt(4-3*h)))
    ds = np.sqrt(np.gradient(r, th)**2 + r**2)
    # whorl overlap: fraction of the current whorl hidden by the next one
    hidden = np.clip((1.0/w**2 - U)/((1.0/w**2) + 1e-12), 0.0, 1.0)
    area = float(np.trapezoid(perim*ds*(1.0-hidden), th))
    sec = np.pi*A*B
    V = float(np.trapezoid(sec*r*(1.0-hidden), th))     # union volume
    sec_i = np.pi*(A*0.95)*(B*0.95)
    V_shell = V - float(np.trapezoid(sec_i*r*(1.0-hidden), th))
    r_c = float(np.trapezoid(r*sec*r*(1-hidden), th) /
                np.trapezoid(sec*r*(1-hidden), th))
    i0 = int(0.85*n); sl = slice(i0, n)
    r_body = float(np.trapezoid(r[sl]*sec[sl]*r[sl]*(1-hidden), th[sl]) /
                   np.trapezoid(sec[sl]*r[sl]*(1-hidden), th[sl]))
    return dict(area=area, V=V, V_shell=V_shell, r_c=r_c, r_body=r_body,
                hidden=hidden)


def objectives(U, Th, w):
    if U <= 0.01 or U >= 0.95 or w <= 1.0:
        return None
    g = geom(U, Th, w)
    if g["V"] <= 0 or g["V_shell"] <= 0:
        return None
    O1 = np.sqrt(g["area"]) / np.cbrt(g["V"])
    m_shell = g["V_shell"]*RHO_SHELL
    m_soft = 0.15*g["V"]*RHO_SOFT
    m_tot = m_shell + m_soft
    r_M = (m_shell*g["r_c"] + m_soft*g["r_body"]) / m_tot
    O2 = abs(g["r_c"] - r_M) / np.cbrt(g["V"])
    return dict(U=U, Th=Th, w=w, O1_inefficiency=O1, O2_stability=O2,
                hidden_frac=float(g["hidden"]), V=g["V"])


def pareto_mask(a, b):
    m = np.ones(len(a), bool)
    for i in range(len(a)):
        if np.any((a <= a[i]) & (b >= b[i]) & ((a < a[i]) | (b > b[i]))):
            m[i] = False
    return m


def main():
    rows = []
    for U in np.linspace(0.05, 0.60, 12):
        for Th in np.linspace(0.15, 0.70, 12):
            for w in np.linspace(1.05, 1.77, 13):     # WM domain is w in [1,1.77]
                r = objectives(float(U), float(Th), float(w))
                if r: rows.append(r)
    with (OUT/"grid.csv").open("w", newline="") as fh:
        wr = csv.DictWriter(fh, fieldnames=list(rows[0]))
        wr.writeheader(); wr.writerows(rows)
    G1 = np.array([r["O1_inefficiency"] for r in rows])
    G2 = np.array([r["O2_stability"] for r in rows])
    P = pareto_mask(G1, G2)
    (OUT/"summary.json").write_text(json.dumps(dict(
        n=len(rows), n_pareto=int(P.sum()),
        O1_min=float(G1.min()), O1_max=float(G1.max()),
        O2_min=float(G2.min()), O2_max=float(G2.max())), indent=1))
    print(f"grid {len(rows)}; Pareto {P.sum()}")
    print(f"O1 {G1.min():.3f}-{G1.max():.3f}  O2 {G2.min():.5f}-{G2.max():.5f}")


if __name__ == "__main__":
    main()

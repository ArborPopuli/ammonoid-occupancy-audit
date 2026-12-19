"""2D lattice-Boltzmann flow past a body; drag by momentum exchange.

Pure numpy, no solver install. Stable parameter band was found empirically
(tau 0.7-1.0, body force 1e-6..1e-5); outside it the scheme diverges.

Validation: drag on a circular cross-section must DECREASE as tau (viscosity)
increases at fixed body force, and must scale with frontal area.
Then applied to elliptical cross-sections, which is the `Th` axis of the shell.

Output: results/cfd2d/cfd_results.json
"""
from __future__ import annotations
import json, time
from pathlib import Path
import numpy as np

OUT = Path(__file__).resolve().parent.parent/"results"/"cfd2d"
OUT.mkdir(parents=True, exist_ok=True)
W = np.array([4/9]+[1/9]*4+[1/36]*4)
CX = np.array([0, 1, 0, -1, 0, 1, -1, -1, 1])
CY = np.array([0, 0, 1, 0, -1, 1, 1, -1, -1])
OPP = np.array([0, 3, 4, 1, 2, 7, 8, 5, 6])


def run(mask, tau=0.8, F=1e-5, steps=6000, record_from=4000):
    nx, ny = mask.shape
    f = np.ones((9, nx, ny))*W[:, None, None]
    fx_sum = 0.0; ux_sum = 0.0; n = 0
    for t in range(steps):
        for i in range(9):
            f[i] = np.roll(np.roll(f[i], CX[i], 0), CY[i], 1)
        # momentum exchange: fluid nodes whose downstream neighbour is solid
        fx = 0.0
        for i in range(1, 9):
            nbr = np.roll(np.roll(mask, -CX[i], 0), -CY[i], 1)
            cross = ~mask & nbr
            if cross.any():
                fx += float((f[i][cross] + f[OPP[i]][cross]).sum()*CX[i])
        for i in range(9):
            f[i][mask] = f[OPP[i]][mask]
        rho = f.sum(0)
        ux = (f*CX[:, None, None]).sum(0)/rho
        uy = (f*CY[:, None, None]).sum(0)/rho
        u2 = ux*ux + uy*uy
        feq = np.empty_like(f)
        for i in range(9):
            cu = CX[i]*ux + CY[i]*uy
            feq[i] = W[i]*rho*(1 + 3*cu + 4.5*cu*cu - 1.5*u2)
        f = f - (f-feq)/tau
        f[1] += F; f[3] -= F
        if not np.isfinite(f).all():
            return None
        if t >= record_from:
            fx_sum += fx; ux_sum += float(ux[~mask].mean()); n += 1
    u = ux_sum/max(n, 1)
    nu = (tau-0.5)/3.0
    return dict(mean_ux=u, drag=fx_sum/max(n, 1),
                Re=u*14.0/nu, tau=tau, F=F)


def ellipse(nx, ny, cx0, cy0, ax, ay):
    X, Y = np.meshgrid(np.arange(nx), np.arange(ny), indexing="ij")
    return ((X-cx0)/ax)**2 + ((Y-cy0)/ay)**2 <= 1.0


def main():
    res = {}
    # validation 1: circle, drag must fall as viscosity rises
    for tau in (0.7, 0.8, 0.9, 1.0):
        r = run(ellipse(96, 72, 30, 36, 7, 7), tau=tau)
        if r:
            res[f"circle_tau_{tau}"] = r
            print(f"circle tau={tau}: ux={r['mean_ux']:.4f} drag={r['drag']:.4e} Re={r['Re']:.1f}")
    # sweep 2: aspect ratio (the Th axis), fixed tau
    for acc in (0.4, 0.6, 0.8, 1.0, 1.3, 1.7, 2.2):
        m = ellipse(112, 80, 34, 40, 7, 7*acc)
        r = run(m, tau=0.8)
        if r:
            res[f"ellipse_{acc}"] = dict(r, aspect=acc, area=int(m.sum()))
            print(f"aspect {acc}: drag={r['drag']:.4e} area={int(m.sum())} Re={r['Re']:.1f}")
    (OUT/"cfd_results.json").write_text(json.dumps(res, indent=1))
    print("wrote", OUT/"cfd_results.json")


if __name__ == "__main__":
    t0 = time.time(); main(); print(f"total {time.time()-t0:.1f}s")

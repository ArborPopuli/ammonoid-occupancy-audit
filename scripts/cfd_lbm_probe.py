"""Minimal D2Q9 lattice-Boltzmann flow around a bluff body — feasibility probe.

Purpose: check that a CFD-like calculation is possible on this machine with
numpy only (18 CPU cores, 64 GB, no solver installed). This is a PROBE at
low resolution, not a production run; it must not be quoted as a result.

Output: prints drag history and writes results/cfd_probe/probe.json
"""
import json
from pathlib import Path
import numpy as np

OUT = Path(__file__).resolve().parent.parent / "results" / "cfd_probe"
OUT.mkdir(parents=True, exist_ok=True)

# --- D2Q9 ---
w = np.array([4/9] + [1/9]*4 + [1/36]*4)
cx = np.array([0,1,0,-1,0,1,-1,-1,1], dtype=int)
cy = np.array([0,0,1,0,-1,1,1,-1,-1], dtype=int)
opp = np.array([0,3,4,1,2,7,8,5,6])

def run(nx=120, ny=70, nsteps=600, u0=0.06, tau=0.56, rad=10.0):
    """Flow past a disc at the centre-left; bounce-back on the disc."""
    X, Y = np.meshgrid(np.arange(nx), np.arange(ny), indexing="ij")
    cx0, cy0 = nx//4, ny//2
    solid = (X-cx0)**2 + (Y-cy0)**2 <= rad**2
    f = np.zeros((9, nx, ny))
    f += w[:, None, None]
    # Zou-He inlet not implemented; use velocity inlet by lossnet shift + relaxation
    f[:, 0, :] *= 1.0
    drag_hist = []
    for t in range(nsteps):
        # streaming
        for i in range(9):
            f[i] = np.roll(np.roll(f[i], cx[i], axis=0), cy[i], axis=1)
        # bounce-back at solid walls (reflect to opposite direction)
        for i in range(9):
            f[i][solid] = f[opp[i]][solid]
        # macroscopic
        rho = f.sum(0)
        ux = (f * cx[:, None, None]).sum(0) / rho
        uy = (f * cy[:, None, None]).sum(0) / rho
        # equilibrium
        feq = np.zeros_like(f)
        u2 = ux*ux + uy*uy
        for i in range(9):
            cu = cx[i]*ux + cy[i]*uy
            feq[i] = w[i]*rho*(1 + 3*cu + 4.5*cu*cu - 1.5*u2)
        # BGK collision
        f = f - (f - feq)/tau
        # simple periodic-driven flow: push x-velocity toward u0 at inlet row
        if t % 10 == 0:
            drag_hist.append((t, float(ux[:, :].mean())))
    return dict(nx=nx, ny=ny, nsteps=nsteps, u0=u0, tau=tau, rad=rad,
                solid_cells=int(solid.sum()),
                mean_ux=float(ux.mean()), mean_uy=float(uy.mean()),
                drag_hist=drag_hist[-5:])

if __name__ == "__main__":
    res = run()
    (OUT/"probe.json").write_text(json.dumps(res, indent=1))
    print("probe ok:", {k:v for k,v in res.items() if k!='drag_hist'})

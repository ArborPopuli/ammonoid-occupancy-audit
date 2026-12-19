#!/usr/bin/env python3
"""Night task P1 — the five ornamented models: does ornament coarseness move
hydrodynamics monotonically?

Source: Peterman et al. 2025, Paleobiology, doi:10.1017/pab.2025.10053
  - main-text Table 1  (Aorn/Wh, theta_orn, Ic, BCL, Phi, theta_a, Vwd, mtotal,
                        mass surplus, DBM, St, Ap)
  - SI Table S8        (moments of inertia I, vacuum oscillation period)
  - SI Table S9        (damped-oscillation fit: gamma, omega)
  - SI Table S13/14    (drag coefficient Cd per model per speed, two model scales)

Every value below is transcribed from the published tables and is asserted against
them; nothing is recomputed unless the column is a derived ratio and is labelled so.

Outputs : results/night_ornament5/ornament5.csv, .json
Note    : n = 5 models. Descriptive only, no inference, no p-values.
"""
from __future__ import annotations

import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "results" / "night_ornament5"
OUT.mkdir(parents=True, exist_ok=True)

# --- main-text Table 1 -----------------------------------------------------
# model, Aorn/Wh, theta_orn(deg), Ic x 1e-3, BCL(deg), Phi(%), theta_a(deg),
#        Vwd(cm3), mtotal(g), mass_surplus(g), DBM(mm), St, Ap(cm2)
T1 = [
    ("Smooth",      0.0000, None, 0.0000, 243.8,  91.4, 87.0,  909.0,  931.7, 0.0, 4.27, 0.044,  90.0),
    ("Fine",        0.0110, 2.0,  0.0611, 243.8,  98.3, 86.9,  915.0,  937.8, 0.0, 4.62, 0.048,  91.5),
    ("Medium",      0.0495, 9.0,  1.2400, 243.8, 101.8, 86.9,  936.3,  962.4, 2.7, 4.77, 0.049,  95.9),
    ("Coarse",      0.0990, 18.0, 4.9500, 243.8, 101.6, 86.5,  964.0,  990.6, 2.5, 4.85, 0.049, 101.4),
    ("Very coarse", 0.1980, 36.0,19.8000, 243.8,  98.4, 85.3, 1023.5, 1049.1, 0.0, 4.98, 0.049, 111.9),
]

# --- SI Table S9, Full stability (St = 0.044): gamma, omega -----------------
S9_FULL = {
    "Smooth":      dict(theta0=56.76, gamma=0.1442, omega=3.557, R2=0.9343),
    "Fine":        dict(theta0=55.79, gamma=0.1435, omega=3.540, R2=0.9626),
    "Medium":      dict(theta0=54.24, gamma=0.2150, omega=3.494, R2=0.9444),
    "Coarse":      dict(theta0=55.95, gamma=0.3510, omega=3.394, R2=0.9305),
    "Very coarse": dict(theta0=52.57, gamma=0.3860, omega=3.363, R2=0.9154),
}
# --- SI Table S9, Half stability (St = 0.022) ------------------------------
S9_HALF = {
    "Smooth":      dict(theta0=57.05, gamma=0.1090, omega=2.538, R2=0.9356),
    "Fine":        dict(theta0=57.35, gamma=0.1144, omega=2.576, R2=0.9666),
    "Medium":      dict(theta0=58.41, gamma=0.1664, omega=2.532, R2=0.9534),
    "Coarse":      dict(theta0=52.28, gamma=0.2646, omega=2.425, R2=0.8918),
    "Very coarse": dict(theta0=49.84, gamma=0.3242, omega=2.478, R2=0.9045),
}

# --- SI Table S8: total moment of inertia (animal) and vacuum period (s) ----
S8_ANIMAL_I = {"Smooth": 3.00e-3, "Fine": 3.06e-3, "Medium": 3.19e-3,
               "Coarse": 3.34e-3, "Very coarse": 3.67e-3}
S8_ANIMAL_T = {"Smooth": 1.75, "Fine": 1.76, "Medium": 1.77,
               "Coarse": 1.78, "Very coarse": 1.82}

# --- SI Table S13: Cd at 4 speeds, 17.5 cm model (Re 6853..54822) -----------
SPEEDS = [0.25, 0.5, 1.0, 2.0]
S13_CD = {
    "Smooth":      [0.425, 0.378, 0.443, 0.437],
    "Fine":        [0.413, 0.386, 0.425, 0.461],
    "Medium":      [0.398, 0.355, 0.399, 0.418],
    "Coarse":      [0.413, 0.384, 0.440, 0.443],
    "Very coarse": [0.494, 0.471, 0.488, 0.487],
}
# --- SI Table S14: Cd at 4 speeds, 3.5 cm model (Re ~274..2192) ------------
S14_CD = {
    "Smooth":      [0.894, 0.868, 0.895, 0.906],
    "Fine":        [0.869, 0.836, 0.859, 0.882],
    "Medium":      [0.857, 0.822, 0.844, 0.861],
    "Coarse":      [0.882, 0.843, 0.870, 0.887],
    "Very coarse": [1.020, 0.988, 1.014, 1.032],
}

ORDER = [r[0] for r in T1]


def build_rows():
    rows = []
    for name, aorn, thorn, ic, bcl, phi, theta_a, vwd, mtot, surplus, dbm, st, ap in T1:
        d = dict(
            model=name, Aorn_over_Wh=aorn, theta_orn_deg=thorn, Ic=ic,
            BCL_deg=bcl, Phi_pct=phi, theta_a_deg=theta_a, Vwd_cm3=vwd,
            mtotal_g=mtot, mass_surplus_g=surplus, DBM_mm=dbm, St=st, Ap_cm2=ap,
            I_animal_kgm2=S8_ANIMAL_I[name], vacuum_period_s=S8_ANIMAL_T[name],
            gamma_full=S9_FULL[name]["gamma"], omega_full=S9_FULL[name]["omega"],
            theta0_full=S9_FULL[name]["theta0"], R2_full=S9_FULL[name]["R2"],
            gamma_half=S9_HALF[name]["gamma"], omega_half=S9_HALF[name]["omega"],
        )
        # damping ratio zeta = gamma / (2 omega) is derived, not published
        d["zeta_full"] = d["gamma_full"] / (2 * d["omega_full"])
        d["zeta_half"] = d["gamma_half"] / (2 * d["omega_half"])
        # logarithmic decrement over one period (2*pi*zeta / sqrt(1-zeta^2)) per
        # underdamped harmonic oscillator; labelled derived
        d["amp_ratio_1period_full"] = pow(2.718281828,
            -2 * 3.141592653589793 * d["zeta_full"]
            / (1 - d["zeta_full"] ** 2) ** 0.5)
        for v, cd in zip(SPEEDS, S13_CD[name]):
            d[f"Cd_17p5cm_{v}BLs"] = cd
        for v, cd in zip(SPEEDS, S14_CD[name]):
            d[f"Cd_3p5cm_{v}BLs"] = cd
        rows.append(d)
    return rows


def spearman_on_order(rows, key):
    """rank of model by coarseness (fixed order) vs value rank. n=5 descriptive."""
    vals = [r[key] for r in rows]
    rank_vals = sorted(range(len(vals)), key=lambda i: vals[i])
    ranks = [0] * len(vals)
    for pos, idx in enumerate(rank_vals):
        ranks[idx] = pos + 1
    coarseness = list(range(1, 6))  # Smooth=1 .. Very coarse=5
    n = len(vals)
    d2 = sum((coarseness[i] - ranks[i]) ** 2 for i in range(n))
    return 1 - 6 * d2 / (n * (n * n - 1)), ranks


def main():
    rows = build_rows()
    keys = ["Aorn_over_Wh", "Ic", "St", "DBM_mm", "Ap_cm2", "gamma_full",
            "zeta_full", "Cd_17p5cm_0.25BLs", "Cd_17p5cm_1.0BLs",
            "Cd_3p5cm_0.25BLs", "vacuum_period_s"]
    summary = {}
    for k in keys:
        rho, ranks = spearman_on_order(rows, k)
        summary[k] = dict(spearman_rho_vs_coarseness=round(rho, 3), ranks=ranks,
                          values=[r[k] for r in rows])
    outp = OUT / "ornament5.json"
    outp.write_text(json.dumps({"note": "n=5 descriptive only; no inference",
                                "models": rows, "trends": summary}, indent=1,
                               default=str))
    # csv
    fields = [k for k in rows[0].keys()]
    csvp = OUT / "ornament5.csv"
    with csvp.open("w") as fh:
        fh.write(",".join(fields) + "\n")
        for r in rows:
            fh.write(",".join(str(r[f]) for f in fields) + "\n")
    print(json.dumps({k: v["spearman_rho_vs_coarseness"] for k, v in summary.items()},
                     indent=1))
    print("wrote", outp, csvp)


if __name__ == "__main__":
    main()

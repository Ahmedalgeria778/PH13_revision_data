# -*- coding: utf-8 -*-
"""
03_LBM_validation/curved_boundary/run_rotating_disk_diffusive.py

A5 (plan de revision PoF) : reprise de la Table S6 (disque tournant, solution
exacte u = U_lid (y, -x)) en **echelle diffusive** au lieu de U_lid fixe.

Au lieu de garder U_lid = 0.05 a toutes les resolutions (ce qui fait varier
nu_lbm = U_lid (N-1)/Re et tau, et laisse le plancher de compressibilite
dominer), on impose

        U_lid(N) = 0.05 * 32 / N

de sorte que nu_lbm = U_lid (N-1)/Re et tau = 3 nu_lbm + 0.5 restent
quasi-constants, et l'erreur de Mach ~ U_lid decroit comme 1/N.

Si la norme L2 decroit alors comme O(h) (ordre ~1), le "plancher" precedent
etait un effet de Mach. Sinon, la correction de paroi mobile courbe est en
defaut.

Sorties : 06_physics/results_lowmach/
"""
from __future__ import annotations

import csv
import json
import os
import sys
import time
from pathlib import Path

import numpy as np

_HERE = Path(__file__).resolve().parent
_ROOT = _HERE.parents[1]
for _p in (_ROOT / "01_geometry", _ROOT / "02_LBM", _HERE):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

from superellipse import Superellipse  # noqa: E402
from solver_curved import CurvedLBM  # noqa: E402

OUT_DIR = _ROOT / "06_physics" / "results_lowmach"
NS = (32, 48, 64, 96)
RE = 100.0
U_REF32 = 0.05
MAX_ITER = 600_000
TOL = 1e-10


def run_one(N: int, Re: float, U_lid: float) -> dict:
    geom = Superellipse(n=2.0)
    sol = CurvedLBM(geom, Re=Re, N=N, U_lid=U_lid, max_iter=MAX_ITER, tol=TOL,
                    lid_mode="all", L_char=N - 1)
    sol.run(verbose=False, use_fast=True)
    fluid = sol.la.fluid.astype(bool)
    X, Y = sol.la.grid.X, sol.la.grid.Y
    ux_e = Y
    uy_e = -X
    # sol.ux, sol.uy sont DEJA normalises par U_lid (cf. CurvedLBM.run).
    du = np.hypot(sol.ux - ux_e, sol.uy - uy_e)[fluid]
    L2 = float(np.sqrt(np.mean(du ** 2)))
    Linf = float(du.max())
    nu_lbm = U_lid * (N - 1) / Re
    tau = 3.0 * nu_lbm + 0.5
    print(f"  N={N:>3d}  U={U_lid:.5f}  nu={nu_lbm:.5f}  tau={tau:.5f}  "
          f"iters={sol.iters:>7d}  res={sol.residual:.2e}  L2={L2:.4e}",
          flush=True)
    return {"N": N, "Re": Re, "U_lid": U_lid, "nu_lbm": nu_lbm, "tau": tau,
            "iters": int(sol.iters), "residual": float(sol.residual),
            "L2": L2, "Linf": Linf}


def main() -> int:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    print("=== A5 Table S6 : disque tournant, echelle diffusive "
          "U=0.05*32/N ===", flush=True)
    t0 = time.time()
    rows = [run_one(N, RE, U_REF32 * 32.0 / N) for N in NS]
    for a, b in zip(rows[:-1], rows[1:]):
        p = np.log(a["L2"] / b["L2"]) / np.log(b["N"] / a["N"])
        print(f"  ordre L2 N {a['N']} -> {b['N']} : {p:.2f}", flush=True)

    with (OUT_DIR / "lowmach_rotating_disk.csv").open("w", newline="",
                                                      encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader(); w.writerows(rows)
    (OUT_DIR / "lowmach_rotating_disk.json").write_text(
        json.dumps(rows, indent=2), encoding="utf-8")
    print(f"\n-> {OUT_DIR}  (total {time.time()-t0:.1f}s)", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

# -*- coding: utf-8 -*-
"""
06_physics/ecrire_ghia_validation_corrigee.py
=============================================
Ecrit 02_LBM/baseline_ghia/ghia_validation_final_corrected.csv : les quatre
metriques Ghia (L2/Linf en u et v) RECALCULEES depuis les champs converges
archives, pour Re=100 et Re=1000, avec l'identite de run complete (iterations,
residu, mean_count, fichier de champ).

Ce fichier supplante ghia_validation_final.csv (importe le 2026-09-18), dont la
ligne Re=1000 portait la valeur de l'etat PLAFONNE a 200000 iterations de la
campagne nominale (residu 4.735101441836336855e-06) et non celle du champ
converge archive (794000 iterations, residu 9.637228532560770944e-10).
L'original et provenance.json ne sont PAS modifies : ils restent le temoin
historique de l'import ; la chaine complete est documentee dans
02_LBM/baseline_ghia/PROVENANCE_CORRECTION.md.

Porte de coherence : les valeurs arrondies a 3 chiffres significatifs sont
comparees a celles REELLEMENT imprimees dans tab:S5 du supplement revise
(Iterations et Residual compris). Toute divergence fait echouer le script.

Lancement : py -3 06_physics/ecrire_ghia_validation_corrigee.py
"""
from __future__ import annotations

import csv
import io
import os
import re

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
GH = os.path.join(ROOT, "02_LBM", "baseline_ghia")
SUPP = os.path.join(ROOT, "08_operator_results", "PH13_manuscript",
                    "PH13_supplementary_revised.tex")
OUT_CSV = os.path.join(GH, "ghia_validation_final_corrected.csv")
NOMS = ("L2_u", "Linf_u", "L2_v", "Linf_v")

du = np.loadtxt(os.path.join(GH, "ghia_reference", "ghiau.txt"), comments="#")[::-1]
dv = np.loadtxt(os.path.join(GH, "ghia_reference", "ghiav.txt"), comments="#")[::-1]
COL = {100: 1, 1000: 3}

rows = []
for Re in (100, 1000):
    tag = "uniform_Re%d_N256.npz" % Re
    z = np.load(os.path.join(GH, "Re%d" % Re, tag))
    N = int(z["ux"].shape[0])
    y = np.linspace(0.0, 1.0, N)
    mid = N // 2
    ui = np.interp(du[:, 0], y, z["ux"][:, mid])
    vi = np.interp(dv[:, 0], y, z["uy"][mid, :])
    gu, gv = du[:, COL[Re]], dv[:, COL[Re]]
    m = (float(np.sqrt(np.mean((ui - gu) ** 2))),
         float(np.max(np.abs(ui - gu))),
         float(np.sqrt(np.mean((vi - gv) ** 2))),
         float(np.max(np.abs(vi - gv))))
    log = np.loadtxt(os.path.join(GH, "Re%d" % Re,
                                  "convergence_ghia_Re%d.log" % Re), delimiter=",")
    rows.append({"Re": Re, **dict(zip(NOMS, m)),
                 "iters": int(z["iters"]), "residual": float(log[-1, 1]),
                 "mean_count": int(z["mean_count"]),
                 "field": "Re%d/%s" % (Re, tag)})

with open(OUT_CSV, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=["Re", *NOMS, "iters", "residual",
                                       "mean_count", "field"])
    w.writeheader()
    w.writerows(rows)
print("->", OUT_CSV)
for r in rows:
    print("   Re=%-5d %s  iters=%d res=%.6e mean_count=%d"
          % (r["Re"], " ".join("%.10e" % r[k] for k in NOMS),
             r["iters"], r["residual"], r["mean_count"]))

# --- porte : tab:S5 du supplement doit imprimer exactement ces arrondis -------
tex = io.open(SUPP, encoding="utf-8").read()
i = tex.index("\\label{tab:S5}")
j = tex.index("\\end{tabular}", i)
block = " ".join(tex[i:j].splitlines())
body = block.split("\\midrule", 1)[1]
tex_rows = [r for r in body.split("\\\\") if re.search(r"\d", r)]
assert len(tex_rows) == len(rows), "tab:S5 : %d lignes, attendu %d" % (len(tex_rows), len(rows))

bad = 0
for r, tr in zip(rows, tex_rows):
    nums = re.findall(r"\$([0-9.]+)\\times10\^.(-?\d+)", tr)
    vals = [float(a) * 10.0 ** int(b) for a, b in nums]
    assert len(vals) == 5, "ligne tab:S5 mal formee : %r" % tr
    want = [float("%.2e" % r[k]) for k in NOMS] + [float("%.2e" % r["residual"])]
    it_tex = int(re.findall(r"(\d[\d\\,]*)\s*&\s*\$", tr)[-1].replace("\\,", ""))
    for k, g, p in zip([*NOMS, "residual"], vals, want):
        if abs(g - p) > 1e-12 * max(1.0, abs(p)):
            bad += 1
            print("   ECART tab:S5 Re=%d %s : imprime %.3e, recalcule %.3e"
                  % (r["Re"], k, g, p))
    if it_tex != r["iters"]:
        bad += 1
        print("   ECART tab:S5 Re=%d iterations : imprime %d, champ %d"
              % (r["Re"], it_tex, r["iters"]))
print("Porte tab:S5 : %s (%d ecarts)" % ("CONFORME" if bad == 0 else "NON CONFORME", bad))
raise SystemExit(1 if bad else 0)
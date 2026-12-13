# -*- coding: utf-8 -*-
"""
06_physics/verifier_metriques_ghia.py
=====================================
Test de reproductibilite des metriques de Table S5 / Fig S9 a partir des
champs ARCHIVES dans `02_LBM/baseline_ghia/`, et porte d'assertions sur la
prose de Sec. S9.3 (le script doit couvrir la prose, pas seulement la table).

On rejoue exactement le chemin de code publie
(`lbm_mrt_reference_square.py::centerline_profiles` puis `ghia_validation`,
lignes 1021-1030) :

    mid = N // 2
    y   = np.linspace(0, 1, N)
    u_mid = ux[:, mid]
    ui    = np.interp(ghia_y, y, u_mid)
    L2    = sqrt(mean((ui - ghia_u)**2))
    Linf  = max(abs(ui - ghia_u))

Reference de comparaison : `ghia_validation_final_corrected.csv` (regenere par
`ecrire_ghia_validation_corrigee.py`). L'ancienne ligne publiee
(`provenance.json::ghia_metrics`, identique a `ghia_validation_final.csv`) est
rappelee a titre de trace : elle provenait du run nominal plafonne a 200000
iterations de la campagne anterieure, pas du champ converge archive.

Aucun calcul lourd : lecture seule, ~1 s.

Sortie : 06_physics/results_audit_L_char/metriques_ghia_reproductibilite.md
"""

from __future__ import annotations

import csv
import os
import re

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
GH = os.path.join(ROOT, "02_LBM", "baseline_ghia")
CSVDIR = os.path.join(ROOT, "docs", "import_priorpaper_ghia", "csv")
SUPP = os.path.join(ROOT, "08_operator_results", "PH13_manuscript",
                    "PH13_supplementary_revised.tex")
OUT = os.path.join(ROOT, "06_physics", "results_audit_L_char")
os.makedirs(OUT, exist_ok=True)

NOMS = ("L2_u", "Linf_u", "L2_v", "Linf_v")
FIELDS = {100: "Re100/uniform_Re100_N256.npz",
          1000: "Re1000/uniform_Re1000_N256.npz"}

# ancienne ligne publiee (provenance.json::ghia_metrics) : trace seulement
ANCIEN = {
    100: (5.0607182323777235e-03, 1.2830310466740102e-02,
          6.7527987333320444e-03, 1.1359284504807526e-02),
    1000: (1.4107802652681743e-02, 3.0031910075291823e-02,
           1.3211690584550372e-02, 2.1247678507250123e-02),
}

L = []
ECARTS = []


def say(s=""):
    L.append(s)
    print(s.encode("ascii", "replace").decode("ascii"))


def sci2(v):
    m, e = ("%.2e" % v).split("e")
    return m + "\\times10^{" + str(int(e)) + "}"


def itfmt(n):
    return "%d\\,%03d" % (n // 1000, n % 1000) if n >= 1000 else str(n)


def check(token, ou, quoi):
    ok = token in ou
    ECARTS.append((quoi, ok))
    say("  [%s] %-28s attendu %-24s %s" % (
        "OK" if ok else "ECART", quoi, token,
        "present" if ok else "ABSENT de la prose"))
    return ok


# --- reference corrigee -----------------------------------------------------
REF = {}
with open(os.path.join(GH, "ghia_validation_final_corrected.csv")) as f:
    for row in csv.DictReader(f):
        Re = int(row["Re"])
        REF[Re] = {"met": tuple(float(row[k]) for k in NOMS),
                   "iters": int(row["iters"]),
                   "residual": float(row["residual"]),
                   "mean_count": int(row["mean_count"])}

du = np.loadtxt(os.path.join(GH, "ghia_reference", "ghiau.txt"), comments="#")[::-1]
dv = np.loadtxt(os.path.join(GH, "ghia_reference", "ghiav.txt"), comments="#")[::-1]
COL = {100: 1, 1000: 3}          # Ghia Table I (u) et II (v) : colonne Re

say("=" * 78)
say("A5.4 — reproductibilite des metriques de Table S5 / Fig S9 (CSV corrige)")
say("=" * 78)
say("Chemin de code rejoue a l'identique (l. 1021-1030 de")
say("lbm_mrt_reference_square.py). Reference : ghia_validation_final_corrected.csv.")
say()
say(f"{'Re':>6} {'metrique':>9} {'recalcule (champ archive)':>26}"
    f" {'corrige':>14} {'ecart':>11} {'%':>9}")
say("-" * 78)

GOT = {}
for Re in (100, 1000):
    z = np.load(os.path.join(GH, FIELDS[Re]))
    N = int(z["ux"].shape[0])
    y = np.linspace(0.0, 1.0, N)
    mid = N // 2
    ui = np.interp(du[:, 0], y, z["ux"][:, mid])
    vi = np.interp(dv[:, 0], y, z["uy"][mid, :])
    gu, gv = du[:, COL[Re]], dv[:, COL[Re]]
    got = (float(np.sqrt(np.mean((ui - gu) ** 2))),
           float(np.max(np.abs(ui - gu))),
           float(np.sqrt(np.mean((vi - gv) ** 2))),
           float(np.max(np.abs(vi - gv))))
    GOT[Re] = got
    worst = 0.0
    for nm, g, p in zip(NOMS, got, REF[Re]["met"]):
        d = 100.0 * (g / p - 1.0)
        worst = max(worst, abs(d))
        say(f"{Re:>6d} {nm:>9} {g:>26.16e} {p:>14.6e} {g - p:>11.3e} {d:>8.3f}%")
    say(f"  Re={Re} : ecart maximal vs CSV corrige = {worst:.3e} %"
        f"   -> {'REPRODUCTION EXACTE' if worst < 1e-9 else 'NON REPRODUIT'}")
    say()

say("  Trace de l'ancienne ligne publiee (run nominal plafonne, campagne")
say("  anterieure) : elle n'est plus la reference du manuscrit.")
for nm, a, g in zip(NOMS, ANCIEN[1000], GOT[1000]):
    say(f"    Re=1000 {nm:>7} : ancien {a:.6e}  champ converge {g:.6e}"
        f"  ({100.0 * (a / g - 1.0):+.1f} %)")
say()

# --- echelle GCI ------------------------------------------------------------
lad = {}
with open(os.path.join(CSVDIR, "gci_progress.csv")) as f:
    for row in csv.reader(f):
        if len(row) >= 5 and row[0].strip() == "500":
            lad[int(row[2])] = (float(row[3]), int(row[4]))
e1, e2, e3 = [lad[N][0] for N in (128, 256, 512)]
its = [lad[N][1] for N in (128, 256, 512)]
r = 2.0
p = np.log(abs((e1 - e2) / (e2 - e3))) / np.log(r)
G = 1.25 * abs(e3 - e2) / (abs(e3) * (r ** p - 1.0)) * 100

# residu nominal Re=1000 (plafond 200000) depuis la liste de relance
res_nom = None
with open(os.path.join(CSVDIR, "pof1_relaunch_list.csv")) as f:
    for row in csv.DictReader(f):
        if (row["Re"] == "1000" and row["control"] == "uniform"
                and row["grid"] == "256" and row["group"] == "stationary"):
            res_nom = float(row["residual_final_old"])
assert res_nom is not None and res_nom > 1e-9, "ligne nominale plafonnee introuvable"

# part de la couche de paroi dans L2(v)^2 a Re=1000
z = np.load(os.path.join(GH, FIELDS[1000]))
N = int(z["ux"].shape[0])
x = np.linspace(0.0, 1.0, N)
vi = np.interp(dv[:, 0], x, z["uy"][N // 2, :])
err2 = (vi - dv[:, COL[1000]]) ** 2
outer = (dv[:, 0] <= 0.15) | (dv[:, 0] >= 0.85)
frac = 100.0 * err2[outer].sum() / err2.sum()

# --- porte prose Sec. S9.3 --------------------------------------------------
tex = open(SUPP, encoding="utf-8").read()
i = tex.index("\\subsection{Square-cavity baseline and grid convergence}")
j = tex.index("\\begin{table}", i)
prose = tex[i:j]

say("  PORTE PROSE Sec. S9.3 (assertions sur le texte, pas seulement la table)")
say("  " + "-" * 74)
check(sci2(GOT[1000][0]), prose, "L2(u) Re1000 corrige")
check(sci2(ANCIEN[1000][0]), prose, "L2(u) Re1000 ancien (cite)")
check(sci2(res_nom), prose, "residu nominal plafonne")
check(itfmt(REF[1000]["iters"]), prose, "iterations Re1000")
check(sci2(REF[1000]["residual"]), prose, "residu converge Re1000")
for N, it in zip((128, 256, 512), its):
    check(itfmt(it), prose, "iterations GCI N=%d" % N)
check("p=%.2f" % p, prose, "ordre GCI")
check("%.2f\\%%" % G, prose, "indice GCI")
check("%.1f\\%%" % frac, prose, "part paroi L2(v)^2")
check("ghia\\_validation\\_final\\_corrected.csv", prose, "pointeur CSV corrige")
say()
n_ok = sum(1 for _, ok in ECARTS if ok)
say("  Porte prose : %d/%d assertions conformes" % (n_ok, len(ECARTS)))
say()

with open(os.path.join(OUT, "metriques_ghia_reproductibilite.md"), "w",
          encoding="utf-8") as fh:
    fh.write("\n".join(L) + "\n")
print("->", os.path.join(OUT, "metriques_ghia_reproductibilite.md"))
raise SystemExit(0 if n_ok == len(ECARTS) else 1)
# -*- coding: utf-8 -*-
"""
Extrait du CSV d'observables tous les chiffres cites dans le manuscrit.

Objectif : aucun nombre du TeX ne doit etre tape a la main. Chaque valeur
utilisee dans la redaction doit pouvoir etre retracee a une ligne du CSV et
a une formule implementee ici.

Usage :
    python extraire_chiffres_papier.py                       # grille 100
    python extraire_chiffres_papier.py --csv <chemin>        # autre grille
    python --help

Le rapport est ecrit sur stdout et dans un fichier texte a cote du CSV.
"""
from __future__ import annotations

import argparse
import csv
import json
import os
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
DEFAULT_CSV = HERE / "results_100" / "physics_observables.csv"

NS = (1.25, 1.5, 1.75, 2.0, 2.5, 3.0, 4.0, 5.0, 6.0, 8.0)
RE_ALL = (100.0, 200.0, 300.0, 400.0, 500.0, 600.0, 700.0, 800.0, 900.0, 1000.0)


def f(r, k):
    return float(r[k])


class Grid:
    def __init__(self, path: Path):
        self.path = Path(path)
        self.rows = list(csv.DictReader(open(self.path, encoding="utf-8-sig")))
        self.by = {(f(r, "n"), f(r, "Re")): r for r in self.rows}
        self.ns = sorted({f(r, "n") for r in self.rows})
        self.res = sorted({f(r, "Re") for r in self.rows})

    def col(self, key, n, Re, norm=None):
        r = self.by[(n, Re)]
        v = f(r, key)
        return v / f(r, norm) if norm else v

    def argmin(self, key, Re, norm=None):
        cand = [(self.col(key, n, Re, norm), n) for n in self.ns if (n, Re) in self.by]
        return min(cand)

    def argmax(self, key, Re, norm=None):
        cand = [(self.col(key, n, Re, norm), n) for n in self.ns if (n, Re) in self.by]
        return max(cand)

    def argabsmax(self, key, Re, norm=None):
        """Max de |valeur|. Indispensable pour psi_primary, qui est negatif
        partout : un max signe renverrait le moins negatif, c'est-a-dire
        l'extremite pointee au lieu du maximum de circulation."""
        cand = [(abs(self.col(key, n, Re, norm)), n) for n in self.ns if (n, Re) in self.by]
        return max(cand)


def band(v):
    """Bande englobante, arrondie vers l'exterieur : ne coupe jamais la donnee."""
    lo, hi = float(np.min(v)), float(np.max(v))
    return (np.floor(lo * 1000) / 1000.0, np.ceil(hi * 1000) / 1000.0)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--csv", default=str(DEFAULT_CSV))
    ap.add_argument("--rapport", default="",
                    help="fichier de sortie du rapport (jamais dans results/, "
                         "qui est verrouille)")
    ap.add_argument("--json", default="",
                    help="sortie machine lisible des chiffres du papier ; c'est "
                         "elle que les generateurs de tables consomment, pour "
                         "qu'aucun nombre du TeX ne soit tape a la main")
    a = ap.parse_args()

    g = Grid(a.csv)
    W = 78
    out = []

    def p(s=""):
        print(s)
        out.append(s)

    p("=" * W)
    p("CHIFFRES DU MANUSCRIT extraits de %s" % g.path)
    p("=" * W)
    p("cas : %d   |   n : %d valeurs   |   Re : %d valeurs"
      % (len(g.rows), len(g.ns), len(g.res)))
    p("n  = %s" % list(g.ns))
    p("Re = %s" % list(g.res))
    manquants = [(n, R) for R in g.res for n in g.ns if (n, R) not in g.by]
    p("couverture : %s" % ("COMPLETE" if not manquants
                           else "INCOMPLETE, %d manquants" % len(manquants)))

    # ---------------------------------------------------------------- 1. KE/A
    p()
    p("-" * W)
    p("1. ENERGIE CINETIQUE NORMALISEE  KE/A = kinetic_energy / area_mask")
    p("-" * W)
    kea = np.array([g.col("kinetic_energy", r_n, r_R, "area_mask")
                    for r_n in g.ns for r_R in g.res if (r_n, r_R) in g.by])
    lo, hi = band(kea)
    p("  famille complete  : [%.4f, %.4f]  ->  bande a citer : [%.3f, %.3f]"
      % (kea.min(), kea.max(), lo, hi))
    p("  (arrondi vers l'EXTERIEUR : la bande citee contient toujours la donnee)")
    kea_e = np.array([g.col("kinetic_energy", r_n, r_R, "area_exact")
                      for r_n in g.ns for r_R in g.res if (r_n, r_R) in g.by])
    p("  meme chose avec area_exact : [%.4f, %.4f]" % (kea_e.min(), kea_e.max()))
    p("  amplitude relative : %.1f %%  (max/min = %.3f)"
      % (100.0 * (kea.max() / kea.min() - 1.0), kea.max() / kea.min()))
    p()
    p("  par Re :")
    for R in g.res:
        s = np.array([g.col("kinetic_energy", n, R, "area_mask") for n in g.ns])
        p("    Re=%-6.0f  [%.4f, %.4f]   amplitude %.1f %%"
          % (R, s.min(), s.max(), 100.0 * (s.max() / s.min() - 1.0)))
    p()
    p("  table KE/A (lignes n, colonnes Re) :")
    p("    %6s" % "n" + "".join("%9.0f" % R for R in g.res))
    for n in g.ns:
        p("    %6.2f" % n + "".join("%9.4f" % g.col("kinetic_energy", n, R, "area_mask")
                                    for R in g.res))
    p()
    p("  KE INTEGREE (non normalisee), a Re=1000 :")
    R = 1000.0
    if R in g.res:
        for n in g.ns:
            p("    n=%-5s  KE=%.4f   A=%.4f   KE/A=%.4f"
              % (n, g.col("kinetic_energy", n, R), g.col("area_mask", n, R),
                 g.col("kinetic_energy", n, R, "area_mask")))

    # ------------------------------------------------------------- 2. D/A, D
    p()
    p("-" * W)
    p("2. DISSIPATION  D/A = dissipation / area_mask   et   D")
    p("-" * W)
    p("  table D/A :")
    p("    %6s" % "n" + "".join("%9.0f" % R for R in g.res))
    for n in g.ns:
        p("    %6.2f" % n + "".join("%9.5f" % g.col("dissipation", n, R, "area_mask")
                                    for R in g.res))
    p()
    p("  table D (integrale) :")
    p("    %6s" % "n" + "".join("%9.0f" % R for R in g.res))
    for n in g.ns:
        p("    %6.2f" % n + "".join("%9.5f" % g.col("dissipation", n, R) for R in g.res))
    p()
    p("  EXTREMA :")
    p("    %6s %-10s %-12s %-10s %-12s" % ("Re", "n*(D/A)", "D/A", "n*(D)", "D"))
    ndA, nd = [], []
    for R in g.res:
        v1, n1 = g.argmin("dissipation", R, "area_mask")
        v2, n2 = g.argmin("dissipation", R)
        ndA.append(n1)
        nd.append(n2)
        p("    %6.0f %-10s %-12.5f %-10s %-12.5f" % (R, n1, v1, n2, v2))
    p()
    p("    n*(D/A) = %s" % (tuple(ndA),))
    p("    n*(D)   = %s" % (tuple(nd),))
    p("    -> n*(D/A) distincts : %s" % sorted(set(ndA)))
    p("    -> n*(D)   distincts : %s" % sorted(set(nd)))
    p()
    R0 = 100.0
    if R0 in g.res:
        s = np.array([g.col("dissipation", n, R0, "area_mask") for n in g.ns])
        p("  D/A a Re=%.0f : [%.5f, %.5f]  ratio = %.3f  (le papier cite 2.4)"
          % (R0, s.min(), s.max(), s.max() / s.min()))
    for R in g.res:
        s = np.array([g.col("dissipation", n, R, "area_mask") for n in g.ns])
        p("    Re=%-6.0f ratio D/A max/min = %.3f" % (R, s.max() / s.min()))

    # ---------------------------------------------- 3. vorticite, enstrophie
    p()
    p("-" * W)
    p("3. ROTATION")
    p("-" * W)
    p("  %6s %-14s %-14s %-14s %-14s" % ("Re", "omega_max(n=1.25)", "omega_max(n=8)",
                                         "enstrophy/A(1.25)", "enstrophy/A(8)"))
    for R in g.res:
        n_lo, n_hi = g.ns[0], g.ns[-1]
        p("    %6.0f %-14.2f %-14.2f %-14.3f %-14.3f"
          % (R, g.col("vorticity_max_abs", n_lo, R), g.col("vorticity_max_abs", n_hi, R),
             g.col("enstrophy", n_lo, R, "area_mask"), g.col("enstrophy", n_hi, R, "area_mask")))
    p()
    p("  extremite pointee (n=%.2f) vs extremite pres carree (n=%.2f) :" % (g.ns[0], g.ns[-1]))
    for R in g.res:
        n_lo, n_hi = g.ns[0], g.ns[-1]
        w_lo, w_hi = g.col("vorticity_max_abs", n_lo, R), g.col("vorticity_max_abs", n_hi, R)
        e_lo = g.col("enstrophy", n_lo, R, "area_mask")
        p("    Re=%-6.0f omega_max pointee/pres-carree : %s"
          % (R, "pointee plus grande" if w_lo > w_hi else "PRES-CARREE plus grande"))
    p()
    p("  psi_primary (circulation) : |psi| maximum en n")
    p("    %6s %-12s %-10s %-12s" % ("Re", "|psi|max", "n*", "valeur signee"))
    for R in g.res:
        v, n = g.argabsmax("psi_primary", R)
        sgn = g.col("psi_primary", n, R)
        p("    %6.0f %-12.4f %-10s %-12.4f" % (R, v, n, sgn))
    p()
    p("  serie |psi_primary| / area a Re=1000 (verifier la saturation) :")
    if 1000.0 in g.res:
        for n in g.ns:
            p("    n=%-5s |psi|=%8.4f   enstrophie/A=%7.3f"
              % (n, abs(g.col("psi_primary", n, 1000.0)),
                 g.col("enstrophy", n, 1000.0, "area_mask")))

    # ------------------------------------------------------ 4. vorticite crue
    p()
    p("-" * W)
    p("4. QUALITE (controle, pas de citation)")
    p("-" * W)
    res = np.array([f(r, "residual_lbm") for r in g.rows])
    p("  residual_lbm : max %.4e  (tous < 1e-8 : %s)"
      % (res.max(), bool((res < 1e-8).all())))
    dv = np.array([f(r, "divergence_max") for r in g.rows])
    p("  divergence_max : max %.3e" % dv.max())
    rho = np.array([f(r, "rho_rel_span") for r in g.rows])
    p("  rho_rel_span : max %.3e" % rho.max())

    # ------------------------------------- 5. convention mecanique du papier
    # Le CSV de production stocke l'integrale discrete (1/Re) integrale(2 S:S dA)
    # evaluee sur le masque gradient-valid, normalisee par area_mask si l'on
    # divise.  Le papier, lui, annonce D = 2 nu integrale(S:S dA) avec
    # nu = 2/Re (Re = U L / nu, U = 1, L = 2) et normalise par area_exact.
    # Les deux conventions different donc d'un facteur deux ET d'une nuance
    # d'aire (mask vs exact, ecart relatif de 0.09 % a 0.96 % selon le cas).
    # Cette section emissionne la convention du papier, explicitement etiquettee,
    # pour que le manuscrit ne cite jamais la mauvaise.
    p()
    p("-" * W)
    p("5. CONVENTION MECANIQUE DU PAPIER  (D = 2 nu integrale(S:S), nu = 2/Re)")
    p("-" * W)

    def D_papier(n, R):
        return 2.0 * g.col("dissipation", n, R)

    def DA_papier(n, R):
        return 2.0 * g.col("dissipation", n, R, "area_exact")

    # auto-controle : les trois valeurs publiees du tableau des regimes
    PUBLIE = {(100.0, 3.0): 3.228e-2, (400.0, 4.0): 1.291e-2, (1000.0, 4.0): 6.901e-3}
    p("  auto-controle contre le tableau des regimes publie :")
    pire_conv = 0.0
    for (R, n), v in sorted(PUBLIE.items()):
        if (n, R) not in g.by:
            p("    Re=%-6.0f n=%-4g ABSENT de la grille" % (R, n))
            continue
        got = DA_papier(n, R)
        rel = abs(got - v) / v
        pire_conv = max(pire_conv, rel)
        p("    Re=%-6.0f n=%-4g publie %.4e  calcule %.6e  ecart %+.4f %%"
          % (R, n, v, got, 100.0 * (got - v) / v))
    p("    ecart relatif maximal : %.4f %%" % (100.0 * pire_conv))

    p()
    p("  minimum echantillonne de D/A (convention papier) et marge au 2e concurrent :")
    p("    %6s %-8s %-14s %-10s %-8s" % ("Re", "n*_D/A", "D/A", "marge %", "n*_D"))
    argmin_da, argmin_d, marge_da = {}, {}, {}
    for R in g.res:
        cand = sorted((DA_papier(n, R), n) for n in g.ns if (n, R) in g.by)
        argmin_da[R] = cand[0][1]
        marge_da[R] = 100.0 * (cand[1][0] - cand[0][0]) / cand[0][0]
        argmin_d[R] = min((D_papier(n, R), n) for n in g.ns if (n, R) in g.by)[1]
        p("    %6.0f %-8s %-14.6e %-10.4f %-8s"
          % (R, ("%g" % argmin_da[R]), cand[0][0], marge_da[R], ("%g" % argmin_d[R])))

    # sensibilite a la normalisation d'aire : la ou les deux conventions
    # donnent un argmin different, le minimum est numeriquement indifferent
    desaccords = []
    for R in g.res:
        cm = min(((g.col("dissipation", n, R) / g.col("area_mask", n, R)), n)
                 for n in g.ns if (n, R) in g.by)[1]
        ce = min((DA_papier(n, R), n) for n in g.ns if (n, R) in g.by)[1]
        if cm != ce:
            desaccords.append((R, cm, ce, marge_da[R]))
    p()
    p("  sensibilite au choix de l'aire (area_mask contre area_exact) :")
    if desaccords:
        for R, cm, ce, mg in desaccords:
            p("    Re=%-6.0f argmin mask n=%-5g  argmin exact n=%-5g  marge %.4f %%"
              "  -> egalite numerique" % (R, cm, ce, mg))
    else:
        p("    les deux normalisations donnent le meme argmin a tous les Reynolds")

    # ------------------------------------------------------ sortie machine
    J = {
        "source_csv": str(g.path),
        "n_cases": len(g.rows),
        "ns": list(g.ns),
        "res": list(g.res),
        "convention_papier": ("D = 2 nu integral(S:S dA) avec nu = 2/Re ; "
                              "D/A normalise par area_exact. La colonne "
                              "dissipation du CSV est l'integrale discrete "
                              "(1/Re) integral(2 S:S dA)."),
        "convention_csv": ("D/A = dissipation / area_mask, sans facteur deux ; "
                           "c'est la convention brute du CSV, differente de celle "
                           "du papier."),
        "controle_tableau_regimes_ecart_rel_max": pire_conv,
        "bandes": {},
        "table": {},
        "argmin": {},
        "marge_argmin_DA_pct": {("%g" % R): marge_da[R] for R in g.res},
        "desaccords_normalisation_aire": [
            {"Re": R, "n_argmin_mask": cm, "n_argmin_exact": ce, "marge_pct": mg}
            for R, cm, ce, mg in desaccords],
        # controles de qualite : ils alimentent le tableau de resume, et doivent
        # donc eux aussi passer par la sortie machine
        "qualite": {
            "n_cases": len(g.rows),
            "residual_lbm_max": float(max(f(r, "residual_lbm") for r in g.rows)),
            "residual_lbm_seuil": 1e-8,
            "tous_residuels_sous_seuil": bool(
                all(f(r, "residual_lbm") < 1e-8 for r in g.rows)),
            "divergence_max": float(max(f(r, "divergence_max") for r in g.rows)),
            "rho_min": float(min(f(r, "rho_min") for r in g.rows)),
            "rho_max": float(max(f(r, "rho_max") for r in g.rows)),
            "rho_rel_span_max": float(max(f(r, "rho_rel_span") for r in g.rows)),
            "area_rel_error_max": float(max(f(r, "area_rel_error") for r in g.rows)),
            "area_rel_error_seuil": 1e-2,
            "cas_echoues": int(sum(1 for r in g.rows
                                   if not f(r, "residual_lbm") < 1e-8
                                   or not f(r, "area_rel_error") < 1e-2)),
        },
    }
    for key, norm in (("KE_A_mask", "area_mask"), ("KE_A_exact", "area_exact")):
        v = [f(r, "kinetic_energy") / f(r, norm) for r in g.rows]
        J["bandes"][key] = {"min": float(np.min(v)), "max": float(np.max(v)),
                            "band_a_citer": list(band(v))}
    for key, norm in (("D_A_papier", None), ("D_A_csv", "area_mask")):
        v = []
        for r in g.rows:
            d = 2.0 * f(r, "dissipation") if norm is None else f(r, "dissipation")
            v.append(d / f(r, norm) if norm else d)
        J["bandes"][key] = {"min": float(np.min(v)), "max": float(np.max(v)),
                            "band_a_citer": list(band(v))}
    for champ, conv in (("dissipation", "csv"), ("D_papier", "papier")):
        v = [2.0 * f(r, "dissipation") if conv == "papier" else f(r, "dissipation")
             for r in g.rows]
        J["bandes"][champ] = {"min": float(np.min(v)), "max": float(np.max(v)),
                              "band_a_citer": list(band(v))}
    for r in g.rows:
        n, R = f(r, "n"), f(r, "Re")
        J["table"].setdefault("%g" % n, {})["%g" % R] = {
            "KE": f(r, "kinetic_energy"),
            "KE_A": f(r, "kinetic_energy") / f(r, "area_mask"),
            "D_csv": f(r, "dissipation"),
            "D_papier": 2.0 * f(r, "dissipation"),
            "D_A_papier": DA_papier(n, R),
            "D_A_csv": g.col("dissipation", n, R, "area_mask"),
            "umax": f(r, "umax"),
            "abs_psi": abs(f(r, "psi_primary")),
            "enstrophy_A": f(r, "enstrophy") / f(r, "area_mask"),
            "vorticity_max_abs": f(r, "vorticity_max_abs"),
            "n_vortices_1pct": int(f(r, "n_vortices_1pct")),
            "n_vortices_3pct": int(f(r, "n_vortices_3pct")),
            "n_vortices_5pct": int(f(r, "n_vortices_5pct")),
            "A_mask": f(r, "area_mask"),
            "A_exact": f(r, "area_exact"),
            "area_rel_error": f(r, "area_rel_error"),
        }
    for R in g.res:
        J["argmin"]["%g" % R] = {
            "n_star_D_A_papier": argmin_da[R],
            "n_star_D_papier": argmin_d[R],
        }

    # Le rapport ne doit JAMAIS atterrir dans 06_physics/results/, qui est
    # verrouille : on l'ecrit par defaut dans 06_physics/rapports/.
    if a.rapport:
        dest = Path(a.rapport).resolve()
    else:
        dest = HERE / "rapports" / (g.path.parent.name + "_chiffres_manuscrit.txt")
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.parent.resolve() == (HERE / "results").resolve():
        print("refus : ecriture dans le repertoire verrouille results/")
        return 1
    dest.write_text("\n".join(out) + "\n", encoding="utf-8")
    print()
    print("rapport ecrit : %s" % dest)

    if a.json:
        jd = Path(a.json).resolve()
        jd.parent.mkdir(parents=True, exist_ok=True)
        if jd.parent.resolve() == (HERE / "results").resolve():
            print("refus : ecriture JSON dans le repertoire verrouille results/")
            return 1
        jd.write_text(json.dumps(J, indent=2), encoding="utf-8")
        print("sortie machine ecrit : %s" % jd)

    if pire_conv > 0.005:
        print()
        print("ECHEC : la convention mecanique ne reproduit plus le tableau des regimes")
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

# -*- coding: utf-8 -*-
"""Campagne C -- analyse du couvercle tangentiel regularise.

Questions :
  * D_ell converge-t-il quand N passe de 512 a 1024 pour un ell fixe ?
  * les differences geométriques n=2,4,8 gardent-elles le meme signe ?
  * le minimum reste-t-il superieur a deux fois l'incertitude de resolution ?
  * comment I_2 et les minima dependent-ils de ell ?

Les champs sont produits par 05_dataset/generate_campaign_c_cases.py.
"""
from __future__ import annotations

import csv
import math
import sys
import time
from collections import defaultdict
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
import campaign_a_fixed_support as CA  # noqa: E402
import campaign_b_high_resolution as CB  # noqa: E402

ROOT = CA.ROOT
PKG = CA.PKG
C_DIR = ROOT / "05_dataset" / "data_regularized_lid"
OUT_DATA = PKG / "data" / "campaign_c"
OUT_FIG = PKG / "figures" / "campaign_c"

# Restricted on 2026-12-04 to the five independently accepted C fields.
# The N=1024 cases were stopped (too slow for the revision deadline) and are
# archived as provenance only.
C_CASES = (
    (4.0, 1000.0, 0.05, 256),
    (4.0, 1000.0, 0.05, 512),
    (4.0, 1000.0, 0.025, 512),
    (2.0, 1000.0, 0.05, 512),
    (8.0, 1000.0, 0.05, 512),
)
FOCUS_DELTA = 0.05
FOCUS_R0 = 0.0625


def find_case(n: float, re: float, ell: float, N: int) -> Path:
    et = f"e{round(ell * 1000):03d}"
    name = (f"se_n{CB.n_token(n)}_Re{int(round(re))}_N{N}_reglid_{et}.npz")
    p = C_DIR / name
    if not p.exists():
        raise FileNotFoundError(f"Campagne C final field missing: {p}")
    return p


def full_dissipation(field: dict) -> float:
    phi, valid, _, h = CA.strain_density(field)
    return 2.0 * float(np.sum(phi[valid])) * h * h


def analyse_case(field: dict) -> dict:
    phi, valid, dist, h = CA.strain_density(field)
    cell = h * h
    d_full = 2.0 * float(np.sum(phi[valid])) * cell
    with np.load(field["path"], allow_pickle=False) as z:
        i2 = float(CA._scalar(z, "I2", float("nan")))
        i2_u2 = float(CA._scalar(z, "I2_over_U2", float("nan")))
        ell = float(CA._scalar(z, "ell", float("nan")))
        l_lid = float(CA._scalar(z, "L_lid", float("nan")))
    out = {
        "scheme": field["scheme"], "source": field["rel"],
        "n": field["n"], "Re": field["Re"], "N": field["N"],
        "ell_over_Lc": ell / CA.L_C_DEFAULT if math.isfinite(ell) else float("nan"),
        "ell": ell, "L_lid": l_lid, "I2": i2, "I2_over_U2": i2_u2,
        "U_lid": field["U_lid"], "nu_lbm": field["nu_lbm"],
        "tau_lbm": field["tau_lbm"], "h": h,
        "D_full": d_full, "q_full": d_full / (np.count_nonzero(valid) * cell),
        "n_valid": int(np.count_nonzero(valid)),
    }
    for frac, r0 in ((FOCUS_DELTA, FOCUS_R0),):
        delta = frac * field["L_c"]
        keep = valid & (dist > delta) & CA.outside_junction_disks(field, r0)
        d_core = 2.0 * float(np.sum(phi[keep])) * cell
        out.update({
            "D_core": d_core,
            "A_core": float(np.count_nonzero(keep)) * cell,
            "q_core": d_core / (np.count_nonzero(keep) * cell),
        })
    return out


def resolution_pairs(rows: list[dict]) -> list[dict]:
    by = defaultdict(dict)
    for r in rows:
        by[(r["n"], r["Re"], r["ell_over_Lc"])][r["N"]] = r
    out = []
    for key, by_n in by.items():
        if 512 not in by_n or 1024 not in by_n:
            continue
        lo, hi = by_n[512], by_n[1024]
        out.append({
            "n": lo["n"], "Re": lo["Re"], "ell_over_Lc": lo["ell_over_Lc"],
            "D_lo_full": lo["D_full"], "D_hi_full": hi["D_full"],
            "rel_change_full": hi["D_full"] / lo["D_full"] - 1.0,
            "D_lo_core": lo["D_core"], "D_hi_core": hi["D_core"],
            "rel_change_core": hi["D_core"] / lo["D_core"] - 1.0,
            "I2_lo": lo["I2_over_U2"], "I2_hi": hi["I2_over_U2"],
        })
    out.sort(key=lambda r: (r["Re"], r["ell_over_Lc"], r["n"]))
    return out


def geometry_pairs(rows: list[dict]) -> list[dict]:
    by = defaultdict(dict)
    for r in rows:
        if r["Re"] != 1000.0 or abs(r["ell_over_Lc"] - 0.05) > 1e-12:
            continue
        by[r["N"]][round(r["n"], 9)] = r
    out = []
    for N, by_n in sorted(by.items()):
        for ni, nj in ((2.0, 4.0), (4.0, 8.0), (2.0, 8.0)):
            if ni not in by_n or nj not in by_n:
                continue
            di = by_n[ni]["D_full"]
            dj = by_n[nj]["D_full"]
            out.append({
                "N": N, "ell_over_Lc": 0.05, "n_i": ni, "n_j": nj,
                "D_i": di, "D_j": dj, "delta_D": di - dj,
                "ratio": di / dj if dj else float("nan"),
                "sign": "+" if di > dj else ("-" if di < dj else "0"),
            })
    return out


def minimum_stability(rows: list[dict], res: list[dict]) -> list[dict]:
    unc = {(r["n"], r["Re"], r["ell_over_Lc"]): abs(r["rel_change_full"])
           for r in res}
    by = defaultdict(dict)
    for r in rows:
        if r["Re"] != 1000.0 or abs(r["ell_over_Lc"] - 0.05) > 1e-12:
            continue
        by[r["N"]][round(r["n"], 9)] = r["D_full"]
    out = []
    for N, by_n in sorted(by.items()):
        if len(by_n) < 2:
            continue
        ordered = sorted(by_n.items(), key=lambda t: t[1])
        (n1, d1), (n2, d2) = ordered[:2]
        u = max([unc.get((n, 1000.0, 0.05), 0.0) for n in (n1, n2)] or [0.0])
        gap = (d2 - d1) / d1 if d1 else float("nan")
        out.append({
            "N": N, "ell_over_Lc": 0.05, "n_min": n1, "D_min": d1,
            "n_runner_up": n2, "D_runner_up": d2,
            "gap_rel": gap, "max_rel_resolution_change": u,
            "identifiable": int(math.isfinite(gap) and gap > 2.0 * u),
        })
    return out


def uniform_comparison() -> list[dict]:
    """D_full du couvercle uniforme B a N=1024, pour separation singulier/regulier."""
    out = []
    for n, re in CB.B_CASES:
        if re != 1000.0:
            continue
        try:
            p = CB.find_b_field(n, re)
        except FileNotFoundError:
            continue
        f = CB.make_field(p, f"diffusive_N{CB.CASE_N[(round(n, 9), round(re, 9))]}",
                          "uniform_campaign_B")
        out.append({
            "n": n, "Re": re, "N": f["N"], "scheme": "uniform_lid",
            "source": f["rel"], "D_full": full_dissipation(f),
            "ell_over_Lc": 0.0,
        })
    return out


def write_csv(path: Path, rows: list[dict], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        for r in rows:
            w.writerow({k: r.get(k, "") for k in fields})


def make_figures(rows, res, geo, uniform) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    OUT_FIG.mkdir(parents=True, exist_ok=True)
    markers = {2.0: "o", 4.0: "s", 8.0: "^"}

    fig, ax = plt.subplots(figsize=(5.0, 3.4))
    for n in (2.0, 4.0, 8.0):
        vals = sorted([r for r in rows if r["n"] == n
                       and abs(r["ell_over_Lc"] - 0.05) < 1e-12],
                      key=lambda r: r["N"])
        if vals:
            ax.plot([r["N"] for r in vals], [r["D_full"] for r in vals],
                    marker=markers[n], ls="-", color="0.2", label=f"n={n:g}")
    uv = sorted([r for r in uniform], key=lambda r: r["n"])
    if uv:
        ax.plot([r["N"] for r in uv], [r["D_full"] for r in uv],
                marker="D", ls=":", color="0.45", label="uniform lid")
    ax.set_xscale("log", base=2)
    ax.set_xlabel("N")
    ax.set_ylabel(r"$D_{\ell}$")
    ax.legend(frameon=False, fontsize=7)
    CA._style_axis(ax)
    fig.tight_layout()
    fig.savefig(OUT_FIG / "fig_campaign_c_regularized_convergence.png", dpi=180)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(5.0, 3.4))
    vals = sorted([r for r in rows if r["n"] == 4.0 and r["Re"] == 1000.0],
                  key=lambda r: (r["ell_over_Lc"], r["N"]))
    for ell in (0.025, 0.05):
        sv = [r for r in vals if abs(r["ell_over_Lc"] - ell) < 1e-12]
        if sv:
            ax.plot([r["N"] for r in sv], [r["I2_over_U2"] for r in sv],
                    marker="o" if ell == 0.025 else "s",
                    ls="-" if ell == 0.025 else "--", color="0.25",
                    label=f"ell/Lc={ell}")
    ax.set_xscale("log", base=2)
    ax.set_xlabel("N")
    ax.set_ylabel(r"$I_2/U_{\mathrm{lid}}^2$")
    ax.legend(frameon=False, fontsize=8)
    CA._style_axis(ax)
    fig.tight_layout()
    fig.savefig(OUT_FIG / "fig_campaign_c_i2_dependence.png", dpi=180)
    plt.close(fig)

    alt = [
        ("fig_campaign_c_regularized_convergence.png",
         "Black-and-white plot of regularized-lid dissipation versus N=512 and "
         "1024 for n=2, 4 and 8 at ell/Lc=0.05, with distinct markers, "
         "compared with the uniform-lid N=1024 values."),
        ("fig_campaign_c_i2_dependence.png",
         "Black-and-white plot of I2 normalized by the lid-speed squared versus "
         "N for ell/Lc=0.025 and 0.05, showing the explicit forcing-strength "
         "dependence."),
    ]
    (OUT_FIG / "alt_text_campaign_C.txt").write_text(
        "\n\n".join(f"{name}: {text}" for name, text in alt) + "\n",
        encoding="utf-8")


def write_report(rows, res, geo, stab) -> None:
    OUT_DATA.mkdir(parents=True, exist_ok=True)
    lines = [
        "# Campagne C -- couvercle regularise",
        "",
        "Question : la dissipation et les tendances geometriques subsistent-elles quand la discontinuite de vitesse aux jonctions est supprimee ?",
        "",
        "## Convergence 512 -> 1024, ell/Lc=0.05",
        "",
        "| n | D_512 | D_1024 | changement |",
        "|---:|---:|---:|---:|",
    ]
    for r in sorted(res, key=lambda r: r["n"]):
        if abs(r["ell_over_Lc"] - 0.05) < 1e-12:
            lines.append(
                f"| {r['n']:g} | {r['D_lo_full']:.6e} | "
                f"{r['D_hi_full']:.6e} | {100*r['rel_change_full']:+.2f}% |")
    lines += [
        "",
        "## Dependance en ell (n=4, Re=1000)",
        "",
        "| ell/Lc | I2/U^2 | D_512 | D_1024 |",
        "|---:|---:|---:|---:|",
    ]
    for ell in (0.025, 0.05):
        sv = [r for r in rows if r["n"] == 4.0 and abs(r["ell_over_Lc"] - ell) < 1e-12]
        i2 = sv[0]["I2_over_U2"] if sv else float("nan")
        byN = {r["N"]: r["D_full"] for r in sv}
        lines.append(
            f"| {ell} | {i2:.6f} | {byN.get(512, float('nan')):.6e} | "
            f"{byN.get(1024, float('nan')):.6e} |")
    lines += [
        "",
        "## Signes geometriques",
        "",
    ]
    for r in geo:
        lines.append(
            f"- N={r['N']}, {r['n_i']:g}-{r['n_j']:g} : "
            f"Delta={r['delta_D']:+.6e}, signe {r['sign']}.")
    lines += [
        "",
        "## Regle d'interpretation",
        "",
        "- La convergence est evaluee pour chaque ell fixe ; aucune limite ell -> 0 finie n'est revendiquee.",
        "- Si le creu n'excede pas deux fois la variation 512 -> 1024, la conclusion prudente du manuscrit est conservee.",
        "- I2 doit toujours etre rapporte : les minimums sont des proprietes de la paire geometrie-forcage.",
        "",
    ]
    (OUT_DATA / "README_campaign_C.md").write_text("\n".join(lines),
                                                    encoding="utf-8")


def main() -> int:
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    t0 = time.time()
    OUT_DATA.mkdir(parents=True, exist_ok=True)
    rows = []
    for n, re, ell, N in C_CASES:
        p = find_case(n, re, ell, N)
        field = CB.make_field(p, "regularized_lid", "campaign_C")
        rows.append(analyse_case(field))
    print(f"[C] analysed {len(rows)} final fields", flush=True)

    res = resolution_pairs(rows)
    geo = geometry_pairs(rows)
    stab = minimum_stability(rows, res)
    uniform = uniform_comparison()

    write_csv(OUT_DATA / "campaign_c_dissipation.csv", rows, [
        "scheme", "source", "n", "Re", "N", "ell_over_Lc", "ell", "L_lid",
        "I2", "I2_over_U2", "U_lid", "nu_lbm", "tau_lbm", "h",
        "D_full", "q_full", "n_valid", "D_core", "A_core", "q_core"])
    write_csv(OUT_DATA / "campaign_c_resolution_pairs.csv", res, [
        "n", "Re", "ell_over_Lc", "D_lo_full", "D_hi_full",
        "rel_change_full", "D_lo_core", "D_hi_core", "rel_change_core",
        "I2_lo", "I2_hi"])
    write_csv(OUT_DATA / "campaign_c_geometry_pairs.csv", geo, [
        "N", "ell_over_Lc", "n_i", "n_j", "D_i", "D_j", "delta_D",
        "ratio", "sign"])
    write_csv(OUT_DATA / "campaign_c_minimum_stability.csv", stab, [
        "N", "ell_over_Lc", "n_min", "D_min", "n_runner_up", "D_runner_up",
        "gap_rel", "max_rel_resolution_change", "identifiable"])
    write_csv(OUT_DATA / "campaign_c_uniform_comparison.csv", uniform, [
        "n", "Re", "N", "scheme", "source", "D_full", "ell_over_Lc"])

    make_figures(rows, res, geo, uniform)
    write_report(rows, res, geo, stab)
    print(f"[C] res={len(res)} geo={len(geo)} stab={len(stab)} "
          f"uniform={len(uniform)}", flush=True)
    print(f"[C] done in {time.time()-t0:.1f}s -> {OUT_DATA}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

# -*- coding: utf-8 -*-
"""Spatial-convergence study on two n-triplets of diffusive LBM fields.

Branch B (diffusive lid), Re = 1000, n = 2 and n = 8, N = 256 / 512 / 728.
No LBM run is performed and no archived field is modified: the six NPZ files
are opened read-only and their SHA-256 is checked before and after.

Definitions are taken verbatim from the already-published revision tooling:

  * ``campaign_a_fixed_support`` (imported, not copied) provides
    ``strain_density``, ``outside_junction_disks``, ``analyse_field``,
    ``boundary_tree``, ``gradient_valid_mask`` and the constants
    ``L_C_DEFAULT``, ``JUNCTIONS``, ``DELTA_FRACTIONS``, ``R0_VALUES``.
  * ``E_k`` and ``psi_max`` follow ``verify_final_state.observables`` /
    ``verify_final_state.psi_max`` exactly (same formulas, same normalized
    velocity convention), reproduced here without importing the solver.

Outputs go exclusively to
``corrections for reviewer/PH13_revision_data/data/spatial_triplets_2026-12-09``.
"""
from __future__ import annotations

import csv
import hashlib
import math
import sys
from pathlib import Path

import numpy as np

# ---------------------------------------------------------------------------
# Repo layout
# ---------------------------------------------------------------------------
CORR = Path(__file__).resolve().parent.parent.parent   # .../PH13_revision_data
PKG = CORR                                           # PH13_revision_data
ROOT = CORR.parent.parent                            # "GIRVD (revised)"
DATA_ROOT = ROOT / "05_dataset"
SCRIPTS = CORR / "scripts" / "final_revision"
OUT = Path(__file__).resolve().parent                # this new folder

for p in (str(SCRIPTS), str(ROOT / "01_geometry")):
    if p not in sys.path:
        sys.path.insert(0, p)

import campaign_a_fixed_support as CA  # noqa: E402

FOCUS_DELTA_FRACTION = 0.05
FOCUS_R0 = 0.0625
FS_GCI = 1.25

# R_u,max of the certification audit, per (n, N).  Provided with the task.
RU_AUDIT = {
    (2.0, 256): 9.935e-9,
    (8.0, 256): 9.825e-9,
    (2.0, 512): 9.911e-9,
    (8.0, 512): 9.874e-9,
    (2.0, 728): 6.149e-9,
    (8.0, 728): 6.836e-9,
}

# (n, N, filename)
CASES = [
    (2.0, 256, "data_diffusive_N256/se_n2p0_Re1000_N256_diffusive.npz"),
    (8.0, 256, "data_diffusive_N256/se_n8p0_Re1000_N256_diffusive.npz"),
    (2.0, 512, "data_diffusive_N512/se_n2p0_Re1000_N512_diffusive.npz"),
    (8.0, 512, "data_diffusive_N512/se_n8p0_Re1000_N512_diffusive.npz"),
    (2.0, 728, "data_diffusive_N728/se_n2p0_Re1000_N728_diffusive_ext1.npz"),
    (8.0, 728, "data_diffusive_N728/se_n8p0_Re1000_N728_diffusive_ext1.npz"),
]
NS = (256, 512, 728)
GEOMS = (2.0, 8.0)

OBSERVABLES = ("D_total", "D_wall", "D_core", "d_core", "E_k", "psi_max")

DEFINITIONS = {
    "D_total": "D_base = 2*sum_{M_r0}(S:S/Re)*h^2, M_r0 = valid & outside the two "
               "junction disks (r0=0.0625); equals D_wall+D_core",
    "D_wall": "2*sum_{M_r0 & dist<=delta}(S:S/Re)*h^2, delta=0.05*L_c, L_c=2",
    "D_core": "2*sum_{M_r0 & dist>delta}(S:S/Re)*h^2, delta=0.05*L_c, L_c=2",
    "A_core": "count(M_r0 & dist>delta)*h^2 (equivalent core area)",
    "d_core": "D_core / A_core (mean dissipation density on the core support; "
              "formerly labelled D/A, ambiguous)",
    "E_k": "0.5*sum_fluid(ux^2+uy^2)*h^2 with ux,uy the archived normalized "
           "velocity (same formula as verify_final_state.observables)",
    "psi_max": "max_fluid|psi|, psi row-wise cumsum of -uy*h (same code as "
               "verify_final_state.psi_max)",
}


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def psi_max(fluid: np.ndarray, uy_norm: np.ndarray, h: float) -> float:
    """Exact copy of verify_final_state.psi_max (no solver involved)."""
    out = np.zeros(fluid.shape, dtype=np.float64)
    for i in range(fluid.shape[0]):
        idx = np.flatnonzero(fluid[i])
        if idx.size == 0:
            continue
        vals = -uy_norm[i, idx] * h
        out[i, idx] = np.cumsum(vals) - vals[0]
    return float(np.max(np.abs(out[fluid]))) if np.any(fluid) else float("nan")


def load_case(n: float, N: int, rel: str) -> dict:
    path = DATA_ROOT / rel
    with np.load(path, allow_pickle=False) as z:
        ux = np.asarray(z["ux"], dtype=float)
        uy = np.asarray(z["uy"], dtype=float)
        fluid = np.asarray(z["fluid"], dtype=bool)
        X = np.asarray(z["X"], dtype=float)
        Y = np.asarray(z["Y"], dtype=float)
        U_lid = float(z["U_lid"])
        nu_lbm = float(z["nu_lbm"])
        tau_lbm = float(z["tau_lbm"])
        Re = float(z["Re"])
        Nz = int(z["N"])
        nz = float(z["n"])
    assert Nz == N and abs(nz - n) < 1e-12, (rel, Nz, nz)
    return {
        "path": path, "rel": rel, "n": n, "Re": Re, "N": N,
        "U_lid": U_lid, "nu_lbm": nu_lbm, "tau_lbm": tau_lbm,
        "L_c": CA.L_C_DEFAULT, "a": 1.0, "b": 1.0,
        "scheme": "diffusive", "primary": 1, "analysis_eligible": 1,
        "ux": ux, "uy": uy, "fluid": fluid, "X": X, "Y": Y,
    }


def focal_rows(field: dict, rows: list[dict]) -> dict:
    """Extract focal values at delta/Lc=0.05, r0=0.0625 plus global E_k/psi."""
    h = 2.0 / (field["N"] - 1)
    fluid = field["fluid"]
    e_k = float(0.5 * np.sum(field["ux"][fluid] ** 2
                            + field["uy"][fluid] ** 2) * h * h)
    psi = psi_max(fluid, field["uy"], h)
    focal = next(r for r in rows
                 if abs(r["delta_fraction"] - FOCUS_DELTA_FRACTION) < 1e-15
                 and abs(r["r0"] - FOCUS_R0) < 1e-15)
    a_core = focal["A_core"]
    return {
        "n": field["n"], "N": field["N"], "h": h,
        "D_total": focal["D_base"],
        "D_wall": focal["D_wall"],
        "D_core": focal["D_core"],
        "A_total": focal["A_wall"] + focal["A_core"],
        "A_core": a_core,
        "A_wall": focal["A_wall"],
        "d_core": focal["D_core"] / a_core if a_core > 0 else float("nan"),
        "E_k": e_k,
        "psi_max": psi,
        "additivity_residual": focal["additivity_residual"],
    }


# ---------------------------------------------------------------------------
# Convergence
# ---------------------------------------------------------------------------
def richardson_ratio(p: float, r12: float, r23: float) -> float:
    return (r12 ** p - 1.0) / (1.0 - r23 ** (-p))


def apparent_order(q: dict[int, float]) -> dict:
    q1, q2, q3 = q[256], q[512], q[728]
    r12 = (512 - 1) / (256 - 1)
    r23 = (728 - 1) / (512 - 1)
    d12 = abs(q2 - q1) / abs(q2) if q2 != 0 else float("nan")
    d23 = abs(q3 - q2) / abs(q3) if q3 != 0 else float("nan")
    out = {"Q256": q1, "Q512": q2, "Q728": q3,
           "Delta12": d12, "Delta23": d23,
           "p_app": float("nan"), "p_valid": 0,
           "phi_ext": float("nan"), "GCI": float("nan"),
           "GCI_status": "GCI non justifié", "GCI_reason": ""}
    mono = (q2 - q1) * (q3 - q2) > 0.0
    out["monotone"] = int(mono)
    if not np.isfinite(d12) or not np.isfinite(d23) or d23 == 0.0:
        out["GCI_reason"] = ("Delta23 nul ou non fini"
                            if d23 == 0.0 else "difference non finie")
        return out
    R = d12 / d23

    def g(p):
        return richardson_ratio(p, r12, r23) - R

    lo, hi = 0.1, 8.0
    if not (np.isfinite(g(lo)) and np.isfinite(g(hi))) or g(lo) * g(hi) > 0.0:
        out["GCI_reason"] = "aucune racine p dans [0.1,8]"
        return out
    from scipy.optimize import brentq
    p = float(brentq(g, lo, hi, xtol=1e-14, rtol=1e-14, maxiter=200))
    out["p_app"] = p
    out["p_valid"] = 1
    if mono and abs(q3) > 0:
        out["phi_ext"] = q3 + (q3 - q2) / (r23 ** p - 1.0)
    if not mono:
        out["GCI_reason"] = "suite non monotone"
        return out
    if not (0.3 <= p <= 6.0):
        out["GCI_reason"] = f"p apparent hors [0.3,6] (p={p:.3f})"
        return out
    gap = r23 ** p - 1.0
    out["GCI"] = FS_GCI * d23 / gap if gap != 0 else float("nan")
    out["GCI_status"] = "GCI justifié"
    out["GCI_reason"] = "suite monotone, p dans [0.3,6]"
    return out


# ---------------------------------------------------------------------------
# Writers
# ---------------------------------------------------------------------------
def fmt(x, nd=6):
    if x is None or (isinstance(x, float) and not np.isfinite(x)):
        return ""
    if isinstance(x, (int, np.integer)):
        return str(int(x))
    return f"{x:.{nd}e}"


def write_table1(focal: dict, full_rows: list[dict], path_csv: Path):
    fields = ["n", "N", "h", "r0", "delta_fraction", "delta", "D_total",
              "D_wall", "D_core", "A_total", "A_core", "A_wall", "d_core",
              "E_k", "psi_max", "additivity_residual"]
    with path_csv.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        for r in full_rows:
            f = focal[(r["n"], r["N"])]
            w.writerow({
                "n": r["n"], "N": r["N"], "h": r["h"], "r0": r["r0"],
                "delta_fraction": r["delta_fraction"], "delta": r["delta"],
                "D_total": r["D_base"], "D_wall": r["D_wall"],
                "D_core": r["D_core"], "A_total": r["A_wall"] + r["A_core"],
                "A_core": r["A_core"], "A_wall": r["A_wall"],
                "d_core": (r["D_core"] / r["A_core"]
                             if r["A_core"] > 0 else float("nan")),
                "E_k": f["E_k"], "psi_max": f["psi_max"],
                "additivity_residual": r["additivity_residual"],
            })


def write_table2(conv: dict, path_csv: Path):
    fields = ["n", "observable", "Q256", "Q512", "Q728", "Delta12", "Delta23",
              "monotone", "p_app", "p_valid", "phi_ext", "GCI", "GCI_status",
              "GCI_reason"]
    with path_csv.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        for n in GEOMS:
            for obs in OBSERVABLES:
                c = conv[(n, obs)]
                row = {"n": n, "observable": obs}
                for k in fields[2:]:
                    row[k] = c[k]
                w.writerow(row)


SUPPORT_TEXT = {
    "D_total": "M_r0 complet (r0=0.0625), sans coupe delta",
    "D_wall": "M_r0 inter d(delta)<=0.1",
    "D_core": "M_r0 inter d(delta)>0.1",
    "A_core": "M_r0 inter d(delta)>0.1",
    "d_core": "M_r0 inter d(delta)>0.1",
    "E_k": "domaine fluide complet",
    "psi_max": "domaine fluide complet",
}


def write_provenance(focal: dict, hashes: dict, path_csv: Path):
    fields = ["geometry_n", "N", "npz_relpath", "sha256_before", "sha256_after",
              "sha256_unchanged", "R_u_max_audit", "support",
              "delta_over_Lc", "r0", "observable", "value", "definition"]
    with path_csv.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        for n, N, rel in CASES:
            f = focal[(n, N)]
            for obs in ("D_total", "D_wall", "D_core", "A_core", "d_core",
                        "E_k", "psi_max"):
                w.writerow({
                    "geometry_n": n, "N": N, "npz_relpath": rel,
                    "sha256_before": hashes[(n, N)]["before"],
                    "sha256_after": hashes[(n, N)]["after"],
                    "sha256_unchanged": int(
                        hashes[(n, N)]["before"] == hashes[(n, N)]["after"]),
                    "R_u_max_audit": RU_AUDIT[(n, N)],
                    "support": SUPPORT_TEXT[obs],
                    "delta_over_Lc": (FOCUS_DELTA_FRACTION
                                      if obs not in ("D_total", "E_k",
                                                     "psi_max") else ""),
                    "r0": FOCUS_R0,
                    "observable": obs, "value": f[obs],
                    "definition": DEFINITIONS[obs],
                })


def md_table1(focal: dict, path_md: Path):
    lines = ["# Tableau 1 -- valeurs physiques aux trois resolutions",
             "",
             "Support focal : $\\delta/L_c=0.05$ ($\\delta=0.1$), $r_0=0.0625$, "
             "$h=2/(N-1)$. $d_{core}=D_{core}/A_{core}$ (anciennement note $D/A$).",
             ""]
    for n in GEOMS:
        lines.append(f"## Geometrie n = {n:g}")
        lines.append("")
        lines.append("| N | h | D_total | D_wall | D_core | A_core | d_core | E_k | psi_max |")
        lines.append("|---:|---:|---:|---:|---:|---:|---:|---:|---:|")
        for N in NS:
            f = focal[(n, N)]
            lines.append(
                f"| {N} | {f['h']:.6e} | {fmt(f['D_total'],4)} | "
                f"{fmt(f['D_wall'],4)} | {fmt(f['D_core'],4)} | "
                f"{f['A_core']:.6f} | {fmt(f['d_core'],4)} | "
                f"{fmt(f['E_k'],6)} | {fmt(f['psi_max'],6)} |")
        lines.append("")
    lines += ["Le tableau complet en $\\delta/L_c \\in \\{0.025,0.05,0.10\\}$ et "
              "$r_0 \\in \\{0,0.03125,0.0625,0.125,0.25\\}$ est dans "
              "`table1_values.csv` (une ligne par N, r0, delta/Lc).", ""]
    path_md.write_text("\n".join(lines), encoding="utf-8")


def md_table2(conv: dict, path_md: Path):
    lines = ["# Tableau 2 -- convergence spatiale",
             "",
             "$\\Delta_{12}=|Q_{512}-Q_{256}|/|Q_{512}|$, "
             "$\\Delta_{23}=|Q_{728}-Q_{512}|/|Q_{728}|$, "
             "$r_{12}=511/255$, $r_{23}=727/511$. "
             "Ordre apparent $p$ : racine de "
             "$|\\Delta_{12}|/|\\Delta_{23}|=(r_{12}^p-1)/(1-r_{23}^{-p})$ "
             "dans $[0.1,8]$. "
             "$\\varphi_{ext}=\\varphi_3+(\\varphi_3-\\varphi_2)/(r_{23}^p-1)$ "
             "(seulement si la suite est monotone et $p$ existe), "
             "$GCI=1.25\\,|\\Delta Q_{23}|/|\\varphi_3|/(r_{23}^p-1)"
             "=1.25\\,\\Delta_{23}/(r_{23}^p-1)$ seulement si la suite est "
             "monotone et $0.3\\le p\\le 6$.",
             ""]
    for n in GEOMS:
        lines.append(f"## Geometrie n = {n:g}")
        lines.append("")
        lines.append("| observable | Q256 | Q512 | Q728 | Delta12 | Delta23 | p | phi_ext | GCI | statut |")
        lines.append("|---|---:|---:|---:|---:|---:|---:|---:|---:|---|")
        for obs in OBSERVABLES:
            c = conv[(n, obs)]
            gci = fmt(c["GCI"], 4) if c["GCI_status"] == "GCI justifié" else "--"
            p = f"{c['p_app']:.3f}" if c["p_valid"] else "--"
            ext = fmt(c["phi_ext"], 5) if c["p_valid"] else "--"
            status = (c["GCI_status"] if c["GCI_status"] == "GCI justifié"
                      else f"non justifie ({c['GCI_reason']})")
            lines.append(
                f"| {obs} | {fmt(c['Q256'],5)} | {fmt(c['Q512'],5)} | "
                f"{fmt(c['Q728'],5)} | {fmt(c['Delta12'],3)} | "
                f"{fmt(c['Delta23'],3)} | {p} | {ext} | {gci} | {status} |")
        lines.append("")
    path_md.write_text("\n".join(lines), encoding="utf-8")


# ---------------------------------------------------------------------------
# Figures (300 dpi, black and white)
# ---------------------------------------------------------------------------
def _fig_style(ax):
    ax.grid(True, color="0.85", lw=0.6)
    ax.tick_params(labelsize=8)
    ax.set_xlabel("$N$", fontsize=9)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)


def make_figures(focal: dict):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    marks = {2.0: "o", 8.0: "s"}
    styles = {2.0: "-", 8.0: "--"}
    greys = {"D_wall": "0.55", "D_core": "0.05"}

    # fig1: D_total vs N
    fig, ax = plt.subplots(figsize=(4.8, 3.6))
    for n in GEOMS:
        ys = [focal[(n, N)]["D_total"] for N in NS]
        ax.plot(NS, ys, marker=marks[n], ls=styles[n], color="0.1", ms=6,
                mfc="white", label=f"n={n:g}")
    ax.set_ylabel("$D_{total}$", fontsize=9)
    ax.legend(fontsize=8, frameon=False)
    _fig_style(ax)
    fig.tight_layout()
    fig.savefig(OUT / "fig1_D_total_vs_N.png", dpi=300)
    plt.close(fig)

    # fig2: D_wall and D_core vs N
    fig, ax = plt.subplots(figsize=(4.8, 3.6))
    for n in GEOMS:
        for obs, ls in (("D_wall", ":"), ("D_core", "-")):
            ys = [focal[(n, N)][obs] for N in NS]
            ax.plot(NS, ys, marker=marks[n], ls=ls, color=greys[obs], ms=6,
                    mfc="white",
                    label=f"n={n:g}, {obs.replace('_', ' ')}")
    ax.set_ylabel("$D$", fontsize=9)
    ax.legend(fontsize=7, frameon=False, ncol=2)
    _fig_style(ax)
    fig.tight_layout()
    fig.savefig(OUT / "fig2_D_wall_D_core_vs_N.png", dpi=300)
    plt.close(fig)

    # fig3: d_core vs N
    fig, ax = plt.subplots(figsize=(4.8, 3.6))
    for n in GEOMS:
        ys = [focal[(n, N)]["d_core"] for N in NS]
        ax.plot(NS, ys, marker=marks[n], ls=styles[n], color="0.1", ms=6,
                mfc="white", label=f"n={n:g}")
    ax.set_ylabel("$d_{core}=D_{core}/A_{core}$", fontsize=9)
    ax.legend(fontsize=8, frameon=False)
    _fig_style(ax)
    fig.tight_layout()
    fig.savefig(OUT / "fig3_d_core_vs_N.png", dpi=300)
    plt.close(fig)


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    hashes = {}
    for n, N, rel in CASES:
        path = DATA_ROOT / rel
        hashes[(n, N)] = {"before": sha256(path), "after": None}

    focal, full_rows = {}, []
    for n, N, rel in CASES:
        field = load_case(n, N, rel)
        rows = CA.analyse_field(field)
        full_rows.extend(rows)
        focal[(n, N)] = focal_rows(field, rows)
        f = focal[(n, N)]
        print(f"[triplet] n={n:g} N={N} D_total={f['D_total']:.6e} "
              f"D_wall={f['D_wall']:.6e} D_core={f['D_core']:.6e} "
              f"d_core={f['d_core']:.6e} E_k={f['E_k']:.6e} "
              f"psi_max={f['psi_max']:.6e} "
              f"add_res={f['additivity_residual']:.2e}", flush=True)

    # convergence
    conv = {}
    for n in GEOMS:
        for obs in OBSERVABLES:
            q = {N: focal[(n, N)][obs] for N in NS}
            conv[(n, obs)] = apparent_order(q)
            c = conv[(n, obs)]
            print(f"[conv] n={n:g} {obs:8s} D12={c['Delta12']:.4e} "
                  f"D23={c['Delta23']:.4e} p={c['p_app']:.4f} "
                  f"GCI={c['GCI']:.4e} ({c['GCI_status']}"
                  f"{': ' + c['GCI_reason'] if c['GCI_reason'] else ''})",
                  flush=True)

    # hashes after
    for n, N, rel in CASES:
        hashes[(n, N)]["after"] = sha256(DATA_ROOT / rel)

    write_table1(focal, full_rows, OUT / "table1_values.csv")
    md_table1(focal, OUT / "table1_values.md")
    write_table2(conv, OUT / "table2_convergence.csv")
    md_table2(conv, OUT / "table2_convergence.md")
    write_provenance(focal, hashes, OUT / "provenance_triplets.csv")
    make_figures(focal)

    changed = [k for k, v in hashes.items() if v["before"] != v["after"]]
    print(f"[triplet] SHA-256 unchanged: {not changed} ({len(hashes)} files)",
          flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

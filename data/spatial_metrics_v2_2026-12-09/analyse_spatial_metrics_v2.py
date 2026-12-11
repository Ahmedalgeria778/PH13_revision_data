# -*- coding: utf-8 -*-
"""Spatial metrics v2 -- d_core and d_mask on the six archived triplet fields.

Branch B (diffusive lid), Re = 1000, n = 2 and n = 8, N = 256 / 512 / 728.
No LBM run is performed: the six NPZ files are opened read-only and their
SHA-256 is checked before and after.  The n = 4, N = 728 field is not read.

Two observables
---------------
d_core = D_core / A_core, the mean dissipation density on the core support
         M_{delta,r0} (delta/Lc = 0.05, r0 = 0.0625), as in the v1 triplet study
         (formerly mislabelled "D/A").

d_mask = D_mask / A_mask, the mean dissipation density on the canonical full
         integration mask M = gradient_valid_mask(fluid) (r0 = 0), with
             A_mask = card(M) * h^2,
             D_mask = 2 * sum_M (S_lbm:S_lbm / Re) * h^2.
         This is the convention of the manuscript / referee #4.3, implemented in
         ``corrections for reviewer/PH13_revision_data/scripts/core_wall/
         core_wall_budget.py`` and in ``05_dataset/verify_final_state.py``
         (``A_mask`` there is the area of the gradient-valid mask).

D_total / A_total at r0 = 0.0625 is reported only as an indicative extra
column; it is NOT d_mask and must not be substituted for it.

Outputs (this folder):
    triplet_metrics_core_v2.csv
    triplet_metrics_mask.csv
    spatial_metrics_provenance.csv
    spatial_metrics_comparison.md
    fig_d_core_convergence.png
    fig_d_mask_convergence.png
    fig_sensitivity_core_vs_mask.png
    README.md

Run from this folder:  py -3 analyse_spatial_metrics_v2.py
"""
from __future__ import annotations

import csv
import hashlib
import json
import math
import sys
from pathlib import Path

import numpy as np

# ---------------------------------------------------------------------------
# Repo layout (read-only inputs)
# ---------------------------------------------------------------------------
OUT = Path(__file__).resolve().parent
ROOT = OUT.parents[3]                      # "GIRVD (revised)"
assert (ROOT / "05_dataset").is_dir(), ROOT
DATA_ROOT = ROOT / "05_dataset"
SCRIPTS = (ROOT / "corrections for reviewer" / "PH13_revision_data"
           / "scripts" / "final_revision")
for p in (str(SCRIPTS), str(ROOT / "01_geometry")):
    if p not in sys.path:
        sys.path.insert(0, p)

import campaign_a_fixed_support as CA  # noqa: E402

FOCUS_DELTA_FRACTION = 0.05
FOCUS_R0 = 0.0625
FS_GCI = 1.25

# The six archived fields of the triplet study (same list as the v1 README).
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

# Production N=256 field used only as an external validation of the canonical
# mask formula against the published manuscript value (read-only).
CROSSCHECK = (2.0, 1000.0, 256, "data_conv256/se_n2p0_Re1000_N256.npz")
CROSSCHECK_MANUSCRIPT_DMASK_OVER_A = 0.01028948132725264  # core_wall_budget.csv


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def load_case(n: float, N: int, rel: str) -> dict:
    path = DATA_ROOT / rel
    with np.load(path, allow_pickle=False) as z:
        field = {
            "path": path, "rel": rel, "n": n, "N": N,
            "Re": float(z["Re"]),
            "U_lid": float(z["U_lid"]),
            "nu_lbm": float(z["nu_lbm"]),
            "tau_lbm": float(z["tau_lbm"]),
            "ux": np.asarray(z["ux"], dtype=float),
            "uy": np.asarray(z["uy"], dtype=float),
            "fluid": np.asarray(z["fluid"], dtype=bool),
            "X": np.asarray(z["X"], dtype=float),
            "Y": np.asarray(z["Y"], dtype=float),
            "L_c": CA.L_C_DEFAULT, "a": 1.0, "b": 1.0,
            "scheme": "diffusive", "primary": 1, "analysis_eligible": 1,
        }
        meta = json.loads(str(z["_meta"])) if "_meta" in z.files else {}
    assert int(field["N"]) == N and abs(field["n"] - n) < 1e-12
    return field, meta


def mask_metrics(field: dict) -> dict:
    """Canonical full-mask metrics + an independent recomputation."""
    h = 2.0 / (field["N"] - 1)
    fluid = field["fluid"]
    valid = CA.gradient_valid_mask(fluid)
    phi, valid_ca, _, h_ca = CA.strain_density(field)
    assert h_ca == h and np.array_equal(valid, valid_ca)
    cell = h * h
    n_cells = int(np.count_nonzero(valid))
    a_mask = float(n_cells) * cell
    d_mask = 2.0 * float(np.sum(phi[valid])) * cell

    # Independent implementation: np.gradient (interior values are the same
    # centred differences) + the manuscript strain formula.
    ux, uy, Re = field["ux"], field["uy"], field["Re"]
    gx = np.gradient(ux, h, axis=1)
    gy = np.gradient(ux, h, axis=0)
    vx = np.gradient(uy, h, axis=1)
    vy = np.gradient(uy, h, axis=0)
    ss = 2.0 * gx ** 2 + 2.0 * vy ** 2 + (gy + vx) ** 2
    d_mask_indep = 2.0 * float(np.sum((ss / Re)[valid])) * cell

    return {"h": h, "n_fluid": int(np.count_nonzero(fluid)),
            "n_cells_mask": n_cells, "A_mask": a_mask, "D_mask": d_mask,
            "d_mask": d_mask / a_mask,
            "D_mask_indep": d_mask_indep,
            "relerr_D_mask_indep": abs(d_mask_indep - d_mask) / d_mask}


def find_focal(rows: list[dict]) -> dict:
    return next(r for r in rows
                if abs(r["delta_fraction"] - FOCUS_DELTA_FRACTION) < 1e-15
                and abs(r["r0"] - FOCUS_R0) < 1e-15)


def find_r0_zero(rows: list[dict]) -> dict:
    return next(r for r in rows
                if abs(r["delta_fraction"] - FOCUS_DELTA_FRACTION) < 1e-15
                and r["r0"] == 0.0)


# ---------------------------------------------------------------------------
# Convergence (non-uniform refinement ratios from h = 2/(N-1))
# ---------------------------------------------------------------------------
def richardson_ratio(p: float, r12: float, r23: float) -> float:
    return (r12 ** p - 1.0) / (1.0 - r23 ** (-p))


def apparent_order(q: dict[int, float]) -> dict:
    q1, q2, q3 = q[256], q[512], q[728]
    # r is the real mesh ratio h_coarse / h_fine = (N_fine-1)/(N_coarse-1).
    r12 = (512 - 1) / (256 - 1)
    r23 = (728 - 1) / (512 - 1)
    d12 = abs(q2 - q1) / abs(q2) if q2 != 0 else float("nan")
    d23 = abs(q3 - q2) / abs(q3) if q3 != 0 else float("nan")
    out = {"Q256": q1, "Q512": q2, "Q728": q3, "r12": r12, "r23": r23,
           "Delta12": d12, "Delta23": d23,
           "p_app": float("nan"), "p_valid": 0,
           "phi_ext": float("nan"), "GCI": float("nan"),
           "GCI_status": "GCI non justifie", "GCI_reason": ""}
    mono = (q2 - q1) * (q3 - q2) > 0.0
    out["monotone"] = int(mono)
    if not np.isfinite(d12) or not np.isfinite(d23) or d23 == 0.0:
        out["GCI_reason"] = "Delta23 nul ou non fini"
        return out
    ratio = d12 / d23

    def g(p):
        return richardson_ratio(p, r12, r23) - ratio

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
    out["GCI_status"] = "GCI justifie"
    out["GCI_reason"] = "suite monotone, p dans [0.3,6]"
    return out


# ---------------------------------------------------------------------------
# Writers
# ---------------------------------------------------------------------------
def fmt(x, nd=6):
    if x is None or (isinstance(x, float) and not np.isfinite(x)):
        return ""
    return f"{x:.{nd}e}"


def write_csv(path: Path, fields: list[str], rows: list[dict]):
    with path.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        for r in rows:
            w.writerow({k: r.get(k, "") for k in fields})


def make_convergence_figure(focal: dict, obs: str, ylabel: str, path: Path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    marks = {2.0: "o", 8.0: "s"}
    styles = {2.0: "-", 8.0: "--"}
    fig, axes = plt.subplots(1, 2, figsize=(8.4, 3.5))
    ax = axes[0]
    for n in GEOMS:
        ys = [focal[(n, N)][obs] for N in NS]
        ax.plot(NS, ys, marker=marks[n], ls=styles[n], color="0.1", ms=6,
                mfc="white", label=f"n={n:g}")
    ax.set_ylabel(ylabel, fontsize=9)
    ax.set_xlabel("$N$", fontsize=9)
    ax.legend(fontsize=8, frameon=False)
    ax.grid(True, color="0.85", lw=0.6)
    ax.tick_params(labelsize=8)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)

    ax = axes[1]
    for n in GEOMS:
        ref = focal[(n, 728)][obs]
        ys = [abs(focal[(n, N)][obs] - ref) / abs(ref) * 100.0 for N in NS[:2]]
        ax.plot(NS[:2], ys, marker=marks[n], ls=styles[n], color="0.1", ms=6,
                mfc="white", label=f"n={n:g}")
    ax.set_yscale("log")
    ax.set_ylabel("$|Q_N-Q_{728}|/|Q_{728}|$  (%)", fontsize=9)
    ax.set_xlabel("$N$", fontsize=9)
    ax.set_xticks(list(NS[:2]))
    ax.legend(fontsize=8, frameon=False)
    ax.grid(True, color="0.85", lw=0.6, which="both")
    ax.tick_params(labelsize=8)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    fig.tight_layout()
    fig.savefig(path, dpi=300)
    plt.close(fig)


def make_sensitivity_figure(focal: dict, conv: dict, path: Path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 2, figsize=(8.8, 3.6))
    ax = axes[0]
    width = 0.18
    xs = np.arange(len(GEOMS))
    combos = [("d_core", "Delta12", "0.2", "////"),
              ("d_core", "Delta23", "0.2", ""),
              ("d_mask", "Delta12", "0.75", "////"),
              ("d_mask", "Delta23", "0.75", "")]
    for k, (obs, key, grey, hatch) in enumerate(combos):
        vals = [conv[(n, obs)][key] * 100.0 for n in GEOMS]
        ax.bar(xs + (k - 1.5) * width, vals, width, color=grey, hatch=hatch,
               edgecolor="black", lw=0.6,
               label=f"{obs}, {key.replace('Delta', 'Δ')}")
    ax.set_xticks(xs)
    ax.set_xticklabels([f"n={n:g}" for n in GEOMS])
    ax.set_ylabel("variation relative (%)", fontsize=9)
    ax.set_yscale("log")
    ax.legend(fontsize=6.5, frameon=False, ncol=2)
    ax.grid(True, color="0.85", lw=0.6, axis="y", which="both")
    ax.tick_params(labelsize=8)

    ax = axes[1]
    marks = {2.0: "o", 8.0: "s"}
    styles = {2.0: "-", 8.0: "--"}
    for n in GEOMS:
        for obs, grey in (("d_core", "0.15"), ("d_mask", "0.55")):
            ref = focal[(n, 728)][obs]
            ys = [focal[(n, N)][obs] / ref for N in NS]
            ax.plot(NS, ys, marker=marks[n], ls=styles[n], color=grey, ms=5,
                    mfc="white", label=f"{obs}, n={n:g}")
    ax.axhline(1.0, color="0.4", lw=0.7)
    ax.set_ylabel("$Q_N/Q_{728}$", fontsize=9)
    ax.set_xlabel("$N$", fontsize=9)
    ax.legend(fontsize=6.5, frameon=False, ncol=2)
    ax.grid(True, color="0.85", lw=0.6)
    ax.tick_params(labelsize=8)
    for a in axes:
        for s in ("top", "right"):
            a.spines[s].set_visible(False)
    fig.tight_layout()
    fig.savefig(path, dpi=300)
    plt.close(fig)


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main() -> int:
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    OUT.mkdir(parents=True, exist_ok=True)

    hashes = {}
    for n, N, rel in CASES:
        hashes[(n, N)] = {"before": sha256(DATA_ROOT / rel), "after": None}

    core_rows, mask_rows, prov_rows = [], [], []
    focal = {}
    for n, N, rel in CASES:
        field, meta = load_case(n, N, rel)
        mm = mask_metrics(field)
        rows = CA.analyse_field(field)
        foc = find_focal(rows)
        zero = find_r0_zero(rows)

        # Canonical checks on the same field.
        assert abs(zero["D_base"] - mm["D_mask"]) <= 1e-12 * mm["D_mask"]
        assert abs((zero["A_core"] + zero["A_wall"]) - mm["A_mask"]) <= 1e-12 * mm["A_mask"]
        assert abs((zero["D_core"] + zero["D_wall"]) - zero["D_base"]) <= 1e-12 * mm["D_mask"]

        d_core = foc["D_core"] / foc["A_core"]
        a_total = foc["A_wall"] + foc["A_core"]
        d_total_ind = foc["D_base"] / a_total
        f_wall = zero["D_wall"] / mm["D_mask"]

        last = (meta or {}).get("last", {})
        d_meta = float(last.get("dissipation", float("nan")))
        nv_meta = int(last.get("n_valid", -1))

        focal[(n, N)] = {
            "n": n, "N": N, "h": mm["h"], "Re": field["Re"],
            "d_core": d_core, "D_core": foc["D_core"], "A_core": foc["A_core"],
            "d_mask": mm["d_mask"], "D_mask": mm["D_mask"],
            "A_mask": mm["A_mask"],
            "d_total_indicative": d_total_ind,
            "D_total": foc["D_base"], "A_total": a_total,
        }

        core_rows.append({
            "n": n, "N": N, "h": mm["h"], "Re": field["Re"],
            "npz_relpath": rel, "sha256_npz": hashes[(n, N)]["before"],
            "delta_over_Lc": FOCUS_DELTA_FRACTION, "r0": FOCUS_R0,
            "support": "M_delta,r0 = M_valid & outside junction disks(r0) & dist>delta",
            "n_cells_core": int(round(foc["A_core"] / (mm["h"] ** 2))),
            "A_core": foc["A_core"], "D_core": foc["D_core"],
            "d_core": d_core,
        })
        mask_rows.append({
            "n": n, "N": N, "h": mm["h"], "Re": field["Re"],
            "npz_relpath": rel, "sha256_npz": hashes[(n, N)]["before"],
            "support": "M = gradient_valid_mask(fluid), r0=0",
            "n_fluid_cells": mm["n_fluid"],
            "A_fluid_indicative": mm["n_fluid"] * mm["h"] ** 2,
            "n_cells_mask": mm["n_cells_mask"], "A_mask": mm["A_mask"],
            "D_mask": mm["D_mask"], "d_mask": mm["d_mask"],
            "D_mask_independent": mm["D_mask_indep"],
            "relerr_D_mask_independent": mm["relerr_D_mask_indep"],
            "D_mask_solver_meta": d_meta, "n_valid_solver_meta": nv_meta,
            "relerr_D_mask_solver_meta": (
                abs(d_meta - mm["D_mask"]) / mm["D_mask"]
                if np.isfinite(d_meta) else float("nan")),
            "D_total_r0_0625_indicative": foc["D_base"],
            "A_total_r0_0625_indicative": a_total,
            "d_total_r0_0625_indicative": d_total_ind,
            "wall_fraction_of_D_mask": f_wall,
        })

        base = {"geometry_n": n, "N": N, "npz_relpath": rel,
                "sha256_before": hashes[(n, N)]["before"],
                "sha256_after": "",
                "sha256_unchanged": "",
                "h": mm["h"]}
        prov_rows.extend([
            dict(base, support_id="M", support_definition=(
                     "gradient_valid_mask(fluid): fluid nodes whose four nearest "
                     "neighbours are fluid (5-point centred gradient)"),
                 A_definition="card(M)*h^2",
                 observable="A_mask", value=mm["A_mask"],
                 formula="A_mask = card(M) * h^2",
                 source_implementation="core_wall_budget.py; verify_final_state.py"),
            dict(base, support_id="M", support_definition="same as above",
                 A_definition="card(M)*h^2",
                 observable="D_mask", value=mm["D_mask"],
                 formula="D_mask = 2*sum_M (S_lbm:S_lbm/Re) * h^2",
                 source_implementation="campaign_a_fixed_support.strain_density"),
            dict(base, support_id="M", support_definition="same as above",
                 A_definition="card(M)*h^2",
                 observable="d_mask", value=mm["d_mask"],
                 formula="d_mask = D_mask / A_mask",
                 source_implementation="this script (cross-checked by np.gradient)"),
            dict(base, support_id="M_delta,r0", support_definition=(
                     "M & {dist(x, Gamma_n) > delta} & outside junction disks(r0), "
                     "delta=0.05*L_c, r0=0.0625"),
                 A_definition="card(M_delta,r0)*h^2",
                 observable="A_core", value=foc["A_core"],
                 formula="A_core = card(M_delta,r0) * h^2",
                 source_implementation="campaign_a_fixed_support.analyse_field"),
            dict(base, support_id="M_delta,r0", support_definition="same as above",
                 A_definition="card(M_delta,r0)*h^2",
                 observable="D_core", value=foc["D_core"],
                 formula="D_core = 2*sum_{M_delta,r0} (S_lbm:S_lbm/Re) * h^2",
                 source_implementation="campaign_a_fixed_support.analyse_field"),
            dict(base, support_id="M_delta,r0", support_definition="same as above",
                 A_definition="card(M_delta,r0)*h^2",
                 observable="d_core", value=d_core,
                 formula="d_core = D_core / A_core",
                 source_implementation="campaign_a_fixed_support.analyse_field"),
            dict(base, support_id="M_r0", support_definition=(
                     "M & outside junction disks(r0), r0=0.0625 (no delta cut)"),
                 A_definition="card(M_r0)*h^2",
                 observable="D_total", value=foc["D_base"],
                 formula="D_total = 2*sum_{M_r0} (S_lbm:S_lbm/Re) * h^2",
                 source_implementation="campaign_a_fixed_support.analyse_field"),
            dict(base, support_id="M_r0", support_definition="same as above",
                 A_definition="card(M_r0)*h^2",
                 observable="A_total", value=a_total,
                 formula="A_total = (card(M_r0) * h^2) = A_wall + A_core",
                 source_implementation="campaign_a_fixed_support.analyse_field"),
            dict(base, support_id="M_r0", support_definition="same as above",
                 A_definition="card(M_r0)*h^2",
                 observable="d_total_indicative", value=d_total_ind,
                 formula="D_total / A_total (INDICATIVE, not d_mask)",
                 source_implementation="campaign_a_fixed_support.analyse_field"),
        ])
        print(f"[v2] n={n:g} N={N} A_mask={mm['A_mask']:.9f} "
              f"D_mask={mm['D_mask']:.9e} d_mask={mm['d_mask']:.9e} "
              f"d_core={d_core:.9e} d_total(indic)={d_total_ind:.9e} "
              f"relerr_indep={mm['relerr_D_mask_indep']:.2e} "
              f"meta_D={d_meta:.9e} meta_nv={nv_meta}", flush=True)

    # hashes after
    for n, N, rel in CASES:
        hashes[(n, N)]["after"] = sha256(DATA_ROOT / rel)
        for r in prov_rows:
            if r["geometry_n"] == n and r["N"] == N:
                r["sha256_after"] = hashes[(n, N)]["after"]
                r["sha256_unchanged"] = int(
                    hashes[(n, N)]["before"] == hashes[(n, N)]["after"])

    # convergence
    conv = {}
    for n in GEOMS:
        for obs in ("d_core", "d_mask", "D_mask", "A_mask",
                    "d_total_indicative"):
            conv[(n, obs)] = apparent_order({N: focal[(n, N)][obs] for N in NS})
            c = conv[(n, obs)]
            print(f"[conv] n={n:g} {obs:18s} D12={c['Delta12']:.4e} "
                  f"D23={c['Delta23']:.4e} p={c['p_app']:.4f} "
                  f"GCI={c['GCI']:.4e} ({c['GCI_status']})", flush=True)

    # external validation on the production field (not one of the six)
    nc, rec, ncc, relc = CROSSCHECK
    with np.load(DATA_ROOT / relc, allow_pickle=False) as z:
        fieldc = {"path": DATA_ROOT / relc, "rel": relc, "n": nc, "N": ncc,
                  "Re": rec, "U_lid": float(z["U_lid"]),
                  "nu_lbm": float(z["nu_lbm"]),
                  "tau_lbm": float(z["tau_lbm"]) if "tau_lbm" in z.files
                  else 0.5 + 3.0 * float(z["nu_lbm"]),
                  "ux": np.asarray(z["ux"], dtype=float),
                  "uy": np.asarray(z["uy"], dtype=float),
                  "fluid": np.asarray(z["fluid"], dtype=bool),
                  "X": np.asarray(z["X"], dtype=float),
                  "Y": np.asarray(z["Y"], dtype=float),
                  "L_c": CA.L_C_DEFAULT, "a": 1.0, "b": 1.0,
                  "scheme": "production", "primary": 1, "analysis_eligible": 1}
    mmc = mask_metrics(fieldc)
    crosscheck = {
        "npz_relpath": relc, "sha256": sha256(DATA_ROOT / relc),
        "n": nc, "Re": rec, "N": ncc,
        "A_mask": mmc["A_mask"], "D_mask": mmc["D_mask"],
        "d_mask": mmc["d_mask"],
        "manuscript_d_mask_over_A": CROSSCHECK_MANUSCRIPT_DMASK_OVER_A,
        "abs_diff": abs(mmc["d_mask"] - CROSSCHECK_MANUSCRIPT_DMASK_OVER_A),
        "relerr": (abs(mmc["d_mask"] - CROSSCHECK_MANUSCRIPT_DMASK_OVER_A)
                   / CROSSCHECK_MANUSCRIPT_DMASK_OVER_A),
    }
    print(f"[crosscheck] production n=2 N=256 d_mask={mmc['d_mask']:.12f} "
          f"vs manuscript {CROSSCHECK_MANUSCRIPT_DMASK_OVER_A:.12f} "
          f"(rel.err {crosscheck['relerr']:.2e})", flush=True)

    # ---- CSV outputs -----------------------------------------------------
    write_csv(OUT / "triplet_metrics_core_v2.csv",
              ["n", "N", "h", "Re", "npz_relpath", "sha256_npz",
               "delta_over_Lc", "r0", "support", "n_cells_core", "A_core",
               "D_core", "d_core"], core_rows)
    write_csv(OUT / "triplet_metrics_mask.csv",
              ["n", "N", "h", "Re", "npz_relpath", "sha256_npz", "support",
               "n_fluid_cells", "A_fluid_indicative", "n_cells_mask",
               "A_mask", "D_mask", "d_mask", "D_mask_independent",
               "relerr_D_mask_independent", "D_mask_solver_meta",
               "n_valid_solver_meta", "relerr_D_mask_solver_meta",
               "D_total_r0_0625_indicative",
               "A_total_r0_0625_indicative", "d_total_r0_0625_indicative",
               "wall_fraction_of_D_mask"], mask_rows)
    write_csv(OUT / "spatial_metrics_provenance.csv",
              ["geometry_n", "N", "npz_relpath", "sha256_before",
               "sha256_after", "sha256_unchanged", "h", "support_id",
               "support_definition", "A_definition", "observable", "value",
               "formula", "source_implementation"], prov_rows)

    # convergence CSV (all observables)
    conv_rows = []
    for n in GEOMS:
        for obs in ("d_core", "d_mask", "D_mask", "A_mask",
                    "d_total_indicative"):
            c = conv[(n, obs)]
            conv_rows.append(dict(n=n, observable=obs, **c))
    write_csv(OUT / "spatial_metrics_convergence.csv",
              ["n", "observable", "Q256", "Q512", "Q728", "r12", "r23",
               "Delta12", "Delta23", "monotone", "p_app", "p_valid",
               "phi_ext", "GCI", "GCI_status", "GCI_reason"], conv_rows)

    # ---- figures ---------------------------------------------------------
    make_convergence_figure(focal, "d_core",
                            "$d_{core}=D_{core}/A_{core}$",
                            OUT / "fig_d_core_convergence.png")
    make_convergence_figure(focal, "d_mask",
                            "$d_{mask}=D_{mask}/A_{mask}$",
                            OUT / "fig_d_mask_convergence.png")
    make_sensitivity_figure(focal, conv,
                            OUT / "fig_sensitivity_core_vs_mask.png")

    # ---- machine-readable summary for the MD -----------------------------
    summary = {
        "crosscheck": crosscheck,
        "conv": {f"{n:g}|{obs}": {k: (v if not isinstance(v, float)
                                      else (None if not np.isfinite(v) else v))
                                  for k, v in conv[(n, obs)].items()}
                 for n in GEOMS
                 for obs in ("d_core", "d_mask", "D_mask", "A_mask",
                             "d_total_indicative")},
        "focal": {f"{n:g}|{N}": focal[(n, N)] for n in GEOMS for N in NS},
    }
    (OUT / "spatial_metrics_summary.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8")

    changed = [k for k, v in hashes.items() if v["before"] != v["after"]]
    print(f"[v2] SHA-256 unchanged: {not changed} ({len(hashes)} files)",
          flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

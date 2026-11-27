# -*- coding: utf-8 -*-
"""Campagne B -- N=1024 fixed-support and junction diagnostics.

Answers: do the N=128..512 trends survive at N=1024?
  * fixed physical support D_delta,r0 for each new N=1024 field,
  * paired 512 -> 1024 changes with explicit scheme tags,
  * paired geometry differences Delta_2,4 and Delta_4,8 at N=1024,
  * junction annuli D_j(r,2r) against ln r and r|S|.

The N=1024 fields are produced by 05_dataset/generate_campaign_b_cases.py.
No frozen directory is written.  Archived N=512 fields are read-only.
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

ROOT = CA.ROOT
PKG = CA.PKG
DATA_ROOT = ROOT / "05_dataset"
B_DIR = DATA_ROOT / "data_diffusive_N1024"
OUT_DATA = PKG / "data" / "campaign_b"
OUT_FIG = PKG / "figures" / "campaign_b"

B_CASES = ((2.0, 1000.0), (4.0, 1000.0), (8.0, 1000.0), (4.0, 100.0))
N_TARGET = 1024
PREFERRED_512 = (
    "data_convHR", "data_corner", "data_convHR_extB", "data_conv256",
    "data_convHR_ext", "data_all190", "data", "data_re_ext",
    "data_re_ext_b", "data_refine", "data_refine_seed",
)


def n_token(n: float) -> str:
    return str(round(n, 2)).replace(".", "p")


def make_field(path: Path, scheme: str, tag: str) -> dict:
    required = ("ux", "uy", "fluid", "X", "Y", "N", "Re", "n")
    with np.load(path, allow_pickle=False) as z:
        if any(k not in z.files for k in required):
            raise ValueError(f"missing arrays in {path}")
        field = {
            "path": path,
            "rel": path.relative_to(ROOT).as_posix(),
            "scheme": scheme,
            "priority": 0,
            "primary": 1,
            "analysis_eligible": 1,
            "campaign_tag": tag,
            "n": float(CA._scalar(z, "n")),
            "Re": float(CA._scalar(z, "Re")),
            "N": int(CA._scalar(z, "N")),
            "U_lid": float(CA._scalar(z, "U_lid", float("nan"))),
            "nu_lbm": float(CA._scalar(z, "nu_lbm", float("nan"))),
            "L_c": float(CA._scalar(z, "L_c", CA.L_C_DEFAULT)),
            "a": float(CA._scalar(z, "a", 1.0)),
            "b": float(CA._scalar(z, "b", 1.0)),
            "ux": np.asarray(z["ux"], dtype=float),
            "uy": np.asarray(z["uy"], dtype=float),
            "fluid": np.asarray(z["fluid"], dtype=bool),
            "X": np.asarray(z["X"], dtype=float),
            "Y": np.asarray(z["Y"], dtype=float),
        }
        field["tau_lbm"] = float(CA._scalar(
            z, "tau_lbm", 0.5 + 3.0 * field["nu_lbm"]))
    return field


def find_b_field(n: float, re: float) -> Path:
    name = (f"se_n{n_token(n)}_Re{int(round(re))}_N{N_TARGET}"
            f"_diffusive.npz")
    path = B_DIR / name
    if not path.exists():
        raise FileNotFoundError(f"Campagne B final field missing: {path}")
    return path


def find_512_field(n: float, re: float, want_diffusive: bool = False) -> Path | None:
    nt = n_token(n)
    reint = int(round(re))
    if want_diffusive:
        p = (DATA_ROOT / "data_diffusive"
             / f"se_n{nt}_Re{reint}_N512_diffusive.npz")
        return p if p.exists() else None
    candidates = []
    for folder in DATA_ROOT.iterdir():
        if not folder.is_dir() or folder.name.startswith("_"):
            continue
        if folder.name in ("data_diffusive_N1024", "data_regularized_lid"):
            continue
        for p in folder.glob(f"*n{nt}_Re{reint}_N512.npz"):
            if "_ckpt" in p.name:
                continue
            try:
                rank = PREFERRED_512.index(folder.name)
            except ValueError:
                rank = len(PREFERRED_512)
            candidates.append((rank, p.name, p))
    if not candidates:
        return None
    candidates.sort()
    return candidates[0][2]


def analyse_tagged(field: dict) -> list[dict]:
    rows = CA.analyse_field(field)
    for r in rows:
        r["campaign_tag"] = field["campaign_tag"]
        r["source_tag"] = field["rel"]
    return rows


def annulus_tagged(field: dict) -> list[dict]:
    phi, valid, _, h = CA.strain_density(field)
    cell = h * h
    s_mag = np.sqrt(np.maximum(phi, 0.0) * field["Re"])
    out = []
    for j, (xj, yj) in enumerate(CA.JUNCTIONS):
        rj = np.hypot(field["X"] - xj, field["Y"] - yj)
        for r in CA.ANNULUS_RADII:
            ann = valid & (rj >= r) & (rj < 2.0 * r)
            count = int(np.count_nonzero(ann))
            if count == 0:
                continue
            out.append({
                "scheme": field["scheme"],
                "campaign_tag": field["campaign_tag"],
                "n": field["n"], "Re": field["Re"], "N": field["N"],
                "junction": "right" if j == 0 else "left",
                "r": r, "ln_r": math.log(r), "n_cells": count,
                "D_annulus": 2.0 * float(np.sum(phi[ann])) * cell,
                "mean_r_S": float(np.mean(r * s_mag[ann])),
                "max_r_S": float(np.max(r * s_mag[ann])),
                "source": field["rel"],
            })
    return out


def write_csv(path: Path, rows: list[dict], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        for r in rows:
            w.writerow({k: r.get(k, "") for k in fields})


def resolution_pairs(rows_b: list[dict], rows_ref: list[dict]) -> list[dict]:
    ref = {}
    for r in rows_ref:
        key = (round(r["n"], 9), r["Re"], r["delta_fraction"], r["r0"])
        ref.setdefault(key, []).append(r)
    out = []
    for b in rows_b:
        key = (round(b["n"], 9), b["Re"], b["delta_fraction"], b["r0"])
        for r in ref.get(key, []):
            out.append({
                "n": b["n"], "Re": b["Re"], "N_lo": r["N"],
                "N_hi": b["N"], "delta_fraction": b["delta_fraction"],
                "delta": b["delta"], "r0": b["r0"],
                "scheme_lo": r["scheme"], "scheme_hi": b["scheme"],
                "source_lo": r["source_tag"], "source_hi": b["source_tag"],
                "D_lo": r["D_core"], "D_hi": b["D_core"],
                "rel_change": b["D_core"] / r["D_core"] - 1.0,
                "abs_change": b["D_core"] - r["D_core"],
                "q_lo": r["q_core"], "q_hi": b["q_core"],
                "rel_change_q": b["q_core"] / r["q_core"] - 1.0,
            })
    out.sort(key=lambda r: (r["Re"], r["n"], r["delta_fraction"], r["r0"],
                            r["scheme_lo"]))
    return out


def geometry_pairs(rows_b: list[dict], paired_a_path: Path) -> list[dict]:
    by_case = defaultdict(dict)
    for r in rows_b:
        if r["Re"] != 1000.0:
            continue
        key = (r["delta_fraction"], r["r0"])
        by_case[key][round(r["n"], 9)] = r["D_core"]

    signs_512 = {}
    if paired_a_path.exists():
        with paired_a_path.open(newline="", encoding="utf-8") as fh:
            for row in csv.DictReader(fh):
                if (row["N"] != "512" or row["pair_kind"] != "focus"
                        or row["Re"] != "1000.0"):
                    continue
                key = (float(row["delta_fraction"]), float(row["r0"]),
                       float(row["n_i"]), float(row["n_j"]))
                signs_512[key] = row["sign"]

    out = []
    for key, by_n in by_case.items():
        frac, r0 = key
        for ni, nj in ((2.0, 4.0), (4.0, 8.0), (2.0, 8.0)):
            if ni not in by_n or nj not in by_n:
                continue
            di, dj = by_n[ni], by_n[nj]
            s512 = signs_512.get((frac, r0, ni, nj), "n/a")
            s1024 = "+" if di > dj else ("-" if di < dj else "0")
            out.append({
                "Re": 1000.0, "N": N_TARGET, "delta_fraction": frac,
                "delta": CA.L_C_DEFAULT * frac, "r0": r0,
                "n_i": ni, "n_j": nj, "D_i": di, "D_j": dj,
                "delta_D": di - dj, "ratio": di / dj if dj else float("nan"),
                "sign_1024": s1024, "sign_512": s512,
                "sign_stable": int(s512 == s1024),
            })
    out.sort(key=lambda r: (r["delta_fraction"], r["r0"], r["n_i"], r["n_j"]))
    return out


def minimum_stability(rows_b: list[dict], res_pairs: list[dict]) -> list[dict]:
    spread = defaultdict(list)
    for p in res_pairs:
        spread[(p["Re"], round(p["n"], 9), p["delta_fraction"],
                p["r0"])].append(abs(p["rel_change"]))
    grouped = defaultdict(dict)
    for r in rows_b:
        key = (r["Re"], r["delta_fraction"], r["r0"])
        grouped[key][round(r["n"], 9)] = r["D_core"]
    out = []
    for key, by_n in grouped.items():
        if len(by_n) < 2:
            continue
        re, frac, r0 = key
        ordered = sorted(by_n.items(), key=lambda t: t[1])
        (n1, d1), (n2, d2) = ordered[:2]
        u = max([abs(v) for k in ((re, n1, frac, r0), (re, n2, frac, r0))
                 for v in spread.get(k, [0.0])] or [0.0])
        gap = d2 - d1
        out.append({
            "Re": re, "N": N_TARGET, "delta_fraction": frac, "r0": r0,
            "n_min": n1, "D_min": d1, "n_runner_up": n2, "D_runner_up": d2,
            "gap_abs": gap, "gap_rel": gap / d1 if d1 else float("nan"),
            "max_rel_resolution_change": u,
            "identifiable": int(math.isfinite(u) and gap / d1 > 2.0 * u),
        })
    out.sort(key=lambda r: (r["Re"], r["delta_fraction"], r["r0"]))
    return out


def make_figures(rows_b, geo, annuli) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    OUT_FIG.mkdir(parents=True, exist_ok=True)
    markers = {2.0: "o", 4.0: "s", 8.0: "^"}

    fig, ax = plt.subplots(figsize=(5.0, 3.4))
    for n in (2.0, 4.0, 8.0):
        vals = [r for r in rows_b if (r["Re"] == 1000.0 and r["n"] == n
                and r["delta_fraction"] == 0.05 and r["r0"] == 0.0625)]
        if vals:
            ax.plot([r["N"] for r in vals], [r["D_core"] for r in vals],
                    marker=markers[n], ls="-", color="0.2", label=f"n={n:g}")
    ax.set_xscale("log", base=2)
    ax.set_xlabel("N")
    ax.set_ylabel(r"$D_{\mathrm{core}}$")
    ax.legend(frameon=False, fontsize=8)
    CA._style_axis(ax)
    fig.tight_layout()
    fig.savefig(OUT_FIG / "fig_campaign_b_core_resolution.png", dpi=180)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(5.0, 3.4))
    for (ni, nj), mk, ls in (((2.0, 4.0), "o", "-"),
                             ((4.0, 8.0), "s", "--"),
                             ((2.0, 8.0), "^", "-.")):
        vals = [r for r in geo if r["n_i"] == ni and r["n_j"] == nj
                and r["delta_fraction"] == 0.05]
        vals.sort(key=lambda r: r["r0"])
        if vals:
            ax.plot([r["r0"] for r in vals], [r["delta_D"] for r in vals],
                    marker=mk, ls=ls, color="0.25", label=f"{ni:g}-{nj:g}")
    ax.axhline(0.0, color="0.6", lw=0.7)
    ax.set_xlabel(r"$r_0$")
    ax.set_xscale("log", base=2)
    ax.set_ylabel(r"$D_{\mathrm{core}}(n_i)-D_{\mathrm{core}}(n_j)$")
    ax.legend(frameon=False, fontsize=8)
    CA._style_axis(ax)
    fig.tight_layout()
    fig.savefig(OUT_FIG / "fig_campaign_b_geometry_differences.png", dpi=180)
    plt.close(fig)

    fig, axes = plt.subplots(1, 2, figsize=(8.0, 3.4))
    for ax, key, ylab in zip(axes, ("D_annulus", "mean_r_S"),
                             (r"$D_j(r,2r)$", r"$r|\mathbf S|$")):
        for n, mk in ((2.0, "o"), (4.0, "s"), (8.0, "^")):
            vals = [a for a in annuli if a["N"] == N_TARGET
                    and a["Re"] == 1000.0 and a["n"] == n
                    and a["junction"] == "right"]
            vals.sort(key=lambda r: r["r"])
            if vals:
                ax.plot([v["ln_r"] for v in vals], [v[key] for v in vals],
                        marker=mk, ls="-", color="0.25", label=f"n={n:g}")
        ax.set_xlabel(r"$\ln r$")
        ax.set_ylabel(ylab)
        ax.legend(frameon=False, fontsize=7)
        CA._style_axis(ax)
    fig.tight_layout()
    fig.savefig(OUT_FIG / "fig_campaign_b_junction_annuli.png", dpi=180)
    plt.close(fig)

    alt = [
        ("fig_campaign_b_core_resolution.png",
         "Black-and-white line plot of fixed-support core dissipation versus "
         "grid resolution N=512 and 1024 for n=2, 4 and 8 at Re=1000, "
         "delta/Lc=0.05 and r0=0.0625; circle, square and triangle markers "
         "identify the three geometries."),
        ("fig_campaign_b_geometry_differences.png",
         "Black-and-white plot of paired core-dissipation differences "
         "D(n_i)-D(n_j) against r0 at N=1024, with distinct markers and line "
         "styles for the pairs 2-4, 4-8 and 2-8."),
        ("fig_campaign_b_junction_annuli.png",
         "Two black-and-white panels showing junction annulus dissipation and "
         "mean r|S| against ln r at N=1024 for n=2, 4 and 8; markers are "
         "circles, squares and triangles."),
    ]
    (OUT_FIG / "alt_text_campaign_B.txt").write_text(
        "\n\n".join(f"{name}: {text}" for name, text in alt) + "\n",
        encoding="utf-8")


def write_report(diss, res, geo, stab, annuli) -> None:
    OUT_DATA.mkdir(parents=True, exist_ok=True)
    pick = lambda rows, **kw: [r for r in rows
                               if all(r.get(k) == v for k, v in kw.items())]
    rep = pick(diss, Re=1000.0, delta_fraction=0.05, r0=0.0625)
    rep.sort(key=lambda r: r["n"])
    g = pick(geo, delta_fraction=0.05, r0=0.0625)
    lines = [
        "# Campagne B -- raffinement selectif N=1024",
        "",
        "Question : les tendances identifiees sur N=128, 256, 512 se maintiennent-elles a N=1024 ?",
        "",
        "## Supports fixes",
        "",
        "| n | D_core N=1024 | D_core N=512 (source) | changement |",
        "|---:|---:|---|---:|",
    ]
    for r in rep:
        matches = [p for p in res if p["n"] == r["n"]
                   and p["delta_fraction"] == 0.05 and p["r0"] == 0.0625]
        if matches:
            p = matches[0]
            lines.append(
                f"| {r['n']:g} | {r['D_core']:.6e} | {p['D_lo']:.6e} "
                f"({p['scheme_lo']}) | {100*p['rel_change']:+.2f}% |")
        else:
            lines.append(f"| {r['n']:g} | {r['D_core']:.6e} | n/a | n/a |")
    lines += [
        "",
        "## Differences geometriques appariees (Re=1000, delta/Lc=0.05, r0=0.0625)",
        "",
        "| paire | Delta N=1024 | signe N=512 | signe N=1024 |",
        "|---|---:|---|---|",
    ]
    for r in g:
        lines.append(
            f"| {r['n_i']:g}-{r['n_j']:g} | {r['delta_D']:+.6e} | "
            f"{r['sign_512']} | {r['sign_1024']} |")
    stable = sum(r["sign_stable"] for r in geo)
    lines += [
        "",
        f"Signes stables : {stable}/{len(geo)} combinaisons support/paire.",
        "",
        "## Interpretations autorisees",
        "",
        "- Si les signes restent stables mais les amplitudes bougent, l'ordre geometrique est robuste et les ecarts quantitatifs restent sensibles a la resolution.",
        "- Le minimum n'est considere comme identifiable que si son ecart au second depasse deux fois la variation de resolution appariee.",
        "- Aucune convergence de la dissipation totale sur domaine complet n'est revendiquee ici.",
        "",
        "## Fichiers",
        "",
        "- `campaign_b_dissipation.csv`",
        "- `campaign_b_resolution_pairs.csv`",
        "- `campaign_b_geometry_pairs.csv`",
        "- `campaign_b_minimum_stability.csv`",
        "- `campaign_b_annuli.csv`",
        "",
        "Les figures et leurs textes alternatifs sont dans `figures/campaign_b/`.",
        "",
    ]
    (OUT_DATA / "README_campaign_B.md").write_text("\n".join(lines),
                                                    encoding="utf-8")


def main() -> int:
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    t0 = time.time()
    OUT_DATA.mkdir(parents=True, exist_ok=True)

    fields_b = []
    fields_ref = []
    diss = []
    annuli = []
    for n, re in B_CASES:
        fb = make_field(find_b_field(n, re), "diffusive_N1024", "campaign_B_N1024")
        fields_b.append(fb)
        diss.extend(analyse_tagged(fb))
        annuli.extend(annulus_tagged(fb))

        for want_diff in (True, False):
            p = find_512_field(n, re, want_diffusive=want_diff)
            if p is None:
                continue
            scheme = CA.classify(p)[0]
            tag = f"archived_N512_{scheme}"
            fr = make_field(p, scheme, tag)
            fields_ref.append(fr)
            diss.extend(analyse_tagged(fr))

    print(f"[B] loaded {len(fields_b)} N=1024 and {len(fields_ref)} N=512 fields",
          flush=True)

    res = resolution_pairs(
        [r for r in diss if r["campaign_tag"] == "campaign_B_N1024"],
        [r for r in diss if r["campaign_tag"].startswith("archived_N512")])
    geo = geometry_pairs(
        [r for r in diss if r["campaign_tag"] == "campaign_B_N1024"],
        CA.OUT_DATA / "campaign_a_paired_differences.csv")
    stab = minimum_stability(
        [r for r in diss if r["campaign_tag"] == "campaign_B_N1024"], res)

    write_csv(OUT_DATA / "campaign_b_dissipation.csv", diss, [
        "campaign_tag", "source_tag", "scheme", "n", "Re", "N", "h",
        "U_lid", "nu_lbm", "tau_lbm", "delta_fraction", "delta", "r0",
        "n_core", "n_wall", "A_core", "A_wall", "D_base", "D_core",
        "D_wall", "q_core", "additivity_residual"])
    write_csv(OUT_DATA / "campaign_b_resolution_pairs.csv", res, [
        "n", "Re", "N_lo", "N_hi", "delta_fraction", "delta", "r0",
        "scheme_lo", "scheme_hi", "source_lo", "source_hi", "D_lo",
        "D_hi", "rel_change", "abs_change", "q_lo", "q_hi", "rel_change_q"])
    write_csv(OUT_DATA / "campaign_b_geometry_pairs.csv", geo, [
        "Re", "N", "delta_fraction", "delta", "r0", "n_i", "n_j",
        "D_i", "D_j", "delta_D", "ratio", "sign_1024", "sign_512",
        "sign_stable"])
    write_csv(OUT_DATA / "campaign_b_minimum_stability.csv", stab, [
        "Re", "N", "delta_fraction", "r0", "n_min", "D_min",
        "n_runner_up", "D_runner_up", "gap_abs", "gap_rel",
        "max_rel_resolution_change", "identifiable"])
    write_csv(OUT_DATA / "campaign_b_annuli.csv", annuli, [
        "scheme", "campaign_tag", "n", "Re", "N", "junction", "r", "ln_r",
        "n_cells", "D_annulus", "mean_r_S", "max_r_S", "source"])

    make_figures(
        [r for r in diss if r["campaign_tag"] == "campaign_B_N1024"],
        geo, annuli)
    write_report(diss, res, geo, stab, annuli)
    print(f"[B] rows={len(diss)} res={len(res)} geo={len(geo)} "
          f"stab={len(stab)} annuli={len(annuli)}", flush=True)
    print(f"[B] done in {time.time()-t0:.1f}s -> {OUT_DATA}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

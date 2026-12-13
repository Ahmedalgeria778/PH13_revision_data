# -*- coding: utf-8 -*-
"""
06_physics/analyse_divergence_N256.py

Referee follow-up: the N=128 database shows a single-cell finite-difference
divergence outlier |div u| = 1.67 at (n,Re) = (1.25, 1000).  The N=256
campaign contains the same case, so we recompute the same diagnostic on every
N=256 field and compare with the N=128 counterparts.

The conv256 .npz files store ux/uy (normalised by U_lid) + metadata only; the
fluid mask and grid are reconstructed exactly from Superellipse.implicit, as in
analyse_revision_N256_all.py.  The finite-difference stencil, the valid-cell
mask and the dissipation integral are those of analyse_divergence_outlier.py,
so N=128 and N=256 values are directly comparable.

Outputs: 06_physics/results_divergence/{divergence_256.csv,
         outlier_n1p25_Re1000_N256.md, synthese_N256.json}
"""
from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

import numpy as np

_HERE = Path(__file__).resolve().parent
_ROOT = _HERE.parent
for _p in (str(_HERE), str(_ROOT / "01_geometry")):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from analyse_divergence_outlier import divergence_and_D  # noqa: E402
from analyse_revision_N256_all import find_n128, reconstruct_mask  # noqa: E402
from etude_convergence_paroi import analyse_case  # noqa: E402

CONV256 = _ROOT / "05_dataset" / "data_conv256"
OUT = _HERE / "results_divergence"
CASE = "se_n1p25_Re1000_N256"


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    rows = []
    for p in sorted(CONV256.glob("*.npz")):
        if "_ckpt" in p.name:
            continue
        with np.load(p) as d:
            ux = np.asarray(d["ux"], float)
            uy = np.asarray(d["uy"], float)
            n = float(d["n"])
            Re = float(d["Re"])
            area = float(d["area_exact"])
            case_id = str(d["case_id"])
        X, Y, fluid = reconstruct_mask(n, ux.shape[0])
        r = divergence_and_D(ux, uy, fluid, X, Y, area, Re)
        rows.append({
            "case_id": case_id, "n": n, "Re": Re,
            "max_abs_div": r["max_abs_div"],
            "median_abs_div": r["median_abs_div"],
            "p99_abs_div": r["p99_abs_div"],
            "mean_abs_div": r["mean_abs_div"],
            "D_A": r["D_A"],
        })
    with (OUT / "divergence_256.csv").open("w", newline="",
                                           encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    # focus case at N=256
    p = CONV256 / f"{CASE}.npz"
    with np.load(p) as d:
        ux = np.asarray(d["ux"], float)
        uy = np.asarray(d["uy"], float)
        n = float(d["n"])
        Re = float(d["Re"])
        area = float(d["area_exact"])
    X, Y, fluid = reconstruct_mask(n, ux.shape[0])
    r = divergence_and_D(ux, uy, fluid, X, Y, area, Re)
    i, j = np.unravel_index(np.nanargmax(r["div"]), r["div"].shape)
    x0, y0 = float(X[i, j]), float(Y[i, j])
    order = np.argsort(-np.abs(np.where(r["valid"], r["div"], 0.0)).ravel())
    results = {}
    for k in (0, 1, 2, 5, 10, 20):
        phi = r["phi"].copy()
        if k > 0:
            flat = phi.ravel()
            flat[order[:k]] = 0.0
            phi = flat.reshape(phi.shape)
        Dk = 2.0 * float(np.sum(phi) * r["cell"])
        results[k] = {"D_A": Dk / area,
                      "rel_change_pct": (Dk / r["D"] - 1.0) * 100.0}

    mx = np.array([q["max_abs_div"] for q in rows])
    rank = int((mx > r["max_abs_div"]).sum()) + 1

    # N=128 counterpart, same stencil
    p128 = find_n128(n, Re)
    if p128 is not None:
        with np.load(p128) as d:
            ux1 = np.asarray(d["ux"], float)
            uy1 = np.asarray(d["uy"], float)
            f1 = np.asarray(d["fluid"]).astype(bool)
            X1 = np.asarray(d["X"], float)
            Y1 = np.asarray(d["Y"], float)
            area1 = float(d["area_exact"])
        r128 = divergence_and_D(ux1, uy1, f1, X1, Y1, area1, Re)
        n128 = {"source": p128.name,
                "max_abs_div": r128["max_abs_div"],
                "median_abs_div": r128["median_abs_div"],
                "D_A": r128["D_A"]}
    else:
        n128 = None

    synth = {
        "case": CASE, "n": n, "Re": Re,
        "max_abs_div": r["max_abs_div"],
        "median_abs_div": r["median_abs_div"],
        "p99_abs_div": r["p99_abs_div"],
        "max_location_x": x0, "max_location_y": y0,
        "D_A_total": r["D_A"],
        "D_A_after_removing_top_k": results,
        "rank_max_div_among_50_n256": rank,
        "n_cases_n256": len(rows),
        "median_of_max_abs_div_n256": float(np.median(mx)),
        "max_of_max_abs_div_n256": float(mx.max()),
        "N128_counterpart": n128,
    }
    (OUT / "synthese_N256.json").write_text(
        json.dumps(synth, indent=2, ensure_ascii=False), encoding="utf-8")

    L = ["# Discrete-divergence outlier at N=256: n=1.25, Re=1000", "",
         f"- max |div u| = {r['max_abs_div']:.4f} at "
         f"(x,y)=({x0:.4f},{y0:.4f})",
         f"- median |div u| = {r['median_abs_div']:.4e}",
         f"- 99th percentile |div u| = {r['p99_abs_div']:.4e}",
         f"- rank of max|div| among the 50 N=256 cases: {rank}/{len(rows)}",
         f"- median of per-case max|div| (50): {np.median(mx):.4f}",
         f"- maximum per-case max|div| (50): {mx.max():.4f}", ""]
    if n128 is not None:
        L += ["## N=128 counterpart (same stencil)", "",
              f"- source: {n128['source']}",
              f"- max |div u| = {n128['max_abs_div']:.4f}",
              f"- median |div u| = {n128['median_abs_div']:.4e}",
              f"- D/A = {n128['D_A']:.6e}", ""]
    L += ["## Sensitivity of D/A to removal of the worst cells (N=256)", "",
          "| cells removed | D/A | relative change |", "|---|---|---|"]
    for k in sorted(results):
        L.append(f"| {k} | {results[k]['D_A']:.6e} | "
                 f"{results[k]['rel_change_pct']:+.3f} % |")
    L.append("")
    (OUT / "outlier_n1p25_Re1000_N256.md").write_text("\n".join(L),
                                                      encoding="utf-8")

    print(f"[div256] {len(rows)} cases")
    print(f"[div256] focus max|div|={r['max_abs_div']:.4f} at "
          f"({x0:.4f},{y0:.4f}); rank {rank}/{len(rows)}")
    if n128 is not None:
        print(f"[div256] N=128 counterpart max|div|="
              f"{n128['max_abs_div']:.4f} ({n128['source']})")
    for k in sorted(results):
        print(f"[div256] remove {k:>2} cells -> D/A change "
              f"{results[k]['rel_change_pct']:+.4f} %")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
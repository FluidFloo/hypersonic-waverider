# -*- coding: utf-8 -*-
"""
Recalculate and verify the Mach 5 3D Euler CFD endpoints and grid sensitivities
using only the Python standard library.
"""

import csv
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RESIDUAL_KEYS = ("continuity", "vx", "vy", "vz", "energy")
GRIDS = ("coarse", "medium", "fine", "r4")
REF_AREAS = {"powerlaw": 308.87874, "cone": 587.69863}
Q_REF_PA = 44611.4


def load_mach5_endpoints():
    latest = {}
    all_rows = []
    seen = set()
    csv_path = ROOT / "data" / "mach5_cfd_endpoints.csv"
    with csv_path.open(encoding="utf-8", newline="") as stream:
        for line_no, raw in enumerate(csv.DictReader(stream), 2):
            design, grid = raw["design"], raw["grid"]
            key = (design, grid)
            vals = {
                k: float(v)
                for k, v in raw.items()
                if v != "" and k not in ("design", "grid", "run_type")
            }
            vals["design"] = design
            vals["grid"] = grid
            vals["run_type"] = raw["run_type"]
            ident = (design, grid, vals["iterations"])
            if ident in seen:
                raise ValueError(f"Duplicate endpoint on line {line_no}")
            seen.add(ident)

            scale = vals["q_Pa"] * vals["S_full_m2"]
            lift_n, drag_n = vals["L_full_N"], vals["D_full_N"]
            checks = {
                "CL": lift_n / scale,
                "CD": drag_n / scale,
                "LD": lift_n / drag_n,
                "q_Pa": Q_REF_PA,
                "S_full_m2": REF_AREAS[design],
            }
            for field, target in checks.items():
                if not math.isclose(vals[field], target, rel_tol=1e-11):
                    raise ValueError(f"Line {line_no} mismatch on {field}")

            vals["rmax"] = max(vals[k] for k in RESIDUAL_KEYS)
            all_rows.append(vals)
            if key not in latest or latest[key]["iterations"] < vals["iterations"]:
                latest[key] = vals

    expected = {(d, g) for d in REF_AREAS for g in GRIDS} | {("cone", "uniform")}
    if set(latest) != expected or len(seen) != 13:
        raise ValueError("Unexpected Mach 5 case inventory")
    return latest, all_rows


def signed_pct_change(coarser, finer):
    """Signed percentage difference 100 * (f_2 - f_1) / |f_2|."""
    return [100.0 * (finer[k] - coarser[k]) / abs(finer[k]) for k in ("CL", "CD", "LD")]


if __name__ == "__main__":
    endpoints, _ = load_mach5_endpoints()
    print("Design     Grid       Cells   Iter        CL         CD       L/D      Rmax   <=1e-6")
    for design in ("powerlaw", "cone"):
        for grid in (*GRIDS, "uniform"):
            if (design, grid) not in endpoints:
                continue
            r = endpoints[(design, grid)]
            print(
                f"{design:10s} {grid:8s} {r['cells']:7.0f} {r['iterations']:6.0f} "
                f"{r['CL']:.7f}  {r['CD']:.7f}  {r['LD']:.5f}  "
                f"{r['rmax']:.2e}  {str(r['rmax'] <= 1e-6):5s}"
            )
        for g1, g2 in zip(GRIDS[:-1], GRIDS[1:]):
            d_pct = signed_pct_change(endpoints[(design, g1)], endpoints[(design, g2)])
            print(
                f"  delta ({g1} -> {g2}): "
                f"dCL={d_pct[0]:+.5f}%, dCD={d_pct[1]:+.5f}%, d(L/D)={d_pct[2]:+.5f}%"
            )

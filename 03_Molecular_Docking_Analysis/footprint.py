"""A_footprint = sum_i A_i,max cos(theta_i), in nm²."""
import argparse
import csv
import numpy as np
from pdbqt_utils import write_json


def projected_footprint(maximum_areas_nm2, angles_deg):
    """Use the reference area and acute local plane angle for each base."""
    areas = np.asarray(maximum_areas_nm2, dtype=float)
    angles = np.asarray(angles_deg, dtype=float)
    if areas.ndim != 1 or not areas.size or areas.shape != angles.shape:
        raise ValueError("Supply one reference area and angle per base")
    if not np.isfinite(areas).all() or np.any(areas <= 0):
        raise ValueError("Reference areas must be finite and positive")
    if not np.isfinite(angles).all() or np.any((angles < 0) | (angles > 90)):
        raise ValueError("Plane angles must be in [0, 90] degrees")
    return areas * np.cos(np.deg2rad(angles))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--base-geometry", required=True, help="CSV: base,maximum_footprint_nm2,angle_deg")
    p.add_argument("--output")
    a = p.parse_args()
    with open(a.base_geometry, newline="", encoding="utf-8-sig") as f:
        rows = list(csv.DictReader(f))
    if not rows or len({r["base"] for r in rows}) != len(rows):
        raise ValueError("Supply a unique label for each base")
    areas = projected_footprint([float(r["maximum_footprint_nm2"]) for r in rows],
                                [float(r["angle_deg"]) for r in rows])
    write_json({"projected_footprint_nm2": float(areas.sum()),
                "per_base": [{"base": r["base"], "projected_footprint_nm2": float(v)}
                             for r, v in zip(rows, areas)]}, a.output)


if __name__ == "__main__":
    main()

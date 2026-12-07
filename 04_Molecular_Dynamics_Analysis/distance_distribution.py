"""Histograms of nearest DNA-atom to surface-atom distances in Å."""
import numpy as np
from analysis_common import cli_main, nearest_surface_distance, positive


def histogram_rows(values, width, maximum=None):
    """Pool atom-frame distances; normalize probabilities over the included range."""
    values = np.asarray(values, dtype=float)
    width = positive(width, "bin_width_A")
    if not values.size or not np.isfinite(values).all() or np.any(values < 0):
        raise ValueError("Distances must be nonempty, finite, and nonnegative")
    limit = max(width, np.ceil(values.max()/width)*width) if maximum is None else positive(maximum, "max_distance_A")
    inner = np.arange(0, limit, width)
    inner = inner[inner < limit]
    edges = np.append(inner, limit)
    counts, _ = np.histogram(values, bins=edges)
    included = int(counts.sum())
    if not included:
        raise ValueError("No distances in the requested histogram range")
    excluded = int(values.size-included)
    return [{"bin_left_A": float(edges[j]), "bin_right_A": float(edges[j+1]),
             "bin_center_A": float((edges[j]+edges[j+1])/2), "count": int(n),
             "probability_in_range": float(n/included),
             "probability_density_per_A": float(n/included/(edges[j+1]-edges[j])),
             "excluded_distances": excluded} for j, n in enumerate(counts)]


def run(system):
    """Pool one nearest-surface distance per selected DNA atom over analyzed frames."""
    settings = system.conf["contact_distance"]
    width = positive(settings.get("bin_width_A"), "contact_distance.bin_width_A")
    maximum = settings.get("max_distance_A")
    pooled = {}
    for _, box in system.frames():
        surface = system.surface_atoms.positions
        for strand, parts in system.classes.items():
            for part, atoms in parts.items():
                d = nearest_surface_distance(atoms.positions, surface, box)
                pooled.setdefault((strand, part), []).append(d)
    rows = []
    for (strand, part), arrays in pooled.items():
        for row in histogram_rows(np.concatenate(arrays), width, maximum):
            rows.append({"strand": strand, "part": part, **row})
    system.write("distance_distribution.csv", rows)


if __name__ == "__main__":
    cli_main(run, contacts=True)

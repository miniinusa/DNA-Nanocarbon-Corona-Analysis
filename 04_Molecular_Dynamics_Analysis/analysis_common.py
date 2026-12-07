"""Shared input handling and mathematical functions for MD post-processing."""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

import MDAnalysis as mda
from MDAnalysis.lib.distances import capped_distance, distance_array
import numpy as np
from scipy.spatial import cKDTree


def positive(value, name):
    if value is None or isinstance(value, bool):
        raise ValueError(f"Specify {name} as a positive number")
    value = float(value)
    if not np.isfinite(value) or value <= 0:
        raise ValueError(f"{name} must be finite and positive")
    return value


def positions_array(xyz):
    xyz = np.asarray(xyz, dtype=np.float64)
    if xyz.ndim != 2 or xyz.shape[1] != 3 or not len(xyz) or not np.isfinite(xyz).all():
        raise ValueError("Coordinates must be a nonempty finite (N, 3) array")
    return xyz


def rg_mass_weighted(xyz, masses):
    """Mass-weighted Rg in Å; independent center of mass for each selection."""
    xyz = positions_array(xyz)
    masses = np.asarray(masses, dtype=np.float64)
    if masses.shape != (len(xyz),) or not np.isfinite(masses).all() or np.any(masses <= 0):
        raise ValueError("A positive PSF mass is required for each selected atom")
    center = np.average(xyz, axis=0, weights=masses)
    return float(np.sqrt(np.average(np.sum((xyz-center)**2, axis=1), weights=masses)))


def e2e_distance(first, last):
    """Euclidean terminal distance in Å, with no periodic correction."""
    xyz = positions_array([first, last])
    return float(np.linalg.norm(xyz[1] - xyz[0]))


def nearest_surface_distance(dna_xyz, surface_xyz, box=None):
    """One nearest selected surface-atom distance (Å) per selected DNA atom."""
    dna_xyz, surface_xyz = map(positions_array, (dna_xyz, surface_xyz))
    if box is None:
        return cKDTree(surface_xyz).query(dna_xyz, k=1)[0]
    # Limit memory usage for periodic systems. MDAnalysis supports triclinic cells.
    return np.concatenate([distance_array(dna_xyz[i:i+256], surface_xyz, box=box).min(axis=1)
                           for i in range(0, len(dna_xyz), 256)])


def contact_number(dna_xyz, surface_xyz, cutoff_A, counting, box=None):
    """Count unique contacting DNA atoms or DNA–surface atom pairs."""
    cutoff_A = positive(cutoff_A, "cutoff_A")
    dna_xyz, surface_xyz = map(positions_array, (dna_xyz, surface_xyz))
    if counting == "unique_dna_atoms":
        return int(np.count_nonzero(nearest_surface_distance(dna_xyz, surface_xyz, box) <= cutoff_A))
    if counting == "atom_pairs":
        if box is None:
            return int(cKDTree(surface_xyz).query_ball_point(dna_xyz, cutoff_A, return_length=True).sum())
        pairs = capped_distance(dna_xyz, surface_xyz, max_cutoff=cutoff_A, box=box, return_distances=False)
        return len(pairs)
    raise ValueError("counting must be 'unique_dna_atoms' or 'atom_pairs'")


def resolve_path(config_path, value, key):
    if not isinstance(value, str) or not value.strip():
        raise ValueError(f"Specify {key} in the configuration")
    path = Path(value).expanduser()
    if not path.is_absolute():
        path = config_path.parent / path
    return path.resolve()


def selection(parent, expression, label):
    if not isinstance(expression, str) or not expression.strip():
        raise ValueError(f"Specify an atom selection for {label}")
    group = parent.select_atoms(expression)
    if not len(group):
        raise ValueError(f"Empty atom selection: {label}")
    return group


def checked_box(box):
    """MDAnalysis cell dimensions: a,b,c (Å) and alpha,beta,gamma (degrees)."""
    if box is None:
        raise ValueError("Periodic contact/distance analysis requires cell dimensions for every frame")
    box = np.asarray(box, dtype=np.float64)
    if box.shape != (6,) or not np.isfinite(box).all() or np.any(box[:3] <= 0) or np.any(box[3:] <= 0) or np.any(box[3:] >= 180):
        raise ValueError("Invalid periodic cell dimensions")
    return box


class System:
    def __init__(self, config_path, *, contacts=False):
        config_path = Path(config_path).resolve()
        self.conf = json.loads(config_path.read_text(encoding="utf-8"))
        c = self.conf
        self.output = resolve_path(config_path, c.get("output_dir", "results"), "output_dir")
        self.psf = resolve_path(config_path, c.get("psf"), "psf")
        self.initial = resolve_path(config_path, c.get("initial_coordinates"), "initial_coordinates")
        self.trajectory = resolve_path(config_path, c.get("trajectory"), "trajectory")
        initial_format = c.get("initial_format")
        # NAMD binary coordinate files often have .coor rather than .namdbin.
        if initial_format is None and self.initial.suffix.lower() == ".coor":
            initial_format = "NAMDBIN"
        self.initial_universe = mda.Universe(str(self.psf), str(self.initial), **({"format": initial_format} if initial_format else {}))
        self.initial_xyz = np.array(self.initial_universe.atoms.positions, copy=True)
        self.initial_box = c.get("initial_box_A")
        if self.initial_box is None:
            self.initial_box = self.initial_universe.dimensions
        self.universe = mda.Universe(str(self.psf), str(self.trajectory), format="DCD")
        if self.initial_xyz.shape != self.universe.atoms.positions.shape:
            raise ValueError("Initial coordinates and DCD must use the same PSF atom order")
        # Explicit times avoid treating the first saved DCD frame as production time zero.
        first = c.get("first_dcd_frame_ps")
        if first is None or isinstance(first, bool):
            raise ValueError("Specify first_dcd_frame_ps from the production output schedule")
        self.first_time = float(first)
        if not np.isfinite(self.first_time) or self.first_time < 0:
            raise ValueError("first_dcd_frame_ps must be finite and nonnegative")
        self.interval = positive(c.get("frame_interval_ps"), "frame_interval_ps")
        self.end_time = self.first_time + (len(self.universe.trajectory)-1)*self.interval
        if not len(self.universe.trajectory):
            raise ValueError("Empty DCD trajectory")
        atoms = self.universe.atoms
        strands = c.get("strands")
        if not isinstance(strands, dict) or not strands:
            raise ValueError("Specify one full atom-selection expression per DNA strand in strands")
        self.strands = {name: selection(atoms, expr, name) for name, expr in strands.items()}
        indices = np.concatenate([ag.indices for ag in self.strands.values()])
        if len(np.unique(indices)) != len(indices):
            raise ValueError("DNA strand selections overlap")
        self.dna = atoms[np.sort(indices)]
        self.surface = selection(atoms, c.get("nanocarbon_selection"), "nanocarbon_selection")
        if np.intersect1d(self.dna.indices, self.surface.indices).size:
            raise ValueError("DNA and nanocarbon selections overlap")
        self.complex = atoms[np.sort(np.concatenate([self.dna.indices, self.surface.indices]))]
        self.periodic = False
        self.include_initial = True
        if contacts:
            settings = c.get("contact_distance", {})
            if not isinstance(settings.get("periodic"), bool):
                raise ValueError("Specify contact_distance.periodic (true or false) from the original analysis")
            self.periodic = settings["periodic"]
            if not isinstance(settings.get("include_initial"), bool):
                raise ValueError("Specify contact_distance.include_initial from the original analysis")
            self.include_initial = settings["include_initial"]
            self.surface_atoms = selection(self.surface, settings.get("surface_atoms"), "surface_atoms")
            self.classes = {}
            for name, strand in self.strands.items():
                parts = {part: selection(strand, settings.get(part), f"{name}/{part}")
                         for part in ("nucleobase", "backbone")}
                if np.intersect1d(parts["nucleobase"].indices, parts["backbone"].indices).size:
                    raise ValueError(f"Nucleobase and backbone selections overlap for {name}")
                self.classes[name] = parts

    def frames(self):
        """Yield production time zero, then saved frames on the explicit time grid."""
        self.universe.trajectory[0]
        if self.include_initial and self.first_time == 0 and not np.allclose(self.universe.atoms.positions, self.initial_xyz, rtol=0, atol=0.002):
            raise ValueError("DCD frame labeled 0 ps differs from initial coordinates; check the production time origin")
        if self.include_initial:
            self.universe.atoms.positions = self.initial_xyz
            yield 0.0, checked_box(self.initial_box) if self.periodic else None
        for i, ts in enumerate(self.universe.trajectory):
            time = self.first_time + i*self.interval
            if self.include_initial and time == 0:
                continue  # The separate production initial structure was already analyzed.
            yield time, checked_box(ts.dimensions) if self.periodic else None

    def summary_frame(self, rows):
        """Find the requested endpoint; never silently substitute a nearby frame."""
        target = positive(self.conf.get("summary_end_ps"), "summary_end_ps")
        matches = [row for row in rows if np.isclose(row["time_ps"], target, rtol=0, atol=1e-8)]
        if len(matches) != 1:
            raise ValueError(f"Requested summary endpoint {target} ps is not a unique saved frame")
        return matches[0]

    def write(self, filename, rows):
        if not rows:
            raise ValueError(f"No results for {filename}")
        self.output.mkdir(parents=True, exist_ok=True)
        path = self.output / filename
        with path.open("w", newline="", encoding="utf-8") as f:
            writer = csv.DictWriter(f, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
        print(f"Saved {path}")


def cli_main(run, *, contacts=False):
    parser = argparse.ArgumentParser(description=run.__doc__)
    parser.add_argument("config", help="JSON configuration with user-supplied file paths and selections")
    args = parser.parse_args()
    try:
        run(System(args.config, contacts=contacts))
    except (ValueError, OSError, KeyError, TypeError) as exc:
        parser.exit(1, f"Error: {exc}\n")

"""D_mean = mean_j d_j, including every nucleobase heavy atom."""
import argparse
import numpy as np
from pdbqt_utils import add_docking_arguments, load_docking_inputs, nearest_distances, write_json


def mean_surface_distance(receptor_xyz, bases):
    distances = np.concatenate(nearest_distances(receptor_xyz, bases))
    return {'mean_distance_A': float(distances.mean()),
            'base_heavy_atom_count': int(distances.size)}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    add_docking_arguments(p)
    a = p.parse_args()
    receptor, bases = load_docking_inputs(a.receptor, a.ligand, a.mode)
    write_json(mean_surface_distance(receptor, bases), a.output)


if __name__ == '__main__':
    main()

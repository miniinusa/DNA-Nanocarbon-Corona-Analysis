"""F_contact (%) = 100 N(d_j <= 4 Å) / N_total."""
import argparse
import numpy as np
from pdbqt_utils import add_docking_arguments, load_docking_inputs, nearest_distances, write_json


def contact_fraction(receptor_xyz, bases, cutoff_A=4.0):
    if not np.isfinite(cutoff_A) or cutoff_A <= 0:
        raise ValueError('Cutoff must be finite and positive')
    distances = np.concatenate(nearest_distances(receptor_xyz, bases))
    count = int(np.count_nonzero(distances <= cutoff_A))
    return {'contact_cutoff_A': cutoff_A, 'contact_atom_count': count,
            'base_heavy_atom_count': int(distances.size),
            'contact_percent': 100 * count / distances.size}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    add_docking_arguments(p)
    p.add_argument('--cutoff', type=float, default=4.0)
    a = p.parse_args()
    receptor, bases = load_docking_inputs(a.receptor, a.ligand, a.mode)
    write_json(contact_fraction(receptor, bases, a.cutoff), a.output)


if __name__ == '__main__':
    main()

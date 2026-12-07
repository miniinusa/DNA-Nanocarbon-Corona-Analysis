"""E_affinity: original Mode-1 Vina score (kcal/mol)."""
import argparse
from pdbqt_utils import vina_score, write_json


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--ligand', required=True)
    p.add_argument('--mode', type=int, default=1)
    p.add_argument('--output')
    a = p.parse_args()
    write_json({'mode': a.mode, 'vina_score_kcal_mol': vina_score(a.ligand, a.mode)}, a.output)

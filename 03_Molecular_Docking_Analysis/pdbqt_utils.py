"""Shared readers for a selected AutoDock Vina pose and carbon receptor."""
from __future__ import annotations

import argparse
import json
import re
from pathlib import Path
from dataclasses import dataclass

import numpy as np
from scipy.spatial import cKDTree

# Canonical nucleobase heavy atoms (sugar, phosphate and H are excluded).
RING = {
    'A': ('N9', 'C8', 'N7', 'C5', 'C6', 'N1', 'C2', 'N3', 'C4'),
    'G': ('N9', 'C8', 'N7', 'C5', 'C6', 'N1', 'C2', 'N3', 'C4'),
    'C': ('N1', 'C2', 'N3', 'C4', 'C5', 'C6'),
    'T': ('N1', 'C2', 'N3', 'C4', 'C5', 'C6'),
}
EXTRA = {'A': ('N6',), 'G': ('O6', 'N2'), 'C': ('O2', 'N4'),
         'T': ('O2', 'O4', 'C7')}

@dataclass(frozen=True)
class Atom:
    name: str
    residue: str
    chain: str
    residue_id: str
    xyz: tuple[float, float, float]
    atom_type: str

@dataclass(frozen=True)
class Base:
    label: str
    identity: str
    atoms: np.ndarray
    ring: np.ndarray


def pose_lines(path, mode=1):
    """Read one numbered MODEL, or a single unnumbered pose (mode 1)."""
    lines = Path(path).read_text(encoding='utf-8').splitlines()
    has_models = any(s.startswith('MODEL') for s in lines)
    if not has_models:
        if mode != 1:
            raise ValueError('An unnumbered structure supports mode 1 only')
        return lines
    poses = {}
    current = None
    for line in lines:
        if line.startswith('MODEL'):
            current = int(line.split()[1])
            if current in poses:
                raise ValueError(f'Duplicate MODEL {current}')
            poses[current] = []
        elif line.startswith('ENDMDL'):
            current = None
        elif current is not None:
            poses[current].append(line)
    if mode not in poses:
        raise ValueError(f'MODEL {mode} is missing from {path}')
    return poses[mode]


def read_atoms(lines):
    atoms = []
    for line in lines:
        if line.startswith(('ATOM  ', 'HETATM')):
            xyz = tuple(float(line[i:i+8]) for i in (30, 38, 46))
            if not np.isfinite(xyz).all():
                raise ValueError('Non-finite coordinates')
            atoms.append(Atom(line[12:16].strip().upper(),
                              line[17:20].strip().upper(), line[21:22],
                              line[22:27].strip(), xyz, line.split()[-1].upper()))
    if not atoms:
        raise ValueError('No ATOM/HETATM records found')
    return atoms


def select_bases(atoms):
    residues = {}
    for atom in atoms:
        key = (atom.chain, atom.residue_id, atom.residue)
        name = 'C7' if atom.name == 'C5M' else atom.name
        residues.setdefault(key, {}).setdefault(name, []).append(atom.xyz)
    # Vina may reorder atom records by torsion-tree branch. Recover sequence
    # order from the original chain and residue identifiers, not record order.
    def residue_order(key):
        chain, residue_id, residue = key
        match = re.fullmatch(r"(-?\d+)([A-Za-z]?)", residue_id)
        if not match:
            raise ValueError(f'Invalid DNA residue identifier: {residue_id}')
        return chain, int(match[1]), match[2], residue
    if len({(key[0], key[1]) for key in residues}) != len(residues):
        raise ValueError('Ambiguous DNA residue identifiers')
    bases = []
    for key in sorted(residues, key=residue_order):
        residue = key[2]
        group = residues[key]
        identity = residue.removeprefix('D').rstrip('35')
        if identity not in RING:
            raise ValueError(f'Unsupported DNA residue: {residue}')
        required = RING[identity] + EXTRA[identity]
        for name in required:
            if len(group.get(name, [])) != 1:
                raise ValueError(f'{residue}: missing or duplicate required atom {name}')
        bases.append(Base(f'{identity}{len(bases)+1}', identity,
                          np.asarray([group[n][0] for n in required]),
                          np.asarray([group[n][0] for n in RING[identity]])))
    return bases


def load_docking_inputs(receptor, ligand, mode=1):
    atoms = read_atoms(pose_lines(receptor))
    # Carbon atom types in standard AutoDock Vina PDBQT files.
    receptor_xyz = np.asarray([a.xyz for a in atoms if a.atom_type in {"C", "A"}], dtype=float)
    if not receptor_xyz.size:
        raise ValueError("No receptor carbon centers found")
    bases = select_bases(read_atoms(pose_lines(ligand, mode)))
    return receptor_xyz, bases


def nearest_distances(receptor_xyz, bases):
    """One minimum center-to-center distance per nucleobase heavy atom (Å)."""
    tree = cKDTree(receptor_xyz)
    return [tree.query(b.atoms, k=1)[0] for b in bases]


def vina_score(path, mode=1):
    """Read the original Vina score; do not estimate an adsorption energy."""
    for line in pose_lines(path, mode):
        if line.startswith('REMARK VINA RESULT:'):
            score = float(line.split(':', 1)[1].split()[0])
            if not np.isfinite(score):
                raise ValueError('Non-finite Vina score')
            return score
    raise ValueError('REMARK VINA RESULT is missing')


def add_docking_arguments(parser):
    parser.add_argument('--receptor', required=True)
    parser.add_argument('--ligand', required=True, help='Docked ligand PDBQT')
    parser.add_argument('--mode', type=int, default=1)
    parser.add_argument('--output', help='JSON output path; default: stdout')


def write_json(data, output=None):
    content = json.dumps(data, indent=2, allow_nan=False) + '\n'
    if output:
        Path(output).write_text(content, encoding='utf-8')
    else:
        print(content, end='')

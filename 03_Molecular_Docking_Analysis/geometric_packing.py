"""Idealized geometric packing = reference area / projected footprint."""
import argparse
import json
import math
from pathlib import Path
from pdbqt_utils import write_json


def geometric_packing(footprint_nm2, reference_area_nm2=10.0):
    if not all(math.isfinite(v) and v > 0 for v in (footprint_nm2, reference_area_nm2)):
        raise ValueError('Areas must be finite and positive')
    return {'reference_area_nm2': reference_area_nm2,
            'projected_footprint_nm2': footprint_nm2,
            'geometric_packing_strands': reference_area_nm2 / footprint_nm2}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    inputs = p.add_mutually_exclusive_group(required=True)
    inputs.add_argument('--footprint', type=float)
    inputs.add_argument('--footprint-json')
    p.add_argument('--reference-area', type=float, default=10.0)
    p.add_argument('--output')
    a = p.parse_args()
    area = a.footprint if a.footprint_json is None else json.loads(
        Path(a.footprint_json).read_text(encoding='utf-8'))['projected_footprint_nm2']
    write_json(geometric_packing(area, a.reference_area), a.output)


if __name__ == '__main__':
    main()

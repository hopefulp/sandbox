#!/home/joonho/anaconda3/bin/python
"""Convert a SIESTA structure or RUN.fdf to <name>.poscar."""

import argparse
import math
from pathlib import Path

import numpy as np
from ase.io import write

from libfdf import get_fdf_dict, normalize_key
from libmath import molecule_images, principal_axis
from libsiesta import analyze_structure, analyze_vacuum, read_atoms


def center_molecule(atoms, cell_size):
    """Keep the orientation and leave at least 5 Ang at each of the six faces."""
    xyz = atoms.positions
    span = np.ptp(xyz, axis=0)
    if not np.isfinite(span).all():
        raise ValueError("invalid coordinate span")
    minimum = span.max() + 10.0
    if cell_size is None:
        cell_size = math.ceil(minimum)
    if not math.isfinite(cell_size) or cell_size < minimum:
        raise ValueError(f"use -c {math.ceil(minimum)} or larger for 5 Ang on each side")

    axis = principal_axis(xyz)
    margin = (cell_size - span) / 2
    atoms.set_cell([cell_size] * 3)
    atoms.positions[:] = (xyz - xyz.min(axis=0)) + margin

    direction = "not unique" if axis is None else " ".join(f"{x:.4f}" for x in axis)
    print(f"Principal axis (x y z)  {direction}")
    print("Span (Ang)             " + " ".join(f"{x:.4f}" for x in span))
    print("Vacuum per side (Ang)  " + " ".join(f"{x:.4f}" for x in margin))
    print(f"Cubic cell edge        {cell_size:g} Ang")


def fdf2poscar(fname, oformat="POSCAR", cell_size=None):
    data = get_fdf_dict(fname)
    analyze_structure(data)

    def get(key, default=None):
        return data.get(normalize_key(key), default)

    atoms = read_atoms(get)
    if atoms is None:
        raise ValueError("check AtomicCoordinatesFormat, lattice and length units")

    # Use the same molecule/periodic classification as sie_check.py -c input.
    analysis = analyze_vacuum(atoms)
    if analysis is None or (analysis.dimension == 0 and analysis.bond_dimension == 0):
        if analysis is not None:
            # Rejoin a molecule split across the original cell boundaries.
            shifts = molecule_images(atoms.get_scaled_positions(wrap=False))
            atoms.positions += shifts @ atoms.cell.array
        center_molecule(atoms, cell_size)

    # POSCAR needs contiguous species groups. Preserve first appearance and within-group order.
    symbols = atoms.get_chemical_symbols()
    order = {sym: i for i, sym in enumerate(dict.fromkeys(symbols))}
    indices = sorted(range(len(atoms)), key=lambda i: order[symbols[i]])
    output = Path(fname).stem + ".poscar"
    write(output, atoms[indices], format="vasp", direct=False, vasp5=True)
    print(f"{output}  {len(atoms)} atoms  {atoms.get_chemical_formula()}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inf", help="input FDF file")
    parser.add_argument("-of", "--out_format", default="POSCAR", help="output file format")
    parser.add_argument("-c", "--cell", type=float,
                        help="molecular cube edge in Ang (default longest x/y/z span + 10 Ang, rounded up to whole Ang)")
    args = parser.parse_args()
    try:
        fdf2poscar(args.inf, args.out_format, args.cell)
    except (OSError, ValueError, KeyError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()

#!/home/joonho/anaconda3/bin/python
"""Combine two SIESTA structures using file 1's cell and file 2's species order."""

import argparse
from pathlib import Path

from libfdf import normalize_key, read_fdf
from libsiesta import read_atoms


def load_structure(path):
    document = read_fdf(path)
    data = document.as_dict()
    atoms = read_atoms(lambda key, default=None: data.get(normalize_key(key), default))
    if atoms is None or not atoms.cell.any():
        raise ValueError(f"{path}: need a cell, species labels, and atomic coordinates")
    species = {}
    for row in data.get("chemicalspecieslabel", ()):
        fields = row.split()
        if len(fields) < 3:
            raise ValueError(f"{path}: invalid ChemicalSpeciesLabel row: {row}")
        species[fields[0]] = fields[2]
    return document, data, atoms, species


def combine(first, second, bond_distance, coordinate_order):
    import numpy as np

    _, data1, atoms1, species1 = load_structure(first)
    _, data2, atoms2, species2 = load_structure(second)
    symbols2 = [row.split()[2] for row in data2["chemicalspecieslabel"]]
    symbols1 = [row.split()[2] for row in data1["chemicalspecieslabel"]]
    rows1 = data1["atomiccoordinatesandatomicspecies"]
    rows2 = data2["atomiccoordinatesandatomicspecies"]
    atom_symbols1 = [species1[row.split()[3]] for row in rows1]
    atom_symbols2 = [species2[row.split()[3]] for row in rows2]
    gold2 = [i for i, symbol in enumerate(atom_symbols2) if symbol == "Au"]

    # Center structure 2 in the in-plane cell, then set its lowest Au
    # (or lowest atom if it contains no Au) above the top Au of structure 1.
    cell_center_xy = 0.5 * (atoms1.cell.array[0, :2] + atoms1.cell.array[1, :2])
    atoms2.positions[:, :2] += cell_center_xy - atoms2.positions[:, :2].mean(axis=0)
    anchor = gold2 if gold2 else list(range(len(atoms2)))
    top_au = max(atoms1.positions[i, 2] for i, symbol in enumerate(atom_symbols1)
                 if symbol == "Au")
    atoms2.positions[:, 2] += top_au + bond_distance - atoms2.positions[anchor, 2].min()

    symbols = list(dict.fromkeys(symbols2 + symbols1))
    ids = {symbol: index for index, symbol in enumerate(symbols, 1)}

    if coordinate_order == 1:
        atom_species = atom_symbols1 + atom_symbols2
        positions = np.concatenate((atoms1.positions, atoms2.positions))
    else:
        atom_species = atom_symbols2 + atom_symbols1
        positions = np.concatenate((atoms2.positions, atoms1.positions))
    coords = tuple(
        f" {xyz[0]:14.8f} {xyz[1]:14.8f} {xyz[2]:14.8f} {ids[symbol]}"
        for xyz, symbol in zip(positions, atom_species)
    )
    from ase.data import atomic_numbers

    csl = tuple(f" {ids[symbol]} {atomic_numbers[symbol]} {symbol}" for symbol in symbols)
    cell_rows = tuple(" " + " ".join(f"{value:.12f}" for value in vector)
                      for vector in atoms1.cell.array)
    header = []
    for key in ("SystemName", "SystemLabel"):
        value = data2.get(normalize_key(key)) or data1.get(normalize_key(key))
        if value:
            header.append(f"{key:<23} {value}")
    header.extend((f"NumberOfAtoms          {len(positions)}",
                   f"NumberOfSpecies        {len(symbols)}"))
    lines = header + [
        "%block ChemicalSpeciesLabel", *csl, "%endblock ChemicalSpeciesLabel",
        "LatticeConstant 1.0 Ang",
        "%block LatticeVectors", *cell_rows, "%endblock LatticeVectors",
        "AtomicCoordinatesFormat Ang",
        "%block AtomicCoordinatesAndAtomicSpecies", *coords,
        "%endblock AtomicCoordinatesAndAtomicSpecies",
    ]
    return "\n".join(lines) + "\n"


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("fdf1", type=Path, help="source of lattice and first coordinates")
    parser.add_argument("fdf2", type=Path, help="source of species order and added coordinates")
    parser.add_argument("-l", type=int, choices=(1,), default=1, help="lattice source file (default: 1)")
    parser.add_argument("-al", type=int, choices=(2,), default=2, help="species order source file (default: 2)")
    parser.add_argument("-ac", type=int, choices=(1, 2), default=1,
                        help="write coordinates from this file first, then the other (default: 1)")
    parser.add_argument("-d", type=float, default=2.88, metavar="ANG",
                        help="target z distance from slab top Au to added Au (default: 2.88)")
    parser.add_argument("-o", "--outfile", type=Path, default=Path("STRUCT.fdf"))
    args = parser.parse_args(argv)
    try:
        output = combine(args.fdf1, args.fdf2, args.d, args.ac)
    except (OSError, ValueError) as exc:
        parser.error(str(exc))
    args.outfile.write_text(output)
    print(f"Wrote {args.outfile} ({output.count(chr(10))} lines)")


if __name__ == "__main__":
    main()

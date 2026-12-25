#!/home/joonho/anaconda3/bin/python
"""Convert geometry files, including SIESTA ANI trajectories to extxyz."""

import argparse
from pathlib import Path


def read_fdf_atoms(filename):
    from libfdf import get_fdf_dict, normalize_key
    from libsiesta import read_atoms

    data = get_fdf_dict(filename)
    atoms = read_atoms(lambda key, default=None: data.get(normalize_key(key), default))
    if atoms is None:
        raise ValueError(f"could not read a complete structure and cell from {filename}")
    return atoms


def find_structure(source, explicit=None):
    if explicit:
        path = Path(explicit).expanduser()
        if not path.is_file():
            raise FileNotFoundError(f"structure file not found: {path}")
        return path
    for name in ("STRUCT.fdf", "STRUCT_OUT"):
        path = source.parent / name
        if path.is_file():
            return path
    return None


def convert_format(filename, out_format="xyz", structure=None, revert=False, output_name=None):
    from ase.io import read, write

    source = Path(filename).expanduser()
    if not source.is_file():
        raise FileNotFoundError(f"input file not found: {source}")
    suffix = source.suffix.lstrip(".")
    if not suffix:
        raise ValueError(f"input should have an extension: {source}")
    stem = source.stem
    if revert:
        stem, suffix = suffix, stem

    fmt = out_format.lower()
    ase_format = "extxyz" if fmt in ("exyz", "extxyz") else fmt
    output = (source.with_name(f"{stem}.{ase_format}") if output_name in (None, "inf")
              else Path(output_name).expanduser())
    source_format = "xyz" if suffix.lower() == "ani" else suffix

    if suffix.lower() in ("fdf",):
        atoms = read_fdf_atoms(source)
        frames = [atoms]
    else:
        frames = read(source, index=":" if suffix.lower() == "ani" else -1,
                      format=source_format)
        if not isinstance(frames, list):
            frames = [frames]

    if suffix.lower() == "ani" and ase_format == "extxyz":
        ref = find_structure(source, structure)
        if ref is None:
            raise ValueError("ANI has no cell; add STRUCT.fdf beside it or pass -s STRUCT.fdf")
        reference = (read_fdf_atoms(ref) if ref.suffix.lower() == ".fdf"
                     else read(ref, format="struct_out"))
        for frame in frames:
            if len(frame) != len(reference):
                raise ValueError(
                    f"atom count differs: ANI has {len(frame)}, {ref} has {len(reference)}")
            frame.set_cell(reference.cell)
            frame.set_pbc(reference.pbc)

    if ase_format == "xyz" and len(frames) == 1:
        write(output, frames[0], format="xyz")
    else:
        write(output, frames, format=ase_format)
    print(f"Wrote {output}")
    if suffix.lower() == "ani" and ase_format == "extxyz":
        print(f"Cell from {ref}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inf", help="input geometry or SIESTA ANI trajectory")
    parser.add_argument("-of", "--out-format", default="xyz",
                        help="output format (use exyz for extended XYZ with cell; default: xyz)")
    parser.add_argument("-l", "--lattice",
                        help="structure file supplying ANI cell (default: sibling STRUCT.fdf or STRUCT_OUT)")
    parser.add_argument("-o", "--outfile", default="inf", metavar="FILE|inf",
                        help="output file; inf uses the input filename stem (default)")
    parser.add_argument("-r", "--revert", action="store_true",
                        help="input name is extension first, e.g. POSCAR.name")
    args = parser.parse_args()
    try:
        convert_format(args.inf, args.out_format, args.lattice, args.revert, args.outfile)
    except (OSError, ValueError, KeyError, ImportError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()

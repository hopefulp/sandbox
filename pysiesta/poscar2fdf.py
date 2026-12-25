#!/home/joonho/anaconda3/bin/python
"""Convert a VASP POSCAR to a SIESTA structure FDF."""

import argparse
from pathlib import Path

from libsiesta import poscar_to_fdf


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("poscar", type=Path)
    parser.add_argument("-o", "--outfile", default="STRUCT.fdf", metavar="FILE|inf",
                        help="output path (default: STRUCT.fdf); inf replaces the input suffix with .fdf")
    parser.add_argument("-sn", "--system-name", help="write SystemName")
    parser.add_argument("-sl", "--system-label", help="write SystemLabel")
    parser.add_argument("-snl", "--system-name-label", action="store_true",
                        help="use the input filename stem for both SystemName and SystemLabel")
    args = parser.parse_args()
    output = args.poscar.with_suffix(".fdf") if args.outfile == "inf" else Path(args.outfile)
    if output.resolve() == args.poscar.resolve():
        parser.error("input and output paths must be different")
    poscar_to_fdf(str(args.poscar), str(output))
    name = args.poscar.stem if args.system_name_label else args.system_name
    label = args.poscar.stem if args.system_name_label else args.system_label
    if name or label:
        from libfdf import format_entry, read_fdf
        doc = read_fdf(output)
        data = doc.as_dict()
        lines = []
        if not data.get("systemname") and name:
            lines.append(format_entry("SystemName", name))
        if not data.get("systemlabel") and label:
            lines.append(format_entry("SystemLabel", label))
        if lines:
            output.write_text("\n".join(lines) + "\n" + output.read_text())


if __name__ == "__main__":
    main()

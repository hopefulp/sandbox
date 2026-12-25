#!/home/joonho/anaconda3/bin/python
"""Convert SIESTA STRUCT_OUT to a structure FDF."""

import argparse
from pathlib import Path

from libsiesta import write_siesta_struct


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("path", type=Path, help="STRUCT_OUT file or job directory containing one")
    parser.add_argument("-o", "--outfile", default="struct_out.fdf",
                        help="output structure FDF (default: struct_out.fdf)")
    parser.add_argument("-u", "--usage", action="help")
    args = parser.parse_args()
    source = args.path.expanduser()
    if source.is_dir():
        matches = sorted(p for p in source.iterdir()
                         if (p.name == "STRUCT_OUT" or p.name.endswith(".STRUCT_OUT")) and p.is_file())
        if not matches:
            parser.error(f"no STRUCT_OUT file found in {source}")
        if len(matches) > 1:
            parser.error(f"multiple STRUCT_OUT files in {source}; specify one: "
                         + ", ".join(p.name for p in matches))
        source = matches[0]
    if not source.is_file():
        parser.error(f"input file not found: {source}")
    write_siesta_struct(source, args.outfile)
    print(f"Wrote {Path(args.outfile).resolve()}")


if __name__ == "__main__":
    main()

#!/home/joonho/anaconda3/bin/python
"""Plot total DOS from a SIESTA .DOS or Eig2DOS output file."""

import argparse
import math
from pathlib import Path
import re


def fermi_level(path):
    """Read the energy reference from an Eig2DOS header or matching .EIG."""
    with path.open() as stream:
        for line in stream:
            line = line.strip()
            if not line:
                continue
            if not line.startswith("#"):
                break
            match = re.match(r"#\s*E_F\s*=\s*(\S+)\s+eV(.*)", line, re.I)
            if match:
                if "shifted to zero" in match[2].lower():
                    return 0.0
                return float(match[1])
    eig = path.with_suffix(".EIG")
    if eig != path and eig.is_file():
        with eig.open() as stream:
            fields = stream.readline().split()
        if not fields:
            raise ValueError(f"missing Fermi energy in {eig}")
        return float(fields[0])
    return None


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("file", type=Path, metavar="DOS_FILE")
    parser.add_argument("-x", "--x-range", nargs=2, type=float, metavar=("X1", "X2"),
                        help="plotted energy range in eV")
    args = parser.parse_args()
    if args.x_range is not None:
        xmin, xmax = args.x_range
        if not (math.isfinite(xmin) and math.isfinite(xmax) and xmin < xmax):
            parser.error("-x requires finite limits with X1 < X2")
    path = args.file.expanduser()

    import matplotlib.pyplot as plt
    import numpy as np

    try:
        data = np.loadtxt(path, ndmin=2)
        ncols = data.shape[1]
        if ncols == 2:
            total = data[:, 1]
        elif ncols == 4:
            total = data[:, 3]  # Eig2DOS includes the total explicitly.
        elif ncols in (3, 5):
            total = data[:, 1] + data[:, 2]  # Sum the two spin diagonal terms.
        else:
            raise ValueError(f"{path}: expected 2, 3, 4 or 5 DOS columns, found {ncols}")
        ef = fermi_level(path)
    except (OSError, ValueError) as exc:
        parser.error(str(exc))

    energy = data[:, 0]
    if ef is None:
        plt.xlabel("Energy (eV)")
    else:
        energy = energy - ef
        plt.axvline(0, linestyle="--", color="gray")
        plt.xlabel("Energy - Ef (eV)")
    plt.plot(energy, total)
    if args.x_range is not None:
        plt.xlim(*args.x_range)
    plt.ylabel("DOS (states/eV)")
    plt.ylim(bottom=0)
    plt.tight_layout()
    output = path.with_name(f"{path.stem}_DOS.png")
    plt.savefig(output, dpi=300)
    print(f"Saved {output}")
    plt.show()


if __name__ == "__main__":
    main()

#!/home/joonho/anaconda3/bin/python
"""Plot band lines directly from a SIESTA .bands file."""

import argparse
import math
from pathlib import Path

from libmath import number


def read_bands(path):
    """Read Fermi energy, k-path distances, spin channels and special points."""
    with path.open(encoding="utf-8") as source:
        def read_line(context):
            for line in source:
                if line.strip():
                    return line.strip()
            raise ValueError(f"unexpected end of file while reading {context}")

        fermi, = map(number, read_line("Fermi energy").split())
        k_limits = read_line("k-path limits").split()
        energy_limits = read_line("energy limits").split()
        if len(energy_limits) == 3:
            raise ValueError("this is a BandPoints file; plotting a path requires BandLines")
        if len(k_limits) != 2 or len(energy_limits) != 2:
            raise ValueError("invalid limits in the .bands header")
        nbands, nspin, nkpts = map(int, read_line("band, spin and k-point counts").split())
        if nbands < 1 or nkpts < 1 or nspin not in (1, 2):
            raise ValueError("invalid band, spin or k-point count")

        distances, energies = [], []
        width = 1 + nbands * nspin
        for index in range(nkpts):
            context = f"k-point {index + 1}"
            fields = read_line(context).split()
            # SIESTA wraps a k-point's eigenvalues across multiple records.
            while len(fields) < width:
                fields.extend(read_line(context).split())
            if len(fields) != width:
                raise ValueError(f"{context}: expected {width - 1} eigenvalues")
            values = list(map(number, fields))
            distances.append(values[0])
            energies.append(values[1:])

        nspecial, = map(int, read_line("number of special points").split())
        if nspecial < 0:
            raise ValueError("invalid special point count")
        special = {}
        for _ in range(nspecial):
            coordinate, *label_text = read_line("special point").split(maxsplit=1)
            label = label_text[0].strip() if label_text else ""
            if len(label) >= 2 and label[0] == label[-1] and label[0] in "\"'":
                label = label[1:-1].strip()
            if label.casefold() in {"g", "gamma", "\\gamma"}:
                label = "Γ"
            labels = special.setdefault(number(coordinate), [])
            if label and label not in labels:
                labels.append(label)

    import numpy as np

    energies = np.asarray(energies).reshape(nkpts, nspin, nbands)
    if not math.isfinite(fermi) or not np.isfinite(distances).all() or not np.isfinite(energies).all():
        raise ValueError("found a nonfinite Fermi energy, k-point or eigenvalue")
    return fermi, distances, energies, {k: "|".join(labels) for k, labels in special.items()}


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("file", type=Path, metavar="BANDS_FILE")
    parser.add_argument("-r", "--reference", choices=("fermi", "vbm"), default="fermi",
                        help="energy zero (default: fermi); vbm uses the highest sampled level at or below Ef")
    parser.add_argument("-y", "--energy-range", nargs=2, type=float, metavar=("EMIN", "EMAX"),
                        help="plotted energy range relative to the selected reference (eV)")
    args = parser.parse_args(argv)
    path = args.file.expanduser()
    if args.energy_range is not None:
        emin, emax = args.energy_range
        if not (math.isfinite(emin) and math.isfinite(emax) and emin < emax):
            parser.error("-y requires finite limits with EMIN < EMAX")

    try:
        fermi, distances, energies, special = read_bands(path)
    except (OSError, ValueError) as exc:
        parser.error(f"{path}: {exc}")

    reference = fermi
    ylabel = r"$E - E_{\mathrm{F}}$ (eV)"
    if args.reference == "vbm":
        occupied = energies[energies <= fermi]
        if occupied.size == 0:
            parser.error(f"{path}: no energies at or below Ef to use as the VBM")
        reference = float(occupied.max())
        ylabel = r"$E - E_{\mathrm{VBM}}$ (eV)"

    import matplotlib.pyplot as plt

    fig, ax = plt.subplots()
    ax.axhline(0, color="0.45", linestyle="--", linewidth=0.9)
    for coordinate in special:
        ax.axvline(coordinate, color="0.8", linewidth=0.8)
    if special:
        ax.set_xticks(list(special))
        ax.set_xticklabels(list(special.values()))

    nspin = energies.shape[1]
    for spin, color in enumerate(("tab:blue", "tab:orange")[:nspin]):
        lines = ax.plot(distances, energies[:, spin, :] - reference, color=color,
                        linewidth=0.9, marker="." if len(distances) == 1 else None)
        if nspin == 2:
            lines[0].set_label(("Spin up", "Spin down")[spin])
    if nspin == 2:
        ax.legend()
    if distances[0] < distances[-1]:
        ax.set_xlim(distances[0], distances[-1])
    if args.energy_range is not None:
        ax.set_ylim(*args.energy_range)
    ax.set_ylabel(ylabel)
    ax.set_xlabel("k-path")
    fig.tight_layout()
    output = path.with_name(f"{path.stem}_bands.png")
    fig.savefig(output, dpi=300)
    print(f"Saved {output}")
    plt.show()


if __name__ == "__main__":
    main()

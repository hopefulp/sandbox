#!/home/joonho/anaconda3/bin/python
"""Create a SIESTA job directory from an existing input, SCF or optimization job."""

import argparse
from pathlib import Path

from libsiesta import (CONTINUATION_PROFILES, DOS_BROADENING, DOS_ENERGY_POINTS,
                       DOS_ENERGY_RANGE, continuation_paths, make_dos_job, make_sp_job,
                       siesta_input_protection, write_continuation)


def copy_inputs(old_dir, new_dir):
    old, new = continuation_paths(old_dir, new_dir)
    protected = siesta_input_protection(old, recursive=True)
    files = []
    for item in old.rglob("*"):
        if not (item.is_file() or item.is_symlink()):
            continue
        if item.absolute() in protected or item.resolve() in protected:
            files.append(item)
    if not any(item == old / "RUN.fdf" for item in files):
        raise ValueError(f"RUN.fdf is not a copyable input in {old}")

    copies = {source.relative_to(old): source for source in files}
    write_continuation(new, copies, {})
    return sorted(copies)


def main(argv=None):
    parser = argparse.ArgumentParser(
        description=__doc__, allow_abbrev=False,
        epilog="Example: sie_make_cont.py -d SI -nd SIsp -j sp")
    parser.add_argument("-d", "--old-dir", required=True, type=Path, metavar="DIR",
                        help="existing SIESTA job directory")
    parser.add_argument("-nd", "--new-dir", required=True, type=Path, metavar="DIR",
                        help="new job directory (must not already exist)")
    parser.add_argument("-j", "--job", choices=("ini", *CONTINUATION_PROFILES), default="ini",
                        help="ini copies inputs (default); sp and dos use SCF or completed opt")
    dos = parser.add_argument_group("DOS options")
    dos.add_argument("-k", "--kpoints", type=int, metavar="N",
                     help="PDOS k-points along each periodic axis (default: reuse SCF sampling)")
    dos.add_argument("-er", "--energy-range", nargs=2, type=float, metavar=("EMIN", "EMAX"),
                     help=f"energy window in eV relative to EF (default: {DOS_ENERGY_RANGE[0]:g} "
                          f"{DOS_ENERGY_RANGE[1]:g})")
    dos.add_argument("-b", "--broadening", type=float, metavar="EV",
                     help=f"Gaussian width in eV (default: {DOS_BROADENING:g})")
    dos.add_argument("-ne", "--ngrid-energy", "--ngrid_energy", type=int, metavar="N",
                     help=f"number of energy points (default: {DOS_ENERGY_POINTS})")
    args = parser.parse_args(argv)
    options = {
        key: value for key, value in {
            "kpoints": args.kpoints, "energy_range": args.energy_range,
            "broadening": args.broadening, "ngrid_energy": args.ngrid_energy,
        }.items() if value is not None
    }
    if args.job != "dos" and options:
        parser.error("DOS options require -j dos")
    try:
        if args.job == "dos":
            files, changes, kpt, reuse_dm = make_dos_job(args.old_dir, args.new_dir, **options)
        elif args.job == "sp":
            files, changes, kpt, reuse_dm = make_sp_job(args.old_dir, args.new_dir)
        else:
            files = copy_inputs(args.old_dir, args.new_dir)
    except (OSError, ValueError, ImportError) as exc:
        parser.error(str(exc))
    print(f"Created {args.new_dir}/ from {args.old_dir}/")
    print("  " + "  ".join(map(str, files)))
    if args.job != "ini":
        added = list(changes.added)
        if kpt is not None:
            added.append("PDOS.kgrid.MonkhorstPack")
        for heading, keys in (("Commented out", changes.commented),
                              ("Changed", changes.changed), ("Added", added)):
            if keys:
                print(f"{heading}: " + ", ".join(keys))
        if args.job == "dos":
            print(f"PDOS k-points: {kpt}" if kpt else "PDOS k-points: inherited from SCF")
        print("SCF restart: saved DM" if reuse_dm else "SCF restart: atomic density")
    return 0


if __name__ == "__main__":
    main()

#!/home/joonho/anaconda3/bin/python
"""Create a new SIESTA single-point job from an FDF structure."""

import argparse
from pathlib import Path

from libfdf import normalize_key, read_fdf
from libsiesta import CALCULATION_TYPES, WRITE_OPTIONS, create_job


def parse_kpoints(value):
    try:
        count = int(value)
    except ValueError:
        return Path(value)
    if count < 1:
        raise argparse.ArgumentTypeError("k-point count must be a positive integer")
    return count


def build_parser():
    parser = argparse.ArgumentParser(
        description=__doc__, allow_abbrev=False,
        epilog='Example: sie_make_ini.py -s h2o.fdf -xc pbe')
    job = parser.add_argument_group("Job and input")
    job.add_argument("-s", "--structure", required=True, type=Path, metavar="FILE",
                     help="structure FDF with SystemName, SystemLabel, species and coordinates (copied as STRUCT.fdf)")
    job.add_argument("-io", "--input-option", dest="input_options", nargs=2,
                     action="append", metavar=("KEY", "VALUE"), default=[],
                     help="set or add an FDF key-value pair; repeat as needed (e.g. -io MD.VariableCell T)")
    job.add_argument("-k", "--kpoints", type=parse_kpoints, metavar="N|FILE",
                     help="grid count along periodic directions (default 5); 0D uses Gamma; "
                          "a KPT.fdf file may be supplied instead")
    job.add_argument("-d", "--directory", "--job", dest="job", type=Path, metavar="DIR",
                     help="job directory (default: uppercase structure filename stem); "
                          "ask before overwriting inputs in an existing directory")
    job.add_argument("-j", "--calculation", choices=CALCULATION_TYPES, default="sp",
                     help="calculation type: sp, opt, md, fc (default: sp)")
    job.add_argument("-wo", "--write_option", choices=WRITE_OPTIONS, default="standard",
                     help="RUN.fdf defaults: minimal (header and structure), standard "
                          "(key settings, default), full (all template settings)")
    pp = parser.add_argument_group("Pseudopotentials (default: ini/psf/)")
    pp.add_argument("-pp", "--pp", "--pp-tag", metavar="DIR",
                    help="PP directory in the current directory, an absolute path, or ini/psf/ tag (e.g. codex)")
    pp.add_argument("-xc", "-ex", "--xc", "--exchange", dest="exchange", type=str.lower, metavar="XC",
                    help="pbe or pb sets GGA/PBE and copies X.psf.pbe as X.psf (LDA uses X.psf)")

    job.add_argument("-noa", "--number-of-atoms", type=int, metavar="N",
                     help="NumberOfAtoms (default: count coordinate rows)")
    job.add_argument("-nos", "--number-of-species", type=int, metavar="N",
                     help="NumberOfSpecies (default: count species rows)")
    return parser


def main(argv=None):
    parser = build_parser()
    args = parser.parse_args(argv)
    try:
        structure_data = read_fdf(args.structure).as_dict()
        for key in ("SystemName", "SystemLabel"):
            if not structure_data.get(normalize_key(key)):
                parser.error(f"{key} is required in structure FDF: {args.structure}")
        job, label, files = create_job(**vars(args))
    except (OSError, ValueError) as exc:
        parser.error(str(exc))
    if job is None:
        return 0
    print(f"Created {job}/ (SystemLabel {label})")
    generated = ["RUN.fdf", "STRUCT.fdf"]
    if (job / "KPT.fdf").is_file() and "KPT.fdf" not in files:
        generated.append("KPT.fdf")
    if args.calculation == "fc":
        generated.append("vibra.fdf")
    print("  " + "  ".join(generated + list(files)))
    source_dirs = {source.parent for source in files.values()}
    if len(source_dirs) == 1:
        source_dir = next(iter(source_dirs))
        ini_dir = Path(__file__).resolve().parent / "ini"
        try:
            shown = source_dir.relative_to(ini_dir.parent).as_posix()
            shown = shown[0].upper() + shown[1:] if shown else shown
        except ValueError:
            shown = str(source_dir)
        print(f"PP was copied from {shown}/")
    else:
        print("PP was copied from " + ", ".join(str(path) for path in sorted(source_dirs)))
    return 0


if __name__ == "__main__":
    main()

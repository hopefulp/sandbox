#!/home/joonho/anaconda3/bin/python
"""Create a new SIESTA single-point job from an FDF structure."""

import argparse
from pathlib import Path

from libfdf import read_fdf
from libsiesta import (CALCULATION_TYPES, SYSTEM_PROFILES, SYSTEM_TYPES, WRITE_OPTIONS,
                       classify_fdf_data, create_job)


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
                     help="structure FDF with species and coordinates (copied as STRUCT.fdf)")
    job.add_argument("-j", "--calculation", choices=CALCULATION_TYPES, default="sp",
                     help="sp (default), opt (fixed cell), copt (relax atoms and cell), md, or fc")
    job.add_argument("-k", "--kpoints", type=parse_kpoints, metavar="N|FILE",
                     help="grid count along periodic directions (default 5); 0D uses Gamma; "
                          "a KPT.fdf file may be supplied instead")
    job.add_argument("--k_shift", "--k-shift", action="store_true",
                     help="shift the grid by 0.5 along periodic directions only")
    job.add_argument("-sys", "--system", choices=SYSTEM_TYPES,
                     help="select a preset directly (default: detect from structure); -io takes precedence")
    job.add_argument("-d", "--directory", "--job", dest="job", type=Path, metavar="DIR",
                     help="job directory (default: structure filename stem, preserving case); "
                          "ask before overwriting inputs in an existing directory")
    job.add_argument("-sn", "--system-name", help="SystemName (default: structure filename stem)")
    job.add_argument("-sl", "--system-label", help="SystemLabel (default: structure filename stem)")
    job.add_argument("-io", "--input-option", dest="input_options", nargs=2,
                     action="append", metavar=("KEY", "VALUE"), default=[],
                     help="set a registered FDF key (e.g. Mixer.Variant for SCF.Mixer.Variant); repeat as needed")
    job.add_argument("-wo", "--write_option", choices=WRITE_OPTIONS, default="standard",
                     help="RUN.fdf defaults: minimal (header and structure), standard "
                          "(key settings, default), full (all template settings)")
    pp = parser.add_argument_group("Pseudopotentials (default: ini/psf/)")
    pp.add_argument("-pp", "--pp", "--pp-tag", metavar="DIR",
                    help="external directory containing X.psf, or an ini/psf/ tag (e.g. codex)")
    pp.add_argument("-xc", "-ex", "--xc", "--exchange", dest="exchange", type=str.lower, metavar="XC",
                    help="pbe or pb sets GGA/PBE; in ini/psf it selects X.psf.pbe (LDA uses X.psf)")

    return parser


def main(argv=None):
    parser = build_parser()
    args = parser.parse_args(argv)
    try:
        selection = "specified" if args.system else "auto"
        if args.system is None:
            args.system = classify_fdf_data(read_fdf(args.structure).as_dict()).kind
        job, label, files = create_job(**vars(args))
    except (OSError, ValueError) as exc:
        parser.error(str(exc))
    if job is None:
        return 0
    print(f"Created {job}/ (SystemLabel {label})")
    defaults = "advanced default" if args.system in SYSTEM_PROFILES else "basic default"
    print(f"System characteristic: {args.system} ({selection}), {defaults}")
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

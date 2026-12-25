#!/home/joonho/anaconda3/bin/python
"""Create a SIESTA job directory from an existing input, SCF or optimization job."""

import argparse
from pathlib import Path

from libfdf import normalize_key, read_fdf, resolve_input_options
from libsiesta import (ContinuationEdits, CONTINUATION_PROFILES, DOS_BROADENING, DOS_ENERGY_POINTS,
                       DOS_ENERGY_RANGE, DOS_KPOINTS, continuation_geometry_file,
                       continuation_geometry_texts, continuation_input_copies, continuation_paths, make_band_job,
                       make_dos_job, make_opt_job, make_sp_job,
                       SYSTEM_TYPES, opt_restart_inputs, replacement_inputs,
                       spin_continuation_inputs, system_input_options,
                       write_continuation)


def copy_inputs(old_dir, new_dir, values, io_keys=(), *, structure=None, pp_sources=(), identity=None,
                job="ini", magnetization=None):
    old, new = continuation_paths(old_dir, new_dir)
    document = read_fdf(old / "RUN.fdf", base_dir=old)
    copies = continuation_input_copies(old, new, document)
    texts = {}
    geometry_source = geometry_file = None
    if job in ("spin", "cont"):
        if job == "spin":
            values, restart_files = spin_continuation_inputs(old, document.as_dict(), magnetization, values)
        else:
            values, restart_files = opt_restart_inputs(old, document.as_dict(), values, magnetization)
        copies = {path: source for path, source in copies.items()
                  if not path.name.lower().endswith((".dm", ".dm.nc"))}
        copies.update(restart_files)
    if structure is not None:
        # Saved electronic states and geometries belong to the old molecule.
        copies = {path: source for path, source in copies.items()
                  if not path.name.lower().endswith((".dm", ".dm.nc", ".xv", ".hsx"))}
        texts = replacement_inputs(old, copies, structure, pp_sources, identity, values, io_keys)
        geometry_source = structure
        geometry_file = Path("STRUCT.fdf")
    elif values:
        texts, geometry_source = continuation_geometry_texts(old, document, values,
                                                             final_geometry=job in ("spin", "cont"), group_added=True,
                                                             allow_interrupted=job == "cont",
                                                             io_keys=io_keys)
        if geometry_source is not None:
            geometry_file = continuation_geometry_file(document).relative_to(old)
    return write_continuation(new, copies, texts, geometry_source=geometry_source,
                              geometry_file=geometry_file,
                              input_edits=ContinuationEdits({}, (), magnetization) if magnetization else None)


def main(argv=None):
    parser = argparse.ArgumentParser(
        description=__doc__, allow_abbrev=False,
        epilog="Examples: sie_make_cont.py SI -j sp | sie_make_cont.py SIsp -j band")
    parser.add_argument("old_dir", type=Path, metavar="OLD_DIR",
                        help="existing SIESTA job directory")
    parser.add_argument("new_dir", nargs="?", type=Path, metavar="NEW_DIR",
                        help="job directory (default: append job name to OLD_DIR); "
                             "ask before overwriting existing inputs")
    parser.add_argument("-j", "--job", choices=("ini", "struct", "opt", "cont", *CONTINUATION_PROFILES, "spin"),
                        help="ini copies inputs; struct replaces STRUCT.fdf (default with -s); opt prepares CG; "
                             "cont restarts optimization from STRUCT_OUT and DM, including interrupted runs; "
                             "sp, dos and band continue an SCF or completed opt; spin prepares a spin job")
    parser.add_argument("-cl", "--copy_label", type=int, choices=(1, 2, 3),
                        help="restart files for sp/opt: 1 DM, 2 DM+XV, 3 DM+XV+CG "
                             "(OPT to SP: 2; OPT to OPT: 3)")
    parser.add_argument("--mag", nargs="+", metavar="ATOM_OR_MOMENT",
                        help="for a spin-polarized destination, set collinear DM.InitSpin from atom-index/moment pairs "
                             "(e.g. --mag 1 1 2 1 3 1) and disable DM restart")
    parser.add_argument("-s", "--structure", type=Path,
                        help="replacement structure for struct or opt")
    parser.add_argument("-p", "--psf", dest="pp_sources", type=Path, action="append", default=[],
                        metavar="FILE|DIR", help="source of missing PSFs; repeat for multiple sources")
    parser.add_argument("-sn", "--system-name", help="write SystemName in STRUCT.fdf (struct: keep the supplied structure's name or use its filename stem)")
    parser.add_argument("-sl", "--system-label", help="write SystemLabel in STRUCT.fdf (struct: keep the supplied structure's label or use its filename stem)")
    parser.add_argument("-snl", "--system-name-label", action="store_true",
                        help="use the replacement structure filename stem for SystemName and SystemLabel")
    parser.add_argument("-sys", "--system", choices=SYSTEM_TYPES,
                        help="apply system-specific settings to the new job; -io takes precedence")
    parser.add_argument("-io", "--input-option", dest="input_options", nargs=2,
                        action="append", metavar=("KEY", "VALUE"), default=[],
                        help="set a registered FDF key (e.g. Mixer.Variant for SCF.Mixer.Variant); repeat as needed")
    dos = parser.add_argument_group("DOS options")
    dos.add_argument("-k", "--kpoints", metavar="N|DIR|FILE",
                     help=f"PDOS grid count (default: {DOS_KPOINTS}); with -j opt, copy KPT.fdf from DIR or FILE")
    dos.add_argument("-er", "--energy-range", nargs=2, type=float, metavar=("EMIN", "EMAX"),
                     help=f"energy window in eV relative to EF (default: {DOS_ENERGY_RANGE[0]:g} "
                          f"{DOS_ENERGY_RANGE[1]:g})")
    dos.add_argument("-b", "--broadening", type=float, metavar="EV",
                     help=f"Gaussian width in eV (default: {DOS_BROADENING:g})")
    dos.add_argument("-ne", "--ngrid-energy", "--ngrid_energy", type=int, metavar="N",
                     help=f"number of energy points (default: {DOS_ENERGY_POINTS})")
    band = parser.add_argument_group("Band options")
    band.add_argument("-bp", "--band-file", type=Path, metavar="FDF",
                      help="FDF with BandLines or BandPoints (default: source path or ASE symmetry path)")
    args = parser.parse_intermixed_args(argv)
    if args.job is None or (args.job == "ini" and args.structure is not None):
        args.job = "struct" if args.structure is not None else "ini"
    old_dir = args.old_dir
    new_dir = args.new_dir
    if new_dir is None:
        source = old_dir.expanduser()
        if source.name in ("", ".."):
            source = source.resolve()
        if not source.name:
            parser.error("NEW_DIR is required when OLD_DIR is the filesystem root")
        new_dir = source.with_name(source.name + args.job)
    options = {
        key: value for key, value in {
            "energy_range": args.energy_range,
            "broadening": args.broadening, "ngrid_energy": args.ngrid_energy,
        }.items() if value is not None
    }
    if args.job == "dos" and args.kpoints is not None:
        try:
            options["kpoints"] = int(args.kpoints)
        except ValueError:
            parser.error("-j dos requires an integer -k N")
    opt_kpoints = args.kpoints if args.job == "opt" else None
    if args.kpoints is not None and args.job not in ("dos", "opt"):
        parser.error("-k requires -j dos or -j opt")
    if args.job != "dos" and options:
        parser.error("DOS options require -j dos")
    if args.job != "band" and args.band_file is not None:
        parser.error("-bp requires -j band")
    if args.copy_label is not None and (args.job not in ("opt", "sp") or args.structure is not None):
        parser.error("-cl requires -j sp or -j opt using the source geometry")
    if args.job == "struct" and args.structure is None:
        parser.error("-j struct requires -s FILE")
    if args.pp_sources and args.structure is None:
        parser.error("-p requires -s FILE")
    if args.job not in ("opt", "struct") and args.structure is not None:
        parser.error("-s requires -j struct or -j opt")
    if args.job not in ("opt", "struct") and (args.system_name or args.system_label or args.system_name_label):
        parser.error("-sn, -sl and -snl require -j struct or -j opt")
    if args.system_name_label and args.structure is None:
        parser.error("-snl requires -s")
    try:
        explicit = resolve_input_options(args.input_options)
        values = system_input_options(args.system, explicit)
        final_edits = ContinuationEdits(values, tuple(explicit), args.mag) if values or args.mag else None
        if args.job == "dos":
            files, changes, extra, reuse_dm = make_dos_job(old_dir, new_dir, input_edits=final_edits, **options)
        elif args.job == "band":
            files, changes, extra, reuse_dm = make_band_job(old_dir, new_dir, band_file=args.band_file, input_edits=final_edits)
        elif args.job == "sp":
            files, changes, extra, reuse_dm = make_sp_job(old_dir, new_dir, input_edits=final_edits, copy_label=args.copy_label)
        elif args.job == "opt":
            system_name = args.system_name
            system_label = args.system_label
            if args.structure is not None:
                source_data = read_fdf(args.structure).as_dict()
                if args.system_name_label:
                    system_name = args.structure.stem
                    system_label = args.structure.stem
                for key, attr in (("systemname", "system_name"), ("systemlabel", "system_label")):
                    current = system_name if attr == "system_name" else system_label
                    if not current and not source_data.get(key):
                        try:
                            value = input(f"{key}: ").strip()
                        except EOFError:
                            value = ""
                        if not value:
                            parser.error(f"missing {key} for -s {args.structure}")
                        if key == "systemname":
                            system_name = value
                        else:
                            system_label = value
            files, already_opt, _ = make_opt_job(
                old_dir, new_dir, structure=args.structure,
                system_name=system_name, system_label=system_label,
                kpoints=opt_kpoints, pp_sources=args.pp_sources, input_edits=final_edits, copy_label=args.copy_label)
            changes = extra = None
            reuse_dm = False
        else:
            identity = {}
            if args.system_name_label:
                identity.update(SystemName=args.structure.stem, SystemLabel=args.structure.stem)
            if args.system_name:
                identity["SystemName"] = args.system_name
            if args.system_label:
                identity["SystemLabel"] = args.system_label
            files = copy_inputs(old_dir, new_dir, values, explicit, structure=args.structure,
                                pp_sources=args.pp_sources, identity=identity,
                                job=args.job, magnetization=args.mag)
    except (OSError, ValueError, ImportError) as exc:
        parser.error(str(exc))
    if files is None:
        return 0
    if args.job in ("sp", "opt") and files.geometry_source is not None and args.structure is None:
        print(f"Opt to {args.job.upper()}")
    print(f"Created {new_dir}/ from {old_dir}/")
    copied = "  ".join(str(file) for file in files.copied)
    print(f"  Copied: {copied or '(none)'}")
    if files.geometry_source is not None:
        print(f"  {files.geometry_file} from {files.geometry_source.name}")
    if (args.job == "spin" or args.mag) and values:
        effective = read_fdf(Path(new_dir) / "RUN.fdf").as_dict()
        values = {key: effective[normalize_key(key)] for key in values}
    if values:
        print("Input options: " + ", ".join(f"{key} = {value}" for key, value in values.items()))
    if args.job == "opt":
        print("Existing CG optimization settings retained" if already_opt
              else "Changed RUN.fdf to fixed-cell CG optimization")
    elif args.job not in ("ini", "spin", "struct", "cont"):
        added = list(changes.added)
        if args.job == "dos" and extra is not None:
            added.append("PDOS.kgrid.MonkhorstPack")
        for heading, keys in (("Commented out", changes.commented),
                              ("Changed", changes.changed), ("Added", added)):
            if keys:
                print(f"{heading}: " + ", ".join(keys))
        if args.job == "dos":
            print(f"PDOS k-points: {extra}" if extra else "PDOS k-points: inherited from SCF")
        elif args.job == "band":
            print(f"Band path: {extra}")
        print("SCF restart: saved DM" if reuse_dm else "SCF restart: atomic density")
    return 0


if __name__ == "__main__":
    main()

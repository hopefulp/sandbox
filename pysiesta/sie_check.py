#!/home/joonho/anaconda3/bin/python
"""Check SIESTA input structures, calculation settings and results."""

import argparse
import math
import sys
import re
from pathlib import Path
from libfdf import FDF_KEY_GROUPS, normalize_key, read_fdf, recorded_input_keys
from libatom import FDF_XC_CODES, OUTPUT_XC_CODES, PSF_XC, psf_xc_code
from libsiesta import DEFAULT_VACUUM_THRESHOLD, MD_FDF_KEYS, classify_md_run
from periodic_table import PERIODIC_TABLE


OUTPUT_SUFFIXES = (".out", ".log")
NUMBER = r"([-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[Ee][-+]?\d+)?)"
TOTAL_RE = re.compile(r"siesta:\s+Total\s*=\s*" + NUMBER + r"(?=\s|$)", re.I)
OPT_ENERGY_RE = re.compile(r"siesta:\s+E_KS\(eV\)\s*=\s*" + NUMBER + r"(?=\s|$)", re.I)
OPT_STEP_RE = re.compile(r"Begin\s+(.+?)\s+(?:opt\.\s*)?move\s*=\s*(\d+)", re.I)
OPT_FORCE_RE = re.compile(r"^\s*Max\s+" + NUMBER + r"\s+constrained\s*$", re.I)
FORCE_TOL_RE = re.compile(r"^\s*redata:\s*Force tolerance\s*=\s*" + NUMBER + r"\s+eV/Ang\b", re.I)
XC_RE = re.compile(r"^\s*XC\.functional\s+(.+?)\s*$", re.IGNORECASE)
AUTHORS_RE = re.compile(r"^\s*XC\.authors\s+(.+?)\s*$", re.IGNORECASE)
MD_LINE_RE = re.compile(r"^\s*MD(?:\.[\w.-]+|_[\w.-]+)?\s+(.+?)\s*$", re.IGNORECASE)
OUT_XC_RE = re.compile(r"^\s*xc_check:\s*(.*?)\s*$", re.IGNORECASE)
OUT_SPIN_RE = re.compile(r"^\s*redata:\s*Spin configuration\s*=\s*(\S.*)$", re.I)
SPIN_MOMENT_RE = re.compile(r"^\s*spin moment:.*?\|S\|\s*=\s*\{[^}]*\}\s*" + NUMBER + r"\s*$", re.I)
RUN_END_RE = re.compile(r"(?:Job completed|>> End of run:|0_NORMAL_EXIT)", re.I)


def find_input(path):
    if path.is_file():
        if path.suffix.lower() == ".fdf":
            return path
        if path.suffix.lower() not in OUTPUT_SUFFIXES:
            return None
        # The sbatch wrapper writes JOB.log beside JOB/ during the run.
        job = path.with_suffix("")
        if job.is_dir():
            return find_input(job)
        candidates = [path.parent / "RUN.fdf", path.parent / f"{path.stem}.fdf"]
        candidates.extend(sorted(path.parent.glob("*.fdf")))
    else:
        candidates = [path / "RUN.fdf", path / f"{path.name}.fdf"]
    return next((item for item in candidates if item.is_file()), None)


def find_output(path):
    if path.is_file() and path.suffix.lower() in OUTPUT_SUFFIXES:
        return path
    job = path if path.is_dir() else path.parent
    # A rerun may leave an older JOB.out behind. Never borrow another job's
    # stdout or treat SIESTA's fdf.<timestamp>.log as calculation output.
    named = [base / (job.name + suffix) for suffix in OUTPUT_SUFFIXES
             for base in (job, job.parent)]
    output = max((p for p in named if p.is_file()),
                 key=lambda p: p.stat().st_mtime_ns, default=None)
    if output is not None:
        return output
    candidates = [job / (name + suffix) for suffix in OUTPUT_SUFFIXES
                  for name in ("siesta", "stdout")]
    candidates.extend(sorted(job.glob("*.out")))
    return next((item for item in candidates if item.is_file()), None)


def input_xc(path):
    functional = authors = None
    visited = set()

    def read(file):
        nonlocal functional, authors
        file = file.resolve()
        if file in visited:
            return
        visited.add(file)
        for raw in file.read_text(errors="replace").splitlines():
            line = re.split(r"[#!;]", raw, maxsplit=1)[0].strip()
            match = XC_RE.match(line)
            if match and functional is None:
                functional = match.group(1).split()[0]
            match = AUTHORS_RE.match(line)
            if match and authors is None:
                authors = match.group(1).split()[0]
            include = re.match(r"%include\s+['\"]?([^\s'\"]+)", line, re.I)
            if include:
                child = file.parent / include.group(1)
                if child.is_file():
                    read(child)

    read(path)
    return functional or "(default)", authors or "(default)"


def output_xc(path):
    lines = path.read_text(errors="replace").splitlines()
    values = [match.group(1) for line in lines if (match := OUT_XC_RE.match(line))]
    for index, value in enumerate(values):
        if value.lower().startswith("exchange-correlation functional"):
            if index + 1 < len(values) and values[index + 1]:
                return values[index + 1]
    return None


def fdf_values(path, keys):
    wanted = {key.lower() for key in keys}
    found = {}
    for raw in path.read_text(errors="replace").splitlines():
        line = re.split(r"[#!;]", raw, maxsplit=1)[0].strip()
        fields = line.split(None, 1)
        if len(fields) == 2 and fields[0].lower() in wanted:
            found[fields[0]] = fields[1]
    return found


def output_md(path):
    result = None
    cell = None
    steps = {}
    for raw in path.read_text(errors="replace").splitlines():
        match = re.match(r"\s*MD\.TypeOfRun\s+([^\s#!;]+)", raw, re.I)
        if match:
            result = match.group(1)
        count = re.match(r"\s*MD\.(Steps|NumCGsteps)\s+(\d+)\b", raw, re.I)
        if count:
            steps.setdefault(count.group(1).lower(), count.group(2))
        match = re.search(r"Geometry optimization:\s*([^\n,;]+)", raw, re.I)
        if match:
            description = match.group(1).strip()
            cell_match = re.search(r"\b(fixed|variable) cell\b", description, re.I)
            if cell_match:
                cell = cell_match.group(1).lower()
    return result, cell, steps.get("steps", steps.get("numcgsteps"))


def read_opt_output(path):
    """Read one snapshot for -c opt and -c tE, even while stdout grows."""
    rows = []
    forces = {}
    step = total = tolerance = None
    finished = False
    converged = None
    with path.open(errors="replace") as stream:
        for line in stream:
            if path.suffix.lower() == ".log" and not line.endswith("\n"):
                break  # last record may be only partly written
            move = OPT_STEP_RE.search(line)
            if move:
                step = int(move.group(2))
                total = None
                continue
            if force := OPT_FORCE_RE.match(line):
                if rows and (step is None or rows[-1][0] == step):
                    forces[rows[-1][0]] = float(force.group(1))
                continue
            if tol := FORCE_TOL_RE.match(line):
                tolerance = float(tol.group(1))
            if RUN_END_RE.search(line):
                finished = True
            if re.match(r"\s*outcoor:\s*Relaxed atomic coordinates\b", line, re.I):
                converged = True
            elif re.search(r"outcoor:\s*Final \(unrelaxed\) atomic coordinates|GEOM_NOT_CONV", line, re.I):
                converged = False
            final = TOTAL_RE.search(line)
            match = final or OPT_ENERGY_RE.search(line)
            if not match:
                continue
            energy = float(match.group(1))
            total = energy if final else None
            if step is not None:
                # The final Total repeats the last E_KS at higher precision.
                if rows and rows[-1][0] == step:
                    rows[-1] = (step, energy)
                else:
                    rows.append((step, energy))
            elif not final:
                rows.append((len(rows), energy))
    return rows, total, forces, tolerance, step, finished, converged


def psf_xc(path):
    code = psf_xc_code(path)
    if code is None:
        return "PSF first line has no XC code"
    if code not in PSF_XC:
        return f"unknown PSF XC code '{code}'"
    description, fdf = PSF_XC[code]
    return f"{code}: {description}; {fdf}"


def output_xc_codes(output_name):
    label = re.sub(r"\s+", " ", output_name.strip().lower())
    return OUTPUT_XC_CODES.get(label)


INI_KEYS = (
    "SystemName", "SystemLabel", "NumberOfAtoms", "NumberOfSpecies",
    "XC.functional", "XC.authors", "PAO.BasisType", "PAO.BasisSize",
    "PAO.EnergyShift", "PAO.SplitNorm", "SolutionMethod", "Spin", "DM.InitSpin",
    "NetCharge", "MeshCutoff", "OccupationFunction", "ElectronicTemperature",
    *FDF_KEY_GROUPS["SCF"], "kgrid_Monkhorst_Pack", "kgrid_cutoff",
    "MD.TypeOfRun", "MD.Steps", "MD.NumCGsteps", "MD.VariableCell",
    "MD.MaxForceTol", "MD.LengthTimeStep", "MD.InitialTemperature",
    "FC.First", "FC.Last", "FC.Displacement",
)


def format_initial_spins(rows, data):
    symbols = {number: symbol for symbol, (number, _) in PERIODIC_TABLE.items()}
    species = {}
    for row in data.get("chemicalspecieslabel", ()):
        index, atomic_number, label, *_ = row.split()
        species[int(index)] = symbols.get(abs(int(atomic_number)), label)
    coordinates = data.get("atomiccoordinatesandatomicspecies", ())
    items = []
    for row in rows:
        serial, *spin = row.split()
        atom = int(serial)
        symbol = "?"
        if 1 <= atom <= len(coordinates):
            fields = coordinates[atom - 1].split()
            if len(fields) >= 4:
                symbol = species.get(int(fields[3]), "?")
        items.append(" ".join([serial, *spin, f"({symbol})"]))
    return ", ".join(items)


def input_summary(path):
    fdf = path if path.is_file() and path.suffix.lower() == ".fdf" else find_input(path)
    if fdf is None:
        raise ValueError(f"RUN.fdf or input FDF not found for {path}")
    data = read_fdf(fdf).as_dict()
    extra_keys = recorded_input_keys(fdf.read_text(encoding="utf-8"))
    values = {}
    for key in (*INI_KEYS, *extra_keys):
        normalized = normalize_key(key)
        value = data.get(normalized)
        if normalized == "dminitspin" and isinstance(value, tuple):
            values["DM.InitSpin"] = format_initial_spins(value, data)
        if isinstance(value, str):
            values[key] = value
    print(f"Input summary ({fdf}):")
    for key, value in values.items():
        if not key.startswith(("MD.", "FC.")):
            print(f"  {key:<25} {value}")

    run_type = values.get("MD.TypeOfRun")
    steps = values.get("MD.Steps", values.get("MD.NumCGsteps"))
    kind = classify_md_run(run_type, steps)[0] if run_type else "sp"
    print(f"\nCalculation theme:: {kind.upper()}")
    for key, value in values.items():
        if key.startswith(("MD.", "FC.")):
            print(f"  {key:<25} {value}")

    functional = str(data.get("xcfunctional", "(default)"))
    authors = str(data.get("xcauthors", "(default)"))
    expected = FDF_XC_CODES.get((functional.lower(), authors.lower()))
    psfs = sorted(fdf.parent.glob("*.psf"))
    print(f"  PP XC")
    if not psfs:
        print("    no PSF files found")
    for psf in psfs:
        code = psf_xc_code(psf)
        if code in PSF_XC:
            desc = PSF_XC[code][0]
            matched = code in expected if expected else None
            status = "match" if matched else "not-match" if matched is False else "unverified"
            print(f"    {psf.name:<12} {code}: {desc} [{status}]")
        else:
            print(f"    {psf.name:<12} {psf_xc(psf)}")


def print_spin(path, stdout, fdf, use_log):
    if use_log:
        if stdout is None:
            raise ValueError(f"stdout (.out or .log) file not found for {path}")
        mode = moment = None
        finished = False
        with stdout.open(errors="replace") as stream:
            for line in stream:
                if match := OUT_SPIN_RE.match(line):
                    mode = match.group(1).strip().lower()
                    moment = None
                    finished = False
                elif match := SPIN_MOMENT_RE.match(line):
                    moment = float(match.group(1))
                elif RUN_END_RE.search(line):
                    finished = True
        prefix = f"Spin ({stdout.name}): "
        if mode is None:
            print(prefix + "unavailable (no spin configuration in output)")
        elif mode in ("none", "unpolarized", "non-polarized", "non-polarised"):
            print(prefix + "unpolarized")
        else:
            label = "Final spin" if finished else "Latest spin"
            value = f"{moment or 0.0:.5f} μB" if moment is not None else "unavailable"
            print(f"{prefix}polarized ({mode}), {label} = {value}")
    elif fdf is not None:
        data = read_fdf(fdf).as_dict()
        mode = data.get("spin")
        if mode is None:
            legacy_flags = (("spinorbit", "spin-orbit"), ("noncollinearspin", "non-collinear"),
                            ("spinpolarized", "polarized"))
            mode = next((name for key, name in legacy_flags
                         if key in data and data[key].lower() in ("", "t", "true", ".true.", "yes")),
                        "none (default)")
        print(f"Spin input ({fdf.name}): {mode}")
    else:
        raise ValueError(f"RUN.fdf or input FDF not found for {path}")


CHECKS = ("xc", "spin", "total", "energy", "total-energy", "tE", "te", "md", "MD", "opt", "ini", "input", "all")


def expand_checks(argv):
    """Accept both '-c opt tE' and '-c input DIR' without consuming DIR as a check."""
    result = []
    i = 0
    while i < len(argv):
        arg = argv[i]
        result.append(arg)
        i += 1
        if arg in ("-c", "-j", "--check") and i < len(argv):
            result.append(argv[i])
            i += 1
            while i < len(argv) and argv[i] in CHECKS:
                result.extend(("-c", argv[i]))
                i += 1
    return result


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("paths", nargs="*", metavar="PATH", help="one or more job directories or files")
    parser.add_argument("-c", "-j", "--check", dest="check", action="append", choices=CHECKS,
                        help="input (default): structure and settings; ini: key settings, explicit -io options and PP XC; "
                             "spin: spin configuration; all: XC and MD")
    parser.add_argument("-l", "--log", action="store_true",
                        help="read spin results from calculation stdout (.log or .out); default: input FDF")
    parser.add_argument("-p", "--include-pp", action="store_true",
                        help="also report XC metadata from PSF files (with -c xc)")
    group = parser.add_argument_group("Input table (-c input)")
    group.add_argument("--structure", choices=("auto", "molecule", "crystal"), default="auto")
    group.add_argument("--vacuum-threshold", "--vacuum", type=float, metavar="ANG",
                       default=DEFAULT_VACUUM_THRESHOLD,
                       help="minimum nuclear gap in angstroms for vacuum (default: %(default)s)")
    group.add_argument("--markdown", action="store_true", help="print Markdown tables")
    args = parser.parse_intermixed_args(expand_checks(sys.argv[1:] if argv is None else argv))
    args.check = args.check or ["input"]
    show_input = "input" in args.check
    if show_input:
        from libsie_input import print_input_tables

        if not math.isfinite(args.vacuum_threshold) or args.vacuum_threshold <= 0:
            parser.error("--vacuum-threshold must be finite and positive")
        args.paths = args.paths or ["."]
        args.check = [item for item in args.check if item != "input"]
        status = print_input_tables(args.paths, args.structure, args.vacuum_threshold, args.markdown)
        if status:
            return status
    if not args.paths:
        parser.error("specify at least one path")
    status = 0
    for index, name in enumerate(args.paths if args.check else ()):
        if index:
            print()
        if len(args.paths) > 1:
            print(f"# {name}")
        try:
            check_path(Path(name).expanduser().resolve(), args)
        except (OSError, ValueError) as exc:
            print(f"{parser.prog}: error: {exc}", file=sys.stderr)
            status = 2
    if show_input:
        print("To see exact keywords, use -c ini")
    return status


def check_path(path, args):
    if not path.exists():
        raise ValueError(f"path does not exist: {path}")
    if "ini" in args.check:
        input_summary(path)
        if args.check == ["ini"]:
            return
    fdf = find_input(path)
    stdout = find_output(path)
    wants_all = "all" in args.check
    wants_xc = wants_all or "xc" in args.check
    wants_energy = any(item.lower() in ("total", "energy", "total-energy", "te")
                        for item in args.check)
    wants_md = wants_all or any(item.lower() == "md" for item in args.check)
    wants_opt = "opt" in args.check
    include_pp = args.include_pp or (wants_all and path.is_dir())
    if "spin" in args.check:
        print_spin(path, stdout, fdf, args.log)
    if wants_md:
        values = fdf_values(fdf, MD_FDF_KEYS) if fdf else {}
        values = {k.lower(): v.split()[0] for k, v in values.items()}
        logged, cell, count = output_md(stdout) if stdout else (None, None, None)
        run_type = logged or values.get("md.typeofrun")
        if count is None:
            count = values.get("md.steps", values.get("md.numcgsteps"))
        if run_type:
            kind, _ = classify_md_run(run_type, count)
            label = {"opt": "Optimization", "md": "MD", "sp": "Single point"}.get(kind, "Run")
            suffix = f", cell = {cell}" if cell else ""
            if kind == "sp":
                suffix = ", MD.Steps = 0"
            print(f"{label}: MD.TypeOfRun = {run_type}{suffix}")
        else:
            print("Run type: unavailable (no MD.TypeOfRun in FDF or mode text in output)")
    if wants_opt or wants_energy:
        if stdout is None:
            raise ValueError(f"stdout (.out or .log) file not found for {path}")
        rows, total, forces, tolerance, current_step, finished, converged = read_opt_output(stdout)
    if wants_opt:
        if tolerance is not None:
            print(f"Force tolerance (MD.MaxForceTol) = {tolerance:g} eV/Ang")
        previous = None
        for step, energy in rows:
            delta = "—" if previous is None else f"{energy - previous:+.6f}"
            force = forces.get(step)
            fmax = "—" if force is None else f"{force:.6f}"
            print(f"Step {step:3d}: total energy = {energy:.6f} eV, ΔE = {delta} eV, Fmax = {fmax} eV/Ang")
            previous = energy
        if not rows:
            print("No completed optimization step energies yet.")
        if converged is True:
            print("Optimization status: converged")
        elif converged is False:
            print("Optimization status: not converged")
        elif not finished:
            if current_step is not None and (not rows or rows[-1][0] != current_step):
                print(f"Current optimization move {current_step:3d}: energy pending")
            print("Optimization status: not converged (job may still be running)")
        else:
            print("Optimization status: finished (convergence unconfirmed)")
    if wants_xc:
        effective_xc = output_xc(stdout) if stdout else None
        if effective_xc:
            expected = output_xc_codes(effective_xc)
            print(f"XC ({stdout.name}): {effective_xc}")
        elif fdf is not None:
            functional, authors = input_xc(fdf)
            expected = FDF_XC_CODES.get((functional.lower(), authors.lower()))
            print(f"XC input ({fdf.name}): {functional} / {authors}")
        else:
            raise ValueError(f"no FDF input or SIESTA output found for XC check: {path}")
        if include_pp:
            base = fdf.parent if fdf is not None else stdout.parent
            psfs = sorted(base.glob("*.psf"))
            psfs += sorted(p for p in base.glob("*.PSF") if p not in psfs)
            if not psfs and path.is_file() and path.suffix.lower() in OUTPUT_SUFFIXES:
                psfs += sorted(p for p in path.parent.parent.glob("*.psf") if p not in psfs)
            outcomes = []
            for psf in psfs:
                code = psf_xc_code(psf)
                matched = code in expected if expected and code in PSF_XC else None
                outcome = "match" if matched is True else "not-match" if matched is False else "unverified"
                outcomes.append(matched)
                print(f"XC PP ({psf.name}): {psf_xc(psf)} [{outcome}]")
            if not psfs:
                print(f"XC PP: no PSF files found in {base}")
            if False in outcomes:
                summary = "not matched"
            elif outcomes and all(outcomes):
                summary = "matched"
            else:
                summary = "unverified"
            print(f"Pseudopotential XC check: {summary}")
    if wants_energy:
        if total is not None:
            print(f"Total energy ({stdout.name}): {total:.6f} eV")
        elif rows:
            step, energy = rows[-1]
            print(f"Latest E_KS ({stdout.name}, step {step:3d}): {energy:.6f} eV")
        else:
            raise ValueError(f"no Total or completed E_KS yet in {stdout}")


if __name__ == "__main__":
    raise SystemExit(main())

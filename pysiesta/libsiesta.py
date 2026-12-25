"""SIESTA job preparation, structures, run types and output cleanup.

Use libfdf for reading and comparing FDF documents, libmath for numerical
operations. Geometry and converter dependencies are imported only on demand.
"""

from copy import deepcopy
from dataclasses import dataclass
import fnmatch
import math
import os
from pathlib import Path
import re
import shlex
import shutil
from tempfile import TemporaryDirectory

from libfdf import (FDF_KEY_TREE, SECTION_TITLES, edit_fdf, format_entry, input_path, input_section, keyword_group,
                    normalize_key, quote_path, read_fdf, record_input_keys, resolve_input_options)
from libmath import number
from libstructure import (DEFAULT_VACUUM_THRESHOLD, SYSTEM_TYPES, VacuumAnalysis, analyze_system,
                          analyze_vacuum, cartesian_orientation)

DEFAULT_KPOINTS = 5


# FDF input generation
INI_DIR = Path(__file__).resolve().parent / "ini"
CSL = "ChemicalSpeciesLabel"
COORDS = "AtomicCoordinatesAndAtomicSpecies"


# SIESTA 5.4.2 defaults for scalar keys whose changes we annotate in RUN.fdf.
SIESTA_DEFAULT_NOTES = {
    normalize_key(key): value for key, value in {
        "XC.functional": "LDA",
        "XC.authors": "PZ",
        "PAO.EnergyShift": "0.01 Ry",
        "Spin": "non-polarized",
        "MeshCutoff": "300 Ry",
        "MaxSCFIterations": "1000",
        "SCF.Mixer.History": "2",
        "SCF.Mixer.Weight": "0.25",
        "SCF.Mixer.Variant": "original",
        "SCF.H.Tolerance": "0.001 eV",
        "MD.TypeOfRun": "CG",
        "MD.Steps": "0",
        "MD.NumCGsteps": "0",
        "MD.VariableCell": "F",
        "MD.MaxForceTol": "0.04 eV/Ang",
        "MD.LengthTimeStep": "1.0 fs",
        "MD.InitialTemperature": "0 K",
    }.items()
}


# Only select keys here. Values and their output order come from FDF_DEFAULTS.
WRITE_OPTIONS = ("minimal", "standard", "full")
STANDARD_KEYS = {
    "XC": ("XC.functional", "XC.authors"),
    "PAO": ("PAO.BasisSize", "PAO.EnergyShift"),
    "Calculation": ("SolutionMethod", "MeshCutoff"),
    "SCF": ("MaxSCFIterations", "SCF.Mix", "SCF.Mixer.Method",
            "SCF.Mixer.Weight", "SCF.Mixer.History", "SCF.DM.Tolerance",
            "SCF.H.Tolerance"),
    "MD": ("MD.TypeOfRun", "MD.Steps"),
}

OPT_DEFAULTS = {"MD.TypeOfRun": "CG", "MD.MaxForceTol": "0.02 eV/Ang"}
CALCULATION_PROFILES = {
    "sp": {"MD.TypeOfRun": "CG", "MD.Steps": 0},
    "opt": {**OPT_DEFAULTS, "MD.NumCGsteps": 300, "MD.VariableCell": "F"},
    "copt": {**OPT_DEFAULTS, "MD.Steps": 300, "MD.VariableCell": "T"},
    "md": {"MD.TypeOfRun": "Verlet", "MD.Steps": 1000,
           "MD.LengthTimeStep": "1.0 fs", "MD.InitialTemperature": "300 K"},
    "fc": {"MD.TypeOfRun": "FC", "FC.First": 1,
           "FC.Last": None, "FC.Displacement": "0.04 Bohr"},
}
CALCULATION_TYPES = tuple(CALCULATION_PROFILES)

SYSTEM_PROFILES = {
    "metal-slab": {"SCF.Mixer.History": "6", "SCF.Mixer.Weight": "0.05"},
}


def system_input_options(system, input_options):
    if system is not None and system not in SYSTEM_TYPES:
        raise ValueError(f"unknown system profile: {system}")
    values = SYSTEM_PROFILES.get(system, {}).copy()
    values.update(resolve_input_options(input_options or ()))
    return values


def _template_defaults():
    sections = {section: {} for section in SECTION_TITLES}
    for subgroups in FDF_KEY_TREE.values():
        for entries in subgroups.values():
            for key, value in entries.items():
                if value is not None:
                    sections.setdefault(input_section(key), {})[key] = value
    return sections


FDF_DEFAULTS = _template_defaults()


def fdf_defaults(exchange=None):
    """Return independent, editable groups for one job."""
    groups = deepcopy(FDF_DEFAULTS)
    if exchange and exchange.lower() == "pbe":
        groups["XC"].update({"XC.functional": "GGA", "XC.authors": "PBE"})
    return groups


def apply_input_options(groups, pairs):
    """Apply explicit FDF key-value pairs to their output sections."""
    for key, value in pairs:
        groups.setdefault(input_section(key), {})[key] = value
    return groups


def input_groups(write_option="standard", exchange=None):
    """Select the RUN.fdf defaults to print, keeping explicitly requested XC."""
    groups = fdf_defaults(exchange)
    if write_option == "full":
        return groups
    if write_option == "minimal":
        return {"XC": groups["XC"]} if exchange else {}
    if write_option != "standard":
        raise ValueError(f"unknown write option: {write_option}")
    return {name: {k: v for k, v in values.items() if k in STANDARD_KEYS[name]}
            for name, values in groups.items() if name in STANDARD_KEYS}


def check_name(name, field):
    if not re.fullmatch(r"[A-Za-z0-9_][A-Za-z0-9_.+-]*", name):
        raise ValueError(f"invalid {field}: {name!r}")
    return name


def job_names(structure, job=None, system_label=None):
    """Resolve the output directory and SystemLabel independently."""
    stem = Path(structure).stem
    directory = Path(job).expanduser() if job is not None else Path(stem)
    check_name(directory.name, "job name")
    return directory, check_name(system_label or stem, "SystemLabel")


def required_block(data, key):
    rows = data.get(normalize_key(key))
    if not isinstance(rows, tuple) or not rows:
        raise ValueError(f"missing or empty %block {key}")
    return rows


def analyze_structure(data):
    """Validate coordinate rows and return atom count and ID-to-label mapping."""
    species = required_block(data, CSL)
    coords = required_block(data, COORDS)
    labels = {}
    for row in species:
        fields = row.split()
        if len(fields) != 3:
            raise ValueError(f"expected species ID, atomic number and label in {CSL}: {row}")
        index, atomic_number, label = fields
        index = int(index)
        if index in labels or not 1 <= index <= len(species) or int(atomic_number) <= 0:
            raise ValueError(f"invalid species index or atomic number in {CSL}: {row}")
        check_name(label, "species label")
        if label in labels.values():
            raise ValueError(f"duplicate species label: {label}")
        labels[index] = label

    for row in coords:
        fields = row.split()
        if len(fields) < 4 or int(fields[3]) not in labels:
            raise ValueError(f"invalid coordinates or unknown species ID: {row}")
        for value in fields[:3]:
            if not math.isfinite(number(value)):
                raise ValueError(f"invalid coordinate: {value}")
    return len(coords), labels


def matches_siesta_default(key, value, default):
    """Compare scalar FDF values, including common alternate unit spellings."""
    # Preserve the distinction between millielectronvolts and megaelectronvolts.
    fields = [part if part == "MeV" else part.casefold()
              for part in str(value).split(maxsplit=1)]
    reference = default.casefold().split(maxsplit=1)
    if fields == reference:
        return True
    literal = str(value).strip().casefold()
    if key == normalize_key("MD.VariableCell"):
        return literal in {"f", "false", ".false.", "no", "n"}
    if key == "spin":
        return literal in {"none", "non-polarised", "np", "n-p"}
    if len(fields) != len(reference):
        return False
    try:
        actual, expected = number(fields[0]), number(reference[0])
    except ValueError:
        return False
    if fields[1:] == reference[1:]:
        return actual == expected

    ry_to_ev = 13.605693123
    bohr_to_ang = 0.529177211
    units = {
        "ev": ("energy", 1.0), "mev": ("energy", 0.001), "MeV": ("energy", 1e6),
        "ry": ("energy", ry_to_ev), "ha": ("energy", 2 * ry_to_ev),
        "ev/ang": ("force", 1.0), "ev/angstrom": ("force", 1.0),
        "ry/bohr": ("force", ry_to_ev / bohr_to_ang),
        "ha/bohr": ("force", 2 * ry_to_ev / bohr_to_ang),
        "fs": ("time", 1.0), "ps": ("time", 1000.0),
    }
    actual_unit = units.get(fields[1])
    expected_unit = units.get(reference[1])
    if actual_unit is None or expected_unit is None or actual_unit[0] != expected_unit[0]:
        return False
    # Allow for rounded unit conversions in the documented defaults.
    return math.isclose(actual * actual_unit[1], expected * expected_unit[1], rel_tol=1e-5)


def defined_input_keys(existing):
    defined = {normalize_key(k) for k in existing}
    # Do not let a modern default override an older spelling in STRUCT.fdf.
    for old, new in (("MD.NumCGsteps", "MD.Steps"), ("MD.MaxCGDispl", "MD.MaxDispl"),
                     ("DM.Tolerance", "SCF.DM.Tolerance"), ("DM.NumberPulay", "SCF.Mixer.History"),
                     ("DM.MixingWeight", "SCF.Mixer.Weight"), ("SpinPolarized", "Spin"),
                     ("kgrid_cutoff", "kgrid_Monkhorst_Pack"), ("kgrid.File", "kgrid_Monkhorst_Pack")):
        if normalize_key(old) in defined:
            defined.add(normalize_key(new))
    return defined


def format_groups(groups, existing=(), *, comment_column=56):
    """Write RUN.fdf sections, with default notes for selected scalar keys."""
    defined = defined_input_keys(existing)
    sections = []
    for group, values in groups.items():
        lines = []
        for key, value in values.items():
            normalized = normalize_key(key)
            if normalized in defined:
                continue
            line = format_entry(key, value)
            default = SIESTA_DEFAULT_NOTES.get(normalized)
            if default is not None and not isinstance(value, tuple):
                if not matches_siesta_default(normalized, value, default):
                    line = f"{line:<{comment_column}}# SIESTA default: {default}"
            lines.append(line)
        if lines:
            sections.append("\n".join(["# " + SECTION_TITLES.get(group, group), *lines]))
    return "\n\n".join(sections)


def pseudopotentials(species_labels, pp=None, exchange=None):
    """Use XC suffixes in ini/psf; external job directories contain plain X.psf."""
    pp_root = (INI_DIR / "psf").resolve()
    library = pp_root
    if pp:
        requested = Path(pp).expanduser()
        # A directory supplied from the current working directory (or by an
        # absolute path) takes precedence; otherwise treat it as an ini/psf tag.
        library = (requested if requested.is_dir() else pp_root / requested).resolve()
    xc = check_name(exchange.lower(), "exchange") if exchange else None
    bundled = library == pp_root or pp_root in library.parents
    suffix = f".{xc}" if bundled and xc not in (None, "lda") else ""

    files = {}
    for species in species_labels:
        filename = f"{species}.psf"
        src = library / (filename + suffix)
        if not src.is_file():
            raise ValueError(f"missing pseudopotential: {src}")
        files[filename] = src

    return files


def kpoints_source(filename):
    """Prefer a local file, then look up a bare template name in ini/fdf."""
    path = Path(filename).expanduser()
    if not path.exists() and path.parent == Path("."):
        path = INI_DIR / "fdf" / path
    if not path.is_file():
        raise ValueError(f"k-point file not found: {filename}")
    check_name(path.name, "k-point filename")
    return path


def make_inputs(structure, job, label, *, system_name=None, number_of_atoms=None,
                number_of_species=None, pp=None, exchange=None, write_option="standard",
                kpoints=None, k_shift=False, calculation="sp", system=None, input_options=None):
    """Return RUN.fdf text, STRUCT.fdf text and source files to copy into the job."""
    doc = read_fdf(structure)
    data = doc.as_dict()
    noa, labels = analyze_structure(data)
    nos = len(labels)
    added_molecular_cell = False
    if calculation.lower() == "fc" and not any(
            data.get(normalize_key(key)) for key in ("LatticeVectors", "LatticeParameters")):
        def get_structure_value(key, default=None):
            return data.get(normalize_key(key), default)
        atoms = read_atoms(get_structure_value)
        if atoms is None:
            raise ValueError("cannot read molecular coordinates for FC cell")
        cell_edge = math.ceil(float((atoms.positions.max(axis=0) - atoms.positions.min(axis=0)).max()) + 10)
        data[normalize_key("LatticeConstant")] = f"{cell_edge} Ang"
        added_molecular_cell = True
    for flag, given, count in [("-noa", number_of_atoms, noa),
                               ("-nos", number_of_species, nos)]:
        if given is not None and given != count:
            raise ValueError(f"{flag} {given} disagrees with the structure ({count})")

    name = system_name or Path(structure).stem
    header = {"SystemName": name, "SystemLabel": label,
              "NumberOfAtoms": noa, "NumberOfSpecies": nos}
    if exchange and exchange.lower() == "pb":
        exchange = "pbe"
    files = pseudopotentials(labels.values(), pp, exchange)
    calculation = calculation.lower()
    if calculation not in CALCULATION_PROFILES:
        raise ValueError(f"unknown calculation type: {calculation}")
    profile = CALCULATION_PROFILES[calculation].copy()
    if calculation == "fc":
        profile["FC.Last"] = noa
    groups = input_groups(write_option, exchange)
    groups["MD"] = {**groups.get("MD", {}), **profile}
    if "MD.NumCGsteps" in profile:
        groups["MD"].pop("MD.Steps", None)
    if system is None:
        system = classify_fdf_data(data).kind
    input_options = resolve_input_options(input_options or ())
    overrides = system_input_options(system, input_options)
    apply_input_options(groups, overrides.items())
    for key in ("SystemName", "SystemLabel", "NumberOfAtoms", "NumberOfSpecies"):
        override = next((value for name, value in overrides.items()
                         if normalize_key(name) == normalize_key(key)), None)
        if override is not None:
            header[key] = override
    name = header["SystemName"]
    label = header["SystemLabel"]
    if not isinstance(name, str) or re.search(r"[\r\n#!;]", name):
        raise ValueError("invalid SystemName")
    check_name(label, "SystemLabel")
    forced = {normalize_key(key) for key in overrides}
    if calculation == "copt":
        # Apply the selected relaxation even if the structure also has MD settings.
        forced.update({"mdtypeofrun", "mdsteps", "mdvariablecell"} & data.keys())
        if "mdnumcgsteps" in data:
            forced.add("mdsteps")
    header_keys = {normalize_key(key) for key in header}
    identity = {"SystemName": name, "SystemLabel": label}
    first = {"Header": {key: value for key, value in header.items()
                         if key not in identity and
                         (normalize_key(key) not in data or normalize_key(key) in forced)}}
    # Explicit settings go before STRUCT.fdf, where they can override a
    # matching value from the source structure (FDF keeps the first definition).
    structure_keys = defined_input_keys(data)
    override_groups = {}
    for group, values in list(groups.items()):
        selected = {key: value for key, value in values.items()
                    if normalize_key(key) in forced and normalize_key(key) not in header_keys
                    and (group != "SCF" or normalize_key(key) in structure_keys)}
        if selected:
            override_groups[group] = selected
            groups[group] = {key: value for key, value in values.items() if key not in selected}
    groups = {group: values for group, values in groups.items() if values}
    # FDF uses the first definition. Explicit XC must precede any XC in STRUCT.fdf.
    if exchange and any(normalize_key(key) in data for key in groups.get("XC", {})):
        first["XC"] = groups.pop("XC")
    annotated = (len(format_entry(key, value)) + 4
                 for section_groups in (first, override_groups, groups)
                 for section in section_groups.values() for key, value in section.items()
                 if normalize_key(key) in SIESTA_DEFAULT_NOTES and not isinstance(value, tuple))
    comment_column = max(56, max(annotated, default=0))
    override_settings = format_groups(override_groups, comment_column=comment_column)
    run = format_groups(first, comment_column=comment_column)
    if override_settings:
        run += "\n\n" + override_settings
    run += "\n\n# Structure\n%include STRUCT.fdf\n"
    run += "# PP source: " + ", ".join(os.path.relpath(p, INI_DIR.parent) for p in files.values()) + "\n"

    # Preserve the complete structure, including CSL, comments and whitespace.
    with doc.path.open(encoding="utf-8", newline="") as source:
        struct = source.read()
    # Write the selected job identity into the copy of the structure.
    lines = struct.splitlines(keepends=True)
    for entry in doc.effective_entries():
        if entry.source == doc.path and entry.normalized_key in ("systemname", "systemlabel"):
            key = "SystemName" if entry.normalized_key == "systemname" else "SystemLabel"
            if entry.value != identity[key]:
                lines[entry.line - 1] = format_entry(key, identity[key]) + "\n"
    struct = "".join(lines)
    # A composite input (e.g. RUN.fdf including STRUCT.fdf) cannot simply
    # reference the old job's files from the new job. Keep it self-contained.
    if any(e.source != doc.path for e in doc.entries) or re.search(
            r"(?im)^\s*%block\s+[\w.-]+\s*<", struct):
        struct = "\n".join(format_entry(e.key, e.value) for e in doc.effective_entries()
                           if keyword_group(e.key) == "structure") + "\n"
        # Only the structure keys survive expansion of a composite input.
        data = {key: value for key, value in data.items() if keyword_group(key) == "structure"}
    if added_molecular_cell:
        struct = struct.rstrip() + f"\n\n# Cubic cell added for FC calculation\nLatticeConstant {cell_edge} Ang\n"
    missing = [format_entry(key, value) for key, value in identity.items()
               if normalize_key(key) not in data]
    if missing:
        struct = "\n".join(missing) + "\n" + struct
    data.update({normalize_key(key): value for key, value in identity.items()})
    kpt_text = None
    has_grid = any(k in data for k in ("kgridmonkhorstpack", "kgridcutoff", "kgridfile"))
    if kpoints is None or isinstance(kpoints, int):
        if isinstance(kpoints, bool) or (kpoints is not None and kpoints < 1):
            raise ValueError("-k must be a positive integer")
        if has_grid:
            if kpoints is not None:
                raise ValueError("structure already defines a k-grid. Omit -k or remove that grid.")
        else:
            def get_structure_value(key, default=None):
                return data.get(normalize_key(key), default)
            atoms = read_atoms(get_structure_value)
            kpt_text = make_kp_fdf(atoms, DEFAULT_KPOINTS if kpoints is None else kpoints,
                                   shifted=k_shift)
            if kpt_text is not None:
                groups["k-points"] = {"%include": "KPT.fdf"}
                # Restore the usual section order when standard/minimal omitted the grid.
                groups = {name: groups[name] for name in FDF_DEFAULTS if name in groups}
    else:
        src = kpoints_source(kpoints)
        if src.name in {"RUN.fdf", "STRUCT.fdf", *files}:
            raise ValueError(f"k-point filename conflicts with a job file: {src.name}")
        if has_grid:
            raise ValueError("structure already defines a k-grid. Omit -k or remove that grid.")
        files[src.name] = src
        groups["k-points"] = {"%include": src.name}
        # Restore the usual section order when standard/minimal omitted the grid.
        groups = {name: groups[name] for name in FDF_DEFAULTS if name in groups}
    existing = data.copy()
    settings = format_groups(groups, existing=existing, comment_column=comment_column)
    if settings:
        run += "\n" + settings + "\n"
    vibra = make_vibra_input(data, noa, labels, label) if calculation == "fc" else None
    return record_input_keys(run, input_options), struct, files, vibra, kpt_text


def make_vibra_input(data, number_of_atoms, labels, label):
    """Build the post-FC Vibra input using the same structure and atomic masses."""
    from ase.data import atomic_masses

    def get(key, default=None):
        return data.get(normalize_key(key), default)

    atoms = read_atoms(get)
    if atoms is None or not atoms.cell.any():
        raise ValueError("FC calculation requires a lattice in the structure for vibra.fdf")
    coords = get("AtomicCoordinatesAndAtomicSpecies")
    if len(coords) != number_of_atoms:
        raise ValueError("coordinate count mismatch for vibra.fdf")
    rows = []
    for row, position, atomic_number in zip(coords, atoms.positions, atoms.numbers):
        species_id = row.split()[3]
        xyz = " ".join(f"{value:.9f}" for value in position)
        rows.append(f" {xyz}  {species_id}  {atomic_masses[atomic_number]:.5f}")
    lattice = atoms.cell.array
    lines = [
        f"SystemLabel {label}", f"NumberOfAtoms {number_of_atoms}",
        "LatticeConstant 1.0 Ang", "%block LatticeVectors",
        *(f" {v[0]:.9f} {v[1]:.9f} {v[2]:.9f}" for v in lattice),
        "%endblock LatticeVectors", "AtomicCoordinatesFormat NotScaledCartesianAng",
        "%block AtomicCoordinatesAndAtomicSpecies", *rows,
        "%endblock AtomicCoordinatesAndAtomicSpecies", "",
        "SuperCell_1 0", "SuperCell_2 0", "SuperCell_3 0",
        "Eigenvectors .true.", "%block BandLines",
        " 1 0.0 0.0 0.0 Gamma", "%endblock BandLines", "",
    ]
    return "\n".join(lines)


def create_job(structure, *, job=None, system_label=None, **options):
    """Create a new single-point job, e.g. create_job("h2o.fdf", exchange="pbe").

    All additional options go to make_inputs. Return the directory, label
    and copied filenames for reporting by the caller.
    """
    options["input_options"] = resolve_input_options(options.get("input_options") or ())
    label = options["input_options"].get("SystemLabel", system_label)
    job, label = job_names(structure, job, label)
    exists = job.exists() or job.is_symlink()
    if job.is_symlink() or (exists and not job.is_dir()):
        raise ValueError(f"{job} exists and is not a directory.")
    if exists and not confirm_input_overwrite(job):
        return None, None, ()
    run, struct, files, vibra, kpt_text = make_inputs(structure, job, label, **options)
    if not exists:
        job.mkdir()
    # Replace generated input files only. Existing calculation outputs and other
    # user files remain in place.
    (job / "RUN.fdf").write_text(run)
    (job / "STRUCT.fdf").write_text(struct, encoding="utf-8")
    if vibra is not None:
        (job / "vibra.fdf").write_text(vibra, encoding="utf-8")
    for filename, src in files.items():
        dest = job / filename
        if not dest.exists() or not src.samefile(dest):
            shutil.copyfile(src, dest)
    if kpt_text is not None:
        (job / "KPT.fdf").write_text(kpt_text, encoding="utf-8")
    return job, label, files


# Continuation jobs
DOS_ENERGY_RANGE = (-20.0, 10.0)  # eV relative to EF
DOS_BROADENING = 0.1              # eV, Gaussian width used by SIESTA
DOS_ENERGY_POINTS = 1000
DOS_KPOINTS = 20
BAND_SEGMENT_POINTS = 40
BAND_PATH_KEYS = ("BandLines", "BandLinesScale", "BandPoints", "BandPointsScale")
FIXED_GEOMETRY_MD = {"MD.TypeOfRun": "CG", "MD.Steps": "0", "MD.VariableCell": "F"}
RELAXATION_KEYS = ("GeometryConstraints", "GeometryMustConverge", "ChangeKgridInMD")
GEOMETRY_RESTART_KEYS = ("MD.UseStructFile", "MD.UseSaveXV", "MD.UseSaveZM")
CONTINUATION_PROFILES = {
    "sp": {
        "comment_out": RELAXATION_KEYS,
        "comment_prefixes": ("FC",),
        "set_values": FIXED_GEOMETRY_MD,
    },
    "dos": {
        "comment_out": (
            *BAND_PATH_KEYS,
            "WriteBands", "WFS.Write.For.Bands", "LocalDensityOfStates",
            "OpticalCalculation", "File.DM.Init", *RELAXATION_KEYS,
        ),
        "comment_prefixes": ("DOS.kgrid", "PDOS.kgrid", "FC"),
        "set_values": {
            "SolutionMethod": "diagon",
            "Harris.Functional": "F",
            "SCF.MustConverge": "T",
            **FIXED_GEOMETRY_MD,
        },
    },
    "band": {
        "comment_out": (
            *BAND_PATH_KEYS, *RELAXATION_KEYS, "ProjectedDensityOfStates",
            "LocalDensityOfStates", "OpticalCalculation", "File.DM.Init",
        ),
        "comment_prefixes": ("DOS.kgrid", "PDOS.kgrid", "FC"),
        "set_values": {"SCF.MustConverge": "T", **FIXED_GEOMETRY_MD},
    },
}


# Each level includes all lower levels, in this order.
RESTART_FILES = (("DM", "DM.UseSaveDM"), ("XV", "MD.UseSaveXV"), ("CG", "MD.UseSaveCG"))


def select_restart_files(old, data, copies, level, input_edits):
    """Copy only the selected checkpoints, setting all three read flags explicitly."""
    label = check_name(data.get("systemlabel", "siesta"), "SystemLabel")
    new_label = check_name(input_edits.values.get("SystemLabel", label), "SystemLabel") if input_edits else label
    for path in list(copies):
        if path.name.lower().endswith((".dm", ".dm.nc", ".dmf", ".xv", ".cg")):
            del copies[path]
    settings = {}
    for index, (extension, key) in enumerate(RESTART_FILES, 1):
        enabled = index <= level
        if extension == "DM" and input_edits and input_edits.magnetization is not None:
            enabled = False
        settings[key] = ".true." if enabled else ".false."
        if enabled:
            source = old / f"{label}.{extension}"
            if not source.is_file() or not source.stat().st_size:
                raise ValueError(f"copy level {level} requires a nonempty {source}")
            copies[Path(f"{new_label}.{extension}")] = source
    return settings


def continuation_input_copies(old, new, document):
    """Choose copied inputs from the effective RUN document and the file inventory."""
    references = {ref.target for ref in document.references}
    data = document.as_dict()
    for key, patterns in (("dmusesavedm", ("*.DM", "*.DM.nc")),
                          ("mdusesavexv", ("*.XV",)), ("readhfromfile", ("*.HSX",)),
                          ("userbasis", ("*.ion", "*.ion.xml")),
                          ("userbasisnetcdf", ("*.ion.nc",))):
        if _fdf_flag(data.get(key)):
            for pattern in patterns:
                references.update(item.resolve() for item in old.glob(pattern))
    copies = {}
    for item in old.rglob("*"):
        if new in item.parents or not item.is_file():
            continue
        if item.suffix.lower() in (".fdf", ".psf", ".psml", ".vps") or item.resolve() in references:
            copies[item.relative_to(old)] = item
    return copies


def confirm_input_overwrite(job):
    try:
        answer = input(f"{job}/ already exists. Overwrite its input files? [y/N] ").strip().lower()
    except EOFError:
        answer = ""
    if answer in ("y", "yes"):
        return True
    print("Cancelled. No files changed.")
    return False


def continuation_paths(old_dir, new_dir):
    old = Path(old_dir).expanduser().resolve()
    new = Path(new_dir).expanduser().absolute()
    if not old.is_dir():
        raise ValueError(f"source directory not found: {old}")
    if not (old / "RUN.fdf").is_file():
        raise ValueError(f"RUN.fdf not found in source directory: {old}")
    if old == new.resolve(strict=False):
        raise ValueError("source and destination directories must be different")
    if new.is_symlink() or (new.exists() and not new.is_dir()):
        raise ValueError(f"{new} exists and is not a regular directory.")
    return old, new


@dataclass(frozen=True)
class ContinuationFiles:
    copied: tuple
    geometry_source: Path = None
    geometry_file: Path = None


@dataclass
class ContinuationEdits:
    values: dict
    io_keys: tuple
    magnetization: list

    def apply(self, folder):
        run = folder / "RUN.fdf"
        document = read_fdf(run)
        changed = set()

        def write_edits(edits):
            for path, content in edits.texts.items():
                relative = path.relative_to(folder.resolve())
                path.write_text(content, encoding="utf-8")
                changed.add(relative)

        if self.values:
            write_edits(edit_fdf(document, set_values=self.values, group_added=True, io_keys=self.io_keys))
            document = read_fdf(run)
        if self.magnetization is not None:
            data = document.as_dict()
            if not is_spin_polarized(lambda key: data.get(normalize_key(key))):
                raise ValueError("--mag requires a spin-polarized destination; use -io Spin polarized")
            rows = initial_spin_rows(data, self.magnetization)
            # Move an inherited block into RUN, so the new job owns its initialization.
            if any(e.normalized_key == "dminitspin" and e.source != document.path
                   for e in document.effective_entries()):
                write_edits(edit_fdf(document, comment_out=["DM.InitSpin"]))
                document = read_fdf(run)
            write_edits(edit_fdf(document, set_values={"DM.InitSpin": rows, "DM.UseSaveDM": ".false."},
                                 group_added=True))
        return changed


def write_continuation(new, copies, texts, *, geometry_source=None, geometry_file=None, input_edits=None):
    """Write a prepared job, asking before replacing an existing job's inputs."""
    if input_edits and input_edits.magnetization is not None:
        copies = {p: src for p, src in copies.items()
                  if not p.name.lower().endswith((".dm", ".dm.nc", ".dmf"))}

    def materialize(folder):
        for destination, source in copies.items():
            if destination not in texts:
                (folder / destination).parent.mkdir(parents=True, exist_ok=True)
                shutil.copy2(source, folder / destination)
        for destination, content in texts.items():
            (folder / destination).parent.mkdir(parents=True, exist_ok=True)
            (folder / destination).write_text(content, encoding="utf-8")

        changed = input_edits.apply(folder) if input_edits else set()
        return ContinuationFiles(tuple(sorted(copies.keys() - texts.keys() - changed)),
                                 geometry_source, geometry_file)
    if not new.exists():
        new.mkdir(parents=True)
        try:
            result = materialize(new)
        except (OSError, ValueError):
            shutil.rmtree(new)
            raise
        return result

    inputs = sorted(copies.keys() | texts.keys())
    for relative in inputs:
        target = new / relative
        if target.is_dir() or any(
            (new / parent).is_symlink()
            or ((new / parent).exists() and not (new / parent).is_dir())
            for parent in relative.parents
        ):
            raise ValueError(f"cannot overwrite input at {target}")

    with TemporaryDirectory(prefix=".sie-inputs-", dir=new.parent) as stage:
        pending = Path(stage) / "pending"
        result = materialize(pending)
        if not confirm_input_overwrite(new):
            return None
        backup = Path(stage) / "backup"
        replaced = {}
        try:
            for relative in inputs:
                target = new / relative
                target.parent.mkdir(parents=True, exist_ok=True)
                original = None
                if target.exists() or target.is_symlink():
                    original = backup / relative
                    original.parent.mkdir(parents=True, exist_ok=True)
                    shutil.copy2(target, original, follow_symlinks=False)
                (pending / relative).replace(target)
                replaced[target] = original
        except OSError:
            for target, original in replaced.items():
                if original is None:
                    target.unlink()
                else:
                    original.replace(target)
            raise
    return result


def _fdf_flag(value):
    return isinstance(value, str) and value.lower().strip(".") in ("", "t", "true", "yes", "y")


def is_spin_polarized(get):
    mode = get("Spin")
    if mode is not None:
        return mode.casefold() not in ("none", "non-polarized", "non-polarised", "np", "n-p")
    return any(_fdf_flag(get(key)) for key in ("SpinPolarized", "NonCollinearSpin", "SpinOrbit"))


def initial_spin_rows(data, magnetization):
    """Format collinear atom-index/moment pairs as a DM.InitSpin block."""
    if len(magnetization) % 2:
        raise ValueError("--mag requires pairs of atom index and spin moment")
    count = int(data["numberofatoms"]) if "numberofatoms" in data else len(required_block(data, COORDS))
    rows = []
    seen = set()
    for index, moment in zip(magnetization[::2], magnetization[1::2]):
        try:
            atom = int(index)
            value = float(moment)
        except ValueError as exc:
            raise ValueError(f"invalid --mag pair: {index} {moment}") from exc
        if not 1 <= atom <= count or atom in seen or not math.isfinite(value):
            raise ValueError(f"invalid --mag pair: {index} {moment}; use unique atom indices from 1 to {count} and finite moments")
        seen.add(atom)
        rows.append(f"{atom} {value}")
    return tuple(rows)


def spin_continuation_inputs(old, data, magnetization, overrides):
    """Set up spin optimization or restart on the existing geometry inputs."""
    polarized = is_spin_polarized(lambda key: data.get(normalize_key(key)))
    settings = {"WriteMullikenPop": "1"} if polarized else {}
    if not polarized:
        steps = data.get("mdsteps", data.get("mdnumcgsteps", "0"))
        kind, _ = classify_md_run(data.get("mdtypeofrun", "CG"), steps)
        if kind != "opt" or int(steps) <= 0:
            settings.update(CALCULATION_PROFILES["opt"])
            if "mdsteps" in data:
                settings["MD.Steps"] = settings.pop("MD.NumCGsteps")
    settings.update(overrides)

    if not polarized or magnetization is not None:
        if not polarized:
            settings.setdefault("Spin", "polarized")
        settings["DM.UseSaveDM"] = ".false."
        return settings, {}

    old_label = check_name(data.get("systemlabel", "siesta"), "SystemLabel")
    new_label = check_name(settings.get("SystemLabel", old_label), "SystemLabel")
    name = Path(f"{new_label}.DM")
    restart = old / f"{old_label}.DM"
    if not restart.is_file() or restart.stat().st_size == 0:
        settings["DM.UseSaveDM"] = ".false."
        return settings, {}

    settings["DM.UseSaveDM"] = ".true."
    if "filedminit" in data or "File.DM.Init" in settings:
        settings["File.DM.Init"] = name.name
    return settings, {name: restart}


def opt_restart_inputs(old, data, values, magnetization):
    """Select the saved DM matching the interrupted optimization's SystemLabel."""
    settings = {"DM.UseSaveDM": ".true.", **values}
    if magnetization is not None:
        settings["DM.UseSaveDM"] = ".false."
    if not _fdf_flag(settings["DM.UseSaveDM"]):
        return settings, {}
    old_label = check_name(data.get("systemlabel", "siesta"), "SystemLabel")
    new_label = check_name(settings.get("SystemLabel", old_label), "SystemLabel")
    restart = old / f"{old_label}.DM"
    if not restart.is_file() or not restart.stat().st_size:
        raise ValueError(f"missing or empty restart density matrix: {restart}")
    if "filedminit" in data or "File.DM.Init" in settings:
        settings["File.DM.Init"] = f"{new_label}.DM"
    return settings, {Path(f"{new_label}.DM"): restart}


def _final_opt_geometry(old, label, data, *, allow_interrupted=False):
    """Read the last saved geometry; cont also accepts an interrupted run."""
    source = old / f"{label}.STRUCT_OUT"
    if not source.is_file():
        raise ValueError(f"final optimization structure not found: {source}")
    if not allow_interrupted and not (old / "0_NORMAL_EXIT").is_file():
        logs = [old / "MESSAGES", *old.glob("*.out"), *old.glob("*.log"),
                old.parent / f"{old.name}.log", old.parent / f"{old.name}.out"]
        for log in logs:
            if not log.is_file() or log.stat().st_mtime < source.stat().st_mtime:
                continue
            with log.open("rb") as stream:
                stream.seek(max(0, log.stat().st_size - 65536))
                tail = stream.read()
            if b">> End of run:" in tail or (log.name == "MESSAGES" and b"INFO: Job completed" in tail):
                break
        else:
            raise ValueError(f"{old}: no normal completion found for the optimization")

    rows = source.read_text(encoding="utf-8").splitlines()
    species_numbers = {int(row.split()[0]): abs(int(row.split()[1]))
                       for row in required_block(data, CSL)}
    try:
        cell = tuple(" ".join(row.split()[:3]) for row in rows[:3])
        count = int(rows[3].split()[0])
        if count < 1 or len(rows) < count + 4:
            raise ValueError("invalid atom count")
        coordinates = []
        for row in rows[4:4 + count]:
            species, atomic_number, x, y, z = row.split()[:5]
            if species_numbers.get(int(species)) != abs(int(atomic_number)):
                raise ValueError(f"species {species} does not match {CSL}")
            if not all(math.isfinite(number(value)) for value in (x, y, z)):
                raise ValueError("nonfinite coordinate")
            coordinates.append(f"{x} {y} {z} {species}")
        if any(len(row.split()) != 3 or not all(math.isfinite(number(v)) for v in row.split())
               for row in cell):
            raise ValueError("invalid lattice vectors")
    except (IndexError, ValueError) as exc:
        raise ValueError(f"{source}: invalid final structure: {exc}") from exc
    return source, {
        "NumberOfAtoms": str(count),
        "LatticeConstant": "1.0 Ang",
        "LatticeVectors": cell,
        "AtomicCoordinatesFormat": "Fractional",
        COORDS: tuple(coordinates),
    }


def continuation_geometry_texts(old, document, values, *, final_geometry, io_keys=(),
                                group_added=False, allow_interrupted=False):
    """Edit copied FDF inputs, using the final cell and coordinates for an opt source."""
    source = None
    disabled = ()
    if final_geometry:
        data = document.as_dict()
        steps = data.get("mdsteps", data.get("mdnumcgsteps", "0"))
        kind, _ = classify_md_run(data.get("mdtypeofrun", "CG"), steps)
        if kind == "opt" and int(steps) > 0:
            label = check_name(data.get("systemlabel", "siesta"), "SystemLabel")
            source, geometry = _final_opt_geometry(old, label, data, allow_interrupted=allow_interrupted)
            values = {**values, **geometry}
            disabled = ("AtomicCoordinatesOrigin", "LatticeParameters", "SuperCell", "Zmatrix",
                        "UseStructFile", "MD.UseStructFile")
            for key in ("MD.UseSaveXV", "MD.UseSaveZM"):
                if _fdf_flag(data.get(normalize_key(key), data.get("usesavedata"))):
                    values.setdefault(key, "F")
        elif allow_interrupted:
            raise ValueError(f"-j cont requires a source optimization: {old}")
    edited = edit_fdf(document, set_values=values, comment_out=disabled,
                      group_added=group_added, io_keys=io_keys)
    texts = {path.relative_to(old): content for path, content in edited.texts.items()}
    if source is not None:
        run = Path("RUN.fdf")
        original = texts.get(run)
        if original is None:
            original = document.path.read_text(encoding="utf-8")
        texts[run] = f"# Geometry from {old.name}/{source.name}\n" + original
    return texts, source


def continuation_geometry_file(document):
    return next((entry.source for entry in document.effective_entries()
                 if entry.normalized_key == normalize_key(COORDS)), document.path)


def _continuation_atoms(data, xv=None, struct_in=None):
    """Read the same geometry used by the continuation input."""
    if xv is not None or struct_in is not None:
        from ase import Atoms
        from ase.units import Bohr

        source = xv if xv is not None else struct_in
        rows = source.read_text().splitlines()
        cell = [[number(value) for value in row.split()[:3]] for row in rows[:3]]
        atoms_data = [row.split() for row in rows[4:4 + int(rows[3].split()[0])]]
        positions = [[number(value) for value in row[2:5]] for row in atoms_data]
        numbers = [abs(int(row[1])) for row in atoms_data]
        if xv is not None:
            atoms = Atoms(numbers=numbers, positions=positions, cell=cell, pbc=True)
            atoms.set_cell(atoms.cell * Bohr, scale_atoms=True)
        else:
            atoms = Atoms(numbers=numbers, scaled_positions=positions, cell=cell, pbc=True)
    else:
        def get(key, default=None):
            return data.get(normalize_key(key), default)
        atoms = read_atoms(get)
    return atoms


def _dos_mesh_text(data, kpoints, xv=None, struct_in=None):
    atoms = _continuation_atoms(data, xv, struct_in)
    if atoms is None:
        raise ValueError("cannot read the source geometry to build the PDOS k-point grid")
    keyword = "PDOS.kgrid.MonkhorstPack"
    text = make_kp_fdf(atoms, kpoints, keyword=keyword)
    if text is None:
        text = "# 0D structure: Gamma only\n" + format_entry(
            keyword, ("1 0 0 0.0", "0 1 0 0.0", "0 0 1 0.0")) + "\n"
    return text


def _band_path_text(data, band_file=None, xv=None, struct_in=None):
    """Use an explicit band path or generate a continuous symmetry path."""
    path_data = read_fdf(band_file).as_dict() if band_file is not None else data
    for key in ("BandPoints", "BandLines"):
        if normalize_key(key) in path_data:
            scale = path_data.get("bandlinesscale", "pi/a")
            return (format_entry("BandLinesScale", scale) + "\n"
                    + format_entry(key, required_block(path_data, key)) + "\n")
    if band_file is not None:
        raise ValueError(f"{band_file}: expected a BandLines or BandPoints block")

    from ase.dft.kpoints import parse_path_string

    atoms = _continuation_atoms(data, xv, struct_in)
    analysis = analyze_vacuum(atoms)
    if analysis is None or not analysis.periodic_axes:
        raise ValueError("no periodic cell found for the band path; supply -bp BAND.fdf")
    periodic = tuple(axis in analysis.periodic_axes for axis in "abc")
    path = atoms.cell.bandpath(npoints=0, pbc=periodic)
    # SIESTA accumulates the distance between successive points in .bands.
    # Use one continuous branch so separated ASE branches are not joined.
    labels = parse_path_string(path.path)[0]
    rows = []
    for index, label in enumerate(labels):
        coords = " ".join(f"{value:.10f}" for value in path.special_points[label])
        name = "Gamma" if label == "G" else label
        count = BAND_SEGMENT_POINTS if index else 1
        rows.append(f"{count:3d}  {coords}  {name}")
    return (format_entry("BandLinesScale", "ReciprocalLatticeVectors") + "\n"
            + format_entry("BandLines", tuple(rows)) + "\n")


def _include_continuation_input(document, paths, copies, texts, filename,
                                heading, content, alternate):
    """Append to an existing include or add one to RUN.fdf."""
    source = next((ref.target for ref in document.references
                   if ref.source == document.path
                   and ref.tokens[0].casefold() == "%include"
                   and ref.target.name.casefold() == filename.casefold()), None)
    if source is not None:
        destination = paths[source]
        original = texts.get(destination)
        if original is None:
            original = source.read_text(encoding="utf-8")
        texts[destination] = original.rstrip() + f"\n\n# {heading}\n" + content
        return destination

    destination = Path(filename)
    suffix = 1
    while destination in copies or destination in texts:
        destination = Path(f"{alternate}{suffix}.fdf")
        suffix += 1
    run = Path("RUN.fdf")
    original = texts.get(run)
    if original is None:
        original = document.path.read_text(encoding="utf-8")
    texts[run] = original.rstrip() + "\n\n%include " + quote_path(destination) + "\n"
    texts[destination] = content
    return destination


def make_dos_job(old_dir, new_dir, *, kpoints=DOS_KPOINTS, energy_range=DOS_ENERGY_RANGE,
                 broadening=DOS_BROADENING, ngrid_energy=DOS_ENERGY_POINTS, input_edits=None):
    """Create a fixed-geometry DOS job from an SCF or completed optimization."""
    emin, emax = energy_range
    if not (math.isfinite(emin) and math.isfinite(emax) and emin < emax):
        raise ValueError("DOS energy range requires finite EMIN < EMAX")
    if not math.isfinite(broadening) or broadening <= 0:
        raise ValueError("DOS broadening must be positive and finite")
    if ngrid_energy < 2:
        raise ValueError("DOS requires at least two energy points")
    # SIESTA requires real tokens even for whole-number energies.
    pdos = (f"EF {float(emin)} {float(emax)} {float(broadening)} {ngrid_energy} eV",)
    return _make_fixed_geometry_job(old_dir, new_dir, "dos",
                                    pdos=pdos, pdos_kpoints=kpoints, input_edits=input_edits)


def make_sp_job(old_dir, new_dir, *, input_edits=None, copy_label=None):
    """Prepare a single point on the source SCF or last optimized structure."""
    return _make_fixed_geometry_job(old_dir, new_dir, "sp", input_edits=input_edits, copy_label=copy_label)


def supplement_psfs(copies, labels, structure_dir, pp_sources):
    """Keep the original job's PSFs and resolve only missing species."""
    supplied = [Path(path).expanduser() for path in pp_sources]
    for path in supplied:
        if not (path.is_dir() or path.is_file()):
            raise ValueError(f"PSF source not found: {path}")
    for species in labels:
        name = species + ".psf"
        destination = Path(name)
        if destination in copies:
            continue
        candidates = [path / name if path.is_dir() else path for path in supplied
                      if path.is_dir() or path.name == name or path.name.startswith(name + ".")]
        candidates.append(structure_dir / name)
        source = next((path for path in candidates if path.is_file()), None)
        if source is None:
            raise ValueError(f"missing {name} for replacement structure; provide -p FILE or -p DIR")
        copies[destination] = source


def replacement_inputs(old, copies, structure, pp_sources, identity, values, io_keys):
    """Prepare and check the new inputs before creating or overwriting the job."""
    source = Path(structure).expanduser().resolve()
    struct = read_fdf(source)
    noa, labels = analyze_structure(struct.as_dict())
    supplement_psfs(copies, labels.values(), source.parent, pp_sources)
    run = Path("RUN.fdf")
    target = Path("STRUCT.fdf")
    original = read_fdf(old / run)
    inputs = {original.path, *(ref.target for ref in original.references)}
    with TemporaryDirectory() as tmp:
        stage = Path(tmp)
        for relative, path in copies.items():
            if relative != target and path.resolve() in inputs:
                (stage / relative).parent.mkdir(parents=True, exist_ok=True)
                shutil.copyfile(path, stage / relative)
        if struct.references:
            # The new structure may include files relative to its own directory.
            text = "\n".join(format_entry(e.key, e.value) for e in struct.effective_entries()) + "\n"
            (stage / target).write_text(text, encoding="utf-8")
        else:
            shutil.copyfile(source, stage / target)
        struct_path = stage / target
        document = read_fdf(struct_path)
        data = document.as_dict()
        overrides = identity or {}
        header = {key: overrides.get(key, data.get(normalize_key(key)) or source.stem)
                  for key in ("SystemName", "SystemLabel")}
        check_name(header["SystemLabel"], "SystemLabel")
        if any(char in header["SystemName"] for char in "\r\n#!;"):
            raise ValueError("invalid SystemName")
        keys = {normalize_key(key) for key in header}
        lines = struct_path.read_text(encoding="utf-8").splitlines(keepends=True)
        for entry in reversed(document.entries):
            if entry.normalized_key in keys:
                del lines[entry.line - 1:entry.end_line or entry.line]
        heading = "\n".join(format_entry(key, value) for key, value in header.items())
        struct_path.write_text(heading + "\n" + "".join(lines), encoding="utf-8")
        combined = read_fdf(stage / run)
        geometry = {entry.normalized_key: entry.source for entry in combined.effective_entries()}
        if any(geometry.get(normalize_key(key)) != stage / target for key in (CSL, COORDS)):
            raise ValueError(f"{old / run} must read species and coordinates from %include STRUCT.fdf")
        texts = {}
        # An inherited name before %include STRUCT.fdf takes precedence in FDF.
        if any(e.normalized_key in keys and e.source != struct_path for e in combined.entries):
            for path, content in edit_fdf(combined, comment_out=header).texts.items():
                if path != struct_path:
                    path.write_text(content, encoding="utf-8")
                    texts[path.relative_to(stage)] = content
            combined = read_fdf(stage / run)
        if values:
            edited = edit_fdf(combined, set_values=values, group_added=True, io_keys=io_keys)
            for path, content in edited.texts.items():
                relative = path.relative_to(stage)
                path.write_text(content, encoding="utf-8")
                texts[relative] = content
        data = read_fdf(stage / run).as_dict()
        for key, expected in (("NumberOfAtoms", noa), ("NumberOfSpecies", len(labels))):
            count = data.get(normalize_key(key))
            if count is None:
                with (stage / target).open("a", encoding="utf-8") as stream:
                    stream.write("\n" + format_entry(key, expected) + "\n")
            elif int(count) != expected:
                raise ValueError(f"{key} = {count} in the combined inputs; replacement requires {expected}")
        texts[target] = (stage / target).read_text(encoding="utf-8")
    return texts


def make_opt_job(old_dir, new_dir, *, structure=None, system_name=None, system_label=None,
                 kpoints=None, pp_sources=(), input_edits=None, copy_label=None):
    """Copy an input job and turn an SP into fixed-cell CG optimization."""
    old, new = continuation_paths(old_dir, new_dir)
    document = read_fdf(old / "RUN.fdf", base_dir=old)
    data = document.as_dict()
    run_type = data.get("mdtypeofrun", "CG").strip().lower()
    steps_key = "MD.Steps" if "mdsteps" in data else "MD.NumCGsteps"
    steps = data.get("mdsteps", data.get("mdnumcgsteps", "0")).split()[0]
    already_opt = run_type == "cg" and int(float(steps)) > 0

    copies = continuation_input_copies(old, new, document)
    texts = {}
    source_kpt = None
    if kpoints is not None:
        source_kpt = Path(kpoints).expanduser()
        if source_kpt.is_dir():
            source_kpt = source_kpt / "KPT.fdf"
        if not source_kpt.is_file():
            raise ValueError(f"k-point file not found: {source_kpt}")
    elif (old / "KPT.fdf").is_file():
        source_kpt = old / "KPT.fdf"
    if source_kpt is not None:
        has_kpt_include = any(ref.target.name.lower() == "kpt.fdf" for ref in document.references)
        if not has_kpt_include:
            has_grid = any(data.get(key) for key in ("kgridmonkhorstpack", "kgridcutoff", "kgridfile"))
            if not has_grid:
                run_text = texts.get(Path("RUN.fdf"), document.path.read_text(encoding="utf-8"))
                texts[Path("RUN.fdf")] = run_text.rstrip() + "\n\n# K-points\n%include KPT.fdf\n"
        copies[Path("KPT.fdf")] = source_kpt.resolve()
    values = {}
    if not already_opt:
        values = {
            "MD.TypeOfRun": "CG",
            steps_key: "300",
            "MD.MaxForceTol": "0.02 eV/Ang",
            "MD.VariableCell": "F",
        }
    source_opt = classify_md_run(run_type, steps)[0] == "opt" and int(steps) > 0
    if structure is None and (copy_label is not None or source_opt):
        flags = select_restart_files(old, data, copies, copy_label or 3, input_edits)
        values.update(flags)
        if "filedminit" in data:
            label = (input_edits.values.get("SystemLabel") if input_edits else None) or data.get("systemlabel", "siesta")
            values["File.DM.Init"] = f"{label}.DM"
    updated, final_structure = continuation_geometry_texts(old, document, values,
                                                          final_geometry=structure is None,
                                                          allow_interrupted=source_opt and structure is None)
    # Preserve a newly added KPT include when the inherited RUN.fdf was also edited.
    if Path("RUN.fdf") in texts and Path("RUN.fdf") in updated:
        updated[Path("RUN.fdf")] = updated[Path("RUN.fdf")].rstrip() + "\n\n# K-points\n%include KPT.fdf\n"
    texts.update(updated)
    if structure is not None:
        source = Path(structure).expanduser().resolve()
        if not source.is_file():
            raise ValueError(f"structure FDF not found: {source}")
        new_doc = read_fdf(source)
        new_data = new_doc.as_dict()
        analyze_structure(new_data)
        if not new_data.get("chemicalspecieslabel") or not new_data.get("atomiccoordinatesandatomicspecies"):
            raise ValueError(f"{source}: missing species or atomic coordinates")
        if not any(ref.target.name == "STRUCT.fdf" for ref in document.references):
            raise ValueError(f"{old}/RUN.fdf does not include STRUCT.fdf, so the replacement structure would not be used")
        identity = {
            "systemname": system_name or new_data.get("systemname"),
            "systemlabel": system_label or new_data.get("systemlabel"),
        }
        if re.search(r"[\r\n#!;]", identity["systemname"] or ""):
            raise ValueError("invalid SystemName")
        if identity["systemlabel"]:
            check_name(identity["systemlabel"], "SystemLabel")
        struct_lines = source.read_text(encoding="utf-8").splitlines()
        for key, value in identity.items():
            if not value:
                raise ValueError(f"missing {key} for replacement structure {source}")
            line_key = "SystemName" if key == "systemname" else "SystemLabel"
            positions = [i for i, line in enumerate(struct_lines)
                         if line.split("#", 1)[0].split() and
                         normalize_key(line.split("#", 1)[0].split()[0]) == key]
            replacement = format_entry(line_key, value)
            if positions:
                struct_lines[positions[0]] = replacement
                for index in reversed(positions[1:]):
                    struct_lines.pop(index)
            else:
                struct_lines.insert(0, replacement)
        struct_copy = "\n".join(struct_lines) + "\n"
        texts[Path("STRUCT.fdf")] = struct_copy
        supplement_psfs(copies, (row.split()[2] for row in required_block(new_data, CSL)),
                        source.parent, pp_sources)
    geometry_source = Path(structure) if structure is not None else final_structure
    geometry_file = (Path("STRUCT.fdf") if structure is not None
                     else continuation_geometry_file(document).relative_to(old) if final_structure else None)
    files = write_continuation(new, copies, texts, geometry_source=geometry_source,
                               geometry_file=geometry_file, input_edits=input_edits)
    return files, already_opt, bool(structure)


def make_band_job(old_dir, new_dir, *, band_file=None, input_edits=None):
    """Prepare a band calculation on the fixed SCF structure."""
    return _make_fixed_geometry_job(old_dir, new_dir, "band", band_file=band_file, input_edits=input_edits)


def _make_fixed_geometry_job(old_dir, new_dir, job, *, pdos=None, pdos_kpoints=None, band_file=None, input_edits=None, copy_label=None):
    old, new = continuation_paths(old_dir, new_dir)
    document = read_fdf(old / "RUN.fdf", base_dir=old)
    data = document.as_dict()
    run_type = data.get("mdtypeofrun", "CG").lower()
    steps = int(data.get("mdsteps", data.get("mdnumcgsteps", "0")))
    if run_type not in ("cg", "broyden", "fire", "none") or (run_type == "none" and steps != 0):
        raise ValueError(f"{old}: use an SCF or completed geometry optimization directory for {job}")
    label = check_name(data.get("systemlabel", "siesta"), "SystemLabel")
    final_structure, geometry_values = _final_opt_geometry(old, label, data) if steps > 0 else (None, {})
    copies = {Path("RUN.fdf"): document.path}
    paths = {document.path: Path("RUN.fdf")}

    def register_reference(source):
        if source not in paths:
            try:
                destination = source.relative_to(old)
            except ValueError:
                destination = Path("_fdf_refs") / str(len(paths)) / source.name
            paths[source] = destination
            copies[destination] = source
        return paths[source]

    for ref in document.references:
        register_reference(ref.target)

    for row in required_block(data, CSL):
        species = check_name(row.split()[2], "species label")
        pps = [old / (species + suffix) for suffix in (".psf", ".psml", ".vps")]
        found = [item for item in pps if item.is_file()]
        if not found:
            raise ValueError(f"{old}: no pseudopotential found for {species}")
        for item in found:
            copies[Path(item.name)] = item
        if _fdf_flag(data.get("userbasisnetcdf")) or _fdf_flag(data.get("userbasis")):
            suffix = ".ion.nc" if _fdf_flag(data.get("userbasisnetcdf")) else ".ion"
            basis = old / (species + suffix)
            if not basis.is_file():
                raise ValueError(f"missing user basis file: {basis}")
            copies[Path(basis.name)] = basis

    usesave = data.get("usesavedata")
    xv = old / f"{label}.XV"
    if not final_structure and _fdf_flag(data.get("mdusesavexv", usesave)) and xv.is_file():
        copies[Path(xv.name)] = xv
    else:
        xv = None
    struct_in = None
    if not final_structure and _fdf_flag(data.get("usestructfile", data.get("mdusestructfile"))):
        struct_in = old / f"{label}.STRUCT_IN"
        if not struct_in.is_file():
            raise ValueError(f"missing structure input: {struct_in}")
        copies[Path(struct_in.name)] = struct_in
    zm = old / f"{label}.ZM"
    if not final_structure and _fdf_flag(data.get("mdusesavezm", usesave)) and zm.is_file():
        copies[Path(zm.name)] = zm
    profile = CONTINUATION_PROFILES[job]
    values = profile["set_values"].copy()
    disabled = list(profile["comment_out"])
    allow_restart = job in ("dos", "band") or _fdf_flag(
        data.get("dmusesavedm", data.get("usesavedata", "T")))
    restart = old / f"{label}.DM"
    reuse_dm = (not input_edits or input_edits.magnetization is None) and allow_restart and restart.is_file() and restart.stat().st_size > 0
    if reuse_dm:
        # The final DM is the seed for a continuation, even when the old
        # calculation started from a custom File.DM.Init.
        for item in (restart, old / f"{label}.DMF"):
            if item.is_file() and item.stat().st_size > 0:
                copies[Path(item.name)] = item
    if job in ("dos", "band"):
        values["DM.UseSaveDM"] = "T" if reuse_dm else "F"
    if job == "dos":
        if "harrisfunctional" not in data:
            values.pop("Harris.Functional")
        values["ProjectedDensityOfStates"] = pdos
    elif job == "sp" and "filedminit" in data:
        disabled.append("File.DM.Init")
    if data.get("kgridfile"):
        grid_name = data["kgridfile"]
        grid_source = (old / grid_name).resolve()
        if not grid_source.is_file():
            raise ValueError(f"missing SCF k-point file: {grid_source}")
        if (grid_name != str(register_reference(grid_source)) or " " in grid_name):
            values["kgrid.File"] = quote_path(paths[grid_source])

    keep_md = GEOMETRY_RESTART_KEYS
    if final_structure:
        values.update(geometry_values)
        disabled.extend(("AtomicCoordinatesOrigin", "LatticeParameters", "SuperCell", "Zmatrix",
                         "UseStructFile", "WriteMDXmol", "WriteMDHistory"))
        keep_md = ()
        if _fdf_flag(usesave):
            values["MD.UseSaveXV"] = "F"
    if copy_label is not None or (job == "sp" and final_structure):
        flags = select_restart_files(old, data, copies, copy_label or 2, input_edits)
        values.update(flags)
        reuse_dm = _fdf_flag(flags["DM.UseSaveDM"])
    md_keep = {normalize_key(key) for key in (*keep_md, *values)}
    prefixes = tuple(normalize_key(key) for key in profile["comment_prefixes"])
    disabled.extend(entry.key for entry in document.effective_entries()
                    if entry.normalized_key.startswith(prefixes)
                    or (entry.normalized_key.startswith("md") and entry.normalized_key not in md_keep))
    edited = edit_fdf(document, comment_out=disabled, set_values=values, paths=paths)
    texts = {paths[source]: content for source, content in edited.texts.items()}
    run = Path("RUN.fdf")
    if final_structure:
        current = texts.get(run)
        if current is None:
            current = document.path.read_text(encoding="utf-8")
        texts[run] = f"# Geometry from {old.name}/{final_structure.name}\n" + current
        data.update({normalize_key(key): value for key, value in geometry_values.items()})

    extra_path = None
    if pdos_kpoints is not None:
        mesh_text = _dos_mesh_text(data, pdos_kpoints, xv=xv, struct_in=struct_in)
        extra_path = _include_continuation_input(document, paths, copies, texts,
                                                  "KPT.fdf", "PDOS k-points", mesh_text, "KPT.PDOS")
    if job == "band":
        band_text = _band_path_text(data, band_file=band_file, xv=xv, struct_in=struct_in)
        extra_path = _include_continuation_input(document, paths, copies, texts,
                                                  "BAND.fdf", "Band path", band_text, "BAND.")
    geometry_file = paths[continuation_geometry_file(document)] if final_structure else None
    files = write_continuation(new, copies, texts, geometry_source=final_structure,
                               geometry_file=geometry_file, input_edits=input_edits)
    return files, edited, extra_path, reuse_dm


# Structure readers and writers
def read_atoms(get):
    """Convert common SIESTA coordinate conventions to angstroms."""
    import numpy as np
    from ase import Atoms
    from ase.cell import Cell
    from ase.units import Bohr

    rows = get("AtomicCoordinatesAndAtomicSpecies")
    species = get("ChemicalSpeciesLabel")
    if not rows or not species:
        return None
    labels = {row.split()[0]: abs(int(row.split()[1])) for row in species}
    fields = [row.split() for row in rows]
    numbers = [labels[row[3]] for row in fields]
    xyz = np.array([[number(x) for x in row[:3]] for row in fields])
    scale = get("LatticeConstant", "1 Bohr").split()
    unit = scale[1].lower() if len(scale) > 1 else "bohr"
    if unit not in ("bohr", "ang", "angstrom"):
        return None
    a = number(scale[0]) * (Bohr if unit == "bohr" else 1)
    cell = None
    vectors = get("LatticeVectors")
    params = get("LatticeParameters")
    if vectors:
        cell = a * np.array([[number(x) for x in line.split()[:3]] for line in vectors])
    elif params:
        cell = a * Cell.fromcellpar([number(x) for x in " ".join(params).split()])
    elif get("LatticeConstant"):
        cell = a * np.eye(3)
    fmt = get("AtomicCoordinatesFormat", "Bohr").lower()
    if fmt in ("fractional", "scaledbylatticevectors"):
        if cell is None:
            return None
        xyz = xyz @ cell
    elif fmt == "scaledcartesian":
        xyz *= a
    elif fmt in ("bohr", "notscaledcartesianbohr"):
        xyz *= Bohr
    elif fmt not in ("ang", "notscaledcartesianang"):
        return None
    return Atoms(numbers=numbers, positions=xyz, cell=cell, pbc=cell is not None)


def classify_fdf_data(data, threshold=DEFAULT_VACUUM_THRESHOLD):
    def get(key, default=None):
        return data.get(normalize_key(key), default)

    return analyze_system(read_atoms(get), threshold)


def analyze_fdf_system(path, threshold=DEFAULT_VACUUM_THRESHOLD):
    """Return system characteristics for a structure FDF or a job directory."""
    return classify_fdf_data(read_fdf(input_path(path)).as_dict(), threshold)


def generate_diatomic(atom1, atom2, r, cell_size, vacuum=10.0):
    """Create ASE Atoms object for diatomic molecule with distance r (Å).
       Cell size is based on maximum distance + 2*vacuum.
       Atoms are centered along the z-axis."""
    from ase import Atoms

    z_center = cell_size / 2.0
    z1 = z_center - r / 2.0
    z2 = z_center + r / 2.0

    atoms = Atoms(
        f'{atom1}{atom2}',
        positions=[
            [cell_size / 2.0, cell_size / 2.0, z1],
            [cell_size / 2.0, cell_size / 2.0, z2],
        ],
        cell=[cell_size, cell_size, cell_size],
        pbc=False
    )
    return atoms


def get_num_species(atoms):
    atom_kinds = []
    for atom in atoms:
        if atom.symbol not in atom_kinds:
            atom_kinds.append(atom.symbol)
    print(f"Unique atoms species: {atom_kinds}")
    return len(atom_kinds)


def write_fdf(filename, atoms):
    """Write a minimal SIESTA structure from ASE atoms using sorted species IDs."""
    from ase.data import atomic_numbers

    symbols = sorted({atom.symbol for atom in atoms})
    ids = {sym: i for i, sym in enumerate(symbols, 1)}
    species = tuple(f" {idx}  {atomic_numbers[sym]}  {sym}" for sym, idx in ids.items())
    vectors = tuple(f" {x:12.6f} {y:12.6f} {z:12.6f}" for x, y, z in atoms.cell)
    coords = tuple(f" {a.x:12.6f} {a.y:12.6f} {a.z:12.6f}  {ids[a.symbol]}" for a in atoms)
    sections = [
        f"NumberOfAtoms {len(atoms)}\nNumberOfSpecies {len(ids)}",
        format_entry(CSL, species),
        "LatticeConstant 1.00000 Ang\n" + format_entry("LatticeVectors", vectors),
        "AtomicCoordinatesFormat Ang\n" + format_entry(COORDS, coords),
    ]
    Path(filename).write_text("\n\n".join(sections) + "\n")


def write_kpoint(kpoints, filename="KPT.fdf"):
    """Write a diagonal, unshifted Monkhorst-Pack grid."""
    x, y, z = map(int, kpoints)
    rows = (f"  {x}   0   0   0.0", f"  0   {y}   0   0.0", f"  0   0   {z}   0.0")
    Path(filename).write_text(format_entry("kgrid_Monkhorst_Pack", rows) + "\n")


def write_siesta_struct(inf, outf):
    """Convert SIESTA STRUCT_OUT coordinates to a structure FDF."""
    from oorinano.calculator import siesta

    siesta.writeAtomicStructure(siesta.read_struct_out(inf), fname=outf)
    return 0


def poscar_to_fdf(filename, output="STRUCT.fdf"):
    """Convert a VASP POSCAR to a structure FDF."""
    from oorinano.calculator import siesta, vasp

    siesta.writeAtomicStructure(vasp.readAtomicStructure(filename), fname=output)


# Structure analysis
def make_kp_fdf(atoms, kpoints=5, threshold=DEFAULT_VACUUM_THRESHOLD, *,
                keyword="kgrid_Monkhorst_Pack", shifted=False):
    """Build KPT.fdf from the periodic dimensions of a structure.

    A scalar kpoints value is used along each periodic lattice direction;
    vacuum directions are set to one. A 0D structure needs no separate KPT.fdf.
    """
    if isinstance(kpoints, bool) or not isinstance(kpoints, int) or kpoints < 1:
        raise ValueError("k-point count must be a positive integer")
    analysis = analyze_vacuum(atoms, threshold)
    if analysis is None or analysis.dimension == 0:
        return None
    axes = analysis.periodic_axes
    mesh = tuple(kpoints if axis in axes else 1 for axis in "abc")
    if analysis.dimension == 1:
        orientation = f"periodic axis {axes[0]}"
    elif analysis.dimension == 2:
        orientation = f"periodic plane {''.join(axes)}"
    else:
        orientation = "periodic axes abc"
    cartesian = cartesian_orientation(atoms.cell, axes)
    if cartesian and analysis.dimension in (1, 2):
        suffix = " plane" if analysis.dimension == 2 else ""
        orientation += f" (Cartesian {cartesian}{suffix})"
    shifts = tuple(0.5 if shifted and axis in axes else 0.0 for axis in "abc")
    rows = tuple(f"  {mesh[0]} 0 0 {shifts[0]:.3f}" if i == 0 else
                 f"  0 {mesh[1]} 0 {shifts[1]:.3f}" if i == 1 else
                 f"  0 0 {mesh[2]} {shifts[2]:.3f}" for i in range(3))
    comment = (f"# Detected dimensionality: {analysis.dimension}D\n"
               f"# {orientation}; vacuum axes {''.join(analysis.vacuum_axes) or 'none'}\n")
    return comment + format_entry(keyword, rows) + "\n"


# Geometry optimization and molecular dynamics labels used by MD.TypeOfRun.
MD_RUN_TYPES = {
    'cg': 'Conjugate-gradient geometry optimization',
    'broyden': 'Broyden geometry optimization',
    'fire': 'FIRE geometry optimization',
    'verlet': 'Molecular dynamics (Verlet)',
    'nose': 'Molecular dynamics (Nosé thermostat)',
    'nose-parrinello-rahman': 'Molecular dynamics (Nosé-Parrinello-Rahman)',
    ' parr-rhaman': 'Molecular dynamics (Parrinello-Rahman)',
    'anneal': 'Molecular dynamics (annealing)',
}

MD_FDF_KEYS = (
    'MD.TypeOfRun', 'MD.Steps', 'MD.NumCGsteps', 'MD.MaxCGDispl', 'MD.MaxForceTol',
    'MD.MaxStressTol', 'MD.VariableCell', 'MD.TargetPressure', 'MD.Length',
    'MD.InitialTimeStep', 'MD.InitialTemperature',
    'MD.FinalTemperature', 'MD.Temperature', 'MD.Timestep',
)


def classify_md_run(run_type, steps=None):
    """Return (kind, description) for an MD.TypeOfRun value."""
    value = run_type.strip().lower()
    if value == "cg" and str(steps).strip() == "0":
        return "sp", "Single point"
    description = MD_RUN_TYPES.get(value)
    if description is None:
        description = f'Unknown SIESTA MD.TypeOfRun: {run_type}'
        kind = 'unknown'
    elif 'optimization' in description:
        kind = 'opt'
    else:
        kind = 'md'
    return kind, description

def fname_alpha_contract(absdir):
    """
    Convert path like H2p_00.70/3.alpha/rc4.80
    → jobname like d0070rc480
    """
    base = os.path.basename(absdir)          # e.g. "rc4.80"
    parent = os.path.basename(os.path.dirname(absdir))  # e.g. "3.alpha"
    grandparent = os.path.basename(os.path.dirname(os.path.dirname(absdir)))  # e.g. "H2p_00.70"

    # from "H2p_00.70" → "0070"
    dist = grandparent.split("_")[-1]  # "00.70"
    dist = dist.replace(".", "").zfill(4)  # "0070"

    # from "rc4.80" → "rc480"
    rc = base.replace(".", "")  # "rc480"

    return f"d{dist}{rc}"


# SIESTA output cleanup and input protection.
SIESTA_OUTPUT_NAMES = {
    '0_NORMAL_EXIT', 'BASIS_ENTHALPY', 'BASIS_HARRIS_ENTHALPY', 'CLOCK',
    'FORCE_STRESS', 'MESSAGES', 'OUTVARS.yml', 'PARALLEL_DIST', 'TIMES',
}
SIESTA_OUTPUT_PATTERNS = (
    'INPUT_TMP.*', '*.out', '*.log', '*.ion', '*.ion.xml',
    '*.BASIS_ENTHALPY', '*.BASIS_HARRIS_ENTHALPY', '*.BONDS', '*.BONDS_FINAL',
    '*.DM', '*.DM.nc', '*.EIG', '*.FA', '*.FAC', '*.HSX', '*.KP', '*.ORB_INDX',
    '*.STRUCT_OUT', '*.STRUCT_NEXT_ITER', '*.XV', '*.alloc', '*.bib', '*.times',
    '*.MD', '*.MDE', '*.ANI', '*.bands', '*.DOS', '*.PDOS', '*.WFSX', '*.PLD',
    '*.DIM', '*.TSHS', '*.TSDE', '*.TS.KP',
) + tuple('*.' + kind + suffix
          for kind in ('RHO', 'DRHO', 'RHOXC', 'RHOINIT', 'VH', 'VT', 'VNA', 'IOCH', 'TOCH', 'BADER')
          for suffix in ('', '.nc', '.cube'))


def siesta_input_protection(root, recursive=False):
    """Preflight input references before deleting anything, including with -R.

    Preserve every FDF/pseudopotential, referenced text file and symlink target.
    Restart/basis files requested by any FDF are conservatively preserved.
    Unknown files, directories and dotfiles are not output candidates.
    """
    root = Path(root).absolute()
    folders = [root]
    if recursive:
        folders = []
        for path, dirs, _ in os.walk(root, followlinks=False):
            dirs[:] = [name for name in dirs if not name.startswith('.') and
                       not (Path(path) / name).is_symlink()]
            folders.append(Path(path))
    protected = set()
    visited = set()

    def protect(path):
        protected.add(path.absolute())
        protected.add(path.resolve())

    def scan(path, base):
        protect(path)
        marker = (path.resolve(), base)
        if marker in visited:
            return
        visited.add(marker)
        try:
            lines = path.read_text(encoding='utf-8').splitlines()
        except (OSError, UnicodeError) as exc:
            raise ValueError(f'Cannot check SIESTA input {path}: {exc}') from exc
        for number, raw in enumerate(lines, 1):
            line = re.split(r'[#!;]', raw, maxsplit=1)[0].strip()
            fields = re.split(r'[\s=:]+', line) if line else []
            if not fields:
                continue
            key = re.sub(r'[._-]', '', fields[0]).lower()
            truth = not fields[1:] or fields[1].strip('.').lower() in ('true', 't', 'yes')
            restart = {'dmusesavedm': ('*.DM', '*.DM.nc'), 'mdusesavexv': ('*.XV',),
                       'userbasis': ('*.ion', '*.ion.xml'),
                       'userbasisnetcdf': ('*.ion.nc',), 'readhfromfile': ('*.HSX',)}
            if truth and key in restart:
                for pattern in restart[key]:
                    for item in base.glob(pattern):
                        protect(item)
            # Only reference lines need quote-aware tokenization (titles may
            # contain ordinary apostrophes such as Devil's staircase).
            if not line.lower().startswith('%include') and '<' not in line:
                continue
            try:
                lexer = shlex.shlex(raw, posix=True, punctuation_chars='<')
                lexer.whitespace_split = True
                lexer.commenters = '#!;'
                lexer.quotes += '`'
                tokens = list(lexer)
            except ValueError as exc:
                raise ValueError(f'{path}:{number}: {exc}') from exc
            if tokens and tokens[0].lower() == '%include':
                position = 1
            elif '<' in tokens:
                position = tokens.index('<') + 1
            else:
                continue
            if position >= len(tokens):
                raise ValueError(f'{path}:{number}: missing referenced filename')
            scan(base / tokens[position], base)

    for folder in folders:
        for item in sorted(folder.iterdir()):
            if item.is_file() and item.suffix.lower() in ('.fdf', '.psf', '.psml', '.vps'):
                protect(item)
                if item.suffix.lower() == '.fdf':
                    scan(item, folder)
    return protected


def select_siesta_files(path, config):
    folder = Path(path).absolute()
    if any(part.startswith('.') for part in folder.parts):
        return []
    protected = getattr(config, 'siesta_protected', None)
    if protected is None:
        protected = siesta_input_protection(folder)
    selected = []
    for item in sorted(folder.iterdir()):
        if item.name.startswith('.') or item.is_dir():
            continue
        if not (item.is_file() or item.is_symlink()):
            continue
        if item in protected or item.resolve() in protected:
            continue
        if item.name in SIESTA_OUTPUT_NAMES or any(fnmatch.fnmatchcase(item.name, pattern)
                                           for pattern in SIESTA_OUTPUT_PATTERNS):
            selected.append(item.name)
    if config.show_match:
        print('SIESTA outputs:', selected)
    return selected

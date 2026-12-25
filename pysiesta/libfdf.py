"""Ordered FDF keyword groups and reusable, standard-library-only reader.

FDF_KEY_TREE is the registry for -io and sets the display order.
Reading existing documents also preserves unregistered labels.
Labels ignore case and '.', '_' and '-'. First occurrence wins, while all
occurrences remain available for inspecting SIESTA's parameter logs.

Values retain their text and units; no SIESTA defaults, semantic aliases or
unit conversions are inferred. Relative references use the calculation's
working directory (the top-level input directory unless base_dir is given).
"""

from dataclasses import dataclass
from pathlib import Path
import re
from typing import Dict, Tuple, Union


# Group -> subgroup -> {canonical FDF label: full input-template value}.
# None registers a key without emitting it by default.
FDF_KEY_TREE = {
    "head": {
        "Identity and counts": {
            "SystemName": None,
            "SystemLabel": None,
            "NumberOfAtoms": None,
            "NumberOfSpecies": None,
        },
    },
    "structure": {
        "Cell and atoms": {
            "ChemicalSpeciesLabel": None,
            "LatticeConstant": None,
            "LatticeParameters": None,
            "LatticeVectors": None,
            "SuperCell": None,
            "AtomicCoordinatesFormat": None,
            "AtomicCoordinatesOrigin": None,
            "AtomicCoordinatesAndAtomicSpecies": None,
            "Zmatrix": None,
            "ZM.UnitsLength": None,
            "ZM.UnitsAngle": None,
            "AtomicMass": None,
        },
    },
    "cal method": {
        "XC": {
            "XC.functional": "LDA",
            "XC.authors": "PZ",
            "XC.hybrid": None,
            "XC.mix": None,
        },
        "Electronic structure": {
            "SolutionMethod": "diagon",
            "Spin": "non-polarized",
            "NetCharge": 0,
            "MeshCutoff": "300 Ry",
            "OccupationFunction": "FD",
            "ElectronicTemperature": "300 K",
            "SpinPolarized": None,
            "NonCollinearSpin": None,
            "SpinOrbit": None,
            "Spin.OrbitStrength": None,
            "TotalSpin": None,
            "FixedSpin": None,
            "Harris.Functional": None,
            "FilterCutoff": None,
            "NeglNonOverlapInt": None,
            "SlabDipoleCorrection": None,
            "ExternalElectricField": None,
            "DFTD3": None,
            "DFTD3.UseXCDefaults": None,
            "LDAU.ProjectorGenerationMethod": None,
            "LDAU.Proj": None,
            "DFTU.Proj": None,
        },
    },
    "basis": {
        "PAO": {
            "PAO.BasisType": "split",
            "PAO.BasisSize": "DZP",
            "PAO.EnergyShift": "0.01 Ry",
            "PAO.SplitNorm": 0.15,
            "PAO.SplitNormH": None,
            "PAO.Basis": None,
            "PAO.BasisSizes": None,
            "PAO.SoftDefault": None,
            "PAO.SoftInnerRadius": None,
            "PAO.SoftPotential": None,
            "PAO.FixSplitTable": None,
        },
        "Pseudopotentials and basis files": {
            "PS.lmax": None,
            "PS.KBprojectors": None,
            "PS.KBsplit": None,
            "User.Basis": None,
            "User.Basis.NetCDF": None,
            "ReparametrizePseudos": None,
        },
    },
    "k-points": {
        "Sampling": {
            "kgrid_Monkhorst_Pack": ('1 0 0  0.0', '0 1 0  0.0', '0 0 1  0.0'),
            "kgrid_cutoff": None,
            "kgrid.File": None,
            "ChangeKgridInMD": None,
            "TimeReversalSymmetry": None,
        },
    },
    "SCF": {
        "Iterations": {
            "MaxSCFIterations": 1000,
            "SCF.MustConverge": "T",
            "MinSCFIterations": None,
        },
        "Mixer": {
            "SCF.Mix": "Hamiltonian",
            "SCF.Mixer.Method": "Pulay",
            "SCF.Mixer.History": 3,
            "SCF.Mixer.Weight": 0.3,
            "SCF.Mix.First": None,
            "SCF.Mixer.Variant": None,
            "SCF.Mixer.Kick": None,
            "SCF.Mixer.Kick.Weight": None,
            "SCF.Mixer.Restart": None,
        },
        "Convergence": {
            "SCF.DM.Converge": "T",
            "SCF.DM.Tolerance": "1.d-4",
            "SCF.H.Converge": "T",
            "SCF.H.Tolerance": "0.001 eV",
            "SCF.EDM.Converge": None,
            "SCF.EDM.Tolerance": None,
            "SCF.Energy.Converge": None,
            "SCF.Energy.Tolerance": None,
        },
        "Density matrix": {
            "DM.MixingWeight": None,
            "DM.NumberPulay": None,
            "DM.NumberBroyden": None,
            "DM.Tolerance": None,
            "DM.UseSaveDM": None,
            "DM.InitSpin": None,
            "DM.PulayOnFile": None,
            "File.DM.Init": None,
            "DM.InitSpinAF": None,
            "DM.AllowReuse": None,
            "DM.AllowExtrapolation": None,
        },
    },
    "MD": {
        "Dynamics and relaxation": {
            "MD.TypeOfRun": "CG",
            "MD.Steps": 0,
            "MD.VariableCell": "F",
            "MD.MaxDispl": "0.2 Bohr",
            "MD.MaxForceTol": "0.04 eV/Ang",
            "MD.NumCGsteps": None,
            "MD.ConstantVolume": None,
            "MD.MaxStressTol": None,
            "MD.MaxCGDispl": None,
            "MD.PreconditionVariableCell": None,
            "MD.TargetPressure": None,
            "MD.TargetStress": None,
            "MD.InitialTimeStep": None,
            "MD.FinalTimeStep": None,
            "MD.LengthTimeStep": None,
            "MD.InitialTemperature": None,
            "MD.TargetTemperature": None,
            "MD.NoseMass": None,
            "MD.ParrinelloRahmanMass": None,
            "GeometryConstraints": None,
            "GeometryMustConverge": None,
        },
        "Restart": {
            "MD.UseSaveXV": None,
            "MD.UseSaveCG": None,
            "MD.UseSaveZM": None,
            "MD.UseSaveZMC": None,
            "MD.UseSaveZMDC": None,
            "MD.UseStructFile": None,
        },
        "Force constants": {
            "MD.FCDispl": None,
            "MD.FCfirst": None,
            "MD.FClast": None,
            "FC.First": None,
            "FC.Last": None,
            "FC.Displacement": None,
        },
    },
    "bands / DOS": {
        "Bands": {
            "BandLinesScale": None,
            "BandLines": None,
            "BandPoints": None,
            "BandPointsScale": None,
            "WriteBands": None,
            "WFS.Energy.Min": None,
            "WFS.Energy.Max": None,
            "WFS.Write.For.Bands": None,
        },
        "DOS": {
            "LocalDensityOfStates": None,
            "ProjectedDensityOfStates": None,
            "PDOS.kgrid_Monkhorst_Pack": None,
            "DOS.EnergyMin": None,
            "DOS.EnergyMax": None,
            "DOS.EnergyStep": None,
            "DOS.Broadening": None,
            "COOP.Write": None,
        },
    },
    "output": {
        "Files and populations": {
            "LongOutput": None,
            "WriteCoorInitial": None,
            "WriteCoorStep": None,
            "WriteCoorXmol": None,
            "WriteCoorCerius": None,
            "WriteMDXmol": None,
            "WriteMDHistory": None,
            "WriteForces": None,
            "WriteDM": None,
            "WriteDMHS": None,
            "SaveRho": None,
            "SaveDeltaRho": None,
            "SaveElectrostaticPotential": None,
            "SaveTotalPotential": None,
            "SaveHS": None,
            "SaveHSX": None,
            "WriteDenchar": None,
            "WriteMullikenPop": None,
            "WriteHirshfeldPop": None,
            "WriteVoronoiPop": None,
            "WriteEigenvalues": None,
            "WriteWaveFunctions": None,
            "WriteXML": None,
            "XML.Write": None,
            "Write.DM.End.Of.Cycle": None,
            "WriteKpoints": None,
            "WriteKbands": None,
            "AllocReportLevel": None,
            "WriteIonPlotFiles": None,
            "MullikenInSCF": None,
            "AtomicCoorFormatOut": None,
        },
    },
    "optical": {
        "Optical response": {
            "OpticalCalculation": None,
            "Optical.Broaden": None,
            "Optical.EnergyMinimum": None,
            "Optical.EnergyMaximum": None,
            "Optical.Mesh": None,
            "Optical.OffsetMesh": None,
            "Optical.PolarizationType": None,
            "Optical.Vector": None,
        },
    },
    "transport": {
        "TranSIESTA": {
            "TS.HS.Save": None,
            "TS.DE.Save": None,
        },
        # Parameters read by the lab MSDFT build in the device calculation.
        "MSDFT": {
            "MSDFT": None,
            "MSDFT.SD.Voltage": None,
            "MSDFT.Gate": None,
            "MSDFT.ElecLeftStart": None,
            "MSDFT.ElecLeftEnd": None,
            "MSDFT.ElecRightStart": None,
            "MSDFT.ElecRightEnd": None,
            "PDOS.Fermi": None,
        },
    },
    "parallel": {
        "Parallelization": {
            "BlockSize": None,
            "ProcessorY": None,
            "Diag.ParallelOverK": None,
            "Diag.Algorithm": None,
            "Diag.DivideAndConquer": None,
            "Diag.Memory": None,
            "UseDomainDecomposition": None,
        },
    },
}

# Flat, ordered views for existing display and comparison tools.
FDF_KEY_GROUPS = {
    group: tuple(key for entries in subgroups.values() for key in entries)
    for group, subgroups in FDF_KEY_TREE.items()
}

# Retain the name already used by the original libfdf.py.
ordered_fdf_keys = [key for keys in FDF_KEY_GROUPS.values() for key in keys]


def normalize_key(key):
    """Normalize an FDF label for lookups and comparison."""
    return re.sub(r"[._-]", "", key).lower()


_CATALOG = {
    normalize_key(key): (group, key, group_index, key_index)
    for group_index, (group, keys) in enumerate(FDF_KEY_GROUPS.items())
    for key_index, key in enumerate(keys)
}


def resolve_input_options(pairs):
    """Resolve -io pairs against the catalog. Later settings for the same key win."""
    values = {}
    for key, value in (pairs.items() if isinstance(pairs, dict) else pairs):
        normalized = normalize_key(key)
        if normalized in _CATALOG:
            canonical = _CATALOG[normalized][1]
        else:
            matches = []
            for candidate in ordered_fdf_keys:
                parts = re.split(r"[._-]", candidate)
                if any(normalize_key("".join(parts[i:])) == normalized
                       for i in range(1, len(parts))):
                    matches.append(candidate)
            if not matches:
                raise ValueError(f"unknown -io key {key!r} (see fdf_show.py --catalog)")
            if len(matches) > 1:
                raise ValueError(f"ambiguous -io key {key!r}: use one of {', '.join(matches)}")
            canonical = matches[0]
        value = str(value)
        if not value.strip() or "\n" in value or "\r" in value:
            raise ValueError(f"-io {canonical} requires a single-line value")
        values[canonical] = value.strip()
    return values


# The job generators keep explicit -io keys in one ordinary RUN.fdf comment.
_IO_KEYS_LINE = re.compile(r"^# -io:[ \t]*(.*)$", re.MULTILINE)


def recorded_input_keys(text):
    match = _IO_KEYS_LINE.search(text)
    return match.group(1).split() if match else []


def record_input_keys(text, keys):
    if not keys:
        return text
    names = dict.fromkeys([*recorded_input_keys(text), *keys])
    line = "# -io: " + " ".join(names)
    if _IO_KEYS_LINE.search(text):
        return _IO_KEYS_LINE.sub(line, text, count=1)
    return line + "\n" + text


def keyword_group(key):
    return _CATALOG.get(normalize_key(key), ("other",))[0]


def display_key(key):
    return _CATALOG.get(normalize_key(key), (None, key))[1]


SECTION_TITLES = {
    "XC": "XC functional (exchange-correlation)",
    "PAO": "PAO basis set (pseudo-atomic orbitals)",
    "Calculation": "Calculation (electronic structure)",
    "SCF": "SCF (self-consistent field)",
    "k-points": "k-points (Monkhorst-Pack)",
    "MD": "MD (geometry optimization and molecular dynamics)",
}


def input_section(key):
    if display_key(key).startswith("XC."):
        return "XC"
    category = keyword_group(key)
    return {"head": "Header", "structure": "Structure", "cal method": "Calculation",
            "basis": "PAO"}.get(category, category)


def keyword_sort_key(key):
    item = _CATALOG.get(normalize_key(key))
    return (item[2], item[3], "") if item else (len(FDF_KEY_GROUPS), 0, normalize_key(key))


class FDFError(ValueError):
    """Unreadable or malformed FDF input, with source context."""


def input_path(name):
    """Resolve a file or directory: RUN.fdf, dirname.fdf, then a sole FDF.

    Exact filenames take priority over case-insensitive matches. Ambiguous
    directories raise an error listing candidates rather than guessing.
    """
    path = Path(name).expanduser()
    if not path.is_dir():
        return path
    candidates = sorted((item for item in path.iterdir()
                         if item.is_file() and item.suffix.lower() == '.fdf'),
                        key=lambda item: item.name)
    dirname = path.absolute().name
    if dirname in ('', '.', '..'):
        dirname = path.resolve().name
    for preferred in ('RUN.fdf', dirname + '.fdf'):
        exact = path / preferred
        if exact.is_file():
            return exact
        matches = [item for item in candidates if item.name.lower() == preferred.lower()]
        if len(matches) == 1:
            return matches[0]
        if len(matches) > 1:
            raise FDFError(f"{path}: ambiguous {preferred}: " + ', '.join(item.name for item in matches))
    if len(candidates) == 1:
        return candidates[0]
    names = ', '.join(item.name for item in candidates) or '(none)'
    raise FDFError(f"{path}: specify an input filename or create RUN.fdf / {dirname}.fdf; "
                   f"available FDF files: {names}")


@dataclass(frozen=True)
class FDFEntry:
    key: str
    value: Union[str, Tuple[str, ...]]
    source: Path
    line: int
    default: bool = False
    end_line: int = 0

    @property
    def normalized_key(self):
        return normalize_key(self.key)

    @property
    def is_block(self):
        return isinstance(self.value, tuple)


@dataclass(frozen=True)
class FDFReference:
    source: Path
    line: int
    tokens: Tuple[str, ...]
    target: Path


@dataclass(frozen=True)
class FDFDocument:
    path: Path
    entries: Tuple[FDFEntry, ...]
    references: Tuple[FDFReference, ...] = ()

    def effective_entries(self):
        """First occurrence of each normalized label, in encounter order."""
        first = {}
        for entry in self.entries:
            first.setdefault(entry.normalized_key, entry)
        return tuple(first.values())

    def as_dict(self) -> Dict[str, Union[str, Tuple[str, ...]]]:
        """Normalized keys -> scalar text or block rows, for future comparisons."""
        return {entry.normalized_key: entry.value for entry in self.effective_entries()}


# FDF quotes are recognized at token starts; apostrophes inside words are valid.
_TOKEN = re.compile(r'''"[^"]*"|'[^']*'|`[^`]*`|[#!;].*|<|[\w$%&@.*/^+~'`"-]+''')


def _lex(line):
    tokens = []
    for match in _TOKEN.finditer(line):
        token = match.group()
        if token[0] in "#!;":
            return tokens, line[:match.start()].strip(), token[1:].strip()
        if len(token) > 1 and token[0] in "\"'`" and token[-1] == token[0]:
            token = token[1:-1]
        tokens.append(token)
    return tokens, line.strip(), ""


def read_fdf(filename, base_dir=None):
    """Read scalars, blocks, %include and label/block '< file' references.

    All reference paths resolve against base_dir, matching a SIESTA run from
    that directory. By default use the input file's parent, including for
    nested includes. Input files and logs are never modified. Missing files,
    include cycles and malformed blocks raise FDFError.
    """
    path = Path(filename).expanduser().resolve()
    base = Path(base_dir).expanduser().resolve() if base_dir is not None else path.parent
    references = {}

    def lines_at(source):
        try:
            return source.read_text(encoding="utf-8").splitlines()
        except (OSError, UnicodeError) as exc:
            raise FDFError(f"{source}: {exc}") from exc

    def reference(source, line, tokens):
        target = (base / tokens[-1]).resolve()
        references[source, line] = FDFReference(source, line, tuple(tokens), target)
        return target

    def parse(source, stack=(), selected=None):
        if source in stack:
            raise FDFError("Cyclic FDF reference: " + " -> ".join(map(str, (*stack, source))))
        if len(stack) >= 64:
            raise FDFError(f"{source}: more than 64 nested FDF references")
        stack = (*stack, source)
        entries = []
        lines = lines_at(source)
        i = 0

        def fail(message, line):
            raise FDFError(f"{source}:{line}: {message}")

        while i < len(lines):
            tokens, content, comment = _lex(lines[i])
            line_no = i + 1
            i += 1
            if not tokens:
                continue
            tag = tokens[0].lower()
            if tag == "%include":
                if len(tokens) != 2:
                    fail("expected %include filename", line_no)
                entries.extend(parse(reference(source, line_no, tokens), stack, selected))
            elif tag == "%block":
                if len(tokens) < 2:
                    fail("missing block label", line_no)
                label = tokens[1]
                rows = []
                if "<" in tokens:
                    spec = [token for token in tokens[2:] if token.lower() != "%dump"]
                    if len(spec) != 2 or spec[0] != "<":
                        fail("expected %block label < filename", line_no)
                    # %dump may appear after the filename. Keep it in the
                    # directive but track the filename separately via spec.
                    row_file = (base / spec[1]).resolve()
                    references[source, line_no] = FDFReference(source, line_no, tuple(tokens), row_file)
                    for row_number, raw in enumerate(lines_at(row_file), 1):
                        row_tokens, row, _ = _lex(raw)
                        if row_tokens:
                            if row_tokens[0].lower() == "%include":
                                raise FDFError(f"{row_file}:{row_number}: %include inside a block "
                                               "is not supported by this reader")
                            rows.append(row)
                else:
                    if any(token.lower() != "%dump" for token in tokens[2:]):
                        fail("unexpected text after block label", line_no)
                    while i < len(lines):
                        row_tokens, row, _ = _lex(lines[i])
                        i += 1
                        if not row_tokens:
                            continue
                        if row_tokens[0].lower() == "%endblock":
                            if len(row_tokens) > 2 or (len(row_tokens) == 2 and
                                    normalize_key(row_tokens[1]) != normalize_key(label)):
                                fail(f"endblock does not match {label}", i)
                            break
                        if row_tokens[0].lower() == "%block":
                            fail(f"nested block inside {label}", i)
                        if row_tokens[0].lower() == "%include":
                            fail("%include inside a block is not supported by this reader", i)
                        rows.append(row)
                    else:
                        fail(f"unterminated block {label}", line_no)
                if selected is None or normalize_key(label) in selected:
                    entries.append(FDFEntry(label, tuple(rows), source, line_no, end_line=i))
            elif tag.startswith("%"):
                fail(f"unexpected directive {tokens[0]}", line_no)
            elif "<" in tokens:
                position = tokens.index("<")
                if position == 0 or len(tokens) != position + 2:
                    fail("expected label(s) < filename", line_no)
                labels = {normalize_key(key) for key in tokens[:position]}
                if selected is not None:
                    labels &= selected
                if labels:
                    redirected = parse(reference(source, line_no, tokens), stack, labels)
                    missing = labels - {entry.normalized_key for entry in redirected}
                    if missing:
                        fail("redirected labels missing: " + ", ".join(sorted(missing)), line_no)
                    entries.extend(redirected)
            elif selected is None or normalize_key(tokens[0]) in selected:
                entries.append(FDFEntry(tokens[0], " ".join(tokens[1:]), source, line_no,
                                        comment.lower() == "default value"))
        return entries

    entries = tuple(parse(path))
    return FDFDocument(path, entries, tuple(references.values()))


def format_entry(key, value):
    """Format a scalar, block or include directive."""
    if key == "%include":
        return f"%include {value}"
    if isinstance(value, tuple):
        rows = "\n".join(" " + row for row in value)
        return f"%block {key}\n{rows}\n%endblock {key}"
    return f"{key:<23} {value}"


def quote_path(path):
    """Quote an FDF filename if its spelling requires it."""
    path = str(path)
    if re.fullmatch(r"[\w.$%&@*/^+~-]+", path):
        return path
    for quote in ('"', "'", '`'):
        if quote not in path:
            return quote + path + quote
    raise FDFError(f"cannot quote FDF filename: {path}")


@dataclass
class FDFEdits:
    texts: Dict[Path, str]
    commented: Tuple[str, ...]
    changed: Tuple[str, ...]
    added: Tuple[str, ...]


def grouped_insertions(document, lines, added):
    """Place new RUN keys after their section's last entry, including its endblock."""
    sections = {}
    for key, value in added.items():
        sections.setdefault(input_section(key), []).append(format_entry(key, value))

    heading_names = {name.casefold(): name for name in (*SECTION_TITLES, *sections)}
    heading_names.update({title.casefold(): name for name, title in SECTION_TITLES.items()})
    headings = {}
    last = {}
    entries = {e.line: e for e in document.entries if e.source == document.path}
    current = None
    block_end = 0
    for number, line in enumerate(lines, 1):
        if number <= block_end:
            continue
        entry = entries.get(number)
        if entry:
            group = input_section(entry.key)
            block_end = entry.end_line or number
            last[group] = block_end
            if current == group:
                headings[group] = block_end
        elif line.lstrip().startswith(("#", "!", ";")):
            name = line.lstrip()[1:].strip().casefold()
            if name in heading_names:
                current = heading_names[name]
                headings[current] = number

    insertions = {}
    for group, rows in sections.items():
        after = headings.get(group, last.get(group))
        if after is None:
            after = len(lines)
            rows = ["", "# " + SECTION_TITLES.get(group, group), *rows]
        insertions.setdefault(after, []).extend(rows)
    return insertions


def edit_fdf(document, *, comment_out=(), set_values=None, paths=None, group_added=False, io_keys=()):
    """Plan edits without writing: disable labels, replace values or append missing ones.

    A job can provide source-to-destination paths to relocate FDF references.
    Edits target the defining file even when its entries come through includes.
    """
    paths = paths or {}
    disabled = {normalize_key(key) for key in comment_out}
    desired = {normalize_key(key): (key, value) for key, value in (set_values or {}).items()}
    if disabled & desired.keys():
        raise FDFError("cannot both disable and set the same FDF key")

    edits = {}

    def edit(source, line, end, replacement):
        edits.setdefault(source, {})[line] = (end, replacement)

    for ref in document.references:
        tokens = list(ref.tokens)
        if tokens[0].casefold() == "%include":
            index = 1
        else:
            redirect = tokens.index("<")
            index = redirect + 1
            if tokens[0].casefold() == "%block":
                while tokens[index].casefold() == "%dump":
                    index += 1
            else:
                labels = [key for key in tokens[:redirect] if normalize_key(key) not in disabled]
                if not labels:
                    edit(ref.source, ref.line, ref.line, None)
                    continue
                tokens = labels + tokens[redirect:]
                index = len(labels) + 1
        target = str(paths.get(ref.target, tokens[index]))
        if tokens != list(ref.tokens) or target != tokens[index]:
            tokens[index] = quote_path(target)
            edit(ref.source, ref.line, ref.line, " ".join(tokens))

    seen_positions = set()
    seen_keys = set()
    commented = {}
    changed = []
    for entry in document.entries:
        position = entry.source, entry.line
        if position in seen_positions:
            continue
        seen_positions.add(position)
        key = entry.normalized_key
        end = entry.end_line or entry.line
        if key in disabled or (key in desired and key in seen_keys):
            edit(entry.source, entry.line, end, None)
            commented.setdefault(key, entry.key)
        elif key in desired:
            name, value = desired[key]
            seen_keys.add(key)
            if entry.value != value:
                edit(entry.source, entry.line, end, format_entry(name, value))
                changed.append(name)

    texts = {}
    added = {key: value for normalized, (key, value) in desired.items() if normalized not in seen_keys}
    if added or io_keys:
        edits.setdefault(document.path, {})
    for source, replacements in edits.items():
        lines = source.read_text(encoding="utf-8").splitlines(keepends=True)
        operations = [(start, end, replacement) for start, (end, replacement) in replacements.items()]
        if group_added and added and source == document.path:
            for after, rows in grouped_insertions(document, lines, added).items():
                if after and not lines[after - 1].endswith("\n"):
                    lines[after - 1] += "\n"
                operations.append((after + 1, after, "\n".join(rows)))
        # At the same start, replace the original entry before inserting above it.
        for start, end, replacement in sorted(operations, reverse=True):
            if replacement is None:
                lines[start - 1:end] = ["# " + line for line in lines[start - 1:end]]
            else:
                lines[start - 1:end] = [replacement + "\n"]
        texts[source] = "".join(lines)
    if added and not group_added:
        new_section = "\n".join(format_entry(key, value) for key, value in added.items())
        texts[document.path] = texts[document.path].rstrip() + "\n\n" + new_section + "\n"
    if io_keys:
        texts[document.path] = record_input_keys(texts[document.path], io_keys)
    return FDFEdits(texts, tuple(commented.values()), tuple(changed), tuple(added))


def get_fdf_dict(filename, base_dir=None):
    """Convenience counterpart to incar_diff.get_incar_dict, retaining blocks."""
    return read_fdf(filename, base_dir=base_dir).as_dict()


def read_kpoint_grid(filename):
    """Read a diagonal Monkhorst-Pack block as (mesh, shift) triples."""
    document = read_fdf(filename)
    block = document.as_dict().get(normalize_key("kgrid_Monkhorst_Pack"))
    if not isinstance(block, tuple) or len(block) != 3:
        raise FDFError(f"{filename}: expected a three-row kgrid_Monkhorst_Pack block")
    mesh, shift = [], []
    for row in block:
        fields = row.split()
        if len(fields) < 4:
            raise FDFError(f"{filename}: invalid Monkhorst-Pack row: {row}")
        values = [float(field.replace("D", "E").replace("d", "e")) for field in fields[:4]]
        if any(values[i] != 0 for i in range(3) if i != len(mesh)):
            raise FDFError(f"{filename}: only diagonal Monkhorst-Pack grids are supported")
        mesh.append(int(values[len(mesh)]))
        shift.append(values[3])
    return tuple(mesh), tuple(shift)


@dataclass(frozen=True)
class FDFDifference:
    key: str
    status: str
    left: Union[FDFEntry, None]
    right: Union[FDFEntry, None]


def compare_fdf_inputs(documents):
    """Yield the keyword, comparison status and per-input entries in catalog order.

    Labels use FDF normalization. Block indentation and separators between
    tokens are ignored. Scalar strings, number spellings and units are compared
    as text; missing values are distinct from bare flags and empty blocks.
    """
    inputs = [{entry.normalized_key: entry for entry in document.effective_entries()}
              for document in documents]

    def value(entry):
        if entry is None:
            return None
        if entry.is_block:
            return ('block', tuple(tuple(_lex(row)[0]) for row in entry.value))
        return ('scalar', entry.value)

    for key in sorted(set().union(*inputs), key=keyword_sort_key):
        entries = tuple(data.get(key) for data in inputs)
        status = '=' if len(set(map(value, entries))) == 1 else 'diff'
        if len(entries) == 2 and None in entries:
            status = 'R' if entries[0] is None else 'L'
        yield next(entry.key for entry in entries if entry is not None), status, entries


def compare_fdf(left, right):
    """Compare two FDFDocuments; status is =, diff, L or R."""
    return tuple(FDFDifference(key, status, *entries)
                 for key, status, entries in compare_fdf_inputs((left, right)))

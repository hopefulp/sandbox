#!/usr/bin/env python3
"""Browse pysiesta recursively by functionality, directory, or script name.

Only the standard library is required. Files are inspected, never imported or
executed. Add curated descriptions/examples to CATALOG; new files still appear
through the filename/extension rules or under 'other'. Paths in examples are
relative to pysiesta, with calculation inputs relative to the working directory.
"""

import argparse
import ast
from collections import defaultdict
from dataclasses import dataclass
import os
from pathlib import Path
import shutil
import sys
import textwrap


CATEGORIES = {
    'structure': 'Build, view, and recover atomic structures',
    'conversion': 'Convert geometry file formats',
    'input': 'Inspect FDF keywords and prepare input templates',
    'analysis': 'Energies, gaps, metadata, potentials, and charge densities',
    'neb': 'Nudged elastic band calculations and examples',
    'job': 'Prepare calculations and submit jobs',
    'dftalpha': 'DFT-alpha executables and helpers',
    'pseudopotential': 'Pseudopotentials and generator inputs',
    'library': 'Reusable Python modules and data definitions',
    'documentation': 'Help and documentation',
    'other': 'Files without a known functional classification',
}
ALIASES = {
    'build': 'structure', 'struct': 'structure',
    'fconv': 'conversion', 'file_conv': 'conversion', 'convert': 'conversion',
    'fdf': 'input', 'work': 'job', 'run': 'job', 'make': 'job',
    'pseudo': 'pseudopotential', 'io': 'library', 'help': 'documentation',
}
IGNORED_DIRS = {'.git', '.hg', '.svn', '__pycache__', '.pytest_cache', '.mypy_cache'}

# Relative path -> (categories, explanation, usage examples/instructions).
# Exact paths distinguish scripts with the same basename in different folders.
CATALOG = {
    'build_struct.py': (
        ('structure',), 'Generate diatomic dissociation geometries as FDF files.',
        ('python build_struct.py -a H H -rmme 0.5 10 0.74 -np 15 -npl 3 -p H2 -o geometries',
         '-rmme sets the minimum, maximum and equilibrium distances in Angstrom.',
         '-np and -npl control sampling above and below equilibrium. -vl sets the vacuum length.',
         'This example writes geometries/H2_00.74.fdf and the other sampled structures.')),
    'aseview.py': (
        ('structure',), 'Read an FDF structure, write structure.cif, and open the ASE viewer.',
        ('python aseview.py STRUCT.fdf',)),
    'structout2fdf.py': (
        ('structure', 'conversion'), 'Convert a SIESTA .STRUCT_OUT geometry into FDF for a subsequent calculation.',
        ('python structout2fdf.py Label.STRUCT_OUT -o STRUCT.fdf',
         'Default output: struct_out.fdf. Requires oorinano.')),
    'fdf2poscar.py': (
        ('conversion', 'structure'), 'Convert FDF to VASP POSCAR format using oorinano.',
        ('python fdf2poscar.py STRUCT.fdf',
         'python fdf2poscar.py molecule.fdf -c 15.0',
         'Writes STRUCT.poscar or molecule.poscar. -c supplies the cell size if missing.')),
    'fdf2xyz.py': (
        ('conversion', 'structure'), 'Convert FDF to XYZ using oorinano.',
        ('python fdf2xyz.py STRUCT.fdf', 'Writes STRUCT.xyz in the working directory.')),
    'poscar2fdf.py': (
        ('conversion', 'structure'), 'Convert a VASP structure to STRUCT.fdf using oorinano.',
        ('python poscar2fdf.py POSCAR',)),
    'convertff.py': (
        ('conversion',), 'Convert FDF to XYZ with oorinano or use ASE for other format pairs.',
        ('python convertff.py STRUCT.fdf -of xyz',
         'python convertff.py sample.xyz -of cif')),
    'fdf2xsf_ase.py': (
        ('conversion', 'structure'), 'Experimental FDF-to-XSF example using ASE; input/output names are hard-coded.',
        ('Prepare h2o.fdf in the working directory, then: python fdf2xsf_ase.py',
         'Writes h2o.xsf with 3 Angstrom vacuum. Source marks this example as unverified; no CLI arguments.')),
    'fdf_show.py': (
        ('input',), 'Display grouped FDF keywords/values, including referenced files and parameter logs.',
        ('python fdf_show.py RUN.fdf --source',
         'python fdf_show.py calculation_dir -k MeshCutoff',
         'python fdf_show.py --catalog')),
    'fdf_diff.py': (
        ('input', 'analysis'), 'Compare two FDF inputs or calculation directories in keyword-group order.',
        ('python fdf_diff.py calc_A calc_B -d',
         'python fdf_diff.py ini/fdf/RUN.fdf example/origin/input/RUN.fdf -d -k SystemLabel --source',
         '-d: differences only; --json: structured comparison.')),
    'diff_fdf.py': (
        ('input', 'analysis'), 'Alternate command name for fdf_diff.py; accepts the same arguments.',
        ('python diff_fdf.py calc_A calc_B -d',)),
    'siesta_getmeta.py': (
        ('analysis',), 'Extract molecular metadata; write metadata.json and molecule_names.tsv.',
        ('python siesta_getmeta.py calculation_dir -o metadata',
         'python siesta_getmeta.py dataset_dir -g -nt 10 -o metadata',
         '-g: recursive group mode; -s all: full stdout report; -u: options and examples.')),
    'sout_ene_tree.py': (
        ('analysis',), 'Collect SIESTA energy components across a directory tree, write CSV, and plot selected rows.',
        ('python sout_ene_tree.py cal -wd 1.dft -so stdout.txt -sr Total -o energies.csv',)),
    'temp.py': (
        ('analysis',), 'Earlier energy-collection and plotting script; see sout_ene_tree.py for the fuller interface.',
        ('python temp.py cal -wd 1.dft -so stdout.txt -o energies.csv',)),
    'siestagap.py': (
        ('analysis', 'dftalpha'), 'Read .EIG or .bands and report Fermi, HOMO, LUMO, and gap energies.',
        ('python siestagap.py Label.EIG', 'python siestagap.py Label.bands')),
    'pav2vh.py': (
        ('analysis',), 'Plane-average a SIESTA potential grid and write PAV.txt (position in Angstrom, potential in eV).',
        ('python pav2vh.py Label.VH',)),
    'pav2drho.py': (
        ('analysis',), 'Plane-average the difference of two compatible density grids and write PAV.txt.',
        ('python pav2drho.py system.RHO reference.RHO',)),
    'siesta_neb.py': (
        ('neb',), 'ASE/SIESTA NEB driver draft for endpoint optimization and a climbing-image path.',
        ('Intended CLI: python siesta_neb.py --struct_ini ini.xyz --struct_fin fin.xyz -n 7',
         'Currently not runnable: run_neb/main are unexpectedly indented and arga.nimages is a typo.')),
    'dev/neb_yeo.py': (
        ('neb',), 'Development ASE/SIESTA NEB example with hard-coded calculator settings and seven images.',
        ('Adapt the calculator/species settings and provide ini.xyz and fin.xyz, then: python dev/neb_yeo.py',
         'Runs endpoint and NEB optimizations; no CLI options.')),
    'py4siesta.py': (
        ('job', 'structure', 'analysis'), 'Interactive NanoCore workflow for k-point sampling, lattice optimization, EOS fitting, and Slurm submission.',
        ('Prepare origin/input/STRUCT.fdf under the working directory, then run python py4siesta.py.',
         'Menu: 1/2 k-points; 3/4 bulk/slab optimization; 5 fitting; 6/7 submit jobs; 0 quit.')),
    'example/py4siesta.py': (
        ('job', 'structure', 'analysis'), 'oorinano variant of the interactive k-point, lattice-optimization, EOS, and Slurm workflow.',
        ('In the example/ directory, run python py4siesta.py with origin/input/STRUCT.fdf in place.',
         'Menu options 1–5 prepare or fit calculations. Options 6 and 7 submit jobs.')),
    'example/origin/slm_siesta_run_b4': (
        ('job',), 'Slurm submission template that stages input files, runs SIESTA with MPI, and collects output.',
        ('Adapt RUNBIN, Slurm resources, INP_DIR, and OUT_DIR to your installation.',
         'From the prepared calculation directory: sbatch slm_siesta_run_b4')),
    'siesta_half': (
        ('dftalpha', 'job'), 'Bundled SIESTA executable for DFT-alpha work (RG Lee).',
        ('./siesta_half < RUN.fdf > stdout.txt',
         'Requires the compatible runtime libraries and prepared input/pseudopotentials.')),
    'siesta_qtc': (
        ('job',), 'Bundled SIESTA executable named siesta_qtc; build-specific features are not documented here.',
        ('./siesta_qtc < RUN.fdf > stdout.txt',
         'Requires the compatible runtime libraries and prepared input/pseudopotentials.')),
    'libfdf.py': (
        ('library', 'input'), 'Shared FDF reader, keyword groups, include handling, and comparison helpers.',
        ('Python API: from libfdf import read_fdf, compare_fdf, FDF_KEY_GROUPS',
         "entries = read_fdf('RUN.fdf')")),
    'libsiesta.py': (
        ('library', 'job', 'dftalpha'), 'Contract a DFT-alpha calculation path into a short job name.',
        ('Python API: from libsiesta import fname_alpha_contract',
         "fname_alpha_contract('H2p_00.70/3.alpha/rc4.80')  # d0070rc480")),
    'siestaio.py': (
        ('library', 'analysis'), 'Read/write SIESTA grids and density matrices; read WFSX, HSX, DIM, PLD, and ion data.',
        ('Python API: import siestaio', "cell, mesh, rho = siestaio.readGrid('Label.RHO')")),
    'grid.py': (
        ('library', 'analysis'), 'Grid container for cell, mesh, volume, and spatial grid operations.',
        ('Python API: from grid import Grid', 'density = Grid(cell, mesh, rho)')),
    'fortranfile.py': (
        ('library',), 'Read/write Fortran unformatted records; used by siestaio.py.',
        ('Python API: from fortranfile import FortranFile',
         "with FortranFile('Label.RHO') as stream: cell = stream.readReals('d')")),
    'meta_key.py': (
        ('library', 'analysis'), 'Metadata fields and table labels used by siesta_getmeta.py.',
        ('Edit META_KEYS to add, remove, or reorder report fields.',
         'Python API: from meta_key import META_KEYS')),
    'info_siesta.py': (
        ('documentation',), 'Recursively list this toolkit by functionality and show descriptions and usage.',
        ('python info_siesta.py', 'python info_siesta.py structure',
         'python info_siesta.py analysis/siestagap', 'python info_siesta.py -w job',
         'python info_siesta.py -w input -j fdf_diff', 'python info_siesta.py ini/fdf')),
}


@dataclass
class Entry:
    path: str
    kind: str
    categories: tuple
    description: str
    usage: tuple

    @property
    def label(self):
        return self.path + ('/' if self.kind == 'directory' else '')


def category_name(name):
    name = name.lower()
    return ALIASES.get(name, name)


def describe_file(path, relative):
    """Describe known files exactly; infer data types/new scripts conservatively."""
    if relative in CATALOG:
        return CATALOG[relative]
    suffix = path.suffix.lower()
    if suffix in {'.psf', '.psml', '.vps'}:
        return (('pseudopotential',), '{} pseudopotential data for {}.'.format(suffix[1:].upper(), path.stem),
                ('Use with the corresponding ChemicalSpeciesLabel in a SIESTA calculation.',))
    if suffix == '.inp' and path.parent.name == 'inp':
        return (('pseudopotential',), 'Atomic pseudopotential-generator input for {}.'.format(path.stem),
                ('Use as input to the appropriate atomic pseudopotential generator; this is not a RUN.fdf file.',))
    if suffix == '.fdf':
        if path.name.upper().startswith('STRUCT'):
            return (('structure', 'input'), 'FDF structure template: species, cell, and atomic coordinates.',
                    ('Include the adapted file in RUN.fdf: %include {}'.format(path.name),))
        purpose = {
            'BASIS': 'Set the PAO basis size, type, energy shift and split norm.',
            'KPT': 'Define the Monkhorst-Pack k-point grid.',
            'KPT.gamma': 'Sample only the Gamma point using a 1 x 1 x 1 grid.',
            'RUN': 'Main SIESTA input with structure, k-point and basis includes.',
            'RUN_uc': 'Solid-state LDA run template with structure, k-point and basis includes.',
        }.get(path.stem, 'SIESTA FDF input template.')
        usage = 'python fdf_show.py {} --source'.format(relative)
        if path.stem.startswith('RUN'):
            return (('input',), purpose, (usage, 'Prepare the included files and pseudopotentials, then run',
                                          'siesta < {} > stdout.txt'.format(path.name)))
        return (('input',), purpose, (usage, 'Reference from RUN.fdf using %include {}'.format(path.name)))
    if suffix in {'.xyz', '.xsf', '.cif', '.traj', '.poscar'} or path.name.upper() in {'POSCAR', 'CONTCAR'}:
        return (('structure',), 'Atomic structure data in {} format.'.format(suffix[1:] or path.name),
                ('Open with a structure viewer that supports this format, or use it as geometry input.',))
    if suffix in {'.md', '.rst'} or path.name.lower().startswith('readme'):
        return (('documentation',), 'Documentation.', ('Read {}.'.format(relative),))

    # Filename hints classify new scripts without loading their dependencies.
    stem = path.stem.lower()
    categories = ('other',)
    for words, category in (
        (('neb',), 'neb'), (('struct', 'poscar', 'geometry'), 'structure'),
        (('convert', '2fdf', 'fdf2'), 'conversion'),
        (('anal', 'energy', 'ene_', 'gap', 'dos', 'band', 'charge', 'rho', 'meta'), 'analysis'),
        (('fdf',), 'input'), (('job', 'slm_', 'slurm', 'submit', 'qsub', 'run_'), 'job'),
        (('lib',), 'library'),
    ):
        if any(word in stem for word in words):
            categories = (category,)
            break
    description = 'No curated description; inspect this file.'
    if categories != ('other',):
        description = '{}-related file (inferred from filename).'.format(categories[0])
    usage = ('No usage documented; inspect {}.'.format(relative),)
    if suffix == '.py' and path.is_file():
        try:
            # Bound reads so accidentally huge files do not slow the catalog.
            with path.open(encoding='utf-8') as stream:
                source = stream.read(262145)
            if len(source) <= 262144:
                tree = ast.parse(source)
                doc = ast.get_docstring(tree)
                if doc:
                    description = doc.split('\n\n', 1)[0].replace('\n', ' ')
                if any(isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute)
                       and node.func.attr == 'ArgumentParser' for node in ast.walk(tree)):
                    usage = ('Declared argparse CLI; inspect options: python {} -h'.format(relative),)
        except (OSError, UnicodeError, SyntaxError) as error:
            usage += ('Source could not be inspected: {}'.format(error),)
    return categories, description, usage


def scan(root, include_all=False):
    """Walk the toolkit, retain relative paths, and aggregate directory functions.

    Symlinks are listed without following them or reading their targets. Cache
    and VCS directories/bytecode are omitted unless include_all is requested.
    """
    entries = []

    def walk_error(error):
        raise error

    for folder, dirs, files in os.walk(root, followlinks=False, onerror=walk_error):
        dirs[:] = [d for d in dirs if include_all or d not in IGNORED_DIRS]
        for name in dirs + files:
            path = Path(folder) / name
            relative = path.relative_to(root).as_posix()
            if not include_all and name not in dirs and path.suffix.lower() in {'.pyc', '.pyo'}:
                continue
            if path.is_symlink():
                entries.append(Entry(relative, 'symlink', ('other',),
                                     'Symbolic link to {} (not followed).'.format(os.readlink(path)),
                                     ('Inspect the link target separately.',)))
            elif name in dirs:
                entries.append(Entry(relative, 'directory', (), '', ()))
            else:
                categories, description, usage = describe_file(path, relative)
                entries.append(Entry(relative, 'file', categories, description, usage))

    # os.walk visits parents first. In reverse, each child's roles are known.
    roles = defaultdict(set)
    for entry in reversed(entries):
        if entry.kind == 'directory':
            entry.categories = tuple(c for c in CATEGORIES if c in roles[entry.path]) or ('other',)
        roles[entry.path.rpartition('/')[0]].update(entry.categories)
    return sorted(entries, key=lambda e: e.path)


def select(entries, query, prefer_file=False):
    """Resolve paths first. Within a category, RUN and STRUCT name files."""
    query = query.strip().rstrip('/')
    if query.startswith('./'):
        query = query[2:]
    if query == '.':
        return entries
    exact = [e for e in entries if e.path == query or e.path.startswith(query + '/')]
    if exact:
        return exact
    if '/' in query:
        # A relative path like dev/neb_yeo may omit the extension.
        matches = [e for e in entries if e.kind != 'directory'
                   and query.lower() in {e.path.lower(), str(Path(e.path).with_suffix('')).lower()}]
        if matches:
            return matches
        head, tail = query.split('/', 1)
        category = category_name(head)
        if category in CATEGORIES:
            return select([e for e in entries if category in e.categories], tail, prefer_file=True)
        return []
    matches = [e for e in entries if e.kind != 'directory'
               and query.lower() in {Path(e.path).name.lower(), Path(e.path).stem.lower()}]
    if matches and (prefer_file or query.isupper()):
        return matches
    category = category_name(query)
    if category in CATEGORIES:
        return [e for e in entries if e.kind != 'directory' and category in e.categories]
    return matches


def show_entry(entry):
    print('\n{} [{}]'.format(entry.label, ', '.join(entry.categories)))
    if entry.kind == 'directory':
        return
    print('  ' + entry.description)
    print('  Usage:')
    for line in entry.usage:
        print('    ' + line)


def overview(entries):
    """Show the paths compactly, reserving descriptions for detail queries."""
    width = max(50, min(100, shutil.get_terminal_size().columns))
    directories = [e for e in entries if e.kind == 'directory']
    if directories:
        print('\nDirectories')
        for entry in directories:
            print('  {}  [{}]'.format(entry.label, ', '.join(entry.categories)))
    for category, title in CATEGORIES.items():
        names = [e.path for e in entries if e.kind != 'directory' and category in e.categories]
        if names:
            print('\n{} ({}) — {}'.format(category, len(names), title))
            print(textwrap.fill('  '.join(names), width, initial_indent='  ', subsequent_indent='  ',
                                break_long_words=False, break_on_hyphens=False))
    print('\n{} files/links, {} directories. Files can belong to multiple categories.'.format(
        len(entries) - len(directories), len(directories)))
    print('Details: info_siesta.py CATEGORY[/FILE] | -w CATEGORY -j FILE | DIRECTORY')


def main(argv=None):
    parser = argparse.ArgumentParser(
        description=__doc__.split('\n\n')[0],
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog='''Examples:
  info_siesta.py                         # recursive overview by functionality
  info_siesta.py structure               # explanations and usage for a category
  info_siesta.py analysis/siestagap       # category/file (extension optional)
  info_siesta.py work/job                # job preparation and submission
  info_siesta.py neb/dev/neb_yeo         # nested script without .py
  info_siesta.py -w input -j fdf_diff     # work/category plus job/file
  info_siesta.py -j neb                  # category via the info_vasp-style option
  info_siesta.py example/py4siesta.py     # exact relative path
  info_siesta.py ini/fdf                 # directory and descendants

Aliases: build=structure, fconv/file_conv=conversion, work/run/make=job.
Examples use paths relative to pysiesta; prepend its path when working elsewhere.
Scientific scripts are never imported or executed by this catalog.''')
    parser.add_argument('query', nargs='*', help='category, file/stem, directory, or category/file; multiple selectors narrow results')
    parser.add_argument('-w', '--work', '-cn', '--cname', help='functional category (or directory/file)')
    parser.add_argument('-j', '--job', help='file/stem or category; combines with -w to narrow results')
    parser.add_argument('-f', '--file', help='relative filename or script stem to explain')
    parser.add_argument('-c', '--classify', '--no-classify', dest='classify', action='store_false',
                        help='list paths without grouping (legacy -c behavior)')
    parser.add_argument('-a', '--all', action='store_true', help='also include cache/VCS directories and bytecode')
    parser.add_argument('-u', '--usage', action='help', help='show this help and exit')
    args = parser.parse_args(argv)
    root = Path(__file__).resolve().parent
    try:
        entries = scan(root, args.all)
    except OSError as error:
        print('info_siesta.py: {}'.format(error), file=sys.stderr)
        return 1
    queries = [q for q in (args.work, args.job, args.file) if q] + args.query
    selected = entries
    for index, query in enumerate(queries):
        selected = select(selected, query, prefer_file=index > 0 or query == args.file)
        if not selected:
            parser.error('no matches for {!r} with the given selectors. Categories: {}'.format(
                query, ', '.join(CATEGORIES)))

    print('SIESTA toolkit: {}'.format(root))
    if not args.classify:
        for entry in selected:
            print(entry.label)
    elif queries:
        for entry in selected:
            show_entry(entry)
    else:
        overview(entries)
        if not args.all:
            print('Cache/VCS directories and bytecode omitted; use --all to include them.')
    return 0


if __name__ == '__main__':
    sys.exit(main())

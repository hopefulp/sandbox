#!/home/joonho/anaconda3/bin/python
"""List SIESTA tools by file type and task. Use -j GROUP for details."""

import argparse
from collections import defaultdict
import os
from pathlib import Path

from libsiesta import DOS_BROADENING, DOS_ENERGY_POINTS, DOS_ENERGY_RANGE, DOS_KPOINTS


MAKE_INI_DETAIL = """Create a SIESTA job directory with RUN.fdf, STRUCT.fdf and PSF files.
STRUCT.fdf includes NumberOfAtoms, NumberOfSpecies,
ChemicalSpeciesLabel, lattice settings when needed, and AtomicCoordinatesAndAtomicSpecies.
If the directory exists, the command asks before overwriting its input files.
option::
  -s structure.fdf : Must contain ChemicalSpeciesLabel and AtomicCoordinatesAndAtomicSpecies.
                     Atom and species counts come from this structure.
  -sn NAME         : SystemName (quote names with spaces).
  -sl LABEL        : SystemLabel.
  -d dirname       : Job directory. Each of -sn, -sl and -d defaults to the
                     structure filename without its final extension, preserving case.
  -j type          : sp (default), opt (fixed cell), copt (relax atoms and cell), md, or fc.
  -wo mode         : minimal, standard (default), or full.
  -pp DIR          : Use X.psf from an external directory (relative or absolute); otherwise search ini/psf/DIR.
                     Default: ini/psf/.
  -xc, -ex XC      : pbe or pb sets GGA/PBE. Within ini/psf, copy X.psf.pbe as X.psf.
  -k N             : Grid count along periodic directions (default 5); 0D uses Gamma.
  --k_shift        : Shift by 0.5 along periodic directions only.
  -sys TYPE        : mol, metal-wire, nonmetal-wire, metal-slab, nonmetal-slab, or crystal.
                     Omit to detect from the structure; specify TYPE to skip system classification.
  -sys metal-slab   : Set SCF.Mixer.History to 6 and SCF.Mixer.Weight to 0.05. -io takes precedence.
  -io KEY VALUE    : Set a registered FDF key, e.g. Mixer.Variant for SCF.Mixer.Variant.
  -k KPT.fdf       : Copy and include a supplied k-point file.
example::
  sie_make_ini.py -s h2o.fdf -pp codex
  sie_make_ini.py -s h2o.fdf -d H2OPBE -xc pbe -k KPT.gamma.fdf
  sie_make_ini.py -s Si.fdf -d Si_copt -j copt
  sie_make_ini.py -s SiNW.fdf -k 8 --k_shift
  sie_make_ini.py -s h2o.fdf -j fc -d H2Ofreq -pp codex"""


MAKE_CONT_DETAIL = f"""Read an old directory and make a new directory.
option::
  OLD_DIR                       : Source directory containing RUN.fdf.
  NEW_DIR                       : Optional destination. Default: append the job type to OLD_DIR.
  -j, --job TYPE                : ini, struct, opt, cont, sp, dos, band, or spin.
                                  Default: struct with -s, otherwise ini.
  -s, --structure FDF           : Replacement structure for the new job. Selects struct when -j is omitted.
  -p, --psf FILE|DIR            : Supply missing species PSFs only; repeat for multiple sources.
  -sn NAME, -sl LABEL           : Write SystemName and SystemLabel at the top of STRUCT.fdf with -j struct.
                                  Each omitted value comes from -s FDF, or its filename stem if missing.
  -snl                          : Use the structure filename stem for both fields.
  -k, --kpoints N|DIR|FILE      : DOS grid count, or with -j opt copy KPT.fdf from DIR/FILE.
  -er, --energy-range EMIN EMAX : DOS range relative to EF in eV (default: {DOS_ENERGY_RANGE[0]:g} {DOS_ENERGY_RANGE[1]:g}).
  -b, --broadening EV           : DOS Gaussian width in eV (default: {DOS_BROADENING:g}).
  -ne, --ngrid-energy N         : Number of DOS energy points (default: {DOS_ENERGY_POINTS}).
  -sys TYPE                     : Select the same presets as sie_make_ini.py. Omit to inherit the source settings.
  -io KEY VALUE                 : Set a registered FDF key; list keys with fdf_show.py --catalog.
  -cl, --copy_label 1|2|3       : Copy DM, DM+XV, or DM+XV+CG. OPT to SP defaults to 2; OPT to OPT to 3.
  --mag ATOM MOMENT ...         : Set DM.InitSpin in RUN.fdf for any spin-polarized destination; disable DM restart.
  -bp, --band-file FDF          : Use BandLines or BandPoints from this file.
--jobs::
  ini   : Copy the source job inputs.
  struct: Replace STRUCT.fdf and reuse the source calculation settings.
  opt   : Prepare a fixed-cell CG geometry optimization. Use the final STRUCT_OUT if the source was optimized.
  cont  : Resume optimization from SystemLabel.STRUCT_OUT and SystemLabel.DM, including interrupted jobs.
  sp    : Prepare a single-point job on the final STRUCT_OUT geometry (SLopt → SLsp).
  dos  : Read SLsp/ and make SLdos/. Add ProjectedDensityOfStates to RUN.fdf
         for the energy range, width and points. Add a PDOS k-grid to KPT.fdf.
         Keep the original SCF k-grid and use the saved DM if available.
  band : Read SLsp/ and make SLband/. Add BAND.fdf with a band path from the
         source, ASE, or -bp. Keep the original SCF k-grid and reuse the saved DM.
  spin : For a non-spin source, prepare spin-polarized optimization with atomic density.
         Use the final STRUCT_OUT if the source was optimized.
         For an already polarized source, set WriteMullikenPop and reuse SystemLabel.DM if available.
Usage::
  sie_make_cont.py SLsp SLopt -j opt
  sie_make_cont.py old_molecule new_molecule -j struct -s new.fdf -p O.psf
  sie_make_cont.py SLsp SLdos -j dos -k 20 -er -8 6 -b 0.1 -ne 1000
  sie_make_cont.py SLsp SLspin -j spin --mag 1 1 2 1 3 1
  sie_make_cont.py SLsp SLband -j band -bp path.fdf"""


# Add a group or a relative path here. The scan lists only files present on disk.
GROUPS = {
    'make': {
        'sie_make_ini.py': MAKE_INI_DETAIL,
        'sie_make_cont.py': MAKE_CONT_DETAIL,
        'fdf_struct_add.py': 'Combine a slab and a second FDF structure using the slab cell.\n'
                             'fdf_struct_add.py slab.fdf molecule.fdf -d 2.88 -o combined.fdf',
        'build_struct.py': 'Generate diatomic FDF geometries at several bond lengths.\n'
                           'build_struct.py -a H H -rmme 0.5 10 0.74 -p H2 -o geometries',
        'libsiesta.py': 'Create FDF inputs, select PSFs, convert structures and analyze SIESTA jobs.\n'
                        'from libsiesta import create_job, write_fdf, analyze_vacuum, make_kp_fdf',
        'ini': 'Starting files for SIESTA calculations and ATOM.',
    },
    'fdf': {
        'fdf_show.py': 'Display FDF keywords by group.\n'
                       'fdf_show.py H2Oopt -g MD\nfdf_show.py --catalog',
        'fdf_diff.py': 'Compare two or more files or job directories. Use -d for differences only.\n'
                       'fdf_diff.py H2O H2Oopt -d',
        'sie_check.py': 'Summarize structure, vacuum, k-grid and calculation settings.\n'
                              'sie_check.py Si H2Ofreq -c input --vacuum 4',
        'libfdf.py': 'Read FDF files, resolve includes and compare inputs.\n'
                     'from libfdf import read_fdf, input_path, compare_fdf',
        'ini/fdf': 'FDF templates for structure, basis and k-points.',
    },
    'atom': {
        'periodic_table.py': 'Element symbol -> [atomic number, metal/nonmetal/metalloid].',
        'libatom.py': 'Read the XC code in the PSF header and look up its functional.\n'
                      'from libatom import PSF_XC, psf_xc_code',
        'ini/inp': 'ATOM pseudopotential generator inputs.',
        'ini/psf': 'Pseudopotential files for SIESTA.',
    },
    'run': {
        'siesta_half': 'Bundled SIESTA executable.\n$SB/pysiesta/siesta_half < RUN.fdf > stdout.txt',
        'siesta_qtc': 'Bundled SIESTA executable.\n$SB/pysiesta/siesta_qtc < RUN.fdf > stdout.txt',
        'py4siesta.py': 'Interactive NanoCore workflow for k-points, lattice scans, EOS and Slurm.',
        'example/origin/slm_siesta_run_b4': 'Example Slurm submission script. Check paths before submission.',
    },
    'convert': {
        'structout2fdf.py': 'Recover relaxed coordinates from a job directory or STRUCT_OUT file.\nstructout2fdf.py H2Oopt -o h2o_relaxed.fdf',
        'poscar2fdf.py': 'Convert POSCAR to STRUCT.fdf or name the output after the input.\nposcar2fdf.py aaa.poscar -o inf',
        'fdf2poscar.py': 'Convert FDF to POSCAR.\nfdf2poscar.py STRUCT.fdf -c 15',
        'fdf2xyz.py': 'Convert FDF to XYZ.\nfdf2xyz.py STRUCT.fdf',
        'convertff.py': 'Convert ANI trajectories to cell-aware extxyz. The cell defaults to sibling STRUCT.fdf or STRUCT_OUT; -l selects another cell source. -o inf names output from input.\n'
                       'convertff.py rsau.ANI -of exyz -o inf\n'
                       'convertff.py rsau.ANI -of exyz -l STRUCT.fdf -o inf',
        'fdf2xsf_ase.py': 'ASE example with fixed paths h2o.fdf and h2o.xsf.',
    },
    'ase': {
        'aseview.py': 'Write structure.cif and open the ASE viewer.\naseview.py STRUCT.fdf',
    },
    'analysis': {
        'libstructure.py': 'Classify an ASE Atoms object by periodicity, orientation and element family.\n'
                           'from libstructure import analyze_system',
        'libmath.py': 'Parse numeric values, compute periodic gaps and translation ranks.',
        'sie_check.py': 'Inspect XC, spin, MD, optimization steps and total energy.\n'
                        'sie_check.py H2Oopt -c all\nsie_check.py H2Oopt.out -c opt tE\n'
                        'sie_check.py dir1 dir2 dir3 -c spin  # input FDF (default)\n'
                        'sie_check.py dir1 dir2 dir3 -c spin --log  # actual run results',
        'siesta_getmeta.py': 'Extract molecular metadata from a job or dataset.\n'
                             'siesta_getmeta.py H2Oopt --stdout H2Oopt.out -o metadata',
        'sout_ene_tree.py': 'Collect and plot energy components from multiple jobs.\n'
                            'sout_ene_tree.py cal -wd 1.dft -so stdout.txt -sr Total -o energies.csv',
        'meta_key.py': 'Metadata fields and labels used by siesta_getmeta.py.',
        'temp.py': 'Earlier version of the energy collection script.',
    },
    'dosband': {
        'plot_bands.py': 'Plot a SIESTA band path directly from .bands.\n'
                         'gnubands alternative: gnubands -F -G SL.bands > bands.dat '
                         '2> bands.gplot && gnuplot -persist bands.gplot\n'
                         'plot_bands.py SL.bands -r vbm -y -3 3',
        'plot_dos.py': 'Plot total DOS from .DOS or Eig2DOS output.\nplot_dos.py SL.DOS -x -3 3',
        'siestagap.py': 'Read Fermi and gap energies from EIG or bands files.\nsiestagap.py si.EIG',
    },
    'charge': {
        'pav2drho.py': 'Plane-average a density difference into PAV.txt.\npav2drho.py system.RHO reference.RHO',
        'pav2vh.py': 'Plane-average a potential grid into PAV.txt.\npav2vh.py system.VH',
        'grid.py': 'Grid class for unit cells, meshes and volumetric data.',
    },
    'io': {
        'siestaio.py': 'Grid, DM, WFSX, HSX, DIM, PLD and ion file I/O.\n'
                       'from siestaio import readGrid, readDM, readWFSX',
        'fortranfile.py': 'Read and write unformatted Fortran records.',
    },
    'neb': {
        'siesta_neb.py': 'Draft ASE/SIESTA NEB driver with known indentation errors.',
        'dev': 'Development scripts.',
        'dev/neb_yeo.py': 'NEB example using ini.xyz and fin.xyz with fixed settings.',
    },
    'example': {
        'example': 'Sample SIESTA workflow.',
        'example/py4siesta.py': 'Interactive oorinano variant of py4siesta.py.',
        'example/origin': 'Template calculation directory.',
        'example/origin/input': 'Example geometry, FDF and PSF inputs.',
    },
    'info': {
        'info_siesta.py': 'List tools and expand a group or file.\ninfo_siesta.py -j fdf',
    },
}

SECTIONS = ('Directory', 'Executable', 'Module', 'Not classified')
ALIASES = {'input': 'fdf', 'conversion': 'convert', 'job': 'run', 'pseudo': 'atom',
           'pseudopotential': 'atom', 'library': 'module', 'structure': 'make',
           'directories': 'directory', 'unclassified': 'not classified',
           'not-classified': 'not classified', 'data': 'not classified'}
DATA_GROUPS = {'.fdf': 'fdf', '.psf': 'atom', '.inp': 'atom', '.psml': 'atom'}


def section(path, name):
    if path.is_dir():
        return 'Directory'
    executable = os.access(path, os.X_OK)
    # Keep known libraries under Module even when marked executable.
    if path.suffix == '.py' and (not executable or path.name.startswith('lib') or name == 'siestaio.py'):
        return 'Module'
    if executable and path.suffix.lower() not in DATA_GROUPS:
        return 'Executable'
    return 'Not classified'


def inventory(root, recursive=False):
    index = {name: (group, detail) for group, items in GROUPS.items()
             for name, detail in items.items()}
    entries = defaultdict(list)
    for folder, dirs, files in os.walk(root):
        dirs[:] = [name for name in dirs if name != '__pycache__']
        for child in dirs + files:
            path = Path(folder) / child
            name = path.relative_to(root).as_posix()
            parent = path.parent.relative_to(root).as_posix()
            fallback = index.get(parent, (DATA_GROUPS.get(path.suffix.lower(), 'other'), ''))[0]
            group, detail = index.get(name, (fallback, ''))
            kind = section(path, name) if name in index else 'Not classified'
            entries[kind, group].append((name, detail))
        if not recursive:
            break
    return entries


def main():
    parser = argparse.ArgumentParser(description=__doc__, epilog=(
        'Examples: info_siesta.py -j fdf | info_siesta.py -j sie_check | info_siesta.py -j ini/psf'))
    parser.add_argument('-j', '--job', '-f', '--file', help='expand a section, group, file, directory or all')
    parser.add_argument('-w', '--work', '-cn', '--cname', help='limit the listing to a group')
    parser.add_argument('query', nargs='?', help='same as -j')
    parser.add_argument('-c', '--no-classify', '--classify', action='store_true', help='omit group headings')
    parser.add_argument('-a', '--all', action='store_true', help='include entries inside subdirectories')
    parser.add_argument('-u', '--usage', action='help')
    args = parser.parse_args()
    root = Path(__file__).resolve().parent
    entries = inventory(root, recursive=bool(args.all or args.job or args.query or args.work))
    groups = [g for g in (*GROUPS, 'other') if any((s, g) in entries for s in SECTIONS)]
    if args.job and args.query:
        parser.error('use -j GROUP or a positional name, not both')
    raw = args.job or args.query or ''
    query = raw.rstrip('/')
    selector = raw if raw.endswith('/') else ALIASES.get(query.lower(), query.lower())
    work = ALIASES.get(args.work.lower(), args.work.lower()) if args.work else None
    if work and work not in groups:
        parser.error('unknown group. Choose from ' + ' '.join(groups))

    print(f'List directory of {root}')
    found = False
    section_order = ('Executable', 'Directory', 'Module', 'Not classified') if selector == 'make' else SECTIONS
    make_order = {name: index for index, name in enumerate(GROUPS['make'])}
    for kind in section_order:
        header = False
        for group in groups:
            if work and work != group:
                continue
            items = entries.get((kind, group), [])
            if selector in groups and selector != group:
                continue
            if selector and selector not in ('all', group, kind.lower()):
                items = [(name, detail) for name, detail in items
                         if name == query or name == query + '.py' or Path(name).parent.as_posix() == query]
            if not items:
                continue
            if not header:
                print(f'\n{kind}::')
                header = found = True
            if not args.no_classify:
                print(f'  {group.upper():<10}::')
            if selector == 'dosband' and group == 'dosband' and kind == 'Executable':
                print('    Make job: cf. sie_make_cont.py (-j make)')
            if group == 'make':
                items = sorted(items, key=lambda item: (make_order.get(item[0], len(make_order)), item[0]))
            else:
                items = sorted(items)
            for name, detail in items:
                label = name + '/' if (root / name).is_dir() else name
                if query and detail:
                    if name == 'sie_make_ini.py':
                        label = Path(name).stem
                    print(f'    {label:<24} :: ' + detail.replace('\n', '\n        '))
                else:
                    print(f'    {label}')
    if not found:
        parser.error(f'no matching entry for {query!r}. Groups: ' + ' '.join(groups))
    print('\nClass Instances:: ' + ' '.join(groups))
    print('            -j for detail')


if __name__ == '__main__':
    main()

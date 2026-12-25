"""Select SIESTA outputs while protecting inputs and referenced input data."""
import fnmatch
import os
from pathlib import Path
import re
import shlex


OUTPUT_NAMES = {
    '0_NORMAL_EXIT', 'BASIS_ENTHALPY', 'BASIS_HARRIS_ENTHALPY', 'CLOCK',
    'FORCE_STRESS', 'MESSAGES', 'OUTVARS.yml', 'PARALLEL_DIST', 'TIMES',
}
OUTPUT_PATTERNS = (
    'INPUT_TMP.*', '*.out', '*.log', '*.ion', '*.ion.xml',
    '*.BASIS_ENTHALPY', '*.BASIS_HARRIS_ENTHALPY', '*.BONDS', '*.BONDS_FINAL',
    '*.DM', '*.DM.nc', '*.EIG', '*.FA', '*.FAC', '*.HSX', '*.KP', '*.ORB_INDX',
    '*.STRUCT_OUT', '*.STRUCT_NEXT_ITER', '*.XV', '*.alloc', '*.bib', '*.times',
    '*.MD', '*.MDE', '*.ANI', '*.bands', '*.DOS', '*.PDOS', '*.WFSX', '*.PLD',
    '*.DIM', '*.TSHS', '*.TSDE', '*.TS.KP',
) + tuple('*.' + kind + suffix
          for kind in ('RHO', 'DRHO', 'RHOXC', 'RHOINIT', 'VH', 'VT', 'VNA', 'IOCH', 'TOCH', 'BADER')
          for suffix in ('', '.nc', '.cube'))


def input_protection(root, recursive=False):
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
        protected = input_protection(folder)
    selected = []
    for item in sorted(folder.iterdir()):
        if item.name.startswith('.') or item.is_dir():
            continue
        if not (item.is_file() or item.is_symlink()):
            continue
        if item in protected or item.resolve() in protected:
            continue
        if item.name in OUTPUT_NAMES or any(fnmatch.fnmatchcase(item.name, pattern)
                                           for pattern in OUTPUT_PATTERNS):
            selected.append(item.name)
    if config.show_match:
        print('SIESTA outputs:', selected)
    return selected

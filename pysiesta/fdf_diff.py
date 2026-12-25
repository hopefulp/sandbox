#!/home/joonho/anaconda3/bin/python
"""Compare two or more FDF files or calculation directories in libfdf group order."""

import argparse
from collections import Counter
from itertools import zip_longest
from pathlib import Path
import json
import sys
import textwrap

from libfdf import (FDFError, FDF_KEY_GROUPS, compare_fdf_inputs, display_key,
                    input_path, keyword_group, normalize_key, read_fdf, read_kpoint_grid)
from libsiesta import read_atoms


def cell_lines(entry, width, source=False):
    if entry is None:
        return ['<absent>']
    if entry.is_block:
        rows = ['']
    else:
        rows = [entry.value or '<bare flag>']
    if source:
        rows.append(f'@ {entry.source}:{entry.line}')
    return [part for row in rows for part in
            (textwrap.wrap(row, width=width, break_long_words=True, break_on_hyphens=False) or [''])]


def lattice_summary(documents, labels):
    keys = ("latticeconstant", "latticeparameters", "latticevectors")
    data = [document.as_dict() for document in documents]
    raw = [tuple(values.get(key) for key in keys) for values in data]
    if len(set(raw)) == 1 and any(value is not None for value in raw[0]):
        return ["Lattice parameters: same"]

    cells = []
    for values in data:
        atoms = read_atoms(lambda key, default=None: values.get(normalize_key(key), default))
        cells.append((*atoms.cell.lengths(), *atoms.cell.angles())
                     if atoms is not None and atoms.cell.any() else None)
    lines = [f"Lattice {label} (a, b, c, alpha, beta, gamma): "
             + (", ".join(f"{value:.6f}" for value in cell) if cell is not None else "unavailable")
             for label, cell in zip(labels, cells)]
    if None in cells:
        return lines + ["Lattice parameters: unavailable for numeric comparison"]
    same = all(max(values) - min(values) <= 1e-6 for values in zip(*cells))
    return lines + [f"Lattice parameters: {'same' if same else 'different'}"]


def include_rows(documents, labels, different):
    references = []
    for document in documents:
        refs = {}
        for ref in document.references:
            if ref.tokens[0].casefold() == "%include":
                refs.setdefault(ref.tokens[1], ref)
        references.append(refs)
    lines = []
    kpt_same = None
    for name in dict.fromkeys(name for refs in references for name in refs):
        matching = [refs.get(name) for refs in references]
        present = [label for label, ref in zip(labels, matching) if ref is not None]
        if name.casefold() != "kpt.fdf":
            if len(present) < len(labels):
                lines.append(f"include {name}: {', '.join(present)} only")
            elif not different:
                lines.append(f"include {name}: same")
            continue
        try:
            grids = [read_kpoint_grid(ref.target) if ref is not None else None for ref in matching]
        except (FDFError, OSError, ValueError) as exc:
            lines.append(f"include {name}: cannot compare ({exc})")
            continue
        same = (None not in grids and len({grid[0] for grid in grids}) == 1
                and all(max(values) - min(values) <= 1e-10
                        for values in zip(*(grid[1] for grid in grids))))
        if None not in grids:
            kpt_same = same
        if not different or not same:
            for label, grid in zip(labels, grids):
                if grid is None:
                    lines.append(f"include {name} {label}: <absent>")
                else:
                    mesh, shift = grid
                    lines.append(f"include {name} {label}: grid {' × '.join(map(str, mesh))}; shift "
                                 f"({', '.join(f'{x:g}' for x in shift)})")
            lines.append(f"include {name}: {'same' if same else 'different'}")
    return lines, kpt_same


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, epilog=(
        'Directories select RUN.fdf, dirname.fdf (also case-insensitive), or a sole .fdf file. '
        'Text tables show block names and comparison status only. '
        'Values are compared as text; omitted defaults are not inferred.'))
    parser.add_argument('files', nargs='+', metavar='FILE_OR_DIR')
    parser.add_argument('-d', '--different', '--Ldiffer', action='store_true', help='show only differences')
    parser.add_argument('-k', '--keys', '--kws', nargs='+', help='keyword substrings, ignoring case and ._-')
    parser.add_argument('-g', '--groups', nargs='+', choices=[*FDF_KEY_GROUPS, 'other'])
    parser.add_argument('--source', action='store_true', help='show defining files and line numbers')
    parser.add_argument('--lattice', action='store_true',
                        help='compare cell lengths a, b, c and angles alpha, beta, gamma')
    parser.add_argument('--json', action='store_true', help='write structured comparison records')
    parser.add_argument('--width', type=int, default=44, help='maximum width of each value column (default: 44)')
    parser.add_argument('--base-dir', help='reference directory override for all inputs')
    args = parser.parse_args(argv)
    if args.width < 12:
        parser.error('--width must be at least 12')
    if len(args.files) < 2:
        parser.error('provide at least two files or directories')
    try:
        documents = [read_fdf(input_path(name), base_dir=args.base_dir) for name in args.files]
    except (FDFError, OSError) as exc:
        parser.exit(2, f'{parser.prog}: error: {exc}\n')
    pair = len(documents) == 2
    if pair:
        labels = ['LEFT', 'RIGHT']
    else:
        labels = [Path(name).name or name for name in args.files]
        repeated = Counter(labels)
        labels = [f'{label} [{i}]' if repeated[label] > 1 else label
                  for i, label in enumerate(labels, 1)]
    if args.lattice:
        print("\n".join(lattice_summary(documents, labels)))
        return 0
    includes, kpt_same = include_rows(documents, labels, args.different)
    rows = []
    for key, status, entries in compare_fdf_inputs(documents):
        normalized = normalize_key(key)
        if args.keys and not any(normalize_key(term) in normalized for term in args.keys):
            continue
        if args.groups and keyword_group(key) not in args.groups:
            continue
        if normalized == 'kgridmonkhorstpack' and kpt_same is not None and None not in entries:
            status = '=' if kpt_same else 'diff'
        rows.append((key, status, entries))
    counts = Counter(status for _, status, _ in rows)
    shown = [row for row in rows if not args.different or row[1] != '=']
    if args.json:
        def record(entry):
            if entry is None:
                return None
            return {'value': entry.value, 'kind': 'block' if entry.is_block else 'scalar',
                    'source': str(entry.source), 'line': entry.line, 'default': entry.default}

        paths = [str(document.path) for document in documents]
        result = dict(zip(('left', 'right'), paths)) if pair else {'inputs': paths}
        result['counts'] = {status: counts[status]
                            for status in (('=', 'diff', 'L', 'R') if pair else ('=', 'diff'))}
        result['entries'] = []
        for key, status, entries in shown:
            values = [record(entry) for entry in entries]
            result['entries'].append({
                'key': display_key(key), 'normalized_key': normalize_key(key),
                'group': keyword_group(key), 'status': status,
                **(dict(zip(('left', 'right'), values)) if pair else {'values': values}),
            })
        print(json.dumps(result, indent=2))
    else:
        for label, document in zip(labels, documents):
            print(f'# {label}: {document.path}')
        legend = '# = same; diff changed'
        print(legend + ('; L left only; R right only' if pair else ''))
        label_width = max([7] + [len(display_key(key)) for key, _, _ in shown])
        cells = [(key, status, [cell_lines(entry, args.width, args.source) for entry in entries])
                 for key, status, entries in shown]
        widths = [max([len(label)] + [len(line) for _, _, values in cells for line in values[i]])
                  for i, label in enumerate(labels)]
        columns = '  '.join([f'{{:<{width}}}' for width in (label_width, *widths)] + ['{}'])
        if cells:
            print('\n' + columns.format('KEYWORD', *labels, 'STATUS'))
        group = None
        for key, status, values in cells:
            current = keyword_group(key)
            if current != group:
                print(f'\n# [{current}]')
                group = current
            for index, line in enumerate(zip_longest(*values, fillvalue='')):
                label = display_key(key) if index == 0 else ''
                print(columns.format(label, *line, status if index == 0 else '').rstrip())
        if not rows:
            print('\n# No matching keywords.')
        elif not shown:
            print('\n# No differences in the selected keywords.')
        summary = f'\n# {counts["="]} same, {counts["diff"]} changed'
        print(summary + (f', {counts["L"]} left only, {counts["R"]} right only' if pair else ''))
        if includes:
            print("\n# Includes\n" + "\n".join(includes))
    for document in documents:
        duplicates = len(document.entries) - len(document.effective_entries())
        if duplicates:
            print(f'{document.path}: {duplicates} repeated entries; first occurrences compared. '
                  'Use fdf_show.py --all-occurrences to inspect every value.', file=sys.stderr)
    return 0


if __name__ == '__main__':
    sys.exit(main())

#!/usr/bin/env python3
"""Compare two FDF files or calculation directories in libfdf group order."""

import argparse
from collections import Counter
from itertools import zip_longest
import json
import sys
import textwrap

from libfdf import (FDFError, FDF_KEY_GROUPS, compare_fdf, display_key,
                    input_path, keyword_group, normalize_key, read_fdf)


def cell_lines(entry, width, source=False):
    if entry is None:
        return ['<absent>']
    if entry.is_block:
        rows = ['[block]'] + (list(entry.value) or ['<empty block>'])
    else:
        rows = [entry.value or '<bare flag>']
    if source:
        rows.append(f'@ {entry.source}:{entry.line}')
    return [part for row in rows for part in
            (textwrap.wrap(row, width=width, break_long_words=True, break_on_hyphens=False) or [''])]


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, epilog=(
        'Directories select RUN.fdf, dirname.fdf (also case-insensitive), or a sole .fdf file. '
        'Values are compared as text; omitted defaults are not inferred.'))
    parser.add_argument('files', nargs=2, metavar='FILE_OR_DIR')
    parser.add_argument('-d', '--different', '--Ldiffer', action='store_true', help='show only differences')
    parser.add_argument('-k', '--keys', '--kws', nargs='+', help='keyword substrings, ignoring case and ._-')
    parser.add_argument('-g', '--groups', nargs='+', choices=[*FDF_KEY_GROUPS, 'other'])
    parser.add_argument('--source', action='store_true', help='show defining files and line numbers')
    parser.add_argument('--json', action='store_true', help='write structured comparison records')
    parser.add_argument('--width', type=int, default=44, help='width of each value column (default: 44)')
    parser.add_argument('--base-dir', help='reference directory override for both inputs')
    args = parser.parse_args(argv)
    if args.width < 12:
        parser.error('--width must be at least 12')
    try:
        left, right = [read_fdf(input_path(name), base_dir=args.base_dir) for name in args.files]
    except FDFError as exc:
        parser.exit(2, f'{parser.prog}: error: {exc}\n')
    rows = [row for row in compare_fdf(left, right)
            if (not args.keys or any(normalize_key(key) in normalize_key(row.key) for key in args.keys))
            and (not args.groups or keyword_group(row.key) in args.groups)]
    counts = Counter(row.status for row in rows)
    shown = [row for row in rows if not args.different or row.status != '=']
    if args.json:
        def record(entry):
            if entry is None:
                return None
            return {'value': entry.value, 'kind': 'block' if entry.is_block else 'scalar',
                    'source': str(entry.source), 'line': entry.line, 'default': entry.default}
        print(json.dumps({
            'left': str(left.path), 'right': str(right.path),
            'counts': {status: counts[status] for status in ('=', 'diff', 'L', 'R')},
            'entries': [{'key': display_key(row.key), 'normalized_key': normalize_key(row.key),
                         'group': keyword_group(row.key), 'status': row.status,
                         'left': record(row.left), 'right': record(row.right)} for row in shown],
        }, indent=2))
    else:
        print(f'# LEFT : {left.path}\n# RIGHT: {right.path}')
        print('# = same; diff changed; L left only; R right only')
        width = args.width
        label_width = max([7] + [len(display_key(row.key)) for row in shown])
        if shown:
            print(f'\n{"KEYWORD":<{label_width}} | {"LEFT":<{width}} | {"RIGHT":<{width}} | STATUS')
        group = None
        for row in shown:
            current = keyword_group(row.key)
            if current != group:
                print(f'\n# [{current}]')
                group = current
            lrows = cell_lines(row.left, width, args.source)
            rrows = cell_lines(row.right, width, args.source)
            for index, (lvalue, rvalue) in enumerate(zip_longest(lrows, rrows, fillvalue='')):
                label = display_key(row.key) if index == 0 else ''
                status = row.status if index == 0 else ''
                print(f'{label:<{label_width}} | {lvalue:<{width}} | {rvalue:<{width}} | {status}')
        if not rows:
            print('\n# No matching keywords.')
        elif not shown:
            print('\n# No differences in the selected keywords.')
        print(f'\n# {counts["="]} same, {counts["diff"]} changed, '
              f'{counts["L"]} left only, {counts["R"]} right only')
    for document in (left, right):
        duplicates = len(document.entries) - len(document.effective_entries())
        if duplicates:
            print(f'{document.path}: {duplicates} repeated entries; first occurrences compared. '
                  'Use fdf_show.py --all-occurrences to inspect every value.', file=sys.stderr)
    return 0


if __name__ == '__main__':
    sys.exit(main())

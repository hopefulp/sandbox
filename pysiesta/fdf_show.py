#!/home/joonho/anaconda3/bin/python
"""Display FDF keywords and values in the groups defined by libfdf.py."""

import argparse
import json
import sys

from libfdf import (FDFError, FDF_KEY_GROUPS, display_key, keyword_group,
                    input_path, keyword_sort_key, normalize_key, read_fdf)


def matches(key, args):
    return (not args.groups or keyword_group(key) in args.groups) and (
        not args.keys or any(normalize_key(pattern) in normalize_key(key) for pattern in args.keys))


def show_entries(entries, args):
    group = None
    for entry in entries:
        current = keyword_group(entry.key)
        if current != group:
            print(f"\n# [{current}]")
            group = current
        label = display_key(entry.key)
        annotations = []
        if entry.default:
            annotations.append("default value")
        if args.source:
            annotations.append(f"{entry.source}:{entry.line}")
        suffix = "  # " + "; ".join(annotations) if annotations else ""
        if args.keys_only:
            print(label + suffix)
        elif entry.is_block:
            print(f"%block {label}{suffix}")
            for row in entry.value:
                print("  " + row)
            print(f"%endblock {label}")
        else:
            print(f"{label:<36} {entry.value}".rstrip() + suffix)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("files", nargs="*", help="FDF inputs, parameter logs, or calculation directories")
    parser.add_argument("-k", "--keys", "--kws", nargs="+", help="keyword substrings (case/punctuation insensitive)")
    parser.add_argument("-g", "--groups", nargs="+", choices=[*FDF_KEY_GROUPS, "other"], help="groups to display")
    parser.add_argument("--catalog", action="store_true", help="list the keyword catalog without reading a file")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--keys-only", action="store_true", help="omit scalar values and block contents")
    mode.add_argument("--json", action="store_true", help="structured records with normalized keys, groups and sources")
    parser.add_argument("--source", action="store_true", help="show defining file and line")
    parser.add_argument("--all-occurrences", action="store_true", help="retain repeated labels, useful for parameter logs")
    parser.add_argument("--base-dir", help="SIESTA working directory for relative references (default: input's parent)")
    args = parser.parse_args(argv)
    if args.catalog:
        if args.files or args.json:
            parser.error("--catalog cannot be combined with input files or --json")
        for group, keys in FDF_KEY_GROUPS.items():
            selected = [key for key in keys if matches(key, args)]
            if selected:
                print(f"# [{group}]")
                print("\n".join(selected))
                print()
        return 0
    if not args.files:
        parser.error("provide an FDF file or use --catalog")
    results = []
    try:
        for name in args.files:
            document = read_fdf(input_path(name), base_dir=args.base_dir)
            entries = document.entries if args.all_occurrences else document.effective_entries()
            entries = sorted((entry for entry in entries if matches(entry.key, args)),
                             key=lambda entry: keyword_sort_key(entry.key))
            results.append((document, entries))
    except FDFError as exc:
        parser.exit(2, f"{parser.prog}: error: {exc}\n")
    if args.json:
        print(json.dumps([
            {"file": str(document.path), "entries": [
                {"key": display_key(entry.key), "normalized_key": entry.normalized_key,
                 "group": keyword_group(entry.key), "kind": "block" if entry.is_block else "scalar",
                 "value": entry.value, "source": str(entry.source), "line": entry.line,
                 "default": entry.default} for entry in entries]}
            for document, entries in results], indent=2))
    else:
        for document, entries in results:
            print(f"# File: {document.path}")
            show_entries(entries, args)
            if not entries:
                print("# No matching keywords.")
            print()
    for document, _ in results:
        duplicates = len(document.entries) - len(document.effective_entries())
        if duplicates and not args.all_occurrences:
            print(f"{document.path}: {duplicates} repeated entries; first occurrences shown. "
                  "Use --all-occurrences to inspect every logged/read value.", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())

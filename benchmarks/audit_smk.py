#!/usr/bin/env python3
"""Read-only static review of Snakemake source files, Python 3.9+.

    python3 audit_smk.py .
    python3 audit_smk.py . --tsv > /tmp/smk-inventory.tsv
    python3 audit_smk.py . --entry Snakefile --entry tests/Snakefile

Reads local source without executing it or importing Snakemake. All conditional
branches count. Only literal include: and snakefile: paths are followed.
Dynamic references, external sources and parsing failures need manual review.
A missing link from the chosen entries is never proof a file can be deleted.
Exit status 0 = scan complete, 1 = warnings (see stderr), 2 = invalid usage.
"""
import argparse
import ast
import csv
import io
import os
from collections import defaultdict, deque
from pathlib import Path
import sys
import tokenize as tok

SKIP = {".git", ".snakemake", ".venv", "venv", "__pycache__", ".tox",
        ".mypy_cache", ".pytest_cache", "node_modules", ".conda"}


def references(source):
    """Look at logical lines, excluding comments and quoted shell/script text."""
    tokens = tok.generate_tokens(io.StringIO(source).readline)
    line, pending = [], None
    for t in tokens:
        if t.type in (tok.COMMENT, tok.NL, tok.INDENT, tok.DEDENT):
            continue
        if t.type not in (tok.NEWLINE, tok.ENDMARKER):
            line.append(t)
            continue
        if not line:
            continue
        first = line[0]
        if pending:
            number, kind = pending
            pending = None
            value = line
        elif (len(line) >= 2 and first.string in ("include", "snakefile")
              and line[1].string == ":"):
            number, kind = first.start[0], first.string
            value = line[2:]
            if not value:
                pending = number, kind
                line = []
                continue
        else:
            if (first.string == "workflow" and len(line) > 2 and
                    line[1].string == "." and line[2].string == "include"):
                yield first.start[0], "workflow.include", None
            line = []
            continue
        path = None
        try:
            expr = tok.untokenize([(v.type, v.string) for v in value])
            node = ast.parse(expr.strip(), mode="eval").body
            if isinstance(node, ast.Constant) and isinstance(node.value, str):
                path = node.value
        except (ValueError, SyntaxError, TypeError):
            pass
        yield number, kind, path
        line = []
    if pending:
        yield pending[0], pending[1], None


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("root", nargs="?", default=".", type=Path)
    parser.add_argument("--entry", action="append", metavar="PATH",
                        help="Entry relative to root. Repeat to combine workflows.")
    parser.add_argument("--exclude", action="append", default=[], metavar="DIR",
                        help="Skip a directory when discovering files. Repeat as needed.")
    parser.add_argument("--tsv", action="store_true", help="Print all files with references.")
    args = parser.parse_args()
    root = args.root.expanduser().resolve()
    if not root.is_dir():
        parser.error(f"Missing project directory: {root}")

    def rel(p):
        return p.relative_to(root).as_posix()

    entries = args.entry
    if not entries:
        choices = ("Snakefile", "snakefile", "workflow/Snakefile", "workflow/snakefile")
        entries = [n for n in choices if (root / n).is_file()][:1]
    if not entries:
        parser.error("No main Snakefile found. Specify --entry relative/to/Snakefile.")
    starts = {(root / n).resolve() for n in entries}
    for path in starts:
        if not path.is_relative_to(root) or not path.is_file():
            parser.error(f"Entry must be a file in {root}: {path}")

    warnings = []
    skip = {(root / p).resolve() for p in args.exclude}
    sources = set(starts)
    for folder, dirs, names in os.walk(root, onerror=lambda e: warnings.append(str(e))):
        base = Path(folder)
        dirs[:] = [n for n in dirs if n not in SKIP and base / n not in skip]
        for name in names:
            if not (name.lower().endswith(".smk") or name.lower() == "snakefile"):
                continue
            file = base / name
            if file.is_symlink() or not file.is_file():
                warnings.append(f"Skipped symlink or special file: {rel(file)}")
            else:
                sources.add(file)

    incoming, links = defaultdict(list), defaultdict(set)
    queue = deque(sorted(sources))
    while queue:
        file = queue.popleft()
        try:
            with tok.open(str(file)) as handle:
                source = handle.read()
            for number, kind, name in references(source):
                where = f"{rel(file)}:{number}"
                if not name or "://" in name or name.startswith(("file:", "~", "$")):
                    warnings.append(f"{where} check {kind} manually (dynamic or external)")
                    continue
                path = (file.parent / name).resolve()
                if not path.is_relative_to(root):
                    warnings.append(f"{where} outside project: {name}")
                    continue
                if not path.is_file():
                    warnings.append(f"{where} missing {kind} target: {name}")
                    continue
                links[file].add(path)
                incoming[path].append((file, number))
                if path not in sources:
                    sources.add(path)
                    queue.append(path)
        except (OSError, UnicodeError, SyntaxError, tok.TokenError, ValueError, RuntimeError) as e:
            warnings.append(f"Could not fully scan {rel(file)}: {e}")

    seen = set(starts)
    queue = deque(starts)
    while queue:
        for path in links[queue.popleft()]:
            if path not in seen:
                seen.add(path)
                queue.append(path)

    writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    if args.tsv:
        writer.writerow(["status", "file", "referenced_from"])
    for file in sorted(sources):
        parents = sorted(incoming[file])
        if file in starts:
            status = "ENTRY"
        elif file in seen:
            status = "LINKED"
        elif parents:
            status = "REVIEW_DISCONNECTED"
        else:
            status = "REVIEW_UNREFERENCED"
        if args.tsv:
            writer.writerow([status, rel(file), ", ".join(f"{rel(p)}:{n}" for p, n in parents)])
        elif file not in seen:
            print(rel(file))

    print("Entry points: " + ", ".join(rel(p) for p in sorted(starts)), file=sys.stderr)
    print(f"{len(sources)} sources, {len(seen)} reachable including entries, "
          f"{len(sources - seen)} to review, {len(warnings)} warnings.", file=sys.stderr)
    for warning in warnings:
        print("WARNING:", warning, file=sys.stderr)
    if warnings:
        print("Incomplete scan. Resolve warnings before judging candidates.", file=sys.stderr)
    return int(bool(warnings))


if __name__ == "__main__":
    sys.exit(main())

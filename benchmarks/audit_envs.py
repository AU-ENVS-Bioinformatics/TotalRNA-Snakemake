#!/usr/bin/env python3
"""Read-only TotalRNA Conda audit. Requires Python 3.9+.

  python3 audit_envs_v4.py qc
  python3 audit_envs_v4.py > env_audit.tsv
  python3 audit_envs_v4.py --list-modules

Print TSV for Conda directives in MODULE/rules/**/*.smk. This scans source
files independently of the active configuration. It does not execute workflow
code. Literal YAML paths and known TotalRNA directory variables are supported.
Requires PyYAML. Suggestions compare declared requirements only. Column 8 is a proposed destination. Check column 9 before switching.
The newest numeric requirement comes from the two YAMLs, not an online index.
Supports unpinned, >=, = (prefix), and == (exact) numeric versions.
REVIEW_CONFLICT proposes overriding a requirement and needs validation.
"""
from pathlib import Path
import argparse
import ast
import io
import re
import tokenize


try:
    import yaml
except ImportError:
    raise SystemExit("Install PyYAML with conda install pyyaml")


def compare_envs(local, shared):
    """Compare explicit package specifications conservatively, without solving."""
    def read(path):
        data = yaml.safe_load(path.read_text())
        if not isinstance(data, dict) or set(data) - {"name", "channels", "dependencies"}:
            raise ValueError
        deps = data.get("dependencies")
        if not isinstance(deps, list) or not deps:
            raise ValueError
        specs = {}
        for dep in deps:
            if not isinstance(dep, str):
                raise ValueError
            match = re.fullmatch(r"([a-zA-Z0-9_.-]+)\s*([=<>!~].*)?", dep.strip())
            if not match or match[1] in specs:
                raise ValueError
            specs[match[1]] = match[2] or ""
        return data.get("channels", []), specs

    try:
        if local.read_bytes() == shared.read_bytes():
            return "SHARED_IDENTICAL", ""
        channels, required = read(local)
        other_channels, available = read(shared)
    except (ValueError, yaml.YAMLError, OSError):
        return "REVIEW_DIFFERENT", "Inspect YAML manually"
    if required.keys() - available.keys():
        return "REVIEW_MISSING_DEPENDENCY", "Missing in shared: " + ", ".join(sorted(required.keys()-available.keys()))
    notes = []
    flags = set()
    for name, old in required.items():
        new = available[name]
        if old == new:
            continue
        proposed, flag = choose(old, new)
        flags.add(flag)
        note = f"{name}: local {old or 'unpinned'}, shared {new or 'unpinned'}"
        if proposed is None:
            note += " -> compare manually"
        elif proposed == new:
            note += f" -> use shared {name}{new}"
        else:
            note += f" -> update shared YAML to {name}{proposed} first"
        if flag == "REVIEW_CONFLICT":
            note += " (overrides a constraint, validate before switching)"
        notes.append(note)
    if channels != other_channels:
        flags.add("REVIEW_CHANNELS")
        notes.append(f"Check channels: local {channels}, shared {other_channels}")
    default = "SHARED_EQUIVALENT" if required == available else "SHARED_SUPERSET"
    priority = ["REVIEW_CONFLICT","REVIEW_VERSION","UPDATE_SHARED","REVIEW_CHANNELS","SHARED_RESTRICTED"]
    status = next((f for f in priority if f in flags), default)
    return status, "; ".join(notes)


def choose(a, b):
    """Compare numeric constraints only. Single equals denotes a prefix."""
    def parse(spec):
        if not spec:
            return "", ()
        m = re.fullmatch(r"(>=|==|=)\s*(\d+(?:\.\d+)*)", spec)
        return (m[1], tuple(map(int, m[2].split(".")))) if m else None

    x, y = parse(a), parse(b)
    if x is None or y is None:
        return None, "REVIEW_VERSION"
    width = max(len(x[1]), len(y[1]))
    def numeric(v):
        return v + (0,) * (width-len(v))
    def subset(first, second):
        op, v = first
        target, w = second
        if not target:
            return True
        if not op:
            return False
        if target == ">=":
            return numeric(v) >= numeric(w)
        if target == "==":
            return op == "==" and numeric(v) == numeric(w)
        if op == "==":
            return numeric(v)[:len(w)] == w
        return op == "=" and v[:len(w)] == w

    if subset(y, x):
        return b, "SHARED_RESTRICTED"
    if subset(x, y):
        return a, "UPDATE_SHARED"
    for prefix, lower in [(x,y),(y,x)]:
        if prefix[0] == "=" and lower[0] == ">=" and numeric(lower[1])[:len(prefix[1])] == prefix[1]:
            return None, "REVIEW_VERSION"
    return (b if numeric(y[1]) >= numeric(x[1]) else a), "REVIEW_CONFLICT"


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("module", nargs="?", default="all", help="Module directory name, e.g. qc (default: all)")
    parser.add_argument("--root", type=Path, default=Path.cwd(), help="Repository or workflow directory")
    parser.add_argument("--list-modules", action="store_true", help="Print available modules and exit")
    args = parser.parse_args()
    root = args.root.resolve()
    wf = root / 'workflow' if (root / 'workflow').is_dir() else root
    variables = dict(qc='QC', rna_classification='RNA', reconstruction='ASSEMBLY',
                     taxonomy='TAXONOMY', phylogeny='PHYLOGENY',
                     habitat_refinement='HABITAT_REFINEMENT',
                     functional_profiling='FUNCTIONAL', viral_sequence_analysis='VIRAL',
                     shared='SHARED')
    dirs = {v+'_ENVS_DIR': wf/k/'envs' for k,v in variables.items()}
    # Legacy alias in TotalRNA utils/paths.py
    dirs['HABITAT_ENVS_DIR'] = dirs['TAXONOMY_ENVS_DIR']
    modules = sorted(p.parent for p in wf.glob('*/rules') if p.is_dir())
    if args.list_modules:
        for module in modules:
            print(module.name)
        return
    choice = args.module
    selected = [p for p in modules if choice in ('all', p.name)]
    if not selected:
        parser.error('No matching module. Available modules: '+', '.join(p.name for p in modules))
    files = [(m,p) for m in modules for p in sorted((m/'rules').rglob('*.smk'))]
    if not any(m in selected for m, _ in files):
        parser.error('No .smk files found under the selected rules directories.')

    def display(p):
        return str(p.relative_to(root)) if p.is_relative_to(root) else str(p)

    def resolve(expr, file):
        try:
            node = ast.parse(expr, mode='eval').body
        except SyntaxError:
            return None
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id=='str' and len(node.args)==1 and not node.keywords:
            node = node.args[0]
        # Only resolve a known directory followed by a literal suffix.
        if isinstance(node, ast.JoinedStr) and len(node.values) == 2:
            prefix, suffix = node.values
            if (isinstance(prefix, ast.FormattedValue)
                    and isinstance(prefix.value, ast.Name)
                    and prefix.conversion == -1 and prefix.format_spec is None
                    and isinstance(suffix, ast.Constant)
                    and re.fullmatch(r"/[\w.-]+\.ya?ml", suffix.value)):
                directory = dirs.get(prefix.value.id)
                if directory is not None:
                    return (directory / suffix.value[1:]).resolve()
            return None
        base = file.parent
        if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Div) and isinstance(node.left, ast.Name):
            base = dirs.get(node.left.id)
            node = node.right
        if base is None or not isinstance(node, ast.Constant) or not isinstance(node.value,str):
            return None
        name = node.value
        if any(c in name for c in ('{','}','$','~','://')) or not name.endswith(('.yaml','.yml')):
            return None
        return (base/name).resolve()

    def classify(path, module):
        shared = dirs['SHARED_ENVS_DIR']/path.name
        local = module/'envs'/path.name
        if not path.is_file():
            return 'MISSING', ''
        if path == shared:
            var = 'SHARED_ENVS_DIR'
            status = 'SHARED'
        elif shared.is_file():
            status, details[path] = compare_envs(path, shared)
            if status in {"REVIEW_MISSING_DEPENDENCY", "REVIEW_DIFFERENT"}:
                return status, ""
            var = "SHARED_ENVS_DIR"
        else:
            if len(users[path]) > 1:
                return 'SHARED_CANDIDATE', ''
            if path != local or module.name not in variables:
                return 'REVIEW_EXTERNAL', ''
            status, var = 'MODULE', variables[module.name]+'_ENVS_DIR'
        return status, f'str({var} / "{path.name}")'

    def row(*fields):
        print('\t'.join(str(x).replace('\t',' ').replace('\n',' ') for x in fields))

    row('module','file','line','rule','status','current','resolved_yaml','suggested','update')
    # Count distinct modules before filtering displayed rows.
    details = {}
    users = {}
    records = []
    for module,file in files:
        src = file.read_text()
        lines = src.splitlines()
        # Ignore comments and the interiors of multiline shell/script strings.
        skip = set()
        try:
            for t in tokenize.generate_tokens(io.StringIO(src).readline):
                if t.type == tokenize.STRING:
                    skip.update(range(t.start[0]+1,t.end[0]+1))
                elif t.type == tokenize.COMMENT:
                    lines[t.start[0]-1] = lines[t.start[0]-1][:t.start[1]]
        except (tokenize.TokenError,IndentationError) as err:
            if module in selected:
                row(module.name,display(file),'','','REVIEW_PARSE',err,'','','')
            continue
        rule = None
        for i,line in enumerate(lines,1):
            if i in skip: continue
            match = re.match(r'^\s*(?:rule|checkpoint)\s+([A-Za-z_]\w*)\s*:',line)
            if match:
                rule = match[1]
                continue
            match = re.match(r'^(\s*)conda:\s*(.*)',line)
            if not match: continue
            parts = [match[2]]
            for following in lines[i:]:
                if not following.strip(): continue
                if len(following)-len(following.lstrip()) <= len(match[1]): break
                parts.append(following.strip())
            expr = ' '.join(parts).strip()
            path = resolve(expr,file)
            if path:
                users.setdefault(path, set()).add(module.name)
            if module in selected:
                records.append((module, file, i, rule, expr, path))

    for module, file, i, rule, expr, path in records:
        status,suggestion = classify(path,module) if path else ('REVIEW_DYNAMIC','')
        row(module.name,display(file),i,rule or '?',status,expr,display(path) if path else '',suggestion,details.get(path,''))


if __name__ == "__main__":
    main()

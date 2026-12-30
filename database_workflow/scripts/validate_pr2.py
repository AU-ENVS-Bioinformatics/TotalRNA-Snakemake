"""Audit the unmodified nine-level PR2 converter before Kraken2 indexing."""
import argparse
import gzip
import re
from pathlib import Path
from itertools import zip_longest

RANKS = ["superkingdom", "kingdom", "phylum", "no rank", "class", "order", "family", "genus", "species"]


def require(ok, message):
    if not ok:
        raise SystemExit("FAIL: " + message)


def read(path):
    return gzip.open(path, "rt") if path.suffix == ".gz" else path.open()


def records(path):
    name = None
    parts = []
    with read(path) as handle:
        for line in handle:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(parts)
                name = line[1:].split()[0]
                parts = []
            elif line.strip():
                require(name is not None, "sequence before header")
                parts.append("".join(line.split()).upper())
    if name is not None:
        yield name, "".join(parts)


def dump(path):
    with path.open() as handle:
        for line in handle:
            yield [x.strip() for x in line.rstrip().split("|")]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("db", "taxonomy", "fasta"):
        parser.add_argument("--" + key, type=Path, required=True)
    parser.add_argument("--require-resolved-species", action="store_true",
                        help="Fail if any terminal label matches PR2 placeholder rules")
    args = parser.parse_args()
    taxdir = args.db / "taxonomy"
    nodes, names, unique = {}, {}, set()
    for tid, parent, rank, *_ in dump(taxdir / "nodes.dmp"):
        require(tid not in nodes and int(tid) > 0, "invalid or duplicate node " + tid)
        nodes[tid] = (parent, rank)
    for tid, label, _, kind, *_ in dump(taxdir / "names.dmp"):
        if kind == "scientific name":
            require(tid not in names and label, "invalid name " + tid)
            names[tid] = label
    require(nodes.get("1") == ("1", "no rank") and names.get("1") == "root", "root")
    require(names.keys() == nodes.keys(), "names/nodes differ")
    for tid, (parent, rank) in nodes.items():
        key = parent, rank, names[tid]
        require(key not in unique, "duplicated child " + str(key))
        unique.add(key)
    mapping = {}
    with (args.db / "seqid2taxid.tsv").open() as handle:
        require(next(handle).split() == ["sequence_id","taxid","pr2_lineage"], "map header")
        for line in handle:
            sid, tid, lineage = line.rstrip("\n").split("\t")
            require(sid not in mapping, "duplicate map entry " + sid)
            mapping[sid] = (tid, lineage)
    seen, visited, unresolved = set(), {"1"}, 0
    with read(args.taxonomy) as handle:
        for line in handle:
            sid, lineage = line.strip().split("\t")
            parts = [s.strip() for s in lineage.removesuffix(";").split(";")]
            require(len(parts) == 9 and all(parts), "bad lineage " + sid)
            require(sid in mapping and sid not in seen, "missing or repeated ID " + sid)
            seen.add(sid)
            tid, original = mapping[sid]
            require(original == ";".join(parts), "map lineage " + sid)
            unresolved += bool(re.search(r"_X+$|_sp\.?$", parts[-1]))
            for expected, label in reversed(list(zip(RANKS, parts))):
                require(tid in nodes and names[tid] == label, "lineage name " + sid)
                visited.add(tid)
                tid, rank = nodes[tid]
                require(rank == expected, "rank " + sid)
            require(tid == "1", "path does not terminate at root " + sid)
    require(seen and seen == mapping.keys(), "taxonomy/map ID mismatch")
    require(visited == nodes.keys(), "unreachable or unused nodes")
    saved = records(args.db / "source" / "pr2_ssu_kraken.fasta")
    for a, b in zip_longest(records(args.fasta), saved):
        require(a and b, "FASTA lengths differ")
        sid, bases = a
        require(sid in seen, "duplicate or unknown FASTA ID " + sid)
        seen.remove(sid)
        require(bases and b == (sid + "|kraken:taxid|" + mapping[sid][0], bases),
                "header or sequence differs for " + sid)
    require(not seen, "missing FASTA records")
    print(f"PASS: {len(mapping)} references, {len(nodes)} nodes, all source paths and bases preserved")
    print(f"Terminal placeholder references: {unresolved}")
    if args.require_resolved_species:
        require(not unresolved, "terminal placeholders present")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Prepare a standalone Kraken2 database from PR2 mothur files.

Expected PR2 v5.1.1 taxonomy layout (nine semicolon-delimited fields):

    Domain;Supergroup;Division;Subdivision;Class;Order;Family;Genus;Species;

e.g.
    head -2 pr2_version_5.1.1_SSU_mothur.tax
    AB353770.1.1740_U	Eukaryota;TSAR;Alveolata;Dinoflagellata;Dinophyceae;Peridiniales;Kryptoperidiniaceae;Unruhdinium;Unruhdinium_kevei;
    AB284159.1.1765_U	Eukaryota;TSAR;Alveolata;Dinoflagellata;Dinophyceae;Peridiniales;Protoperidiniaceae;Protoperidinium;Protoperidinium_bipes;

The script creates an NCBI-style taxonomy tree with synthetic taxids, rewrites
the PR2 FASTA headers with ``|kraken:taxid|<taxid>``, and writes an audit table.
It does not run ``kraken2-build``. The exact follow-up commands are printed when
conversion finishes and are also saved in BUILD_COMMANDS.txt.

Only Python's standard library is required. Plain-text and gzip-compressed input
files are both accepted.
"""

import argparse
import gzip
import re
import sys
from collections import Counter
from pathlib import Path


PR2_LEVELS = (
    "Domain",
    "Supergroup",
    "Division",
    "Subdivision",
    "Class",
    "Order",
    "Family",
    "Genus",
    "Species",
)

# Kraken/NCBI has no literal "supergroup", "division", or "subdivision" ranks.
# For a useful eight-rank Kraken/Bracken hierarchy, PR2 Supergroup is represented
# as kingdom and PR2 Division as phylum. PR2 Subdivision is retained as "no rank";
# it therefore remains part of the LCA tree without shifting Class through Species
# by one level.
KRAKEN_RANKS = (
    "superkingdom",  # PR2 Domain (normally Eukaryota)
    "kingdom",       # PR2 Supergroup (pragmatic Kraken/Bracken representation)
    "phylum",        # PR2 Division
    "no rank",       # PR2 Subdivision
    "class",
    "order",
    "family",
    "genus",
    "species",
)

VALID_SEQUENCE = re.compile(r"^[A-Za-z*.-]+$")


def parse_arguments():
    parser = argparse.ArgumentParser(
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
        description=(
            "Convert PR2 v5.1.1 mothur FASTA and taxonomy files into the "
            "taxonomy and tagged FASTA needed for a standalone Kraken2 database."
        ),
        epilog=(
            "After conversion, run the two commands written to "
            "OUTPUT_DIR/BUILD_COMMANDS.txt."
        ),
    )
    parser.add_argument("--fasta", required=True, type=Path,
                        help="PR2 mothur FASTA file (.gz is accepted)")
    parser.add_argument("--taxonomy", required=True, type=Path,
                        help="PR2 mothur taxonomy file (.gz is accepted)")
    parser.add_argument("--output-dir", required=True, type=Path,
                        help="New or empty Kraken2 database directory")
    parser.add_argument(
        "--first-taxid", type=int, default=10_000_000,
        help="First synthetic taxid (taxid 1 is reserved for root)",
    )
    parser.add_argument(
        "--threads", type=int, default=15,
        help="Thread count inserted into the suggested Kraken2 build command",
    )
    return parser.parse_args()


def open_text(path):
    """Open a plain-text or gzip-compressed file in text mode."""
    return gzip.open(path, "rt") if path.suffix.lower() == ".gz" else path.open("r")


def validate_inputs(args):
    for label, path in (("FASTA", args.fasta), ("taxonomy", args.taxonomy)):
        if not path.is_file():
            raise FileNotFoundError(f"{label} file does not exist: {path}")
    if args.first_taxid <= 1:
        raise ValueError("--first-taxid must be greater than 1")
    if args.threads < 1:
        raise ValueError("--threads must be at least 1")


def read_taxonomy(taxonomy_file):
    """Return {sequence_id: nine-part lineage}, validating PR2 structure."""
    sequence_taxonomy = {}

    with open_text(taxonomy_file) as handle:
        for line_number, raw_line in enumerate(handle, start=1):
            line = raw_line.rstrip("\n\r")
            if not line.strip():
                continue

            fields = line.split("\t", maxsplit=1)
            if len(fields) != 2:
                raise ValueError(
                    f"Taxonomy line {line_number}: expected exactly an ID, a tab, "
                    "and a semicolon-delimited lineage"
                )

            sequence_id = fields[0].strip()
            lineage = [taxon.strip() for taxon in fields[1].split(";")]

            # A terminal semicolon creates one final empty element; internal empty
            # levels are invalid because they would break the parent-child path.
            if lineage and lineage[-1] == "":
                lineage.pop()

            if not sequence_id or any(character.isspace() for character in sequence_id):
                raise ValueError(
                    f"Taxonomy line {line_number}: invalid sequence ID {sequence_id!r}"
                )
            if len(lineage) != len(PR2_LEVELS):
                raise ValueError(
                    f"Taxonomy line {line_number} ({sequence_id}): found "
                    f"{len(lineage)} levels, expected {len(PR2_LEVELS)}. "
                    f"Lineage: {';'.join(lineage)}"
                )
            if any(not taxon for taxon in lineage):
                raise ValueError(
                    f"Taxonomy line {line_number} ({sequence_id}): an internal "
                    "taxonomy level is empty"
                )
            if sequence_id in sequence_taxonomy:
                if sequence_taxonomy[sequence_id] != lineage:
                    raise ValueError(
                        f"Taxonomy line {line_number}: {sequence_id} occurs more "
                        "than once with conflicting lineages"
                    )
                raise ValueError(
                    f"Taxonomy line {line_number}: duplicate sequence ID {sequence_id}"
                )

            sequence_taxonomy[sequence_id] = tuple(lineage)

    if not sequence_taxonomy:
        raise ValueError(f"No taxonomy records were read from {taxonomy_file}")
    return sequence_taxonomy


def build_taxonomy(sequence_taxonomy, first_taxid):
    """Build a tree keyed by complete paths and map each sequence to its leaf."""
    
    next_taxid = first_taxid

    # Taxonomy paths are represented by tuples and assigned synthetic taxids.
    # The empty path () is the Kraken2/NCBI root node (taxid 1). As new lineage
    # paths are encountered they are added to the tree and assigned sequential
    # taxids starting at --first-taxid.
    #
    # Example:
    #
    # root (1)
    # └── Eukaryota (10000000)
    # └── TSAR (10000001)
    # └── Alveolata (10000002)
    # └── Dinoflagellata (10000003)
    # ...
    #
    # Every unique lineage path receives exactly one taxid and can be shared by
    # many descendant sequences. Species-level taxids become the values stored
    # in sequence_to_taxid and are later inserted into Kraken FASTA headers.

    path_to_taxid = {(): 1}
    nodes = {
        1: {
            "parent": 1,
            "rank": "no rank",
            "pr2_level": "Root",
            "name": "root",
            "path": (),
        }
    }
    sequence_to_taxid = {}

    # Sorting makes synthetic taxids reproducible even if taxonomy input order
    # changes between otherwise identical files.
    
    for sequence_id in sorted(sequence_taxonomy):
        lineage = sequence_taxonomy[sequence_id]
        parent_path = ()
        parent_taxid = 1

        for level, taxon_name in enumerate(lineage):
            current_path = parent_path + (taxon_name,)
            if current_path not in path_to_taxid:
                current_taxid = next_taxid
                next_taxid += 1
                path_to_taxid[current_path] = current_taxid
                nodes[current_taxid] = {
                    "parent": parent_taxid,
                    "rank": KRAKEN_RANKS[level],
                    "pr2_level": PR2_LEVELS[level],
                    "name": taxon_name,
                    "path": current_path,
                }
            parent_path = current_path
            parent_taxid = path_to_taxid[current_path]

        sequence_to_taxid[sequence_id] = parent_taxid

    return nodes, sequence_to_taxid


def write_taxonomy_files(nodes, taxonomy_directory):
    """Write NCBI-format nodes.dmp/names.dmp plus a human-readable audit TSV."""
    taxonomy_directory.mkdir(parents=True, exist_ok=True)
    nodes_file = taxonomy_directory / "nodes.dmp"
    names_file = taxonomy_directory / "names.dmp"
    audit_file = taxonomy_directory / "pr2_taxonomy_nodes.tsv"

    with nodes_file.open("w") as nodes_handle, \
            names_file.open("w") as names_handle, \
            audit_file.open("w") as audit_handle:
        audit_handle.write(
            "taxid\tparent_taxid\tkraken_rank\tpr2_level\tname\tfull_lineage\n"
        )

        for taxid in sorted(nodes):
            node = nodes[taxid]

            # Full 13-field NCBI nodes.dmp layout. Kraken2 primarily needs taxid,
            # parent taxid, and rank, but the complete layout is safest.
            nodes_handle.write(
                f"{taxid}\t|\t{node['parent']}\t|\t{node['rank']}\t|\t"
                f"\t|\t0\t|\t0\t|\t1\t|\t0\t|\t0\t|\t0\t|\t"
                f"0\t|\t0\t|\t\t|\n"
            )
            names_handle.write(
                f"{taxid}\t|\t{node['name']}\t|\t\t|\tscientific name\t|\n"
            )
            audit_handle.write(
                f"{taxid}\t{node['parent']}\t{node['rank']}\t"
                f"{node['pr2_level']}\t{node['name']}\t"
                f"{';'.join(node['path'])}\n"
            )

    return nodes_file, names_file, audit_file


def write_kraken_fasta(input_fasta, output_fasta, sequence_to_taxid):
    """Copy sequences while replacing headers with Kraken2 taxid-tagged IDs."""
    found_sequences = set()
    sequence_count = 0
    current_id = None
    current_has_bases = False

    with open_text(input_fasta) as input_handle, output_fasta.open("w") as output_handle:
        for line_number, raw_line in enumerate(input_handle, start=1):
            line = raw_line.rstrip("\n\r")
            if line.startswith(">"):
                if current_id is not None and not current_has_bases:
                    raise ValueError(f"FASTA record {current_id} has no sequence")

                original_header = line[1:].strip()
                sequence_id = original_header.split(maxsplit=1)[0] if original_header else ""
                if not sequence_id:
                    raise ValueError(f"FASTA line {line_number}: empty header")
                if sequence_id in found_sequences:
                    raise ValueError(f"FASTA line {line_number}: duplicate ID {sequence_id}")
                if sequence_id not in sequence_to_taxid:
                    raise KeyError(
                        f"FASTA line {line_number}: {sequence_id} has no matching "
                        "entry in the PR2 taxonomy file"
                    )

                found_sequences.add(sequence_id)
                sequence_count += 1
                current_id = sequence_id
                current_has_bases = False
                output_handle.write(
                    f">{sequence_id}|kraken:taxid|{sequence_to_taxid[sequence_id]}\n"
                )
            else:
                sequence = "".join(line.split())
                if not sequence:
                    continue
                if current_id is None:
                    raise ValueError(
                        f"FASTA line {line_number}: sequence encountered before a header"
                    )
                if not VALID_SEQUENCE.fullmatch(sequence):
                    raise ValueError(
                        f"FASTA line {line_number} ({current_id}): invalid sequence character"
                    )
                current_has_bases = True
                output_handle.write(sequence.upper() + "\n")

        if current_id is not None and not current_has_bases:
            raise ValueError(f"FASTA record {current_id} has no sequence")

    if sequence_count == 0:
        raise ValueError(f"No FASTA records were read from {input_fasta}")

    missing_from_fasta = set(sequence_to_taxid) - found_sequences
    return sequence_count, missing_from_fasta


def write_mapping(sequence_to_taxid, sequence_taxonomy, output_file):
    """Write sequence-to-taxid mappings with full PR2 lineage for auditing."""
    with output_file.open("w") as handle:
        handle.write("sequence_id\ttaxid\tpr2_lineage\n")
        for sequence_id in sorted(sequence_to_taxid):
            handle.write(
                f"{sequence_id}\t{sequence_to_taxid[sequence_id]}\t"
                f"{';'.join(sequence_taxonomy[sequence_id])}\n"
            )


def validate_tree(nodes, sequence_to_taxid):
    """Perform structural checks before writing the database inputs."""
    for taxid, node in nodes.items():
        if node["parent"] not in nodes:
            raise RuntimeError(f"Taxid {taxid} has missing parent {node['parent']}")
        if taxid != 1 and node["parent"] == taxid:
            raise RuntimeError(f"Non-root taxid {taxid} is self-parented")

    invalid_leaves = set(sequence_to_taxid.values()) - set(nodes)
    if invalid_leaves:
        raise RuntimeError(f"Sequence mappings contain missing taxids: {invalid_leaves}")


def write_build_commands(output_directory, source_fasta, threads):
    """Save reproducible commands; --add-to-library must precede --build."""
    db = output_directory.resolve()
    fasta = source_fasta.resolve()
    commands = (
        f"kraken2-build --add-to-library {fasta} --db {db}\n"
        f"kraken2-build --build --threads {threads} --db {db}\n"
        f"kraken2-inspect --db {db} > {db / 'inspect.txt'}\n"
    )
    command_file = output_directory / "BUILD_COMMANDS.txt"
    command_file.write_text(commands)
    return command_file, commands


def main():
    args = parse_arguments()

    try:
        validate_inputs(args)

        output_directory = args.output_dir
        taxonomy_directory = output_directory / "taxonomy"
        source_directory = output_directory / "source"

        # Refuse a partly built database because mixing old and new taxonomy or
        # library files can silently produce an invalid result.
        forbidden_existing = (
            output_directory / "hash.k2d",
            output_directory / "opts.k2d",
            output_directory / "taxo.k2d",
            output_directory / "library",
        )
        existing = [str(path) for path in forbidden_existing if path.exists()]
        if existing:
            raise FileExistsError(
                "Output directory already contains Kraken2 build products: "
                + ", ".join(existing)
                + ". Choose a new/empty output directory."
            )

        taxonomy_directory.mkdir(parents=True, exist_ok=True)
        source_directory.mkdir(parents=True, exist_ok=True)

        sequence_taxonomy = read_taxonomy(args.taxonomy)
        print(f"Read {len(sequence_taxonomy):,} PR2 taxonomy records.")

        nodes, sequence_to_taxid = build_taxonomy(
            sequence_taxonomy, args.first_taxid
        )
        validate_tree(nodes, sequence_to_taxid)

        nodes_file, names_file, audit_file = write_taxonomy_files(
            nodes, taxonomy_directory
        )

        kraken_fasta = source_directory / "pr2_ssu_kraken.fasta"
        fasta_count, missing_from_fasta = write_kraken_fasta(
            args.fasta, kraken_fasta, sequence_to_taxid
        )

        mapping_file = output_directory / "seqid2taxid.tsv"
        write_mapping(sequence_to_taxid, sequence_taxonomy, mapping_file)

        command_file, commands = write_build_commands(
            output_directory, kraken_fasta, args.threads
        )

        rank_counts = Counter(node["rank"] for node in nodes.values())
        print(f"Created {len(nodes):,} taxonomic nodes (including root).")
        print(f"Wrote {fasta_count:,} FASTA records with Kraken2 taxids.")
        print("Kraken rank counts:")
        for rank, count in sorted(rank_counts.items()):
            print(f"  {rank:12s} {count:,}")

        if missing_from_fasta:
            print(
                f"WARNING: {len(missing_from_fasta):,} taxonomy entries had no "
                "matching FASTA sequence.",
                file=sys.stderr,
            )

        print("\nCreated:")
        for path in (
            nodes_file, names_file, audit_file, kraken_fasta,
            mapping_file, command_file,
        ):
            print(f"  {path}")

        print("\nNext commands:\n" + commands, end="")

    except (OSError, ValueError, KeyError, RuntimeError) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        return 1

    return 0


if __name__ == "__main__":
    raise SystemExit(main())

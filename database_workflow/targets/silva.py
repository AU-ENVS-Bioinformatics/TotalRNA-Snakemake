"""SILVA reference, Kraken2, Bracken, BLAST and SortMeRNA outputs."""

from pathlib import Path
from typing import List

from scripts.silva_download import resolve


################################################################################
# SILVA REFERENCE FASTA PATHS
################################################################################

def silva_fasta_path(
    root: Path,
    version: str,
    marker: str,
) -> str:
    """Path shared by the decompression, combination and indexing rules."""

    return str(
        root
        / marker
        / "fasta"
        / f"SILVA_{version}_{marker}Ref_NR99_tax_silva_trunc.fasta"
    )


################################################################################
# VALIDATE SILVA CONFIGURATION AND SELECT SORTMERNA INDEXES
################################################################################

def sortmerna_targets(
    config: dict,
) -> List[str]:
    """Validate SILVA selections before including the index rule."""

    silva = config["silva"]

    if "run" in silva:
        raise ValueError(
            "Update silva.yaml to the flat SILVA configuration."
        )

    # Validate reference, Kraken2 and SortMeRNA switches.
    for key, allowed in [
        ("references", ("SSU", "LSU")),
        ("kraken", ("SSU",)),
        ("sortmerna", ("SSU", "LSU", "SSU_LSU")),
    ]:

        flags = (
            silva["sortmerna"]["indexes"]
            if key == "sortmerna"
            else silva[key]
        )

        if not isinstance(flags, dict) or set(flags) != set(allowed):
            raise ValueError(
                f"Expected {key} switches for {allowed}"
            )

        if any(type(value) is not bool for value in flags.values()):
            raise ValueError(
                f"Use true or false for silva.{key} switches"
            )

    # Validate additional processing switches.
    for key in ("domain", "blastdb", "concat"):

        if type(silva[key]) is not bool:
            raise ValueError(
                f"Use true or false for silva.{key}"
            )

    # Select requested SortMeRNA indexes.
    markers = [
        marker
        for marker in ("SSU", "LSU", "SSU_LSU")
        if silva["sortmerna"]["indexes"][marker]
    ]

    # Combined indexing requires concatenated references.
    if "SSU_LSU" in markers and not silva["concat"]:
        raise ValueError(
            "SSU_LSU indexing requires silva.concat: true"
        )

    # Reference dependencies.
    for marker in ("SSU", "LSU"):

        if (
            silva["concat"] or marker in markers
        ) and not silva["references"][marker]:

            raise ValueError(
                f"Enable silva.references.{marker} "
                "for the requested SILVA outputs"
            )

    # Domain-specific references and BLAST databases require SSU.
    if (
        silva["domain"] or silva["blastdb"]
    ) and not silva["references"]["SSU"]:

        raise ValueError(
            "Domain and BLAST outputs require "
            "silva.references.SSU: true"
        )

    # Validate SortMeRNA parameters.
    for key in (
        "threads",
        "combined_max_pos",
        "staged_max_pos",
    ):

        value = silva["sortmerna"][key]

        if type(value) is not int or value < 1:
            raise ValueError(
                f"silva.sortmerna.{key} must be a positive integer"
            )

    return markers


################################################################################
# SILVA DATABASE OUTPUTS
################################################################################

def silva_outputs(
    database_root: Path,
    config: dict,
) -> List[str]:
    """Return all requested SILVA database resources."""

    silva = config["silva"]

    version = silva["version"]
    kraken_version = silva["kraken_version"]

    root = database_root / "SILVA" / version

    outputs: List[str] = []


    ############################################################################
    # SILVA REFERENCE FASTA FILES
    ############################################################################

    for marker, enabled in silva["references"].items():

        if not enabled:
            continue

        _, relative_path = resolve(
            version=version,
            resource="fasta",
            marker=marker,
            kraken_version=kraken_version,
        )

        # Compressed reference FASTA.
        outputs.append(
            str(database_root / relative_path)
        )

        # Decompressed reference FASTA.
        outputs.append(
            str(database_root / relative_path.with_suffix(""))
        )


    ############################################################################
    # PREBUILT KRAKEN2 AND BRACKEN DATABASES
    ############################################################################

    for marker, enabled in silva["kraken"].items():

        if not enabled:
            continue

        _, relative_path = resolve(
            version=version,
            resource="kraken",
            marker=marker,
            kraken_version=kraken_version,
        )

        archive = database_root / relative_path

        kraken_dir = archive.parent

        # Compressed Kraken2 archive.
        outputs.append(
            str(archive)
        )

        # Extracted Kraken2 database files.
        for filename in [
            "hash.k2d",
            "opts.k2d",
            "taxo.k2d",
            "kraken2_inspect.txt",
            "seqid2taxid.map",
            "README",
        ]:

            outputs.append(
                str(kraken_dir / filename)
            )

        # Prebuilt Bracken read-length distributions.
        for length in [50, 75, 100, 150, 200, 250]:

            outputs.append(
                str(
                    kraken_dir
                    / f"database{length}mers.kmer_distrib"
                )
            )


    ############################################################################
    # DOMAIN-SPECIFIC SSU REFERENCES
    ############################################################################

    if silva["domain"]:

        for domain in ("bacteria", "archaea"):

            outputs.append(
                str(
                    root
                    / "SSU"
                    / f"SILVA_{version}_SSU_{domain}"
                    / f"SILVA_{version}_{domain}_SSU.dna.fasta"
                )
            )


    ############################################################################
    # DOMAIN-SPECIFIC SSU BLAST DATABASES
    ############################################################################

    if silva["blastdb"]:

        for domain in ("bacteria", "archaea"):

            outputs.append(
                str(
                    root
                    / "SSU"
                    / f"SILVA_{version}_SSU_{domain}"
                    / "blast_db"
                )
            )


    ############################################################################
    # COMBINED SSU AND LSU REFERENCE
    ############################################################################

    if silva["concat"]:

        # Combined FASTA with SSU_ and LSU_ prefixes.
        outputs.append(
            silva_fasta_path(
                root,
                version,
                "SSU_LSU",
            )
        )

        # SSU reference contig identifiers.
        ssu = Path(
            silva_fasta_path(
                root,
                version,
                "SSU",
            )
        )

        outputs.append(
            str(ssu.with_suffix(".contigs_ids"))
        )


    ############################################################################
    # SORTMERNA INDEXES
    ############################################################################

    for marker in sortmerna_targets(config):

        outputs.append(
            str(
                root
                / marker
                / "sortmerna"
                / "5.0.0"
                / "idx"
            )
        )

    return outputs
"""Expected SILVA database outputs."""

from pathlib import Path
from typing import List

from scripts.silva_download import resolve


def silva_outputs(
    database_root: Path,
    config: dict,
) -> List[str]:
    """Return requested SILVA database resources."""

    silva = config["silva"]

    version = silva["version"]
    kraken_version = silva["kraken_version"]

    outputs: List[str] = []

    # Reference FASTA resources.
    for marker, enabled in silva["run"]["fasta"].items():

        if not enabled:
            continue

        _, relative_path = resolve(
            version=version,
            resource="fasta",
            marker=marker,
            kraken_version=kraken_version,
        )

        outputs.append(
            str(database_root / relative_path)
        )

        # Decompressed FASTA.
        if silva["run"].get("decompress", False):

            outputs.append(
                str(database_root / relative_path.with_suffix(""))
            )

    # Prebuilt Kraken2 resources.
    for marker, enabled in silva["run"]["kraken"].items():

        if not enabled:
            continue

        _, relative_path = resolve(
            version=version,
            resource="kraken",
            marker=marker,
            kraken_version=kraken_version,
        )

        outputs.append(
            str(database_root / relative_path)
        )

    # Domain-specific SSU references.
    if silva["run"].get("domain", False):

        for domain in ["bacteria", "archaea"]:

            outputs.append(
                f"{database_root}/SILVA/{version}/SSU/"
                f"SILVA_{version}_SSU_{domain}/"
                f"SILVA_{version}_{domain}_SSU.dna.fasta"
            )

    # Domain-specific BLAST databases.
    if silva["run"].get("blastdb", False):

        for domain in ["bacteria", "archaea"]:

            outputs.append(
                f"{database_root}/SILVA/{version}/SSU/"
                f"SILVA_{version}_SSU_{domain}/blast_db"
            )

    return outputs
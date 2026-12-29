"""SILVA reference, Kraken2, BLAST and SortMeRNA outputs."""
from pathlib import Path
from typing import List

from scripts.silva_download import resolve


def silva_fasta_path(root: Path, version: str, marker: str) -> str:
    """Path shared by the decompression, combination and indexing rules."""
    return str(root / marker / "fasta" / f"SILVA_{version}_{marker}Ref_NR99_tax_silva_trunc.fasta")


def sortmerna_targets(config: dict) -> List[str]:
    """Validate SILVA selections before including the index rule."""
    if "run" in config["silva"]:
        raise ValueError("Update silva.yaml to the flat SILVA configuration supplied with these rules.")
    for key, allowed in [
        ("references", ("SSU", "LSU")),
        ("kraken", ("SSU",)),
        ("sortmerna", ("SSU", "LSU", "SSU_LSU")),
    ]:
        flags = config["silva"]["sortmerna"]["indexes"] if key == "sortmerna" else config["silva"][key]
        if not isinstance(flags, dict) or set(flags) != set(allowed):
            raise ValueError(f"Expected {key} switches for {allowed}")
        if any(type(value) is not bool for value in flags.values()):
            raise ValueError(f"Use true or false for silva.{key} switches")

    for key in ("domain", "blastdb", "concat"):
        if type(config["silva"][key]) is not bool:
            raise ValueError(f"Use true or false for silva.{key}")

    markers = [
        marker for marker in ("SSU", "LSU", "SSU_LSU")
        if config["silva"]["sortmerna"]["indexes"][marker]
    ]
    if "SSU_LSU" in markers and not config["silva"]["concat"]:
        raise ValueError("SSU_LSU indexing requires silva.concat: true")
    for marker in ("SSU", "LSU"):
        if (config["silva"]["concat"] or marker in markers) and not config["silva"]["references"][marker]:
            raise ValueError(f"Enable silva.references.{marker} for the requested SILVA outputs")
    if (config["silva"]["domain"] or config["silva"]["blastdb"]) and not config["silva"]["references"]["SSU"]:
        raise ValueError("Domain and BLAST outputs require silva.references.SSU: true")
    for key in ("threads", "combined_max_pos", "staged_max_pos"):
        value = config["silva"]["sortmerna"][key]
        if type(value) is not int or value < 1:
            raise ValueError(f"silva.sortmerna.{key} must be a positive integer")
    return markers


def silva_outputs(database_root: Path, config: dict) -> List[str]:
    """Return requested resources, including decompressed FASTAs."""
    version = config["silva"]["version"]
    root = database_root / "SILVA" / version
    outputs = []
    for key, resource in (("references", "fasta"), ("kraken", "kraken")):
        for marker, enabled in config["silva"][key].items():
            if enabled:
                _, relative = resolve(
                    version=version,
                    resource=resource,
                    marker=marker,
                    kraken_version=config["silva"]["kraken_version"],
                )
                outputs.append(str(database_root / relative))
                if resource == "fasta":
                    outputs.append(str(database_root / relative.with_suffix("")))

    for domain in ("bacteria", "archaea"):
        folder = root / "SSU" / f"SILVA_{version}_SSU_{domain}"
        if config["silva"]["domain"]:
            outputs.append(str(folder / f"SILVA_{version}_{domain}_SSU.dna.fasta"))
        if config["silva"]["blastdb"]:
            outputs.append(str(folder / "blast_db"))

    if config["silva"]["concat"]:
        outputs.append(silva_fasta_path(root, version, "SSU_LSU"))
        ssu = Path(silva_fasta_path(root, version, "SSU"))
        outputs.append(str(ssu.with_suffix(".contigs_ids")))

    for marker in sortmerna_targets(config):
        outputs.append(str(root / marker / "sortmerna" / "5.0.0" / "idx"))
    return outputs

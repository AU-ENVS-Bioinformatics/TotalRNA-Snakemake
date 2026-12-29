"""Expected contamination database outputs."""

import re

from pathlib import Path
from typing import Dict, List
from urllib.parse import urlsplit

################################################################################
# BWA-MEM2 INDEX EXTENSIONS
################################################################################

INDEX_SUFFIXES = (
    ".0123",
    ".amb",
    ".ann",
    ".bwt.2bit.64",
    ".pac",
)

################################################################################
# SELECT ENABLED CONTAMINATION SOURCES
################################################################################

def selected_sources(
    config: dict,
) -> Dict[str, dict]:
    """Return enabled individual and grouped contamination references."""

    sources: Dict[str, dict] = {}

    contamination_sources = config["contaminants"]["contamination_sources"]

    for group, block in contamination_sources.items():

        if not isinstance(block, dict):
            raise ValueError(
                f"Invalid contamination group: {group}"
            )

        # Standalone references, e.g. phix.
        if "enabled" in block or "url" in block:

            entries = {
                group: block,
            }

        # Grouped references, e.g. human.
        else:

            entries = block

        for name, item in entries.items():

            if not isinstance(item, dict):
                raise ValueError(
                    f"Invalid contamination reference: {group}/{name}"
                )

            if not isinstance(item.get("enabled"), bool):
                raise ValueError(
                    f"Set enabled to true or false for {group}/{name}"
                )

            if not item["enabled"]:
                continue

            # Validate reference and directory names.
            for identifier in [group, name]:

                if not isinstance(identifier, str) or not re.fullmatch(
                    r"[A-Za-z0-9][A-Za-z0-9_.-]*",
                    identifier,
                ):
                    raise ValueError(
                        f"Invalid reference identifier: {identifier}"
                    )

            source = f"{group}/{name}"

            url = item.get("url")

            if not isinstance(url, str) or not url.strip():
                raise ValueError(
                    f"Missing download URL for {source}"
                )

            parsed = urlsplit(url)

            if (
                parsed.scheme not in ("https", "http", "ftp")
                or not parsed.hostname
            ):
                raise ValueError(
                    f"Invalid download URL for {source}"
                )

            # Determine whether ZIP extraction is required.
            archive = (
                "zip"
                if parsed.path.lower().endswith(".zip")
                else "auto"
            )

            sources[source] = {
                "url": url,
                "archive": archive,
            }

    return sources

################################################################################
# CONTAMINATION CATALOGUE
################################################################################

def catalogue_plan(
    database_root: Path,
    config: dict,
    sources: Dict[str, dict],
):
    """Resolve selected catalogue references and BWA-MEM2 index files."""

    contaminants = config["contaminants"]

    contamination_dir = database_root / "Contamination"

    concat = contaminants.get("concat", [])

    bwa_index = contaminants.get("bwa_index", False)

    # Validate catalogue configuration.
    if not isinstance(concat, list) or not all(
        isinstance(source, str)
        for source in concat
    ):
        raise ValueError(
            "contaminants.concat must be a list of reference identifiers."
        )

    if len(set(concat)) != len(concat):
        raise ValueError(
            "Duplicate references detected in contaminants.concat."
        )

    if not isinstance(bwa_index, bool):
        raise ValueError(
            "contaminants.bwa_index must be true or false."
        )

    if bwa_index and not concat:
        raise ValueError(
            "BWA-MEM2 indexing requires a non-empty concat list."
        )

    # Resolve all configured references independently of download status.
    lookup = {}

    for group, block in contaminants["contamination_sources"].items():

        # Standalone references.
        if "enabled" in block or "url" in block:

            entries = [
                (group, group)
            ]

        # Grouped references.
        else:

            entries = [
                (f"{group}.{name}", name)
                for name in block
            ]

        for identifier, name in entries:

            if identifier in lookup:
                raise ValueError(
                    f"Ambiguous contamination reference: {identifier}"
                )

            lookup[identifier] = f"{group}/{name}"

    # Resolve selected catalogue FASTA files.
    inputs: List[str] = []

    for identifier in concat:

        if identifier not in lookup:
            raise ValueError(
                f"Unknown contamination reference: {identifier}. "
                f"Available references: {list(lookup)}"
            )

        source = lookup[identifier]

        fasta = (
            contamination_dir
            / "sources"
            / f"{source}.fasta"
        )

        # Disabled references are permitted if already downloaded.
        if source not in sources and not fasta.is_file():
            raise ValueError(
                f"Reference '{identifier}' is disabled and missing: "
                f"{fasta}. Enable its download or remove it from concat."
            )

        inputs.append(str(fasta))

    # Concatenated reference catalogue.
    catalogue = str(
        contamination_dir / "contamination_sources.fasta"
    )

    # BWA-MEM2 index files.
    index_files: List[str] = []

    if bwa_index:

        index_files = [
            f"{catalogue}{suffix}"
            for suffix in INDEX_SUFFIXES
        ]

    return inputs, catalogue, index_files

################################################################################
# CONTAMINATION DATABASE OUTPUTS
################################################################################

def contaminants_outputs(
    database_root: Path,
    config: dict,
) -> List[str]:
    """Return requested contamination database resources."""

    sources = selected_sources(config)

    concat_inputs, catalogue, index_files = catalogue_plan(
        database_root=database_root,
        config=config,
        sources=sources,
    )

    outputs: List[str] = []

    # Individual contamination reference FASTA files.
    for source in sources:

        outputs.append(
            str(
                database_root
                / "Contamination"
                / "sources"
                / f"{source}.fasta"
            )
        )

    # Concatenated contamination reference catalogue.
    if concat_inputs:

        outputs.append(catalogue)

    # BWA-MEM2 index files.
    outputs.extend(index_files)

    return outputs
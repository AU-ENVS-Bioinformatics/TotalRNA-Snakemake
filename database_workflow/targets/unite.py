"""Plan UNITE targets offline."""

import re

from datetime import datetime
from pathlib import Path
from typing import List


################################################################################
# UNITE DATABASE DIRECTORY
################################################################################

def unite_directory(
    database_root: Path,
    config: dict,
) -> Path:
    """Return the version-specific UNITE directory."""

    version = config["unite"]["version"]
    release = config["unite"].get("release")

    if not isinstance(version, str) or not re.fullmatch(
        r"[0-9]+\.[0-9]+",
        version,
    ):
        raise ValueError(
            'Use a quoted unite.version such as "10.2"'
        )

    root = database_root / "UNITE" / version

    if release is None:
        return root

    if not isinstance(release, str) or not re.fullmatch(
        r"\d{2}\.\d{2}\.\d{4}",
        release,
    ):
        raise ValueError(
            "Use DD.MM.YYYY or null for unite.release"
        )

    datetime.strptime(release, "%d.%m.%Y")

    return root / release


################################################################################
# UNITE DATABASE OUTPUTS
################################################################################

def unite_outputs(
    database_root: Path,
    config: dict,
) -> List[str]:
    """Return requested UNITE database resources."""

    root = unite_directory(database_root, config)

    unite = config["unite"]

    fungi = unite.get("references", {}).get("fungi", True)
    blast = unite.get("blastdb", False)

    if not isinstance(fungi, bool) or not isinstance(blast, bool):
        raise ValueError(
            "Use true or false for fungi and blastdb"
        )

    if not fungi:

        if blast:
            raise ValueError(
                "unite.blastdb requires unite.references.fungi"
            )

        return []

    outputs: List[str] = []

    # Fungal FASTA reference.
    outputs.append(
        str(root / "fasta" / "sh_general_release_dynamic.fasta")
    )

    # Original downloaded filename.
    outputs.append(
        str(root / "fasta" / "source_filename.txt")
    )

    # Fungal nucleotide BLAST database.
    if blast:

        outputs.append(
            str(root / "blast_db")
        )

    return outputs
"""PR2 SSU mothur FASTA and taxonomy targets."""

from pathlib import Path
from typing import List

from scripts.pr2_download import normalize, resolve, resolve_release


################################################################################
# RESOLVE PR2 DATABASE VERSION
################################################################################

def pr2_version(
    config: dict,
) -> str:
    """Resolve the requested tag before expanding output paths."""

    requested = config["pr2"]["version"]

    if requested is None or requested == "latest":

        requested = resolve_release()["tag_name"]

    return normalize(requested)


################################################################################
# PR2 DATABASE OUTPUTS
################################################################################

def pr2_outputs(
    database_root: Path,
    config: dict,
) -> List[str]:
    """Return compressed and decompressed PR2 resources."""

    version = pr2_version(config)

    outputs: List[str] = []

    for kind in ("fasta", "tax"):

        _, relative_path = resolve(
            version=version,
            kind=kind,
        )

        archive = database_root / relative_path

        # Compressed reference.
        outputs.append(
            str(archive)
        )

        # Decompressed reference.
        outputs.append(
            str(archive.with_suffix(""))
        )

    return outputs
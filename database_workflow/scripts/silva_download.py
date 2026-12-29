#!/usr/bin/env python3

"""
Download and verify SILVA reference database resources.

Supported resources:
    - SSU reference FASTA
    - LSU reference FASTA
    - Prebuilt SSU Kraken2 database archive

The script can be executed independently or through Snakemake.
"""

import argparse
import hashlib
import logging
import re
import shlex
import subprocess
import sys

from pathlib import Path
from tempfile import TemporaryDirectory
from typing import Optional, Sequence, Tuple


################################################################################
# CONSTANTS
################################################################################

SILVA_BASE_URL = (
    "https://www.arb-silva.de/fileadmin/silva_databases"
)

DEFAULT_KRAKEN_VERSION = "2.1.6"


################################################################################
# LOGGING
################################################################################

def setup_logging() -> None:
    """Configure timestamped execution logging."""

    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s [%(levelname)s] %(message)s",
        datefmt="%Y-%m-%d %H:%M:%S",
    )


################################################################################
# ARGUMENT PARSING
################################################################################

def parse_arguments(
    argv: Optional[Sequence[str]] = None,
) -> argparse.Namespace:
    """Parse command-line arguments."""

    parser = argparse.ArgumentParser(
        description="Download and verify SILVA database resources.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )

    parser.add_argument(
        "--version",
        type=str,
        required=True,
        help="SILVA database release, e.g. 138.2.",
    )

    parser.add_argument(
        "--resource",
        type=str,
        choices=["fasta", "kraken"],
        required=True,
        help="SILVA resource to download.",
    )

    parser.add_argument(
        "--marker",
        type=str,
        choices=["SSU", "LSU"],
        default="SSU",
        help="Ribosomal RNA marker.",
    )

    parser.add_argument(
        "--kraken-version",
        type=str,
        default=DEFAULT_KRAKEN_VERSION,
        help="Kraken2 database release.",
    )

    parser.add_argument(
        "--db-root",
        type=Path,
        default=Path("databases"),
        help="Root directory for database installation.",
    )

    parser.add_argument(
        "--retries",
        type=int,
        default=5,
        help="Number of download retries.",
    )

    modes = parser.add_mutually_exclusive_group()

    modes.add_argument(
        "--print-url",
        action="store_true",
        help="Print the resolved download URL and exit.",
    )

    modes.add_argument(
        "--check",
        action="store_true",
        help="Check resource availability without downloading the archive.",
    )

    modes.add_argument(
        "--force",
        action="store_true",
        help="Replace an existing resource after successful verification.",
    )

    return parser.parse_args(argv)


################################################################################
# VERSION VALIDATION
################################################################################

def validate_version(version: str) -> str:
    """Validate a numeric software or database release identifier."""

    if not isinstance(version, str):
        raise ValueError(
            "Database versions must be provided as strings."
        )

    if not re.fullmatch(r"[0-9]+(?:\.[0-9]+)*", version):
        raise ValueError(
            f"Invalid version identifier: {version}"
        )

    return version


################################################################################
# RESOURCE RESOLUTION
################################################################################

def resolve(
    version: str,
    resource: str,
    marker: str,
    kraken_version: str = DEFAULT_KRAKEN_VERSION,
) -> Tuple[str, Path]:
    """
    Resolve the download URL and relative installation path.

    Returns
    -------
    tuple[str, Path]
        Official download URL and relative output path.
    """

    version = validate_version(version)

    release_url = (
        f"{SILVA_BASE_URL}/release_{version}"
    )

    if marker not in {"SSU", "LSU"}:
        raise ValueError(
            f"Unsupported SILVA marker: {marker}"
        )

    if resource == "fasta":

        filename = (
            f"SILVA_{version}_{marker}Ref_NR99"
            "_tax_silva_trunc.fasta.gz"
        )

        url = (
            f"{release_url}/Exports/{filename}"
        )

        relative_path = (
            Path("SILVA")
            / version
            / marker
            / "fasta"
            / filename
        )

    elif resource == "kraken":

        if marker != "SSU":
            raise ValueError(
                "Kraken2 downloads currently support SSU only."
            )

        kraken_version = validate_version(kraken_version)

        archive_version = version.replace(".", "_")

        filename = (
            f"SILVA_{archive_version}_k2db.tgz"
        )

        url = (
            f"{release_url}/Kraken2/"
            f"{kraken_version}/{marker}/{filename}"
        )

        relative_path = (
            Path("SILVA")
            / version
            / marker
            / "kraken"
            / kraken_version
            / filename
        )

    else:
        raise ValueError(
            f"Unsupported SILVA resource: {resource}"
        )

    return url, relative_path

################################################################################
# DOWNLOAD
################################################################################

def download_file(
    url: str,
    output: Path,
    retries: int = 5,
) -> None:
    """Download a file using curl with visible progress reporting."""

    if retries < 0:
        raise ValueError(
            "Number of retries must be zero or greater."
        )

    command = [
        "curl",
        "--fail",
        "--location",
        "--show-error",
        "--retry", str(retries),
        "--retry-delay", "10",
        "--connect-timeout", "30",
        "--output", str(output),
        url,
    ]

    logging.info("Downloading: %s", url)

    logging.info(
        "Executing command: %s",
        shlex.join(command),
    )

    subprocess.run(
        command,
        check=True,
    )

    file_size_mb = output.stat().st_size / (1024 ** 2)

    logging.info(
        "Download completed: %s (%.2f MiB)",
        output.name,
        file_size_mb,
    )

################################################################################
# RESOURCE AVAILABILITY
################################################################################

def check_resource(
    url: str,
) -> None:
    """Check whether the requested resource is available."""

    command = [
        "curl",
        "--fail",
        "--location",
        "--silent",
        "--show-error",
        "--head",
        "--connect-timeout", "30",
        url,
    ]

    subprocess.run(
        command,
        check=True,
    )

    logging.info("Resource available: %s", url)


################################################################################
# CHECKSUM VALIDATION
################################################################################

def read_md5(
    checksum_file: Path,
) -> str:
    """Read the expected MD5 checksum from a SILVA checksum file."""

    content = checksum_file.read_text(
        encoding="utf-8"
    ).strip().split()

    if not content:
        raise ValueError(
            f"Empty checksum file: {checksum_file}"
        )

    expected_md5 = content[0].lower()

    if not re.fullmatch(r"[a-f0-9]{32}", expected_md5):
        raise ValueError(
            f"Invalid MD5 checksum: {expected_md5}"
        )

    return expected_md5


def calculate_md5(
    filepath: Path,
    chunk_size: int = 1024 * 1024,
) -> str:
    """Calculate the MD5 checksum without loading the file into memory."""

    checksum = hashlib.md5()

    with filepath.open("rb") as handle:

        for chunk in iter(
            lambda: handle.read(chunk_size),
            b"",
        ):
            checksum.update(chunk)

    return checksum.hexdigest()


def verify_md5(
    filepath: Path,
    expected_md5: str,
) -> None:
    """Verify a downloaded resource against its published MD5."""

    logging.info("Verifying checksum: %s", filepath)

    observed_md5 = calculate_md5(filepath)

    if observed_md5 != expected_md5:
        raise ValueError(
            f"Checksum mismatch for {filepath}\n"
            f"Expected: {expected_md5}\n"
            f"Observed: {observed_md5}"
        )

    logging.info("MD5 verification successful: %s", observed_md5)


################################################################################
# RESOURCE INSTALLATION
################################################################################

def download_silva(
    url: str,
    output: Path,
    retries: int = 5,
    force: bool = False,
) -> None:
    """
    Download and verify a SILVA resource.

    Temporary files are stored in the destination directory.
    The final output is published only after checksum verification.
    """

    output.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    checksum_url = f"{url}.md5"

    with TemporaryDirectory(
        dir=output.parent,
        prefix=".silva_download_",
    ) as temporary_directory:

        temporary_dir = Path(temporary_directory)

        temporary_file = temporary_dir / output.name

        checksum_file = temporary_dir / f"{output.name}.md5"

        # Retrieve the official checksum.
        download_file(
            url=checksum_url,
            output=checksum_file,
            retries=retries,
        )

        expected_md5 = read_md5(checksum_file)

        logging.info("Published MD5: %s", expected_md5)

        # Verify an existing installation when executed independently.
        if output.exists() and not force:

            logging.info("Existing resource found: %s", output)

            verify_md5(
                filepath=output,
                expected_md5=expected_md5,
            )

            logging.info("Existing resource is valid.")

            return

        # Download the requested resource.
        download_file(
            url=url,
            output=temporary_file,
            retries=retries,
        )

        # Validate before publishing the final file.
        verify_md5(
            filepath=temporary_file,
            expected_md5=expected_md5,
        )

        temporary_file.replace(output)

        logging.info("Resource successfully saved: %s", output)


################################################################################
# MAIN
################################################################################

def main(
    argv: Optional[Sequence[str]] = None,
) -> int:
    """Execute the SILVA download workflow."""

    args = parse_arguments(argv)

    setup_logging()

    try:

        url, relative_path = resolve(
            version=args.version,
            resource=args.resource,
            marker=args.marker,
            kraken_version=args.kraken_version,
        )

        output = (
            args.db_root.expanduser().resolve()
            / relative_path
        )

        if args.print_url:
            print(url)
            return 0

        logging.info("SILVA version: %s", args.version)
        logging.info("Resource: %s", args.resource)
        logging.info("Marker: %s", args.marker)
        logging.info("Source: %s", url)
        logging.info("Destination: %s", output)

        if args.resource == "kraken":
            logging.info(
                "Kraken2 version: %s",
                args.kraken_version,
            )

        if args.check:

            check_resource(url)
            check_resource(f"{url}.md5")

            return 0

        download_silva(
            url=url,
            output=output,
            retries=args.retries,
            force=args.force,
        )

        return 0

    except (
        ValueError,
        OSError,
        subprocess.CalledProcessError,
    ) as error:

        logging.error("%s", error)

        return 1


if __name__ == "__main__":
    sys.exit(main())
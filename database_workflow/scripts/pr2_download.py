#!/usr/bin/env python3
"""Download the PR2 SSU mothur FASTA and taxonomy archives. Requires curl."""
import argparse
import gzip
import hashlib
import json
import re
import subprocess
import sys
import tempfile
from pathlib import Path

REPO = "pr2database/pr2database"
API = f"https://api.github.com/repos/{REPO}/releases"
KINDS = ("fasta", "tax")
CURL = ["curl", "-fsSL", "--retry", "4", "--connect-timeout", "30",
        "--proto", "=https", "--proto-redir", "=https"]


def normalize(version):
    if not isinstance(version, str) or not re.fullmatch(r"v?[0-9]+(?:\.[0-9]+)+", version):
        raise ValueError('Expected a numeric PR2 version such as "5.1.1"')
    return version.removeprefix("v")


def resolve_release(version=None):
    """Fetch one GitHub release. None selects GitHub's latest stable release."""
    latest = version is None or version == "latest"
    endpoint = "latest" if latest else "tags/v" + normalize(version)
    result = subprocess.run(
        CURL + ["--max-time", "60", "-H", "Accept: application/vnd.github+json",
                "--", f"{API}/{endpoint}"], capture_output=True, text=True,
    )
    if result.returncode:
        raise RuntimeError(f"GitHub lookup failed ({endpoint}): {result.stderr.strip()}")
    release = json.loads(result.stdout)
    actual = normalize(release["tag_name"])
    if release.get("draft") or release.get("prerelease"):
        raise ValueError("Expected a published stable PR2 release")
    if not latest and actual != normalize(version):
        raise ValueError(f"Requested {version}, received {actual}")
    return release


def resolve_assets(release):
    """Require one matched pair of mothur archives from the same release."""
    assets = {}
    for kind in KINDS:
        suffix = f"_SSU_mothur.{kind}.gz"
        matches = [a for a in release["assets"] if a["name"].endswith(suffix)]
        if len(matches) != 1:
            raise ValueError(f"{release['tag_name']}: expected one {suffix}, found {len(matches)}")
        asset = matches[0]
        assets[kind] = dict(filename=asset["name"], url=asset["browser_download_url"],
                            size=asset["size"], digest=asset.get("digest"))
    if assets["fasta"]["filename"][:-9] != assets["tax"]["filename"][:-7]:
        raise ValueError("The FASTA and taxonomy archive names have different prefixes")
    return assets


def resolve(version, kind):
    """Existing targets/pr2.py interface. Pinned output paths resolve offline."""
    if kind not in KINDS:
        raise ValueError("Expected fasta or tax")
    if version is None or version == "latest":
        release = resolve_release()
        version = normalize(release["tag_name"])
        url = resolve_assets(release)[kind]["url"]
    else:
        version = normalize(version)
        url = None
    filename = f"pr2_version_{version}_SSU_mothur.{kind}.gz"
    relative = Path("PR2") / version / "SSU" / "mothur" / filename
    return url or f"https://github.com/{REPO}/releases/download/v{version}/{filename}", relative


def verify(path, asset, kind):
    if path.stat().st_size != asset["size"]:
        raise ValueError(f"Size mismatch for {path.name}")
    digest = asset["digest"]
    if digest and digest.startswith("sha256:"):
        sha = hashlib.sha256()
        with path.open("rb") as stream:
            for block in iter(lambda: stream.read(1024 * 1024), b""):
                sha.update(block)
        if "sha256:" + sha.hexdigest() != digest.lower():
            raise ValueError(f"SHA256 mismatch for {path.name}")
    else:
        print(f"No SHA256 supplied for {path.name}", file=sys.stderr)
    with gzip.open(path, "rb") as stream:
        first = stream.readline()
        if kind == "fasta" and not first.startswith(b">"):
            raise ValueError("Missing FASTA header")
        if kind == "tax" and len(first.split(None, 1)) != 2:
            raise ValueError("Expected a sequence ID and lineage")
        while stream.read(1024 * 1024):
            pass  # Verify the gzip CRC through EOF.


def download(dest, asset, kind, force=False):
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and not force:
        verify(dest, asset, kind)
        print(f"Verified existing file: {dest}")
        return
    with tempfile.TemporaryDirectory(dir=dest.parent) as tmp:
        archive = Path(tmp) / dest.name
        subprocess.run(CURL + ["--output", str(archive), "--", asset["url"]], check=True)
        verify(archive, asset, kind)
        archive.replace(dest)
    print(f"Verified and saved: {dest}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--version", default="latest", help="latest (default), 5.1.1 or v5.1.1")
    parser.add_argument("--resource", choices=(*KINDS, "both"), default="both")
    parser.add_argument("--db-root", type=Path, default=Path.cwd())
    parser.add_argument("--lookup-only", action="store_true", help="Inspect GitHub metadata only")
    parser.add_argument("--force", action="store_true", help="Replace existing files after verification")
    args = parser.parse_args()
    release = resolve_release(args.version)
    version = normalize(release["tag_name"])
    assets = resolve_assets(release)
    print(f"PR2 release: {release['tag_name']}", flush=True)
    for kind in KINDS if args.resource == "both" else (args.resource,):
        asset = assets[kind]
        _, relative = resolve(version, kind)
        dest = args.db_root.expanduser().resolve() / relative
        print(f"{kind}: {asset['url']}\nDestination: {dest}", flush=True)
        if not args.lookup_only:
            download(dest, asset, kind, args.force)


if __name__ == "__main__":
    try:
        main()
    except (ValueError, KeyError, OSError, EOFError, RuntimeError, subprocess.CalledProcessError) as error:
        sys.exit(f"PR2 error: {error}")

import argparse
import shutil
import tarfile
import tempfile
from pathlib import Path
from urllib.request import urlopen
import json
import sys
from typing import NamedTuple
from urllib.parse import urlsplit


class Release(NamedTuple):
    date: str
    doi: str
    records: int

import re
from datetime import date
from html.parser import HTMLParser

REPOSITORY = "https://unite.ut.ee/repository.php"


class Rows(HTMLParser):
    def __init__(self):
        super().__init__()
        self.rows = []
        self.cell = None
        self.row = []

    def handle_starttag(self, tag, attrs):
        if tag == "tr":
            self.row = []
        elif tag == "td":
            self.cell = []

    def handle_data(self, text):
        if self.cell is not None:
            self.cell.append(text)

    def handle_endtag(self, tag):
        if tag == "td" and self.cell is not None:
            self.row.append(" ".join("".join(self.cell).split()))
            self.cell = None
        elif tag == "tr":
            self.rows.append(self.row)


def resolve(version: str, requested_date=None) -> Release:
    print("Repository:", REPOSITORY, flush=True)
    table = Rows()
    with urlopen(REPOSITORY, timeout=60) as response:
        table.feed(response.read().decode("utf-8"))
    table.close()
    matches = []
    for row in table.rows:
        if len(row) < 8 or row[0] != version or row[2] != "Fungi":
            continue
        if "UNITE general FASTA release for Fungi." not in row[7]:
            continue
        doi = re.fullmatch(r"https?://(?:dx\.)?doi\.org/(10\.\d+/BIO/\d+)", row[6])
        if doi:
            records = sum(int(x.replace(" ", "")) for x in row[3:5])
            matches.append(Release(date.fromisoformat(row[1]).strftime("%d.%m.%Y"), doi[1], records))
    dates = sorted({item.date for item in matches}, key=lambda d: d.split(".")[::-1])
    if dates:
        chosen = requested_date or dates[-1]
        print("Available dates:", ", ".join(dates), "Selected:", chosen)
        matches = [item for item in matches if item.date == chosen]
    if len(matches) != 1:
        raise ValueError(f"Expected one standard fungal FASTA for {version}, found {len(matches)}. Check the UNITE table.")
    return matches[0]

def archive_url(release: Release, metadata: dict) -> str:
    matches = [
        item["attributes"] for item in metadata["data"]
        if item["attributes"]["identifier"] == release.doi
        and item["attributes"]["title"] == "UNITE general FASTA release for Fungi"
    ]
    if len(matches) != 1:
        raise ValueError(f"Expected one standard fungal record for {release.doi}")
    urls = [
        media["url"] for media in matches[0]["media"]
        if media["name"] == f"sh_general_release_{release.date}.tgz"
    ]
    if len(urls) != 1 or urlsplit(urls[0]).scheme != "https":
        raise ValueError(f"Missing or ambiguous HTTPS archive for {release.doi}")
    return urls[0]


def main():
    parser = argparse.ArgumentParser(description="Resolve or download UNITE fungal ITS FASTA.")
    parser.add_argument("--version", required=True)
    parser.add_argument("--date", help="Pin DD.MM.YYYY, default newest matching release")
    parser.add_argument("--lookup-only", action="store_true", help="Print metadata without downloading the archive")
    parser.add_argument("--output-dir", type=Path, default=Path.cwd())
    args = parser.parse_args()

    release = resolve(args.version, args.date)
    filename = f"sh_general_release_dynamic_{release.date}.fasta"
    api = f"https://api.plutof.ut.ee/v1/public/dois/?identifier={release.doi}"
    print(f"Version: {args.version}\nDOI (UNITE repository): {release.doi}\nAPI request: {api}", flush=True)

    # Step 2. Ask PlutoF for the metadata associated with this DOI.
    with urlopen(api, timeout=60) as response:
        metadata = json.load(response)

    # Step 3. Read the matching archive URL from the metadata's media list.
    url = archive_url(release, metadata)
    print(f"Archive URL (PlutoF): {url}\nFASTA: {filename}", flush=True)
    if args.lookup_only:
        return

    # Step 4. Download the archive and extract only the exact standard FASTA.
    folder = args.output_dir.expanduser()
    folder.mkdir(parents=True, exist_ok=True)
    target = folder / filename
    if target.exists():
        raise FileExistsError(f"Already present: {target}")
    with tempfile.TemporaryDirectory(dir=folder) as work:
        archive = Path(work) / "unite.tgz"
        fasta = Path(work) / filename
        with urlopen(url, timeout=120) as response, archive.open("wb") as out:
            shutil.copyfileobj(response, out)
        with tarfile.open(archive, "r:gz") as tar:
            member = tar.getmember(filename)
            if not member.isfile():
                raise ValueError(f"Expected a regular file: {filename}")
            with tar.extractfile(member) as source, fasta.open("wb") as out:
                shutil.copyfileobj(source, out)
        with fasta.open("rb") as source:
            count = sum(line.startswith(b">") for line in source)
        if count != release.records:
            raise ValueError(f"Expected {release.records} records, found {count}")
        fasta.rename(target)
    print(f"Saved {count:,} sequences to {target}")


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, KeyError, tarfile.TarError) as error:
        sys.exit(f"UNITE error: {error}")

"""Download the public processed GSE72094 matrix and its GPL15048 probe table."""

import argparse
import gzip
import io
from pathlib import Path
from shutil import copyfileobj
from urllib.request import urlopen


MATRIX = "GSE72094_series_matrix.txt.gz"
PLATFORM = "GPL15048_probes.tsv"
MATRIX_URL = f"https://ftp.ncbi.nlm.nih.gov/geo/series/GSE72nnn/GSE72094/matrix/{MATRIX}"
PLATFORM_URL = "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL15nnn/GPL15048/soft/GPL15048_family.soft.gz"
JAPAN_MATRIX = "GSE31210_series_matrix.txt.gz"
JAPAN_MATRIX_URL = f"https://ftp.ncbi.nlm.nih.gov/geo/series/GSE31nnn/GSE31210/matrix/{JAPAN_MATRIX}"
JAPAN_PLATFORM = "GPL570.annot.gz"
JAPAN_PLATFORM_URL = f"https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL570/annot/{JAPAN_PLATFORM}"


def extract_probe_table(source, destination):
    with gzip.GzipFile(fileobj=source) as gzipped, io.TextIOWrapper(gzipped, encoding="utf-8") as text:
        for line in text:
            if line.strip() == "!platform_table_begin":
                break
        else:
            raise ValueError("The GPL15048 SOFT file has no probe table")
        staging = destination.with_suffix(".part")
        with staging.open("w", encoding="utf-8", newline="") as output:
            for line in text:
                if line.strip() == "!platform_table_end":
                    break
                output.write(line)
            else:
                raise ValueError("The GPL15048 probe table is truncated")
        staging.replace(destination)


def download(url, destination):
    if destination.exists():
        return
    staging = destination.with_suffix(".part")
    with urlopen(url, timeout=75) as source, staging.open("wb") as output:
        copyfileobj(source, output, length=2**20)
    staging.replace(destination)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--japan", action="store_true", help="Also download GSE31210 and GPL570 annotations")
    args = parser.parse_args()
    args.directory.mkdir(parents=True, exist_ok=True)
    download(MATRIX_URL, args.directory / MATRIX)
    platform = args.directory / PLATFORM
    if not platform.exists():
        with urlopen(PLATFORM_URL, timeout=75) as source:
            extract_probe_table(source, platform)
    if args.japan:
        download(JAPAN_PLATFORM_URL, args.directory / JAPAN_PLATFORM)
        download(JAPAN_MATRIX_URL, args.directory / JAPAN_MATRIX)


if __name__ == "__main__":
    main()

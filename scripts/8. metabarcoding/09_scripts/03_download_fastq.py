
#!/usr/bin/env python3

import csv
import hashlib
import shutil
import time
from pathlib import Path
from urllib.request import Request, urlopen

MANIFEST = Path("01_metadata/03_selected_samples.tsv")
OUTPUT = Path("02_raw_data")
OUTPUT.mkdir(parents=True, exist_ok=True)

CHUNK_SIZE = 1024 * 1024
MAX_ATTEMPTS = 3


def md5_checksum(path):
    digest = hashlib.md5()

    with path.open("rb") as handle:
        for chunk in iter(
            lambda: handle.read(CHUNK_SIZE), b""
        ):
            digest.update(chunk)

    return digest.hexdigest()


def verify_file(path, expected_size, expected_md5):
    if not path.is_file():
        return False

    if path.stat().st_size != expected_size:
        return False

    return md5_checksum(path).lower() == expected_md5.lower()


def download_file(url, destination, size, checksum):
    if verify_file(destination, size, checksum):
        print(f"  VERIFIED (existing): {destination.name}")
        return

    temporary = destination.with_name(destination.name + ".part")

    for attempt in range(1, MAX_ATTEMPTS + 1):
        print(f"  Download attempt {attempt}: {destination.name}")

        try:
            temporary.unlink(missing_ok=True)

            request = Request(
                url,
                headers={"User-Agent": "MetabarcodingPilot/1.0"}
            )

            with urlopen(request, timeout=120) as response:
                with temporary.open("wb") as out:
                    shutil.copyfileobj(response, out, CHUNK_SIZE)

            if not verify_file(temporary, size, checksum):
                raise ValueError(
                    "File size or MD5 checksum mismatch"
                )

            temporary.replace(destination)

            print(f"  VERIFIED: {destination.name}")
            return

        except Exception as error:
            print(f"  ERROR: {error}")
            temporary.unlink(missing_ok=True)

            if attempt < MAX_ATTEMPTS:
                time.sleep(3)

    raise RuntimeError(
        f"Download failed after {MAX_ATTEMPTS} attempts: "
        f"{destination.name}"
    )


with MANIFEST.open(newline="") as handle:
    samples = list(csv.DictReader(handle, delimiter="\t"))

if not samples:
    raise RuntimeError("Selected-sample manifest is empty.")

jobs = []

for sample in samples:
    run = sample["run_accession"].strip()

    urls = sample["fastq_ftp"].split(";")
    checksums = sample["fastq_md5"].split(";")
    sizes = sample["fastq_bytes"].split(";")

    if not (
        len(urls) == len(checksums) == len(sizes) == 2
    ):
        raise ValueError(f"Incomplete FASTQ metadata: {run}")

    for mate, (url, checksum, size) in enumerate(
        zip(urls, checksums, sizes), start=1
    ):
        url = url.strip()
        checksum = checksum.strip().lower()
        size = int(size.strip())

        if not url.startswith(
            ("ftp.sra.ebi.ac.uk/", "https://")
        ):
            raise ValueError(f"Unexpected URL: {url}")

        if url.startswith("ftp.sra.ebi.ac.uk/"):
            url = "https://" + url

        filename = url.rsplit("/", 1)[-1]
        expected_name = f"{run}_{mate}.fastq.gz"

        if filename != expected_name:
            raise ValueError(
                f"Unexpected FASTQ filename: {filename}"
            )

        if len(checksum) != 32:
            raise ValueError(f"Invalid MD5 metadata: {run}")

        jobs.append((
            url,
            OUTPUT / filename,
            size,
            checksum
        ))

required_bytes = sum(job[2] for job in jobs)
free_bytes = shutil.disk_usage(OUTPUT).free

if free_bytes < required_bytes * 3:
    raise RuntimeError(
        "Insufficient free disk space for safe downloading."
    )

print(f"Samples: {len(samples)}")
print(f"FASTQ files: {len(jobs)}")
print(f"Compressed data: {required_bytes / 1024**2:.1f} MiB")

for index, (url, path, size, checksum) in enumerate(
    jobs, start=1
):
    print(f"\n[{index}/{len(jobs)}]")
    download_file(url, path, size, checksum)

print("\nDOWNLOAD COMPLETE")
print("All FASTQ files passed size and MD5 verification.")


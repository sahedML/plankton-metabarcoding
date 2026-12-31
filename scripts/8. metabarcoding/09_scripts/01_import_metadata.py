
#!/usr/bin/env python3

import csv
import json
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import urlopen

PROJECT = "PRJNA413654"
OUTPUT = Path("01_metadata")
OUTPUT.mkdir(parents=True, exist_ok=True)

fields = [
    "run_accession",
    "study_accession",
    "sample_accession",
    "secondary_sample_accession",
    "experiment_accession",
    "experiment_title",
    "sample_title",
    "sample_description",
    "library_name",
    "library_strategy",
    "library_layout",
    "instrument_platform",
    "instrument_model",
    "fastq_ftp",
    "fastq_md5",
    "fastq_bytes",
    "read_count",
    "base_count",
    "collection_date",
    "country",
    "environment_biome",
    "environment_feature",
    "environment_material",
]

params = urlencode({
    "result": "read_run",
    "query": f"study_accession={PROJECT}",
    "fields": ",".join(fields),
    "format": "json",
    "limit": 0,
})

url = "https://www.ebi.ac.uk/ena/portal/api/search?" + params

print(f"Retrieving metadata for {PROJECT}...")

with urlopen(url, timeout=120) as response:
    records = json.load(response)

if not records:
    raise RuntimeError("No records returned from ENA.")

def save_tsv(filename, rows):
    with open(OUTPUT / filename, "w", newline="") as f:
        writer = csv.DictWriter(
            f,
            fieldnames=fields,
            delimiter="\t",
            extrasaction="ignore",
        )
        writer.writeheader()
        writer.writerows(rows)

save_tsv("01_all_runs.tsv", records)

def is_candidate(record):
    description = " ".join(
        str(record.get(field) or "")
        for field in (
            "experiment_title",
            "sample_title",
            "sample_description",
            "library_name",
        )
    ).lower()

    return (
        "18s" in description
        or "eukaryot" in description
        or "euk_" in description
    )

candidates = [
    record for record in records
    if is_candidate(record)
    and record.get("library_layout") == "PAIRED"
]

save_tsv("02_candidate_18S_runs.tsv", candidates)

print(f"Total sequencing runs: {len(records)}")
print(f"Candidate paired-end 18S runs: {len(candidates)}")
print("Metadata saved in 01_metadata/")
print("Note: Candidate marker assignments require verification.")


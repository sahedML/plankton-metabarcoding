
#!/usr/bin/env python3

import csv
from collections import defaultdict
from pathlib import Path

INPUT = Path("01_metadata/02_candidate_18S_runs.tsv")
OUTPUT = Path("01_metadata/03_selected_samples.tsv")

with INPUT.open(newline="") as f:
    rows = list(csv.DictReader(f, delimiter="\t"))

selected = defaultdict(list)

for r in rows:
    location = r.get("country", "").strip()
    country = location.split(":", 1)[0].strip()

    if country not in {"Spain", "France", "Andorra"}:
        continue

    urls = r.get("fastq_ftp", "").split(";")
    md5s = r.get("fastq_md5", "").split(";")

    if len(urls) != 2 or len(md5s) != 2:
        continue

    if not all(urls) or not all(md5s):
        continue

    try:
        reads = int(r.get("read_count") or 0)
    except ValueError:
        continue

    if reads < 30000:
        continue

    r["country_name"] = country
    r["lake_name"] = location.split(":", 1)[1].strip()
    r["read_pairs"] = reads

    selected[country].append(r)

final = []

for country in ["Spain", "France", "Andorra"]:
    candidates = sorted(
        selected[country],
        key=lambda r: (
            -r["read_pairs"],
            r["run_accession"]
        )
    )

    used_lakes = set()

    for r in candidates:
        lake = r["lake_name"].casefold()

        if lake in used_lakes:
            continue

        final.append(r)
        used_lakes.add(lake)

        if len(used_lakes) == 4:
            break

fields = [
    "run_accession",
    "library_name",
    "country_name",
    "lake_name",
    "collection_date",
    "read_pairs",
    "fastq_ftp",
    "fastq_md5",
    "fastq_bytes",
]

with OUTPUT.open("w", newline="") as f:
    writer = csv.DictWriter(
        f,
        fieldnames=fields,
        delimiter="\t",
        extrasaction="ignore"
    )
    writer.writeheader()
    writer.writerows(final)

print(f"Selected {len(final)} samples")
print()

for r in final:
    print(
        r["run_accession"],
        "|", r["country_name"],
        "|", r["lake_name"],
        "|", r["read_pairs"], "read pairs"
    )

print(f"\nSaved: {OUTPUT}")

if len(final) != 12:
    print("WARNING: Fewer than 12 eligible samples.")


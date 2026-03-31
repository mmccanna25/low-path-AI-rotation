#!/usr/bin/env python3

import pandas as pd
from Bio import SeqIO
import re
import os

# ======================
# USER INPUTS
# ======================
input_dir = "aligned_fastas"
metadata_dir = "metadata_segments"
output_dir = "dated_fastas"

segments = ["ha", "na", "pb2", "pb1", "pa", "np", "m1", "ns1"]

strain_column = "strain"
date_column = "date"

os.makedirs(output_dir, exist_ok=True)

# ======================
# HELPERS
# ======================
def normalize_strain(name):
    name = name.strip()

    # Remove trailing _X (e.g. _2)
    name = re.sub(r"_\d+$", "", name)

    return name

def normalize_date(date):
    if pd.isna(date) or date == "?":
        return None

    parts = str(date).split("-")
    parts += ["XX", "XX"]
    return "-".join(parts[:3])

# ======================
# MAIN LOOP
# ======================
for seg in segments:
    print(f"\nProcessing segment: {seg.upper()}")

    fasta_path = os.path.join(input_dir, f"aligned_{seg}.fasta")
    metadata_path = os.path.join(metadata_dir, f"metadata_{seg}.tsv")
    output_path = os.path.join(output_dir, f"{seg}_dated.fasta")

    if not os.path.exists(fasta_path):
        print(f"  Skipping {seg}: FASTA not found")
        continue

    if not os.path.exists(metadata_path):
        print(f"  Skipping {seg}: metadata not found")
        continue

    # ======================
    # LOAD METADATA
    # ======================
    metadata = pd.read_csv(metadata_path, sep="\t", dtype=str)

    metadata = metadata.dropna(subset=[strain_column])
    metadata = metadata[metadata[date_column].notna()]
    metadata = metadata[metadata[date_column] != "?"]

    strain_to_date = dict(
        zip(
            metadata[strain_column].apply(normalize_strain),
            metadata[date_column]
        )
    )

    print(f"  Loaded {len(strain_to_date)} strain-date pairs")

    # ======================
    # PROCESS FASTA
    # ======================
    updated_records = []
    missing = []

    for record in SeqIO.parse(fasta_path, "fasta"):
        original_id = record.id

        # Handle pipe-delimited headers
        base_id = original_id.split("|")[0]
        norm_id = normalize_strain(base_id)

        if norm_id in strain_to_date:
            date = normalize_date(strain_to_date[norm_id])

            if date:
                # Remove existing date if present
                new_id = re.sub(r"\|\d{4}-\d{2}-\d{2}", "", norm_id)

                # Add new date
                new_id = f"{new_id}|{date}"

                record.id = new_id
                record.description = ""
        else:
            missing.append(original_id)

        updated_records.append(record)

    # ======================
    # WRITE OUTPUT
    # ======================
    SeqIO.write(updated_records, output_path, "fasta")

    print(f"  Wrote {len(updated_records)} sequences → {output_path}")
    print(f"  Missing dates: {len(missing)}")

    if missing:
        missing_file = os.path.join(output_dir, f"{seg}_missing.txt")
        with open(missing_file, "w") as f:
            for m in missing:
                f.write(m + "\n")

print("\n✅ All segments processed with segment-specific metadata.")
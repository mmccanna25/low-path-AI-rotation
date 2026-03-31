#!/usr/bin/env python3

from Bio import SeqIO
import os
import re

# ======================
# USER INPUTS
# ======================
input_dir = "aligned_fastas"
output_dir = "filtered_fastas"

segments = ["ha", "na", "pb2", "pb1", "pa", "np", "m1", "ns1"]

os.makedirs(output_dir, exist_ok=True)

# ======================
# HELPERS
# ======================
def normalize_strain(name):
    name = name.strip()

    # Remove anything after pipe
    name = name.split("|")[0]

    # Remove trailing _X
    name = re.sub(r"_\d+$", "", name)

    return name

def find_fasta(seg):
    """Auto-detect FASTA file for a segment"""
    for file in os.listdir(input_dir):
        if seg in file.lower() and file.lower().endswith((".fasta", ".fa", ".fna")):
            return os.path.join(input_dir, file)
    return None

# ======================
# STEP 1: COLLECT STRAINS
# ======================
segment_strains = {}

for seg in segments:
    fasta_path = find_fasta(seg)

    if fasta_path is None:
        print(f"❌ No FASTA found for {seg}")
        continue

    strains = set()

    for record in SeqIO.parse(fasta_path, "fasta"):
        strain = normalize_strain(record.id)
        strains.add(strain)

    segment_strains[seg] = strains
    print(f"{seg.upper()}: {len(strains)} strains")

# ======================
# STEP 2: FIND INTERSECTION
# ======================
print("\nFinding shared strains across all segments...")

shared_strains = set.intersection(*segment_strains.values())

print(f"✅ Shared strains: {len(shared_strains)}")

# Save list (very useful)
with open(os.path.join(output_dir, "shared_strains.txt"), "w") as f:
    for s in sorted(shared_strains):
        f.write(s + "\n")

# ======================
# STEP 3: FILTER FASTAS
# ======================
for seg in segments:
    fasta_path = find_fasta(seg)

    if fasta_path is None:
        continue

    output_path = os.path.join(output_dir, f"{seg}_dated.fasta")

    kept = []
    removed = 0

    for record in SeqIO.parse(fasta_path, "fasta"):
        strain = normalize_strain(record.id)

        if strain in shared_strains:
            # Clean header to just strain name (IMPORTANT for TreeSort)
            record.id = strain
            record.description = ""
            kept.append(record)
        else:
            removed += 1

    SeqIO.write(kept, output_path, "fasta")

    print(f"\n{seg.upper()}:")
    print(f"  Kept: {len(kept)}")
    print(f"  Removed: {removed}")

print("\n🎉 Done. Filtered FASTAs are TreeSort-ready.")
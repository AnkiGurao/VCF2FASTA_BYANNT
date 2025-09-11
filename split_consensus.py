import os
import argparse
from Bio import SeqIO

# Define all valid nucleotide characters (IUPAC codes included)
VALID_BASES = set("ATCGRYSWKMBVDHNatcgryswkmbvdhn-")  # Include '-' as valid for deletions

def parse_regions_file(regions_file):
    regions = []
    with open(regions_file, "r") as f:
        for line in f:
            parts = line.strip().split()
            if len(parts) >= 4:
                chrom = parts[0]
                start = int(parts[1])
                end = int(parts[2])
                name = parts[3]
                regions.append((chrom, start, end, name))
    return regions

def extract_region_with_iupac(seq, start, end):
    """
    Extract a region from the sequence, treating all valid IUPAC bases and deletions ('-') as nucleotides,
    considering insertions (lowercase letters) by subtracting their count from the total length.
    """
    ref_count = 0
    insertion_count = 0
    extracted_seq = ""
    region_length = abs(end - start)

    for char in seq:
        if char in VALID_BASES:
            ref_count += 1  # Count deletions '-' as valid bases too
        if char.islower() and char in VALID_BASES:
            insertion_count += 1  # Count insertions (lowercase bases)

        if ref_count > start and ref_count <= end:
            extracted_seq += char

        if ref_count >= end:
            break

    # Adjust the length by subtracting insertions
    adjusted_length = region_length - insertion_count
    if adjusted_length < 0:
        adjusted_length = 0

    return extracted_seq[:adjusted_length]

def extract_regions(regions, consensus_dir, output_dir):
    for cons_file in os.listdir(consensus_dir):
        if not cons_file.endswith(".fa") and not cons_file.endswith(".fasta"):
            continue
        cons_path = os.path.join(consensus_dir, cons_file)
        cons_record = SeqIO.read(cons_path, "fasta")
        cons_seq = str(cons_record.seq)

        print(f"\nProcessing consensus file: {cons_file}")

        for chrom, start, end, name in regions:
            region_length = abs(end - start)
            extracted_seq = extract_region_with_iupac(cons_seq, start, end)

            if len(extracted_seq) < region_length:
                print(f"  Warning: extracted length {len(extracted_seq)} is shorter than expected {region_length} for {name}")

            output_file = os.path.join(output_dir, f"{os.path.splitext(cons_file)[0]}_{name}.fa")
            with open(output_file, "w") as f_out:
                f_out.write(f">{os.path.splitext(cons_file)[0]}_{name}\n")
                f_out.write(extracted_seq + "\n")

            print(f"  Extracted {name}: {start}-{end} (length {len(extracted_seq)}) to {output_file}")

def main():
    parser = argparse.ArgumentParser(description="Extract regions from consensus sequences using regions.txt coordinates with IUPAC codes.")
    parser.add_argument("--regions_file", required=True, help="Path to regions.txt")
    parser.add_argument("--consensus_dir", required=True, help="Directory with consensus FASTA files")
    parser.add_argument("--output_dir", required=True, help="Directory to save extracted regions")
    args = parser.parse_args()

    if not os.path.exists(args.regions_file):
        print(f"Error: regions file not found: {args.regions_file}")
        return
    if not os.path.exists(args.consensus_dir):
        print(f"Error: consensus directory not found: {args.consensus_dir}")
        return

    os.makedirs(args.output_dir, exist_ok=True)

    print("Parsing regions file...")
    regions = parse_regions_file(args.regions_file)
    print(f"Loaded {len(regions)} regions.")

    extract_regions(regions, args.consensus_dir, args.output_dir)
    print("\nExtraction complete!")

if __name__ == "__main__":
    main()

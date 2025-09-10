import os
import argparse
from Bio import SeqIO, pairwise2
from Bio.pairwise2 import format_alignment

def load_regions(regions_file):
    """Load regions from a BED-like regions file."""
    regions = []
    with open(regions_file, "r") as f:
        for line in f:
            if line.strip() and not line.startswith("#"):
                parts = line.strip().split()
                if len(parts) >= 4:
                    chrom = parts[0]
                    start = int(parts[1])
                    end = int(parts[2])
                    name = parts[3]
                    regions.append((chrom, start, end, name))
    return regions

def extract_region_from_alignment(aln_ref, aln_cons):
    """
    Extract the aligned segment from the consensus sequence based on the reference alignment,
    treating deletions ('-') as normal characters, and adjusting the reference count by
    subtracting the number of inserted lowercase bases.
    """
    ref_pos = 0
    cons_pos = 0
    adjusted_start = None
    adjusted_end = None
    insertion_count = 0  # Count of inserted lowercase characters

    for i in range(len(aln_ref)):
        ref_char = aln_ref[i]
        cons_char = aln_cons[i]

        # Mark start index at the first non-gap character in reference
        if adjusted_start is None and ref_char != '-':
            adjusted_start = cons_pos

        # Count insertions (lowercase letters)
        if cons_char.islower():
            insertion_count += 1

        # Update positions only if characters are not gaps
        if ref_char != '-':
            ref_pos += 1
        if cons_char != '-':
            cons_pos += 1

        # Mark end index at the last non-gap character in reference
        if ref_char != '-':
            adjusted_end = cons_pos

    if adjusted_start is None or adjusted_end is None:
        return ""
    
    # Adjust end by subtracting the count of insertions
    adjusted_end = adjusted_end - insertion_count
    adjusted_end = max(adjusted_start, adjusted_end)  # Ensure valid range
    
    return aln_cons[adjusted_start:adjusted_end]

def extract_regions(regions, consensus_dir, output_dir, verbose=False):
    """Extract regions from consensus sequences based on provided coordinates."""
    for cons_file in os.listdir(consensus_dir):
        if not cons_file.endswith(".fa") and not cons_file.endswith(".fasta"):
            continue
        cons_path = os.path.join(consensus_dir, cons_file)
        cons_record = SeqIO.read(cons_path, "fasta")
        cons_seq = str(cons_record.seq)
        
        print(f"\nProcessing consensus file: {cons_file}")
        
        for chrom, start, end, name in regions:
            # Extract the corresponding reference segment from consensus
            ref_seq = cons_seq[start:end]
            
            # Perform local alignment between reference segment and consensus
            alignments = pairwise2.align.localms(ref_seq, cons_seq, 2, -1, -0.5, -0.1, one_alignment_only=True)
            
            if not alignments:
                print(f"  Warning: No alignment found for region '{name}' ({chrom}:{start}-{end})")
                continue
            
            aln = alignments[0]
            aln_ref = aln.seqA
            aln_cons = aln.seqB
            
            # Extract aligned segment with adjustment
            aligned_segment = extract_region_from_alignment(aln_ref, aln_cons)
            
            if not aligned_segment:
                print(f"  Warning: Could not extract region '{name}' ({chrom}:{start}-{end})")
                continue
            
            output_file = os.path.join(output_dir, f"{os.path.splitext(cons_file)[0]}_{name}.fa")
            with open(output_file, "w") as f_out:
                f_out.write(f">{os.path.splitext(cons_file)[0]}_{name}\n")
                f_out.write(aligned_segment + "\n")
            
            if verbose:
                print(f"  Alignment:\n{format_alignment(*aln)}")
            print(f"  Extracted region '{name}' to {output_file}")

def main():
    parser = argparse.ArgumentParser(description="Extract regions from consensus sequences using regions file.")
    parser.add_argument("--regions_file", required=True, help="BED-like file with regions to extract")
    parser.add_argument("--consensus_dir", required=True, help="Directory with consensus FASTA files")
    parser.add_argument("--output_dir", required=True, help="Directory to save extracted regions")
    parser.add_argument("--verbose", action="store_true", help="Show detailed alignment information")
    args = parser.parse_args()

    # Validate input paths
    if not os.path.exists(args.regions_file):
        print(f"Error: Regions file not found: {args.regions_file}")
        return
    if not os.path.exists(args.consensus_dir):
        print(f"Error: Consensus directory not found: {args.consensus_dir}")
        return

    os.makedirs(args.output_dir, exist_ok=True)

    print("Loading regions...")
    regions = load_regions(args.regions_file)
    if not regions:
        print("Error: No regions found in the file.")
        return
    print(f"Loaded {len(regions)} regions.")

    extract_regions(regions, args.consensus_dir, args.output_dir, verbose=args.verbose)
    print("\nExtraction complete!")

if __name__ == "__main__":
    main()

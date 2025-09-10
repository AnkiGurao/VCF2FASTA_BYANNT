import os
import argparse
from Bio import SeqIO, pairwise2
from Bio.pairwise2 import format_alignment

def load_reference_sequences(reference_dir):
    """Load all gene reference sequences from a directory."""
    gene_refs = {}
    for file in os.listdir(reference_dir):
        if file.endswith(".fasta") or file.endswith(".fa"):
            path = os.path.join(reference_dir, file)
            record = SeqIO.read(path, "fasta")
            gene_name = os.path.splitext(file)[0]
            gene_refs[gene_name] = str(record.seq)
    return gene_refs

def extract_regions(reference_sequences, consensus_dir, output_dir, verbose=False):
    """Align consensus sequences to reference genes and extract regions."""
    for cons_file in os.listdir(consensus_dir):
        if not cons_file.endswith(".fa") and not cons_file.endswith(".fasta"):
            continue
        cons_path = os.path.join(consensus_dir, cons_file)
        cons_record = SeqIO.read(cons_path, "fasta")
        cons_seq = str(cons_record.seq)
        
        print(f"\nProcessing consensus file: {cons_file}")
        
        for gene_name, gene_seq in reference_sequences.items():
            # Perform local alignment
            alignments = pairwise2.align.localms(gene_seq, cons_seq, 2, -1, -0.5, -0.1, one_alignment_only=True)
            
            if not alignments:
                print(f"  Warning: No alignment found for gene '{gene_name}' in {cons_file}")
                continue
            
            aln = alignments[0]
            ref_start = aln.start
            ref_end = aln.end
            aligned_segment = cons_seq[ref_start:ref_end]
            
            # Save the extracted region
            output_file = os.path.join(output_dir, f"{os.path.splitext(cons_file)[0]}_{gene_name}.fa")
            with open(output_file, "w") as f_out:
                f_out.write(f">{os.path.splitext(cons_file)[0]}_{gene_name}\n")
                f_out.write(aligned_segment + "\n")
            
            if verbose:
                print(f"  Alignment details:\n{format_alignment(*aln)}")
            print(f"  Extracted gene '{gene_name}' to {output_file}")

def main():
    parser = argparse.ArgumentParser(description="Extract gene regions by aligning reference sequences to consensus sequences.")
    parser.add_argument("--reference_dir", required=True, help="Directory with reference gene FASTA files")
    parser.add_argument("--consensus_dir", required=True, help="Directory with consensus FASTA files")
    parser.add_argument("--output_dir", required=True, help="Directory to save extracted regions")
    parser.add_argument("--verbose", action="store_true", help="Show detailed alignment information")
    args = parser.parse_args()

    # Validate directories
    for dir_path in [args.reference_dir, args.consensus_dir]:
        if not os.path.exists(dir_path):
            print(f"Error: Directory not found: {dir_path}")
            return

    os.makedirs(args.output_dir, exist_ok=True)

    print("Loading reference sequences...")
    gene_refs = load_reference_sequences(args.reference_dir)
    if not gene_refs:
        print("Error: No reference sequences found.")
        return
    print(f"Loaded {len(gene_refs)} reference sequences.")

    extract_regions(gene_refs, args.consensus_dir, args.output_dir, verbose=args.verbose)
    print("\nExtraction complete!")

if __name__ == "__main__":
    main()

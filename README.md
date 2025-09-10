# VCF2FASTA_BYANNT
CONVERT VCF TO MULTIPLE FASTA BY ANNOTATIONS
Gene-wise Consensus Extraction from Mitochondrial Sequences
Overview
This pipeline extracts gene-wise sequences from multiple consensus mitochondrial FASTA files using per-gene reference FASTA files as guides. It handles insertions, deletions, and SNPs in the consensus sequences, providing gene-specific FASTA outputs for downstream analyses.
-Input Data
-Consensus FASTA sequences
-Insertions are in lowercase
-Deletions are represented as -
-SNPs are incorporated as alternate alleles/reference alleles
-Per-gene reference FASTA files (used as mapping guides)

Note: This workflow does not require a GTF/GFF annotation file.

Approach
-Load per-gene reference sequences from the reference FASTA directory.
-Iterate over each consensus FASTA file:
-Align each gene reference to the consensus sequence using local pairwise alignment.
-Identify the best matching region in the consensus.
-Extract the aligned segment.
-Save the extracted sequences as individual FASTA files, named with the consensus sample and gene name.

Challenges Addressed
-Coordinate shifts due to insertions/deletions:
-Sequence alignment accounts for variable lengths in consensus sequences.

Per-gene mapping:
-Each gene is aligned individually to locate its exact position in the consensus sequence.

Output:
-One FASTA file per gene per consensus sample.

Example usage:
python split_fasta.py --reference_dir path/to/reference/ --consensus_dir path/to/consensus/ --output_dir path/to/output/ --verbose

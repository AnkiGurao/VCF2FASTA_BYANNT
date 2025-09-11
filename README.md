# Consensus Sequence Region Extractor

A Python script to extract genomic regions from consensus sequences based on a coordinates file (`regions.txt`). This tool is designed for biological datasets where sequences include IUPAC ambiguity codes, insertions (lowercase bases), and deletions (`-`). It adjusts the extraction by counting insertions and treating deletions as valid bases, ensuring accurate output that aligns with biological expectations.

---

# Features

✔ Supports full IUPAC nucleotide ambiguity codes (R, Y, S, W, K, M, B, D, H, V, and N)  
✔ Treats deletions (`-`) as valid bases during extraction  
✔ Adjusts extracted region length by subtracting insertions (lowercase nucleotides)  
✔ Handles multiple consensus FASTA files in batch mode  
✔ Provides warnings when extracted sequences differ from expected region lengths  
✔ User-friendly command-line interface with argument parsing  
✔ Outputs gene-wise FASTA files named with sequence and region identifiers

---

#  Input Files
A folder containing one or more consensus sequence files in FASTA format (.fa or .fasta).

Requirements (output of bcftools consensus with options -I --mark-del - --mark-ins lc):
Each file should have one sequence with a header line starting with >.
The sequence can include:
Uppercase letters: A, T, C, G — representing nucleotides.
Lowercase letters: insertions relative to the reference sequence.
Hyphen (-): deletions relative to the reference sequence.
IUPAC ambiguity codes: R, Y, S, W, K, M, B, D, H, V, N (uppercase or lowercase).

# `regions.txt`
A tab-separated file defining genomic regions:
<chromosome> <start> <end> <region_name>

# output expected
The script will generate separate FASTA files for each defined region in the regions.txt file and for each consensus sequence in the input directory.


usage: split_fasta_try4.py [-h] --regions_file REGIONS_FILE
                           --consensus_dir CONSENSUS_DIR
                           --output_dir OUTPUT_DIR


















**How It Works
**
Reads the regions file and parses genomic intervals.

Iterates over consensus sequences in the specified directory.

Extracts regions by counting all valid nucleotide characters, including deletions (-).

Subtracts insertions (lowercase letters) from the total length to ensure accurate extraction.

Saves each extracted region into its own FASTA file.

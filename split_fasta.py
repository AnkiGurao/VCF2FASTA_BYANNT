Key Counting Rules
✔ Deletions (-) are treated as valid nucleotides
✔ Unlike some tools that skip gaps in alignments, this script counts deletions (-) as part of the sequence, acknowledging their presence in alignments. This is biologically relevant when analyzing regions with missing data or sequencing errors.
✔ Insertions (lowercase letters) are counted negatively
✔ Insertions are represented by lowercase nucleotides (e.g., a, c, g, t). The script subtracts the number of inserted bases from the total reference count, ensuring that extra bases do not inflate the extracted region size.
✔ IUPAC ambiguity codes are treated as valid bases
✔ The script accepts ambiguity codes like R, Y, S, W, K, M, B, D, H, V, N in both uppercase and lowercase forms. This ensures that regions with uncertain bases are still processed correctly without being discarded.
✔ Region length is adjusted post-extraction
✔ After counting, the final extracted sequence length is computed by subtracting insertions from the reference length, ensuring that extracted regions conform to expected biological coordinates while accounting for alignment variations.

Why This Approach is Unique

✔ Preserves biologically significant features
Deletions and ambiguity codes are not ignored but fully counted, giving a more accurate representation of the sequence data.
✔ Corrects alignment artifacts
Insertions are accounted for by reducing the effective length, preventing misleading interpretation of region size.
✔ Robust to sequencing and alignment errors
Real-world sequence data often includes inconsistencies. This method gracefully handles such cases without prematurely discarding or miscounting regions.
✔ Works with diverse datasets
By supporting IUPAC codes, both uppercase and lowercase, this script is compatible with a wide range of sequence formats and annotations.

Practical Implications

✔ Allows accurate extraction of gene regions from consensus sequences, even in cases where insertions or deletions occur.
✔ Facilitates downstream analyses like variant calling, phylogenetics, and evolutionary studies without data loss.
✔ Provides clear warnings when extracted regions deviate from expected lengths, helping researchers identify problematic areas.

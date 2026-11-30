import pysam
from collections import defaultdict
import sys
 
bam = pysam.AlignmentFile(sys.argv[1], "rb")

base_counts = defaultdict(int)
unmapped_bases = 0

for read in bam:
    # Count unmapped reads separately
    if read.is_unmapped:
        # full read length counts as unmapped nucleotides
        if read.query_length:
            unmapped_bases += read.query_length
        continue

    # Skip secondary alignments (avoid double counting multi-mappers)
    if read.is_secondary:
        continue

    # Include primary + supplementary
    ref = bam.get_reference_name(read.reference_id)

    # aligned portion of the read (excludes soft clips etc.)
    aligned_bases = read.query_alignment_length

    base_counts[ref] += aligned_bases

# Add unmapped as its own category
base_counts["unmapped"] = unmapped_bases

# Compute total
total_bases = sum(base_counts.values())


with open(sys.argv[1].replace(".bam","_mapped_nuc.tsv"), 'w') as f:
    f.write("Genome\tBases\tPercentage\n")

    for ref, count in base_counts.items():
        perc = 100 * count / total_bases
        f.write(f"{ref}\t{count}\t{perc:.2f}\n")
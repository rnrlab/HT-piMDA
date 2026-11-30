from Bio import SeqIO
from collections import Counter
import gzip
import sys
import matplotlib.pyplot as plt

fastq_file = "../FastQ_processed/barcode23/barcode23_PC_no_abinitio.fastq"

kmer_left_count = Counter()

gc_motifs_list = []

for rec in SeqIO.parse(fastq_file, "fastq"): #handle replaced
    kmer_left_count.update([rec.seq[:6]])

    gc_motifs_list.append(100.0*sum(b in "CG" for b in str(rec.seq[:6]))/6)

with open(fastq_file.replace(".fastq","_kmerCounts_ReadsNOabinitio.tsv"), 'w') as f:
    
    f.write("motif\tcg_percentage\tcount\n")

    for motif, count in kmer_left_count.items():
        gc_perc = 100.0*sum(b in "CG" for b in motif)/6
        f.write(f"{motif}\t{round(gc_perc,2)}\t{count}\n")


plt.hist(gc_motifs_list, bins=50)
plt.show()
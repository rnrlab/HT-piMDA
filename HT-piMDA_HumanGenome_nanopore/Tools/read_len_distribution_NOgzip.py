from Bio import SeqIO
from collections import Counter
import sys

fastq_file = sys.argv[1]  
len_out_file = sys.argv[2]  
len_list_original = []

with open(fastq_file, "r") as handle:
    for rec in SeqIO.parse(handle, "fastq"):
        len_list_original.append(len(rec.seq))

freq_dict = Counter(len_list_original)

all_numbers = sorted(set(freq_dict))
with open(len_out_file, "w") as f:
    f.write("len\tnum_read\n")
    for n in all_numbers:
        f.write(f"{n}\t{freq_dict.get(n, 0)}\n")
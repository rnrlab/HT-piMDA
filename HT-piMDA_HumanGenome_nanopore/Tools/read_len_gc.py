from Bio import SeqIO
from Bio.SeqUtils import gc_fraction
from collections import Counter
import gzip
import sys

fastq_file = sys.argv[1]  
len_gc_out_file = sys.argv[2]  
len_gc_output = "Read_len\tGC\n"



with open(len_gc_out_file, "w") as fo:
    fo.write("Read_len\tGC\n")

    n = 0
    with gzip.open(fastq_file, "rt") as handle:
        for rec in SeqIO.parse(handle, "fastq"):
            n += 1 
            fo.write(str(len(rec.seq))+"\t"+str(round(gc_fraction(rec.seq) * 100,3))+"\n")

            if n % 100000 == 0:
                print(n)


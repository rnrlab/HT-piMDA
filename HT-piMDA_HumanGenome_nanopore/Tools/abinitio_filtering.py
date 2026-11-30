from Bio import SeqIO
import matplotlib.pyplot as plt
import gzip
from collections import Counter
import sys


fastq_file = sys.argv[1] # e.g.  "../FastQ_processed/barcode11/barcode11_PC.fastq.gz"

n_abinitio = 0
n_abinitio_par = 0
n_noab = 0
n_total = 0

#ratio_A_list_out = "A_count\tRead_len\n"
#ratio_A_list = []

partial_abinitio_records = []
no_abinitio_records = []

with open(fastq_file.replace(".fastq.gz","_abinitio20.fastq"), "w") as fo_abinitio:
    with gzip.open(fastq_file, "rt") as handle:
        for rec in SeqIO.parse(handle, "fastq"):
            n_total += 1

            read_len = len(rec.seq)
            A_count = rec.seq.count("TACTCCCA")+rec.seq.count("TGGGAGTA")
            A_ratio_seq = A_count*8/read_len

            #ratio_A_list_out += str(A_count)+"\t"+str(read_len)+"\n"
            #ratio_A_list.append(A_ratio_seq)      

            if A_ratio_seq >= 0.2:
                SeqIO.write(rec, fo_abinitio, "fastq")
                n_abinitio += 1
            
            elif A_count == 0:
                no_abinitio_records.append(rec)
                n_noab += 1

            else:
                ab_initio = False
                for i in range(read_len):
                    read_part_w = rec.seq[i:i+60]
                    A_count = read_part_w.count("TACTCCCA")+read_part_w.count("TGGGAGTA") # 
                    B_count = read_part_w.count("CTTTGGTAGGCCATTA")+read_part_w.count("TAATGGCCTACCAAAG") # TGTAGG
                    C_count = read_part_w.count("GTGGCACATACCCTA")+read_part_w.count("TAGGGTATGTGCCAC") #+: GTGGCTCATACCCTA / TAGGGTATGAGCCAC
            
                    ratio_ABC = (A_count*8+B_count*16+C_count*15)/50
                    count_ABC = A_count+B_count+C_count

                    if count_ABC >= 2:
                        ab_initio = True
                        break
                if ab_initio:
                    partial_abinitio_records.append(rec)
                    n_abinitio_par += 1
                else:
                    no_abinitio_records.append(rec)
                    n_noab += 1

with open(fastq_file.replace(".fastq.gz","_abinitio_partial.fastq"), "w") as fo_ab_partial:
    SeqIO.write(partial_abinitio_records, fo_ab_partial, "fastq")

with open(fastq_file.replace(".fastq.gz","_no_abinitio.fastq"), "w") as fo_no_ab:
    SeqIO.write(no_abinitio_records, fo_no_ab, "fastq")

with open(fastq_file.replace(".fastq.gz","_abinitio_filter_stats.tsv"), "w") as fo_txt:
    fo_txt.write("Total\t"+str(n_total)+"\t"+str(n_total/n_total)+"\n")
    fo_txt.write("Abinitio_20\t"+str(n_abinitio)+"\t"+str(n_abinitio/n_total)+"\n")
    fo_txt.write("Abinitio_partial\t"+str(n_abinitio_par)+"\t"+str(n_abinitio_par/n_total)+"\n")
    fo_txt.write("No_Abinitio\t"+str(n_noab)+"\t"+str(n_noab/n_total)+"\n")
    fo_txt.write("Check_total\t"+str(n_abinitio+n_abinitio_par+n_noab)+"\n")

"""
plt.figure(figsize=(8,5))
plt.hist(ratio_A_list, bins=100, color='skyblue', edgecolor='black', align='left')
plt.show()
"""


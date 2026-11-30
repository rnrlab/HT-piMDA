from Bio import SeqIO
from collections import Counter
import sys
import numpy as np
import matplotlib.pyplot as plt
import re
import os
import pysam

bam_file = "../FastQ_processed/barcode02/barcode02_PC_map.bam"
#bam_file = sys.argv[1]

mappings = pysam.AlignmentFile(bam_file, "rb")

prev_read_id = "NA"
for m_read in mappings:

    if m_read.query_name != prev_read_id:

        #Print prev info
        if prev_read_id != "NA":
            if 2048 in read_flags or 2064 in read_flags:
                print(prev_read_id, read_targets, read_flags)

        #Create new (always starts with primary)
        prev_read_id = m_read.query_name
        if m_read.flag == 0 or m_read.flag == 16: #Prob redundant
            
            read_targets = [m_read.reference_name]
            read_flags = [m_read.flag]

            primary_ref = m_read.reference_name
            primary_ref_start = m_read.reference_start
            primary_ref_end = m_read.reference_end
            primary_read_start = m_read.query_alignment_start
            primary_read_end = m_read.query_alignment_end

        
    else:
        if m_read.flag == 2048 or m_read.flag == 2064:
            read_targets.append(m_read.reference_name)
            read_flags.append(m_read.flag)

            supp_ref_start = m_read.reference_start
            supp_ref_end = m_read.reference_end
            supp_read_start = m_read.query_alignment_start
            supp_read_end = m_read.query_alignment_end

            if m_read.reference_name == primary_ref:

                #Calculate genomic distance
                sorted_ref = sorted([(primary_ref_start, primary_ref_end), (supp_ref_start, supp_ref_end)])
    
                genomic_dist = sorted_ref[1][0] - sorted_ref[0][1] ## Distance = (Start of 2nd) - (End of 1st)

                print(sorted_ref, genomic_dist)
                #Calculate read distance



import subprocess   
import os
from Bio import SeqIO

#subprocess.run("rm -r FastQ_processed",shell=True)
#subprocess.run("mkdir FastQ_processed",shell=True)

for fastq in ["barcode02_cat","barcode03_cat","barcode04_cat","barcode05_cat","barcode01"]: 
    print("Processing: ", fastq)
    barcode_id = fastq.split(".")[0]
    
    #0) Preparations pre-trim
    
    subprocess.run("mkdir FastQ_processed/"+barcode_id, shell=True)
    
    
    #1) Split in 10M files, filter and trim adapters 
    
    #split in 10M subset (due to RAM limitations)
    subprocess.run("seqkit split2 --force --by-size 2500000 piMDA_hgDNA_fastq_v2/"+fastq+" --out-dir FastQ_processed/"+barcode_id+"/", shell=True)
    
    #Removes adapter+barcode (PoreChop)
    
    
    for fastq_part in os.listdir("FastQ_processed/"+barcode_id):
        if barcode_id+".part_" in fastq_part:
            subprocess.run("Tools/Porechop/porechop-runner.py -i FastQ_processed/"+barcode_id+"/"+fastq_part+" -o FastQ_processed/"+barcode_id+"/"+fastq_part.replace(".fastq.gz","_PC.fastq.gz")+" --extra_end_trim 0 --thread 30", shell=True)
            #--extra trim end 0 may be removed later
    
            
    #Re-join parts
    subprocess.run("cat FastQ_processed/"+barcode_id+"/"+barcode_id+".part_*_PC.fastq.gz > FastQ_processed/"+barcode_id+"/"+barcode_id+"_PC.fastq.gz ",shell=True)

    
    #2) Stats after trimming
    
    #2.a) Length
    
    subprocess.run("python Tools/read_len_distribution.py FastQ_processed/"+barcode_id+"/"+barcode_id+"_PC.fastq.gz FastQ_processed/"+barcode_id+"/"+barcode_id+"_PC_read_len.tsv", shell=True)

    subprocess.run("python Tools/read_len_gc.py FastQ_processed/"+barcode_id+"/"+barcode_id+"_PC.fastq.gz FastQ_processed/"+barcode_id+"/"+barcode_id+"_read_len_gc.tsv", shell=True)

    
    #3) Mapping reads (minimap)
    
    subprocess.run("Tools/minimap2-2.30_x64-linux/minimap2 -ax map-ont -t 32 Human_gDNA_T2T/T2T-CHM13v2.0.fna FastQ_processed/"+barcode_id+"/"+barcode_id+"_PC.fastq.gz > FastQ_processed/"+barcode_id+"/"+barcode_id+"_PC_map.sam", shell=True)
    
    subprocess.run("samtools view --threads 32 -bh FastQ_processed/"+barcode_id+"/"+barcode_id+"_PC_map.sam > FastQ_processed/"+barcode_id+"/"+barcode_id+"_PC_map.bam", shell=True)
    subprocess.run("rm FastQ_processed/"+barcode_id+"/"+barcode_id+"_PC_map.sam", shell=True)
    subprocess.run("samtools flagstats --threads 32 FastQ_processed/"+barcode_id+"/"+barcode_id+"_PC_map.bam > FastQ_processed/"+barcode_id+"/"+barcode_id+"_PC_map_stats.txt", shell=True)
    subprocess.run("samtools sort --threads 32 -o FastQ_processed/"+barcode_id+"/"+barcode_id+"_PC_map_sorted.bam FastQ_processed/"+barcode_id+"/"+barcode_id+"_PC_map.bam", shell=True)
    subprocess.run("rm FastQ_processed/"+barcode_id+"/"+barcode_id+"_PC_map.bam", shell=True)
    subprocess.run("samtools index FastQ_processed/"+barcode_id+"/"+barcode_id+"_PC_map_sorted.bam", shell=True)

    subprocess.run("samtools coverage FastQ_processed/"+barcode_id+"/"+barcode_id+"_PC_map_sorted.bam > FastQ_processed/"+barcode_id+"/"+barcode_id+"_PC_map_coverage.tsv", shell=True)

    subprocess.run("mosdepth -t 32 -n --by 50000 FastQ_processed/"+barcode_id+"/"+barcode_id+"_PC_map_sorted_depth FastQ_processed/"+barcode_id+"/"+barcode_id+"_PC_map_sorted.bam", shell=True)

    #Alter:
    #subprocess.run("samtools depth --threads 32 -a FastQ_processed/"+barcode_id+"/"+barcode_id+"_PC_map_sorted.bam > FastQ_processed/"+barcode_id+"/"+barcode_id+"_PC_map_sorted_depth.txt", shell=True)
    

    
    #4) Check chimeric reads

    subprocess.run("python Tools/chimeric_analyzer.py -b FastQ_processed/"+barcode_id+"/"+barcode_id+"_PC_map_sorted.bam -q 10 -o FastQ_processed/"+barcode_id+"/"+barcode_id+"_per_read_chimeras.csv -s FastQ_processed/"+barcode_id+"/"+barcode_id+"_chimeras_summary.csv", shell=True)
    
    #5) CG bias
    subprocess.run("samtools view -h -b -F 2308 FastQ_processed/"+barcode_id+"/"+barcode_id+"_PC_map_sorted.bam > FastQ_processed/"+barcode_id+"/"+barcode_id+"_PC_map_sorted_primary.bam", shell=True)
    subprocess.run("java -jar Tools/picard.jar CollectGcBiasMetrics I=FastQ_processed/"+barcode_id+"/"+barcode_id+"_PC_map_sorted_primary.bam O=FastQ_processed/"+barcode_id+"/"+barcode_id+"_PC_map_sorted_primary_gc_bias_metrics.txt CHART=FastQ_processed/"+barcode_id+"/"+barcode_id+"_PC_map_sorted_primary_gc_bias_metrics.pdf S=FastQ_processed/"+barcode_id+"/"+barcode_id+"_PC_map_sorted_primary_gc_bias_metrics_summary.txt R=Human_gDNA_T2T/T2T-CHM13v2.0.fna", shell=True)
    subprocess.run("rm FastQ_processed/"+barcode_id+"/"+barcode_id+"_PC_map_sorted_primary.bam", shell=True)

    #6) Intracorrelation
    subprocess.run("pysamstats -t coverage_binned FastQ_processed/"+barcode_id+"/"+barcode_id+"_PC_map_sorted.bam --max-depth=1000000000 --fasta Human_gDNA_T2T/T2T-CHM13v2.0.fna --window-size=1000000 > FastQ_processed/"+barcode_id+"/"+barcode_id+"_PC_map_sorted_1Mb_cov.txt ", shell=True)

    #7) SV
    subprocess.run("sniffles --input FastQ_processed/"+barcode_id+"/"+barcode_id+"_PC_map_sorted.bam --snf FastQ_processed/"+barcode_id+"/"+barcode_id+"_PC_map_sorted.sniffles.snf --threads 30", shell=True)

    if barcode_id == "barcode01":
        subprocess.run("sniffles --input FastQ_processed/barcode01/barcode01_PC_map_sorted.sniffles.snf FastQ_processed/barcode02_cat/barcode02_cat_PC_map_sorted.sniffles.snf FastQ_processed/barcode03_cat/barcode03_cat_PC_map_sorted.sniffles.snf FastQ_processed/barcode04_cat/barcode04_cat_PC_map_sorted.sniffles.snf FastQ_processed/barcode05_cat/barcode05_cat_PC_map_sorted.sniffles.snf --vcf FastQ_processed/"+barcode_id+"/"+barcode_id+"_PC_map_sorted_vsSamples.sniffles.vcf --threads 30", shell=True)

        #only CDS+CpG
        subprocess.run("bedtools intersect -a FastQ_processed/barcode01/barcode01_PC_map_sorted_vsSamples.sniffles.vcf -b ../piMDA_hgDNA_Illumina_May26/Human_gDNA_T2T/Annotations/CDS_CpG_union.bed -header -u > FastQ_processed/barcode01/barcode01_PC_map_sorted_vsSamples_CDS-CpG.sniffles.vcf", shell = True)
    
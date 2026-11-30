import subprocess   
import os
from Bio import SeqIO

subprocess.run("rm -r FastQ_processed",shell=True)
subprocess.run("mkdir FastQ_processed",shell=True)

for fastq in os.listdir("FastQ_cat_piMDA"):
    print("Processing: ", fastq)
    barcode_id = fastq.split(".")[0]

    
    #0) Preparations pre-trim
    subprocess.run("mkdir FastQ_processed/"+barcode_id, shell=True)
    subprocess.run("python Tools/read_len_distribution.py FastQ_cat_piMDA/"+fastq+" FastQ_processed/"+barcode_id+"/"+barcode_id+"_read_len.tsv", shell=True)

    #1) Split in 10M files, filter and trim adapters 
    
    #split in 10M subset (due to RAM limitations)
    subprocess.run("seqkit split2 --force --by-size 10000000 FastQ_cat_piMDA/"+fastq+" --out-dir FastQ_processed/"+barcode_id+"/", shell=True)

    #Removes adapter+barcode (PoreChop)
    
    for fastq_part in os.listdir("FastQ_processed/"+barcode_id):
        if barcode_id+".part_" in fastq_part:
            subprocess.run("Tools/Porechop/porechop-runner.py -i FastQ_processed/"+barcode_id+"/"+fastq_part+" -o FastQ_processed/"+barcode_id+"/"+fastq_part.replace(".fastq.gz","_PC.fastq.gz")+" --extra_end_trim 0 --thread 32", shell=True)
    
    #Re-join parts
    subprocess.run("cat FastQ_processed/"+barcode_id+"/"+barcode_id+".part_*_PC.fastq.gz > FastQ_processed/"+barcode_id+"/"+barcode_id+"_PC.fastq.gz ",shell=True)
    
    #2) Stats after trimming

    #2.a) Length
    subprocess.run("python Tools/read_len_distribution.py FastQ_processed/"+barcode_id+"/"+barcode_id+"_PC.fastq.gz FastQ_processed/"+barcode_id+"/"+barcode_id+"_PC_read_len.tsv", shell=True)

    #3) Due to barcode "crosstalk" ->  Classify reads into full ab-initio/partial ab-initio/no ab-initio)
    subprocess.run("python Tools/abinitio_filtering.py FastQ_processed/"+barcode_id+"/"+barcode_id+"_PC.fastq.gz", shell=True)

    #4) NO ABinitio fastq read processing
    
        #4.1) Mapping reads + stats (minimap)

    subprocess.run("Tools/minimap2-2.30_x64-linux/minimap2 -ax map-ont -t 32 Ref_genomes/final_ref/Mock_metag_final_ref_OrderName.fasta FastQ_processed/"+barcode_id+"/"+barcode_id+"_PC_no_abinitio.fastq > FastQ_processed/"+barcode_id+"/"+barcode_id+"_PC_map.sam", shell=True)
    subprocess.run("samtools view -bh FastQ_processed/"+barcode_id+"/"+barcode_id+"_PC_map.sam > FastQ_processed/"+barcode_id+"/"+barcode_id+"_PC_map.bam", shell=True)
    subprocess.run("samtools flagstats FastQ_processed/"+barcode_id+"/"+barcode_id+"_PC_map.bam > FastQ_processed/"+barcode_id+"/"+barcode_id+"_PC_map_stats.txt", shell=True)

    subprocess.run("samtools sort -o FastQ_processed/"+barcode_id+"/"+barcode_id+"_PC_map_sorted.bam FastQ_processed/"+barcode_id+"/"+barcode_id+"_PC_map.bam", shell=True)
    subprocess.run("samtools index FastQ_processed/"+barcode_id+"/"+barcode_id+"_PC_map_sorted.bam", shell=True)
    subprocess.run("samtools coverage FastQ_processed/"+barcode_id+"/"+barcode_id+"_PC_map_sorted.bam > FastQ_processed/"+barcode_id+"/"+barcode_id+"_PC_map_coverage.tsv", shell=True)
    subprocess.run("python Tools/Mapped_nucleotides_stats.py FastQ_processed/"+barcode_id+"/"+barcode_id+"_PC_map.bam",shell=True)
    subprocess.run("samtools depth -a FastQ_processed/"+barcode_id+"/"+barcode_id+"_PC_map_sorted.bam > FastQ_processed/"+barcode_id+"/"+barcode_id+"_PC_map_sorted_depth.txt", shell=True)
    
    #Alternative:
    #subprocess.run("mosdepth -t 32 -n --by 50000 FastQ_processed/"+barcode_id+"/"+barcode_id+"_PC FastQ_processed/"+barcode_id+"/"+barcode_id+"_PC_map_sorted.bam", shell=True)

        #4.2) Check chimeric reads

    subprocess.run("python Tools/chimeric_analyzer.py -b FastQ_processed/"+barcode_id+"/"+barcode_id+"_PC_map_sorted.bam -q 10 -o FastQ_processed/"+barcode_id+"/"+barcode_id+"_per_read_chimeras.csv -s FastQ_processed/"+barcode_id+"/"+barcode_id+"_chimeras_summary.csv", shell=True)
    
    
        #4.3) amplification recurrence

    subprocess.run("pysamstats -t coverage_binned FastQ_processed/"+barcode_id+"/"+barcode_id+"_PC_map_sorted.bam --max-depth=1000000000 --fasta Ref_genomes/final_ref/Mock_metag_final_ref_OrderName.fasta --window-size=1000 > FastQ_processed/"+barcode_id+"/"+barcode_id+"_PC_map_sorted_1kb_cov.txt ", shell=True)

        #4.4) GC bias

    subprocess.run("samtools view -h -b -F 2308 FastQ_processed/"+barcode_id+"/"+barcode_id+"_PC_map_sorted.bam > FastQ_processed/"+barcode_id+"/"+barcode_id+"_PC_map_sorted_primary.bam", shell=True)
    subprocess.run("java -jar Tools/picard.jar CollectGcBiasMetrics I=FastQ_processed/"+barcode_id+"/"+barcode_id+"_PC_map_sorted_primary.bam O=FastQ_processed/"+barcode_id+"/"+barcode_id+"_PC_map_sorted_primary_gc_bias_metrics.txt CHART=FastQ_processed/"+barcode_id+"/"+barcode_id+"_PC_map_sorted_primary_gc_bias_metrics.pdf S=FastQ_processed/"+barcode_id+"/"+barcode_id+"_PC_map_sorted_primary_gc_bias_metrics_summary.txt R=Ref_genomes/RefG.fasta", shell=True)

        #4.5) Assembly 
        
    subprocess.run("flye --nano-hq FastQ_processed/"+barcode_id+"/"+barcode_id+"_PC_no_abinitio.fastq --out-dir FastQ_processed/"+barcode_id+"/"+barcode_id+"_flye_output --genome-size 18m --meta -t 32", shell=True) 
    

    #5) Analysis (Metaquast)
    
    subprocess.run("Tools/minimap2-2.30_x64-linux/minimap2 -ax map-ont -t 32 FastQ_processed/"+barcode_id+"/"+barcode_id+"_flye_output/assembly.fasta FastQ_processed/"+barcode_id+"/"+barcode_id+"_PC_no_abinitio.fastq > FastQ_processed/"+barcode_id+"/"+barcode_id+"_PC_map_FlyeAssembly.sam", shell=True)
    subprocess.run("samtools view -bh FastQ_processed/"+barcode_id+"/"+barcode_id+"_PC_map_FlyeAssembly.sam > FastQ_processed/"+barcode_id+"/"+barcode_id+"_PC_map_FlyeAssembly.bam", shell=True)
    subprocess.run("samtools sort -o FastQ_processed/"+barcode_id+"/"+barcode_id+"_PC_map_FlyeAssembly_sorted.bam FastQ_processed/"+barcode_id+"/"+barcode_id+"_PC_map_FlyeAssembly.bam", shell=True)
    subprocess.run("samtools index FastQ_processed/"+barcode_id+"/"+barcode_id+"_PC_map_FlyeAssembly_sorted.bam", shell = True)
    subprocess.run("conda deactivate", shell=True)
    subprocess.run("conda activate metaquast_env", shell=True)
    subprocess.run("quast -r Ref_genomes/RefG.faa --nanopore FastQ_processed/"+barcode_id+"/"+barcode_id+"_PC_no_abinitio.fastq --circos --min-contig 50 --threads 32 -o FastQ_processed/"+barcode_id+"/"+barcode_id+"_metaquast FastQ_processed/"+barcode_id+"/"+barcode_id+"_flye_output/assembly.fasta", shell=True) #./   
    #metaquast.py FastQ_processed/barcode11_cat/barcode11_cat_flye_output/assembly.fasta -r Ref_genomes/BS.fasta,Ref_genomes/EC.fasta,Ref_genomes/PA_NY8688_sr.fasta,Ref_genomes/KR.fasta --bam FastQ_processed/barcode11_cat/barcode11_cat_PC_map.bam --circos --threads 10 -o FastQ_processed/barcode11_cat/barcode11_cat_metaquast
    

#subprocess.run("metaqust.py FastQ_processed/*cat/barcode*_cat_flye_output/assembly.fasta -r Ref_genomes/BS.fasta,Ref_genomes/EC.fasta,Ref_genomes/PA_NY8688_sr.fasta,Ref_genomes/KR.fasta --circos --threads 32 -o Metaquast_results",shell=True)

#subprocess.run("metaquast.py --bam FastQ_processed/barcode11_cat/barcode11_cat_PC_map_FlyeAssembly_sorted.bam,FastQ_processed/barcode12_cat/barcode12_cat_PC_map_FlyeAssembly_sorted.bam,FastQ_processed/barcode13_cat/barcode13_cat_PC_map_FlyeAssembly_sorted.bam,FastQ_processed/barcode14_cat/barcode14_cat_PC_map_FlyeAssembly_sorted.bam,FastQ_processed/barcode15_cat/barcode15_cat_PC_map_FlyeAssembly_sorted.bam,FastQ_processed/barcode16_cat/barcode16_cat_PC_map_FlyeAssembly_sorted.bam,FastQ_processed/barcode17_cat/barcode17_cat_PC_map_FlyeAssembly_sorted.bam,FastQ_processed/barcode18_cat/barcode18_cat_PC_map_FlyeAssembly_sorted.bam,FastQ_processed/barcode19_cat/barcode19_cat_PC_map_FlyeAssembly_sorted.bam,FastQ_processed/barcode20_cat/barcode20_cat_PC_map_FlyeAssembly_sorted.bam,FastQ_processed/barcode21_cat/barcode21_cat_PC_map_FlyeAssembly_sorted.bam,FastQ_processed/barcode22_cat/barcode22_cat_PC_map_FlyeAssembly_sorted.bam,FastQ_processed/barcode23_cat/barcode23_cat_PC_map_FlyeAssembly_sorted.bam,FastQ_processed/barcode24_cat/barcode24_cat_PC_map_FlyeAssembly_sorted.bam -r Ref_genomes/final_ref/Indiv_files/1_BS.fasta,Ref_genomes/final_ref/Indiv_files/2_EC.fasta,Ref_genomes/final_ref/Indiv_files/3_PA.fasta,Ref_genomes/final_ref/Indiv_files/4_KR.fasta --circos --min-contig 0 --threads 32 -o /home/victor/tmp_test/Metaquast_results FastQ_processed/*cat/barcode*_cat_flye_output/assembly.fasta",shell=True)

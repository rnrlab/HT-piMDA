import os
import subprocess

#subprocess.run("mkdir -p FastQ_processed", shell=True)

for expt in ["Ctrl","RP_1","RP_2","PI_1","PI_2"]:

    print(expt)
    #0) Create folder with results
    subprocess.run("mkdir -p FastQ_processed/"+expt,shell=True)

    #1) Map reads + subset
    subprocess.run("bowtie2 -x Human_gDNA_T2T/T2T-CHM13v2.0 -1 FastQ_processed/"+expt+"/"+expt+"_1.fq.gz -2 FastQ_processed/"+expt+"/"+expt+"_2.fq.gz -p 30 | samtools sort -@ 30 -o FastQ_processed/"+expt+"/"+expt+"_aligned_sorted.bam -", shell=True)
    subprocess.run("samtools flagstat -@ 32 FastQ_processed/"+expt+"/"+expt+"_aligned_sorted.bam > FastQ_processed/"+expt+"/"+expt+"_aligned_sorted_flagstats.tsv", shell=True)
    subprocess.run("./Tools/bbmap/reformat.sh in=FastQ_processed/"+expt+"/"+expt+"_aligned_sorted.bam out=FastQ_processed/"+expt+"/"+expt+"_aligned_sorted_220M.bam samplereadstarget=440000000 threads=32", shell=True)

        
    #2) Mapping stats
    subprocess.run("samtools coverage FastQ_processed/"+expt+"/"+expt+"_aligned_sorted_220M.bam > FastQ_processed/"+expt+"/"+expt+"_aligned_sorted_220M_coverage.tsv",shell=True)
    subprocess.run("samtools index FastQ_processed/"+expt+"/"+expt+"_aligned_sorted_220M.bam", shell=True)
    subprocess.run("mosdepth -t 32 -n --by 50000 FastQ_processed/"+expt+"/"+expt+"_aligned_sorted_220M FastQ_processed/"+expt+"/"+expt+"_aligned_sorted_220M.bam", shell=True)

    #3) GC windows for correlation
    subprocess.run("bedtools nuc -fi Human_gDNA_T2T/T2T-CHM13v2.0.fna -bed Human_gDNA_T2T/T2T_CHM13_50k.bed")

    #4) Intracorrelation
    subprocess.run("pysamstats -t coverage_binned FastQ_processed/"+expt+"/"+expt+"_aligned_sorted_220M.bam --max-depth=1000000000 --fasta Human_gDNA_T2T/T2T-CHM13v2.0.fna --window-size=1000000 > FastQ_processed/"+expt+"/"+expt+"_aligned_sorted_220M_1Mb_cov.txt ", shell=True)

    #5) SNV
    subprocess.run("gatk AddOrReplaceReadGroups -I FastQ_processed/"+expt+"/"+expt+"_aligned_sorted_220M.bam -O FastQ_processed/"+expt+"/"+expt+"_aligned_sorted_220M_RG.bam -RGID "+expt+" -RGSM "+expt+" -RGLB "+expt+" -RGPL ILLUMINA -RGPU "+expt, shell=True)
    subprocess.run("samtools index FastQ_processed/"+expt+"/"+expt+"_aligned_sorted_220M_RG.bam", shell=True)
    
    subprocess.run("gatk HaplotypeCaller -R Human_gDNA_T2T/T2T-CHM13v2.0.fna -I FastQ_processed/"+expt+"/"+expt+"_aligned_sorted_220M_RG.bam -O FastQ_processed/"+expt+"/"+expt+"_aligned_sorted_220M_HaplotypeCaller.vcf.gz -ERC GVCF --pcr-indel-model NONE", shell=True)
    

    if expt == "Ctrl":
        subprocess.run("gatk CombineGVCFs -R Human_gDNA_T2T/T2T-CHM13v2.0.fna --variant FastQ_processed/Ctrl/Ctrl_aligned_sorted_220M_HaplotypeCaller.vcf.gz --variant FastQ_processed/RP_1/RP_1_aligned_sorted_220M_HaplotypeCaller.vcf.gz --variant FastQ_processed/RP_2/RP_2_aligned_sorted_220M_HaplotypeCaller.vcf.gz --variant FastQ_processed/PI_1/PI_1_aligned_sorted_220M_HaplotypeCaller.vcf.gz --variant FastQ_processed/PI_2/PI_2_aligned_sorted_220M_HaplotypeCaller.vcf.gz -O Ctrl_RP_PI_CombinedGVCFs.vcf.gz", shell=True)
        subprocess.run("gatk GenotypeGVCFs -R Human_gDNA_T2T/T2T-CHM13v2.0.fna -V Ctrl_RP_PI_CombinedGVCFs.vcf.gz -O Ctrl_RP_PI_Genotyped.vcf.gz", shell=True)
        subprocess.run('gatk SelectVariants -R Human_gDNA_T2T/T2T-CHM13v2.0.fna -V Ctrl_RP_PI_Genotyped.vcf.gz  --select-type-to-include SNP -O Ctrl_RP_PI_Genotyped_SNPs.vcf.gz ', shell=True)
        subprocess.run('gatk VariantFiltration -V Ctrl_RP_PI_Genotyped_SNPs.vcf.gz -filter "QD < 2.0" --filter-name "QD2"  -filter "QUAL < 30.0" --filter-name "QUAL30" -filter "FS > 60.0" --filter-name "FS60"  -filter "SOR > 3.0" --filter-name "SOR3" -filter "MQ < 40.0" --filter-name "MQ40" -filter "MQRankSum < -12.5" --filter-name "MQRankSum-12.5"  -filter "ReadPosRankSum < -8.0" --filter-name "ReadPosRankSum-8" -O Ctrl_RP_PI_Genotyped_filteredSNVparams.vcf.gz ', shell=True)

        #General SNV calling
        subprocess.run("python3 ./Tools/snp_metrics_gatk.py --ctrl-vcf Ctrl_RP_PI_Genotyped_filteredSNVparams.vcf.gz --query-vcf Ctrl_RP_PI_Genotyped_filteredSNVparams.vcf.gz --output-prefix amplification_metrics --ctrl-sample Ctrl --query-samples Ctrl PI_1 PI_2 RP_1 RP_2 --query-min-dp 10 --ctrl-min-dp 10 --min-gq 20 --min-alt 4 --min-vaf 0.2 --min-ab-depth 10", shell=True)

        #General SNV calling (CDS-CpG) 
        subprocess.run('gatk VariantFiltration -V Ctrl_RP_PI_Genotyped_SNPs.vcf.gz -L Human_gDNA_T2T/Annotations/CDS_CpG_union.bed -filter "QD < 2.0" --filter-name "QD2"  -filter "QUAL < 30.0" --filter-name "QUAL30" -filter "FS > 60.0" --filter-name "FS60"  -filter "SOR > 3.0" --filter-name "SOR3" -filter "MQ < 40.0" --filter-name "MQ40" -filter "MQRankSum < -12.5" --filter-name "MQRankSum-12.5"  -filter "ReadPosRankSum < -8.0" --filter-name "ReadPosRankSum-8" -O Ctrl_RP_PI_Genotyped_filteredSNVparams_CDSCpG.vcf.gz ', shell=True)
        
        subprocess.run("python3 ./Tools/snp_metrics_gatk.py --ctrl-vcf Ctrl_RP_PI_Genotyped_filteredSNVparams_CDSCpG.vcf.gz --query-vcf Ctrl_RP_PI_Genotyped_filteredSNVparams_CDSCpG.vcf.gz --output-prefix amplification_metrics_CDS-CpG --ctrl-sample Ctrl --query-samples Ctrl PI_1 PI_2 RP_1 RP_2 --query-min-dp 10 25 50 100 --ctrl-min-dp 10 --min-gq 20 --min-alt 4 --min-vaf 0.2 --min-ab-depth 10", shell=True)

        #Benchmark on germline homozygous
        subprocess.run("python3 ./Tools/snp_metrics_gatk.py --ctrl-vcf Ctrl_RP_PI_Genotyped_filteredSNVparams_CDSCpG.vcf.gz --query-vcf Ctrl_RP_PI_Genotyped_filteredSNVparams_CDSCpG.vcf.gz --output-prefix amplification_metrics_CDS-CpG_highVAF --ctrl-sample Ctrl --query-samples Ctrl PI_1 PI_2 RP_1 RP_2 --query-min-dp 10 25 50 100 --ctrl-min-dp 10 --min-gq 20 --min-alt 4 --min-vaf 0.95 --min-ab-depth 10", shell=True)

        #Now indels
        subprocess.run("bcftools norm -m -any -f Human_gDNA_T2T/T2T-CHM13v2.0.fna Ctrl_RP_PI_Genotyped.vcf.gz -O z -o Ctrl_RP_PI_Genotyped_normalized.vcf.gz", shell=True)
        subprocess.run("bcftools index Ctrl_RP_PI_Genotyped_normalized.vcf.gz", shell=True)
        subprocess.run("bcftools view -v indels Ctrl_RP_PI_Genotyped_normalized.vcf.gz -O z -o Ctrl_RP_PI_Genotyped_normalized_indels_raw.vcf.gz", shell=True)
        subprocess.run("bcftools index Ctrl_RP_PI_Genotyped_normalized_indels_raw.vcf.gz", shell=True)
        subprocess.run("bcftools filter -e 'QUAL < 20 || INFO/QD < 2.0 || INFO/FS > 200.0' Ctrl_RP_PI_Genotyped_normalized_indels_raw.vcf.gz -O z -o Ctrl_RP_PI_Genotyped_normalized_indels_locus_filtered.vcf.gz", shell=True)
        subprocess.run("bcftools index -t Ctrl_RP_PI_Genotyped_normalized_indels_locus_filtered.vcf.gz", shell=True)
        
        subprocess.run("python ./Tools/indel_metrics_gatk.py --ctrl-vcf Ctrl_RP_PI_Genotyped_normalized_indels_locus_filtered.vcf.gz --query-vcf Ctrl_RP_PI_Genotyped_normalized_indels_locus_filtered.vcf.gz --output-prefix amplification_metrics --ctrl-sample Ctrl --query-samples Ctrl PI_1 PI_2 RP_1 RP_2 --query-min-dp 10 --ctrl-min-dp 10 --min-gq 20 --min-alt 4 --min-vaf 0.2 --min-ab-depth 10", shell=True)

        subprocess.run('gatk VariantFiltration -V Ctrl_RP_PI_Genotyped_normalized_indels_locus_filtered.vcf.gz -L Human_gDNA_T2T/Annotations/CDS_CpG_union.bed -O  Ctrl_RP_PI_Genotyped_normalized_indels_locus_filtered_CpG-CDS.vcf.gz ', shell=True)
        subprocess.run("python ./Tools/indel_metrics_gatk.py --ctrl-vcf Ctrl_RP_PI_Genotyped_normalized_indels_locus_filtered_CpG-CDS.vcf.gz --query-vcf Ctrl_RP_PI_Genotyped_normalized_indels_locus_filtered_CpG-CDS.vcf.gz --output-prefix amplification_metrics_CpG-CDS --ctrl-sample Ctrl --query-samples Ctrl PI_1 PI_2 RP_1 RP_2 --query-min-dp 10 25 50 100 --ctrl-min-dp 10 --min-gq 20 --min-alt 4 --min-vaf 0.2 --min-ab-depth 10", shell=True)
    
    #alternative SNV with bcftools (this is for testing)
    #subprocess.run("bcftools mpileup -f Human_gDNA_T2T/T2T-CHM13v2.0.fna FastQ_processed/"+expt+"/"+expt+"_aligned_sorted_220M_RG.bam | bcftools call -mv -V indels -o FastQ_processed/"+expt+"/"+expt+"_aligned_sorted_220M_RG_bcftoolsVar.vcf.gz", shell=True)
    #subprocess.run("bcftools index -t FastQ_processed/"+expt+"/"+expt+"_aligned_sorted_220M_RG_bcftoolsVar.vcf.gz", shell=True)
    #subprocess.run('gatk VariantFiltration -V FastQ_processed/'+expt+'/'+expt+'_aligned_sorted_220M_RG_bcftoolsVar.vcf.gz -L Human_gDNA_T2T/Annotations/chm13v2.0_RefSeq_Liftoff_v5.2_CDS_1ntFix.bed -O FastQ_processed/'+expt+'/'+expt+'_aligned_sorted_220M_RG_bcftoolsVar_CDS.vcf.gz ', shell=True)
    #subprocess.run("python3 Tools/snp_metrics_bcftools.py --control FastQ_processed/Ctrl/Ctrl_aligned_sorted_220M_RG_bcftoolsVar_CDS.vcf.gz --min-alt 3 --min-vaf 0.2 --control-min-dp 6 --amplified FastQ_processed/"+expt+"/"+expt+"_aligned_sorted_220M_RG_bcftoolsVar_CDS.vcf.gz --amp-min-dp 6 12 20 30 50 100 200 --output-prefix FastQ_processed/"+expt+"/"+expt+"_aligned_sorted_220M_RG_bcftoolsVar_SNV_sites_CDS --summary-tsv FastQ_processed/"+expt+"/"+expt+"_aligned_sorted_220M_RG_bcftoolsVar_SNV_metrics_CDS.tsv ",shell=True)

    os.makedirs("FastQ_processed/"+expt+"/"+expt+"_SNV_calling_subsets", exist_ok=True)
    
    for n_Mpair in ["50"]: #,"5","10","20"
        subprocess.run("seqtk sample -s100 FastQ_processed/"+expt+"/"+expt+"_1.fq.gz "+n_Mpair+"000000 | gzip > FastQ_processed/"+expt+"/"+expt+"_1_"+n_Mpair+"M.fq.gz", shell=True)
        subprocess.run("seqtk sample -s100 FastQ_processed/"+expt+"/"+expt+"_2.fq.gz "+n_Mpair+"000000 | gzip > FastQ_processed/"+expt+"/"+expt+"_2_"+n_Mpair+"M.fq.gz", shell=True)
        subprocess.run("bowtie2 -x Human_gDNA_T2T/T2T-CHM13v2.0 -1 FastQ_processed/"+expt+"/"+expt+"_1_"+n_Mpair+"M.fq.gz -2 FastQ_processed/"+expt+"/"+expt+"_2_"+n_Mpair+"M.fq.gz -p 30 | samtools sort -@ 30 -o FastQ_processed/"+expt+"/"+expt+"_aligned_sorted_"+n_Mpair+"M.bam -", shell=True)
    
        subprocess.run("gatk AddOrReplaceReadGroups -I FastQ_processed/"+expt+"/"+expt+"_aligned_sorted_"+n_Mpair+"M.bam -O FastQ_processed/"+expt+"/"+expt+"_aligned_sorted_"+n_Mpair+"M_RG.bam -RGID "+expt+" -RGSM "+expt+" -RGLB "+expt+" -RGPL ILLUMINA -RGPU "+expt, shell=True)
        subprocess.run("samtools index FastQ_processed/"+expt+"/"+expt+"_aligned_sorted_"+n_Mpair+"M_RG.bam", shell=True)
        subprocess.run("gatk HaplotypeCaller -R Human_gDNA_T2T/T2T-CHM13v2.0.fna -I FastQ_processed/"+expt+"/"+expt+"_aligned_sorted_"+n_Mpair+"M_RG.bam -O FastQ_processed/"+expt+"/"+expt+"_SNV_calling_subsets/"+expt+"_aligned_sorted_"+n_Mpair+"M_HaplotypeCaller.vcf.gz -ERC GVCF --pcr-indel-model NONE", shell=True)

        if expt == "Ctrl":
            subprocess.run("gatk CombineGVCFs -R Human_gDNA_T2T/T2T-CHM13v2.0.fna --variant FastQ_processed/Ctrl/Ctrl_SNV_calling_subsets/Ctrl_aligned_sorted_"+n_Mpair+"M_HaplotypeCaller.vcf.gz --variant FastQ_processed/RP_1/RP_1_SNV_calling_subsets/RP_1_aligned_sorted_"+n_Mpair+"M_HaplotypeCaller.vcf.gz --variant FastQ_processed/RP_2/RP_2_SNV_calling_subsets/RP_2_aligned_sorted_"+n_Mpair+"M_HaplotypeCaller.vcf.gz --variant FastQ_processed/PI_1/PI_1_SNV_calling_subsets/PI_1_aligned_sorted_"+n_Mpair+"M_HaplotypeCaller.vcf.gz --variant FastQ_processed/PI_2/PI_2_SNV_calling_subsets/PI_2_aligned_sorted_"+n_Mpair+"M_HaplotypeCaller.vcf.gz -O FastQ_processed/Ctrl/Ctrl_SNV_calling_subsets/Ctrl_RP_PI_CombinedGVCFs_"+n_Mpair+"M.vcf.gz", shell=True)
            subprocess.run("gatk GenotypeGVCFs -R Human_gDNA_T2T/T2T-CHM13v2.0.fna -V FastQ_processed/Ctrl/Ctrl_SNV_calling_subsets/Ctrl_RP_PI_CombinedGVCFs_"+n_Mpair+"M.vcf.gz -O FastQ_processed/Ctrl/Ctrl_SNV_calling_subsets/Ctrl_RP_PI_CombinedGVCFs_"+n_Mpair+"M_Genotyped.vcf.gz", shell=True)
            subprocess.run('gatk SelectVariants -R Human_gDNA_T2T/T2T-CHM13v2.0.fna -V FastQ_processed/Ctrl/Ctrl_SNV_calling_subsets/Ctrl_RP_PI_CombinedGVCFs_'+n_Mpair+'M_Genotyped.vcf.gz  --select-type-to-include SNP -O FastQ_processed/Ctrl/Ctrl_SNV_calling_subsets/Ctrl_RP_PI_CombinedGVCFs_'+n_Mpair+'M_Genotyped_SNPs.vcf.gz ', shell=True)
            subprocess.run('gatk VariantFiltration -V FastQ_processed/Ctrl/Ctrl_SNV_calling_subsets/Ctrl_RP_PI_CombinedGVCFs_'+n_Mpair+'M_Genotyped_SNPs.vcf.gz -L Human_gDNA_T2T/Annotations/CDS_CpG_union.bed -filter "QD < 2.0" --filter-name "QD2"  -filter "QUAL < 30.0" --filter-name "QUAL30" -filter "FS > 60.0" --filter-name "FS60"  -filter "SOR > 3.0" --filter-name "SOR3" -filter "MQ < 40.0" --filter-name "MQ40" -filter "MQRankSum < -12.5" --filter-name "MQRankSum-12.5"  -filter "ReadPosRankSum < -8.0" --filter-name "ReadPosRankSum-8" -O FastQ_processed/Ctrl/Ctrl_SNV_calling_subsets/Ctrl_RP_PI_CombinedGVCFs_'+n_Mpair+'M_Genotyped_SNPs_CDSCpG.vcf.gz ', shell=True)
            subprocess.run("python3 ./Tools/snp_metrics_gatk.py --ctrl-vcf Ctrl_RP_PI_Genotyped_filteredSNVparams_CDSCpG.vcf.gz --ctrl-sample Ctrl --query-vcf FastQ_processed/Ctrl/Ctrl_SNV_calling_subsets/Ctrl_RP_PI_CombinedGVCFs_"+n_Mpair+"M_Genotyped_SNPs_CDSCpG.vcf.gz --query-samples Ctrl PI_1 PI_2 RP_1 RP_2 --output-prefix FastQ_processed/Ctrl/Ctrl_SNV_calling_subsets/amplification_metrics_CDS-CpG_"+n_Mpair+"M  --query-min-dp 10 --ctrl-min-dp 10 --min-gq 20 --min-alt 4 --min-vaf 0.2", shell=True)

            #Also indels
            subprocess.run("bcftools norm -m -any -f Human_gDNA_T2T/T2T-CHM13v2.0.fna FastQ_processed/Ctrl/Ctrl_SNV_calling_subsets/Ctrl_RP_PI_CombinedGVCFs_"+n_Mpair+"M_Genotyped.vcf.gz -O z -o FastQ_processed/Ctrl/Ctrl_SNV_calling_subsets/Ctrl_RP_PI_CombinedGVCFs_"+n_Mpair+"M_Genotyped_normalized.vcf.gz", shell=True)
            subprocess.run("bcftools index FastQ_processed/Ctrl/Ctrl_SNV_calling_subsets/Ctrl_RP_PI_CombinedGVCFs_"+n_Mpair+"M_Genotyped_normalized.vcf.gz", shell=True)
            subprocess.run("bcftools view -v indels FastQ_processed/Ctrl/Ctrl_SNV_calling_subsets/Ctrl_RP_PI_CombinedGVCFs_"+n_Mpair+"M_Genotyped_normalized.vcf.gz -O z -o FastQ_processed/Ctrl/Ctrl_SNV_calling_subsets/Ctrl_RP_PI_CombinedGVCFs_"+n_Mpair+"M_Genotyped_normalized_indels_raw.vcf.gz", shell=True)
            subprocess.run("bcftools index FastQ_processed/Ctrl/Ctrl_SNV_calling_subsets/Ctrl_RP_PI_CombinedGVCFs_"+n_Mpair+"M_Genotyped_normalized_indels_raw.vcf.gz", shell=True)
            subprocess.run("bcftools filter -e 'QUAL < 20 || INFO/QD < 2.0 || INFO/FS > 200.0' FastQ_processed/Ctrl/Ctrl_SNV_calling_subsets/Ctrl_RP_PI_CombinedGVCFs_"+n_Mpair+"M_Genotyped_normalized_indels_raw.vcf.gz -O z -o FastQ_processed/Ctrl/Ctrl_SNV_calling_subsets/Ctrl_RP_PI_CombinedGVCFs_"+n_Mpair+"M_Genotyped_normalized_indels_locus_filtered.vcf.gz", shell=True)
            subprocess.run("bcftools index -t FastQ_processed/Ctrl/Ctrl_SNV_calling_subsets/Ctrl_RP_PI_CombinedGVCFs_"+n_Mpair+"M_Genotyped_normalized_indels_locus_filtered.vcf.gz", shell=True)
         
            subprocess.run('gatk VariantFiltration -V FastQ_processed/Ctrl/Ctrl_SNV_calling_subsets/Ctrl_RP_PI_CombinedGVCFs_'+n_Mpair+'M_Genotyped_normalized_indels_locus_filtered.vcf.gz -L Human_gDNA_T2T/Annotations/CDS_CpG_union.bed -O  FastQ_processed/Ctrl/Ctrl_SNV_calling_subsets/Ctrl_RP_PI_CombinedGVCFs_'+n_Mpair+'M_Genotyped_normalized_indels_locus_filtered_CpG-CDS.vcf.gz ', shell=True)
            subprocess.run("python ./Tools/indel_metrics_gatk.py --ctrl-vcf Ctrl_RP_PI_Genotyped_normalized_indels_locus_filtered_CpG-CDS.vcf.gz --query-vcf FastQ_processed/Ctrl/Ctrl_SNV_calling_subsets/Ctrl_RP_PI_CombinedGVCFs_"+n_Mpair+"M_Genotyped_normalized_indels_locus_filtered_CpG-CDS.vcf.gz --output-prefix FastQ_processed/Ctrl/Ctrl_SNV_calling_subsets/amplification_metrics_CDS-CpG_"+n_Mpair+"M --ctrl-sample Ctrl --query-samples Ctrl PI_1 PI_2 RP_1 RP_2 --query-min-dp 10 25 50 100 --ctrl-min-dp 10 --min-gq 20 --min-alt 4 --min-vaf 0.2 --min-ab-depth 10", shell=True)           
            

        #Alternative bcftools 
        #subprocess.run("bcftools mpileup --threads 30 -f Human_gDNA_T2T/T2T-CHM13v2.0.fna FastQ_processed/"+expt+"/"+expt+"_aligned_sorted_"+n_Mpair+"M.bam | bcftools call -mv -V indels -o FastQ_processed/"+expt+"/"+expt+"_SNV_calling_subsets/"+expt+"_aligned_sorted_"+n_Mpair+"M_bcftoolsVar.vcf.gz", shell=True)
        #subprocess.run("bcftools index -t FastQ_processed/"+expt+"/"+expt+"_SNV_calling_subsets/"+expt+"_aligned_sorted_"+n_Mpair+"M_bcftoolsVar.vcf.gz", shell=True)
        
        #subprocess.run('gatk VariantFiltration -V FastQ_processed/'+expt+'/'+expt+'_SNV_calling_subsets/'+expt+'_aligned_sorted_'+n_Mpair+'M_bcftoolsVar.vcf.gz -L Human_gDNA_T2T/Annotations/chm13v2.0_RefSeq_Liftoff_v5.2_CDS_1ntFix.bed -O FastQ_processed/'+expt+'/'+expt+'_SNV_calling_subsets/'+expt+'_aligned_sorted_'+n_Mpair+'M_bcftoolsVar_CDS.vcf.gz', shell=True)
        #subprocess.run("python3 Tools/snp_metrics_bcftools.py --control FastQ_processed/Ctrl/Ctrl_aligned_sorted_220M_RG_bcftoolsVar_CDS.vcf.gz --control-min-dp 10 --amplified FastQ_processed/"+expt+"/"+expt+"_SNV_calling_subsets/"+expt+"_aligned_sorted_"+n_Mpair+"M_bcftoolsVar_CDS.vcf.gz --amp-min-dp 10 20 --output-prefix FastQ_processed/"+expt+"/"+expt+"_SNV_calling_subsets/"+expt+"_aligned_sorted_"+n_Mpair+"M_bcftoolsVar_CDS_SNVs --summary-tsv FastQ_processed/"+expt+"/"+expt+"_SNV_calling_subsets/"+expt+"_aligned_sorted_"+n_Mpair+"M_bcftoolsVar_CDS_SNV_metrics_CDS.tsv ",shell=True)
    
    #6) Coverage by strats
        
        # Cytobands
    subprocess.run("bedtools coverage -sorted -a Human_gDNA_T2T/Annotations/chm13v2.0_cytobands_allchrs_NoCensat.bed -b FastQ_processed/"+expt+"/"+expt+"_aligned_sorted_220M.bam > FastQ_processed/"+expt+"/"+expt+"_220M_cytobands_cov.tsv", shell=True)
    subprocess.run("bedtools coverage -sorted -mean -a Human_gDNA_T2T/Annotations/chm13v2.0_cytobands_allchrs_NoCensat.bed -b FastQ_processed/"+expt+"/"+expt+"_aligned_sorted_220M.bam > FastQ_processed/"+expt+"/"+expt+"_220M_cytobands_depth.tsv", shell=True)
    subprocess.run("bedtools coverage -sorted -hist -a Human_gDNA_T2T/Annotations/chm13v2.0_cytobands_allchrs_NoCensat.bed -b FastQ_processed/"+expt+"/"+expt+"_aligned_sorted_220M.bam > FastQ_processed/"+expt+"/"+expt+"_220M_cytobands_cov_hist.tsv", shell=True)
    subprocess.run("bedtools nuc -fi Human_gDNA_T2T/T2T-CHM13v2.0.fna -bed Human_gDNA_T2T/Annotations/chm13v2.0_cytobands_allchrs_NoCensat.bed > FastQ_processed/"+expt+"/"+expt+"_220M_cytobands_GC.tsv", shell=True)

        # CenSat
    subprocess.run("bedtools coverage -sorted -a Human_gDNA_T2T/Annotations/chm13v2.0_censat_v2.1_NCid.bed -b FastQ_processed/"+expt+"/"+expt+"_aligned_sorted_220M.bam > FastQ_processed/"+expt+"/"+expt+"_220M_censat_cov.tsv", shell=True)
    subprocess.run("bedtools coverage -sorted -mean -a Human_gDNA_T2T/Annotations/chm13v2.0_censat_v2.1_NCid.bed -b FastQ_processed/"+expt+"/"+expt+"_aligned_sorted_220M.bam > FastQ_processed/"+expt+"/"+expt+"_220M_censat_depth.tsv", shell=True)

    subprocess.run("bedtools coverage -sorted -hist -a Human_gDNA_T2T/Annotations/chm13v2.0_censat_v2.1_NCid.bed -b FastQ_processed/"+expt+"/"+expt+"_aligned_sorted_220M.bam > FastQ_processed/"+expt+"/"+expt+"_220M_censat_cov_hist.tsv", shell=True)
    subprocess.run("bedtools nuc -fi Human_gDNA_T2T/T2T-CHM13v2.0.fna -bed Human_gDNA_T2T/Annotations/chm13v2.0_censat_v2.1_NCid.bed > FastQ_processed/"+expt+"/"+expt+"_220M_censat_GC.tsv", shell=True)

        # Transcript
    subprocess.run("bedtools coverage -sorted -a Human_gDNA_T2T/Annotations/chm13v2.0_RefSeq_Liftoff_v5.2_transcript.bed -b FastQ_processed/"+expt+"/"+expt+"_aligned_sorted_220M.bam > FastQ_processed/"+expt+"/"+expt+"_220M_transcript_cov.tsv", shell=True)
    subprocess.run("bedtools coverage -sorted -mean -a Human_gDNA_T2T/Annotations/chm13v2.0_RefSeq_Liftoff_v5.2_transcript.bed -b FastQ_processed/"+expt+"/"+expt+"_aligned_sorted_220M.bam > FastQ_processed/"+expt+"/"+expt+"_220M_transcript_depth.tsv", shell=True)

    subprocess.run("bedtools coverage -sorted -hist -a Human_gDNA_T2T/Annotations/chm13v2.0_RefSeq_Liftoff_v5.2_transcript.bed-b FastQ_processed/"+expt+"/"+expt+"_aligned_sorted_220M.bam > FastQ_processed/"+expt+"/"+expt+"_220M_transcript_cov_hist.tsv", shell=True)

        # Exon
    subprocess.run("bedtools coverage -sorted -a Human_gDNA_T2T/Annotations/chm13v2.0_RefSeq_Liftoff_v5.2_exon.bed -b FastQ_processed/"+expt+"/"+expt+"_aligned_sorted_220M.bam > FastQ_processed/"+expt+"/"+expt+"_220M_exon_cov.tsv", shell=True)
    subprocess.run("bedtools coverage -sorted -mean -a Human_gDNA_T2T/Annotations/chm13v2.0_RefSeq_Liftoff_v5.2_exon.bed -b FastQ_processed/"+expt+"/"+expt+"_aligned_sorted_220M.bam > FastQ_processed/"+expt+"/"+expt+"_220M_exon_depth.tsv", shell=True)
    subprocess.run("bedtools coverage -sorted -hist -a Human_gDNA_T2T/Annotations/chm13v2.0_RefSeq_Liftoff_v5.2_exon.bed -b FastQ_processed/"+expt+"/"+expt+"_aligned_sorted_220M.bam > FastQ_processed/"+expt+"/"+expt+"_220M_exon_cov_hist.tsv", shell=True)
    subprocess.run("bedtools nuc -fi Human_gDNA_T2T/T2T-CHM13v2.0.fna -bed Human_gDNA_T2T/Annotations/chm13v2.0_RefSeq_Liftoff_v5.2_exon.bed > FastQ_processed/"+expt+"/"+expt+"_220M_exon_GC.tsv", shell=True)

        # CDS
    subprocess.run("bedtools coverage -sorted -a Human_gDNA_T2T/Annotations/chm13v2.0_RefSeq_Liftoff_v5.2_CDS.bed -b FastQ_processed/"+expt+"/"+expt+"_aligned_sorted_220M.bam > FastQ_processed/"+expt+"/"+expt+"_220M_CDS_cov.tsv", shell=True)
    subprocess.run("bedtools coverage -sorted -mean -a Human_gDNA_T2T/Annotations/chm13v2.0_RefSeq_Liftoff_v5.2_CDS.bed -b FastQ_processed/"+expt+"/"+expt+"_aligned_sorted_220M.bam > FastQ_processed/"+expt+"/"+expt+"_220M_CDS_depth.tsv", shell=True)

    subprocess.run("bedtools coverage -sorted -hist -a Human_gDNA_T2T/Annotations/chm13v2.0_RefSeq_Liftoff_v5.2_CDS.bed -b FastQ_processed/"+expt+"/"+expt+"_aligned_sorted_220M.bam > FastQ_processed/"+expt+"/"+expt+"_220M_CDS_cov_hist.tsv", shell=True)
    subprocess.run("bedtools nuc -fi Human_gDNA_T2T/T2T-CHM13v2.0.fna -bed Human_gDNA_T2T/Annotations/chm13v2.0_RefSeq_Liftoff_v5.2_CDS.bed > FastQ_processed/"+expt+"/"+expt+"_220M_CDS_GC.tsv", shell=True)

        # CpG islands
    subprocess.run("bedtools coverage -sorted -a Human_gDNA_T2T/Annotations/cpgIslandExt_NCid_sorted.bed -b FastQ_processed/"+expt+"/"+expt+"_aligned_sorted_220M.bam > FastQ_processed/"+expt+"/"+expt+"_220M_CpG_cov.tsv", shell=True)
    subprocess.run("bedtools coverage -sorted -mean -a Human_gDNA_T2T/Annotations/cpgIslandExt_NCid_sorted.bed -b FastQ_processed/"+expt+"/"+expt+"_aligned_sorted_220M.bam > FastQ_processed/"+expt+"/"+expt+"_220M_CpG_depth.tsv", shell=True)
    subprocess.run("bedtools coverage -sorted -hist -a Human_gDNA_T2T/Annotations/cpgIslandExt_NCid_sorted.bed -b FastQ_processed/"+expt+"/"+expt+"_aligned_sorted_220M.bam > FastQ_processed/"+expt+"/"+expt+"_220M_CpG_cov_hist.tsv", shell=True)
    subprocess.run("bedtools nuc -fi Human_gDNA_T2T/T2T-CHM13v2.0.fna -bed Human_gDNA_T2T/Annotations/cpgIslandExt_NCid_sorted.bed > FastQ_processed/"+expt+"/"+expt+"_220M_CpG_GC.tsv", shell=True)

        # Telomeres
    subprocess.run("bedtools coverage -sorted -a Human_gDNA_T2T/Annotations/CHM13_telomeres.bed -b FastQ_processed/"+expt+"/"+expt+"_aligned_sorted_220M.bam > FastQ_processed/"+expt+"/"+expt+"_220M_telomeres_cov.tsv", shell=True)
    subprocess.run("bedtools coverage -sorted -mean -a Human_gDNA_T2T/Annotations/CHM13_telomeres.bed -b FastQ_processed/"+expt+"/"+expt+"_aligned_sorted_220M.bam > FastQ_processed/"+expt+"/"+expt+"_220M_telomeres_depth.tsv", shell=True)
    subprocess.run("bedtools nuc -fi Human_gDNA_T2T/T2T-CHM13v2.0.fna -bed Human_gDNA_T2T/Annotations/CHM13_telomeres.bed > FastQ_processed/"+expt+"/"+expt+"_220M_telomeres_GC.tsv", shell=True)

        # Imperfect GC homopolymers ge21
    subprocess.run("bedtools coverage -sorted -a Human_gDNA_T2T/Annotations/CHM13_SimpleRepeat_imperfecthomopolge21_GC_slop5.bed -b FastQ_processed/"+expt+"/"+expt+"_aligned_sorted_220M.bam > FastQ_processed/"+expt+"/"+expt+"_220M_imphomopGCge21_cov.tsv", shell=True)
    subprocess.run("bedtools coverage -sorted -mean -a Human_gDNA_T2T/Annotations/CHM13_SimpleRepeat_imperfecthomopolge21_GC_slop5.bed -b FastQ_processed/"+expt+"/"+expt+"_aligned_sorted_220M.bam > FastQ_processed/"+expt+"/"+expt+"_220M_imphomopGCge21_depth.tsv", shell=True)
    subprocess.run("bedtools nuc -fi Human_gDNA_T2T/T2T-CHM13v2.0.fna -bed Human_gDNA_T2T/Annotations/CHM13_SimpleRepeat_imperfecthomopolge21_GC_slop5.bed > FastQ_processed/"+expt+"/"+expt+"_220M_imphomopGCge21_GC.tsv", shell=True)

        # perfect GC homopolymers ge21
    subprocess.run("bedtools coverage -sorted -a Human_gDNA_T2T/Annotations/CHM13_SimpleRepeat_homopolymer_ge21_GC_slop5.bed -b FastQ_processed/"+expt+"/"+expt+"_aligned_sorted_220M.bam > FastQ_processed/"+expt+"/"+expt+"_220M_homopGCge21_cov.tsv", shell=True)
    subprocess.run("bedtools coverage -sorted -mean -a Human_gDNA_T2T/Annotations/CHM13_SimpleRepeat_homopolymer_ge21_GC_slop5.bed -b FastQ_processed/"+expt+"/"+expt+"_aligned_sorted_220M.bam > FastQ_processed/"+expt+"/"+expt+"_220M_homopGCge21_depth.tsv", shell=True)
    subprocess.run("bedtools nuc -fi Human_gDNA_T2T/T2T-CHM13v2.0.fna -bed Human_gDNA_T2T/Annotations/CHM13_SimpleRepeat_homopolymer_ge21_GC_slop5.bed > FastQ_processed/"+expt+"/"+expt+"_220M_homopGCge21_GC.tsv", shell=True)

        # RepeatMasker
    subprocess.run("bedtools coverage -sorted -a Human_gDNA_T2T/Annotations/chm13v2.0_RepeatMasker_4.1.2p1.2022Apr14_NCid_sorted.bed -b FastQ_processed/"+expt+"/"+expt+"_aligned_sorted_220M.bam > FastQ_processed/"+expt+"/"+expt+"_220M_RepeatMasker_cov.tsv", shell=True)
    subprocess.run("bedtools coverage -sorted -mean -a Human_gDNA_T2T/Annotations/chm13v2.0_RepeatMasker_4.1.2p1.2022Apr14_NCid_sorted.bed -b FastQ_processed/"+expt+"/"+expt+"_aligned_sorted_220M.bam > FastQ_processed/"+expt+"/"+expt+"_220M_RepeatMasker_depth.tsv", shell=True)
    subprocess.run("bedtools nuc -fi Human_gDNA_T2T/T2T-CHM13v2.0.fna -bed Human_gDNA_T2T/Annotations/chm13v2.0_RepeatMasker_4.1.2p1.2022Apr14_NCid_sorted.bed > FastQ_processed/"+expt+"/"+expt+"_220M_RepeatMasker_GC.tsv", shell=True)

        # Individual genes (exons)
    subprocess.run("bedtools coverage -sorted -a Human_gDNA_T2T/Annotations/chm13v2.0_RefSeq_Liftoff_v5.2_merged_exons_per_gene_sorted.bed -b FastQ_processed/"+expt+"/"+expt+"_aligned_sorted_220M.bam > FastQ_processed/"+expt+"/"+expt+"_220M_ExonmRNA_cov.tsv", shell=True)
    subprocess.run("bedtools coverage -sorted -mean -a Human_gDNA_T2T/Annotations/chm13v2.0_RefSeq_Liftoff_v5.2_merged_exons_per_gene_sorted.bed -b FastQ_processed/"+expt+"/"+expt+"_aligned_sorted_220M.bam > FastQ_processed/"+expt+"/"+expt+"_220M_ExonmRNA_depth.tsv", shell=True)
    subprocess.run("bedtools nuc -fi Human_gDNA_T2T/T2T-CHM13v2.0.fna -bed Human_gDNA_T2T/Annotations/chm13v2.0_RefSeq_Liftoff_v5.2_merged_exons_per_gene_sorted.bed > FastQ_processed/"+expt+"/"+expt+"_220M_ExonmRNA_GC.tsv", shell=True)

        # Individual genes (CDS)
    subprocess.run("bedtools coverage -sorted -a Human_gDNA_T2T/Annotations/chm13v2.0_RefSeq_Liftoff_v5.2_merged_CDS_per_gene_sorted.bed -b FastQ_processed/"+expt+"/"+expt+"_aligned_sorted_220M.bam > FastQ_processed/"+expt+"/"+expt+"_220M_CDSperGene_cov.tsv", shell=True)
    subprocess.run("bedtools coverage -sorted -mean -a Human_gDNA_T2T/Annotations/chm13v2.0_RefSeq_Liftoff_v5.2_merged_CDS_per_gene_sorted.bed -b FastQ_processed/"+expt+"/"+expt+"_aligned_sorted_220M.bam > FastQ_processed/"+expt+"/"+expt+"_220M_CDSperGene_depth.tsv", shell=True)
    subprocess.run("bedtools nuc -fi Human_gDNA_T2T/T2T-CHM13v2.0.fna -bed Human_gDNA_T2T/Annotations/chm13v2.0_RefSeq_Liftoff_v5.2_merged_CDS_per_gene_sorted.bed > FastQ_processed/"+expt+"/"+expt+"_220M_CDSperGene_GC.tsv", shell=True)

    #7) GC bias
    subprocess.run("java -jar Tools/picard.jar CollectGcBiasMetrics I=FastQ_processed/"+expt+"/"+expt+"_aligned_sorted_220M.bam O=FastQ_processed/"+expt+"/"+expt+"_aligned_sorted_220M_primary_gc_bias_metrics.txt CHART=FastQ_processed/"+expt+"/"+expt+"_aligned_sorted_220M_primary_gc_bias_metrics.pdf S=FastQ_processed/"+expt+"/"+expt+"_aligned_sorted_220M_primary_gc_bias_metrics_summary.txt R=Human_gDNA_T2T/T2T-CHM13v2.0.fna", shell=True)

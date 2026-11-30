#!/usr/bin/env python3
import gzip
import csv
import argparse
import os

def parse_vcf(vcf_path, min_qual=20.0, min_dp=10, min_mq=20.0, min_alt=3, min_vaf=0.25):
    """
    Parses a single-sample .vcf.gz file.
    If a site fails min_qual, min_mq, min_dp, min_alt, or min_vaf, it is omitted 
    from the returned dictionary, effectively classifying it as '0/0' (Homozygous Ref/Uncalled).
    """
    variants = {}
    
    with gzip.open(vcf_path, 'rt') as f:
        for line in f:
            if line.startswith('#'):
                continue
                
            cols = line.strip().split('\t')
            chrom, pos, _, ref, alt, qual, _, info, fmt, sample = cols[:10]
            
            # 1. SNV Filter
            if len(ref) != 1 or len(alt) != 1 or ref not in 'ACGTacgt' or alt not in 'ACGTacgt':
                continue
                
            # 2. Quality (QUAL) Filter
            try:
                if float(qual) < min_qual:
                    continue
            except ValueError:
                continue

            # 3. Mapping Quality (MQ) Filter
            info_dict = dict(item.split('=', 1) for item in info.split(';') if '=' in item)
            try:
                if float(info_dict.get('MQ', 0)) < min_mq:
                    continue
            except ValueError:
                continue

            # Parse FORMAT and SAMPLE fields
            fmt_dict = dict(zip(fmt.split(':'), sample.split(':')))
            gt = fmt_dict.get('GT', './.')
            
            if gt in ['0/0', '0|0', './.']:
                continue
            
            # 4. Strict Depth (DP), ALT Count, and VAF Filters
            ad_str = fmt_dict.get('AD', '')
            if not ad_str or ad_str == '.':
                continue
                
            try:
                ad_parts = ad_str.split(',')
                ref_count, alt_count = int(ad_parts[0]), int(ad_parts[1])
                dp_val = ref_count + alt_count
            except (ValueError, IndexError):
                continue
                
            vaf = alt_count / dp_val if dp_val > 0 else 0.0

            if dp_val < min_dp or alt_count < min_alt or vaf < min_vaf:
                continue
            
            variants[(chrom, int(pos))] = {
                'ref': ref,
                'alt': alt,
                'gt': gt,
                'dp': dp_val,
                'ref_count': ref_count,
                'alt_count': alt_count,
                'vaf': round(vaf, 4)
            }
            
    return variants


def is_het(gt):
    return gt in ['0/1', '1/0', '0|1', '1|0']

def is_hom_alt(gt):
    return gt in ['1/1', '1|1']


def main():
    parser = argparse.ArgumentParser(description="Benchmark SNVs treating low depth/alt counts/VAF as 0/0 (Ref).")
    parser.add_argument("--control", required=True, help="Path to control .vcf.gz")
    parser.add_argument("--amplified", required=True, help="Path to amplified .vcf.gz")
    parser.add_argument("--control-min-dp", type=int, default=10, help="Minimum total depth DP for control VCF (default: 10)")
    parser.add_argument("--amp-min-dp", type=int, nargs="+", default=[10, 20, 30], help="Space-separated list of min DP thresholds for amplified VCF (e.g. 10 20 30)")
    parser.add_argument("--min-qual", type=float, default=20.0, help="Minimum QUAL (default: 20)")
    parser.add_argument("--min-mq", type=float, default=30.0, help="Minimum mapping quality MQ (default: 30)")
    parser.add_argument("--min-alt", type=int, default=3, help="Minimum ALT read count requirement (default: 3)")
    parser.add_argument("--min-vaf", type=float, default=0.25, help="Minimum Variant Allele Frequency VAF requirement (default: 0.25)")
    parser.add_argument("--output-prefix", default="benchmark_site_results", help="Prefix for per-site output TSV files")
    parser.add_argument("--summary-tsv", default="benchmark_summary.tsv", help="Summary metrics TSV output")
    args = parser.parse_args()

    # Parse Control VCF once
    print(f"Parsing control VCF with min_dp={args.control_min_dp}, min_alt={args.min_alt}, min_vaf={args.min_vaf}...")
    ctrl_vars = parse_vcf(
        args.control, 
        min_qual=args.min_qual, 
        min_dp=args.control_min_dp, 
        min_mq=args.min_mq, 
        min_alt=args.min_alt,
        min_vaf=args.min_vaf
    )
    ctrl_keys = set(ctrl_vars.keys())
    total_ctrl_vars = len(ctrl_keys)

    summary_headers = [
        "CONTROL_MIN_DP", "AMP_MIN_DP", "MIN_ALT", "MIN_VAF", "MIN_QUAL", "MIN_MQ",
        "TOTAL_CTRL_VARS", "TOTAL_AMP_VARS", "TRUE_POSITIVES", "FALSE_NEGATIVES", "FALSE_POSITIVES",
        "SENSITIVITY_PCT", "PRECISION_PCT", "F1_SCORE_PCT", "EXACT_GT_CONCORDANCE_PCT",
        "BASELINE_HETS", "CONCORDANT_HETS", "GENOTYPE_ADO", "LOCUS_ADO", "TOTAL_ADO",
        "OVERALL_ADO_RATE_PCT", "ALLELIC_IMBALANCE"
    ]
    summary_rows = [summary_headers]

    # Iterate through all requested min_dp values for Amplified VCF
    for amp_dp in args.amp_min_dp:
        print(f"Testing amplified VCF with min_dp={amp_dp}, min_alt={args.min_alt}, min_vaf={args.min_vaf}...")
        amp_vars = parse_vcf(
            args.amplified, 
            min_qual=args.min_qual, 
            min_dp=amp_dp, 
            min_mq=args.min_mq, 
            min_alt=args.min_alt,
            min_vaf=args.min_vaf
        )
        amp_keys = set(amp_vars.keys())

        tp_sites = ctrl_keys.intersection(amp_keys)
        fn_sites = ctrl_keys - amp_keys
        fp_sites = amp_keys - ctrl_keys

        total_amp_vars = len(amp_keys)

        exact_gt_matches = sum(1 for pos in tp_sites if ctrl_vars[pos]['gt'] == amp_vars[pos]['gt'])

        sensitivity = (len(tp_sites) / total_ctrl_vars * 100) if total_ctrl_vars > 0 else 0.0
        precision = (len(tp_sites) / total_amp_vars * 100) if total_amp_vars > 0 else 0.0
        f1_score = (2 * precision * sensitivity / (precision + sensitivity)) if (precision + sensitivity) > 0 else 0.0
        genotype_concordance = (exact_gt_matches / len(tp_sites) * 100) if len(tp_sites) > 0 else 0.0

        total_ctrl_hets = 0
        concordant_hets = 0
        ado_genotype_dropout = 0
        ado_locus_dropout = 0
        allelic_imbalance = 0

        rows = []
        all_sites = sorted(list(ctrl_keys.union(amp_keys)))

        for chrom, pos in all_sites:
            in_ctrl = (chrom, pos) in ctrl_vars
            in_amp = (chrom, pos) in amp_vars

            if in_ctrl and in_amp:
                c = ctrl_vars[(chrom, pos)]
                a = amp_vars[(chrom, pos)]
                ctrl_gt, ctrl_dp, ctrl_vaf = c['gt'], c['dp'], c['vaf']
                amp_gt, amp_dp_val, amp_vaf = a['gt'], a['dp'], a['vaf']
                
                status = "True Positive (Exact Match)" if ctrl_gt == amp_gt else "True Positive (Genotype Discordant)"

                if is_het(ctrl_gt):
                    total_ctrl_hets += 1
                    if is_het(amp_gt):
                        concordant_hets += 1
                        if amp_vaf < 0.35 or amp_vaf > 0.65:
                            status += " | Allelic Imbalance"
                            allelic_imbalance += 1
                    elif is_hom_alt(amp_gt):
                        status = "True Positive | ADO (Turned Hom Alt)"
                        ado_genotype_dropout += 1

            elif in_ctrl and not in_amp:
                c = ctrl_vars[(chrom, pos)]
                ctrl_gt, ctrl_dp, ctrl_vaf = c['gt'], c['dp'], c['vaf']
                amp_gt, amp_dp_val, amp_vaf = "0/0", 0, 0.0
                status = "False Negative (Locus/Allele Dropout)"

                if is_het(ctrl_gt):
                    total_ctrl_hets += 1
                    ado_locus_dropout += 1

            else:  # in_amp and not in_ctrl
                a = amp_vars[(chrom, pos)]
                ctrl_gt, ctrl_dp, ctrl_vaf = "0/0", 0, 0.0
                amp_gt, amp_dp_val, amp_vaf = a['gt'], a['dp'], a['vaf']
                status = "False Positive (Amplification Artifact)"

            rows.append([
                chrom, pos,
                ctrl_vars[(chrom, pos)]['ref'] if in_ctrl else amp_vars[(chrom, pos)]['ref'],
                ctrl_vars[(chrom, pos)]['alt'] if in_ctrl else amp_vars[(chrom, pos)]['alt'],
                ctrl_gt, ctrl_dp, ctrl_vaf,
                amp_gt, amp_dp_val, amp_vaf,
                status
            ])

        # Write site-level output for this amp_dp run
        per_site_filename = f"{args.output_prefix}_dp{amp_dp}.tsv"
        with open(per_site_filename, 'w', newline='') as f:
            writer = csv.writer(f, delimiter='\t')
            writer.writerow(["CHROM", "POS", "REF", "ALT", "CTRL_GT", "CTRL_DP", "CTRL_VAF", "AMP_GT", "AMP_DP", "AMP_VAF", "STATUS"])
            writer.writerows(rows)

        total_ado = ado_genotype_dropout + ado_locus_dropout
        ado_rate = (total_ado / total_ctrl_hets * 100) if total_ctrl_hets > 0 else 0.0

        # Append metrics row to master summary table
        summary_rows.append([
            args.control_min_dp,
            amp_dp,
            args.min_alt,
            args.min_vaf,
            args.min_qual,
            args.min_mq,
            total_ctrl_vars,
            total_amp_vars,
            len(tp_sites),
            len(fn_sites),
            len(fp_sites),
            round(sensitivity, 4),
            round(precision, 4),
            round(f1_score, 4),
            round(genotype_concordance, 4),
            total_ctrl_hets,
            concordant_hets,
            ado_genotype_dropout,
            ado_locus_dropout,
            total_ado,
            round(ado_rate, 4),
            allelic_imbalance
        ])

    # Write combined summary table
    with open(args.summary_tsv, 'w', newline='') as f:
        writer = csv.writer(f, delimiter='\t')
        writer.writerows(summary_rows)

    print("Benchmarking complete!")

if __name__ == "__main__":
    main()
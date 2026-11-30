#!/usr/bin/env python3
import argparse
import csv
import gzip
import math
import re
import statistics
from collections import defaultdict

MISSING_GTS = {None, "", ".", "./.", ".|."}
MISSING_SAMPLE = {
    "raw": ".",
    "gt": None,
    "ad": None,
    "dp": None,
    "gq": None,
    "ab": None,
}

def open_text(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path, "rt")

def safe_int(value):
    if value in (None, "", "."):
        return None
    try:
        return int(value)
    except ValueError:
        return None

def parse_gt(value):
    if value in MISSING_GTS:
        return None
    parts = re.split(r"[\/|]", value)
    if not parts or any(x == "." for x in parts):
        return None
    try:
        return tuple(sorted(int(x) for x in parts))
    except ValueError:
        return None

def gt_string(gt):
    return "." if gt is None else "/".join(map(str, gt))

def is_homref(gt):
    return gt is not None and all(a == 0 for a in gt)

def is_nonref(gt):
    return gt is not None and any(a > 0 for a in gt)

def is_het(gt):
    return gt is not None and len(gt) == 2 and gt[0] != gt[1]

def parse_sample(fmt_keys, raw):
    values = raw.split(":") if raw not in (None, "") else []
    d = {key: (values[i] if i < len(values) else ".")
         for i, key in enumerate(fmt_keys)}

    gt = parse_gt(d.get("GT"))
    ad_raw = d.get("AD")
    ad = None
    if ad_raw not in (None, "", "."):
        try:
            ad = [int(x) if x != "." else 0 for x in ad_raw.split(",")]
        except ValueError:
            ad = None

    dp = safe_int(d.get("DP"))
    if dp is None and ad is not None:
        dp = sum(ad)

    gq = safe_int(d.get("GQ"))

    ab = None
    if ad is not None and len(ad) >= 2:
        denom = ad[0] + ad[1]
        if denom > 0:
            ab = ad[1] / denom

    return {
        "raw": raw,
        "gt": gt,
        "ad": ad,
        "dp": dp,
        "gq": gq,
        "ab": ab,
    }

def callable_gt(sample, min_dp, min_gq):
    """Evaluates strict site callability based solely on depth and genotype quality."""
    return (
        sample["gt"] is not None
        and sample["dp"] is not None
        and sample["dp"] >= min_dp
        and sample["gq"] is not None
        and sample["gq"] >= min_gq
    )

def get_effective_gt(sample, min_alt=0, min_vaf=0.0):
    """
    Applies post-genotyping ALT count and VAF filters to non-ref calls.
    Failing calls are reclassified as hom-ref (0, 0) without masking site callability.
    """
    gt = sample["gt"]
    if not is_nonref(gt):
        return gt

    ad = sample["ad"]
    alt_count = ad[1] if (ad is not None and len(ad) >= 2) else 0
    ab = sample["ab"] if sample["ab"] is not None else 0.0

    if alt_count < min_alt or ab < min_vaf:
        return (0, 0)
    return gt

def fmt_num(x, digits=6):
    if x is None or (isinstance(x, float) and math.isnan(x)):
        return "NA"
    if isinstance(x, int):
        return str(x)
    return f"{x:.{digits}f}"

def ratio(num, den):
    return None if den == 0 else num / den

def median_or_none(values):
    return None if not values else statistics.median(values)

def mean_or_none(values):
    return None if not values else statistics.mean(values)

def pearson(x, y):
    if len(x) < 2 or len(y) != len(x):
        return None
    mx, my = statistics.mean(x), statistics.mean(y)
    sx = sum((v - mx) ** 2 for v in x)
    sy = sum((v - my) ** 2 for v in y)
    if sx == 0 or sy == 0:
        return None
    return sum((a - mx) * (b - my) for a, b in zip(x, y)) / math.sqrt(sx * sy)

def ranks(values):
    order = sorted(range(len(values)), key=lambda i: values[i])
    out = [0.0] * len(values)
    i = 0
    while i < len(order):
        j = i + 1
        while j < len(order) and values[order[j]] == values[order[i]]:
            j += 1
        rank = (i + 1 + j) / 2.0
        for k in range(i, j):
            out[order[k]] = rank
        i = j
    return out

def spearman(x, y):
    if len(x) < 2 or len(y) != len(x):
        return None
    return pearson(ranks(x), ranks(y))

def classify_depth(sample, min_dp, min_gq):
    dp, gq, gt = sample["dp"], sample["gq"], sample["gt"]
    if dp is None:
        return "DP_missing"
    if dp == 0:
        return "DP_zero"
    if dp < min_dp:
        return "low_DP"
    if gt is None:
        return "adequate_DP_missing_GT"
    if gq is None or gq < min_gq:
        return "adequate_DP_low_or_missing_GQ"
    return "callable"

def load_vcf_sites(vcf_path, target_samples=None, include_filtered=False):
    """
    Reads a VCF file and extracts target sample data for biallelic Indels.
    Returns (selected_samples, sites_dict, filters_dict, total_records, excluded_filt, excluded_non_indel)
    """
    total_records = 0
    excluded_filtered = 0
    excluded_non_indel = 0
    sites = defaultdict(dict)
    filters = {}

    with open_text(vcf_path) as fh:
        sample_names = None
        sample_indices = {}

        for line in fh:
            if line.startswith("##"):
                continue
            if line.startswith("#CHROM"):
                header = line.rstrip("\n").split("\t")
                all_vcf_samples = header[9:]

                if target_samples is None:
                    sample_names = all_vcf_samples
                else:
                    missing = [s for s in target_samples if s not in all_vcf_samples]
                    if missing:
                        raise SystemExit(f"Sample(s) {missing!r} not found in {vcf_path}")
                    sample_names = target_samples

                sample_indices = {s: all_vcf_samples.index(s) for s in sample_names}
                continue
            if line.startswith("#") or not line.strip():
                continue
            if sample_names is None:
                raise SystemExit(f"VCF #CHROM header not found in {vcf_path}")

            total_records += 1
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 10:
                continue

            chrom, pos, _id, ref, alt, qual, filt, info, fmt = fields[:9]

            if not include_filtered and filt != "PASS":
                excluded_filtered += 1
                continue

            # Keep biallelic Indels (exclude multiallelics and single-nucleotide variants)
            if "," in alt or (len(ref) == 1 and len(alt) == 1):
                excluded_non_indel += 1
                continue

            site_key = (chrom, pos, ref, alt)
            filters[site_key] = filt
            fmt_keys = fmt.split(":")

            for name in sample_names:
                idx = sample_indices[name]
                raw_val = fields[9 + idx] if 9 + idx < len(fields) else "."
                sites[site_key][name] = parse_sample(fmt_keys, raw_val)

    return sample_names, sites, filters, total_records, excluded_filtered, excluded_non_indel

def main():
    ap = argparse.ArgumentParser(
        description="Compute Indel recovery metrics relative to a control sample VCF across DP thresholds."
    )
    ap.add_argument("--ctrl-vcf", required=True, help="Path to Control VCF file")
    ap.add_argument("--ctrl-sample", default="Ctrl", help="Sample column name for Control (default: Ctrl)")
    ap.add_argument("--query-vcf", required=True, help="Path to Query samples VCF file")
    ap.add_argument("--query-samples", nargs="*", default=None,
                    help="Query sample column names; default: all samples in Query VCF")
    ap.add_argument("-o", "--output-prefix", required=True)
    ap.add_argument("--ctrl-min-dp", type=int, default=10,
                    help="Fixed minimum DP threshold for Control sample (default: 10)")
    ap.add_argument("--query-min-dp", type=int, nargs="+", default=[5, 10, 15, 20],
                    help="One or more minimum DP thresholds to evaluate for Query samples (default: 5 10 15 20)")
    ap.add_argument("--min-gq", type=int, default=20)
    ap.add_argument("--min-alt", type=int, default=3,
                    help="Minimum ALT read count for non-ref calls (default: 3)")
    ap.add_argument("--min-vaf", type=float, default=0.25,
                    help="Minimum Variant Allele Frequency for non-ref calls (default: 0.25)")
    ap.add_argument("--min-ab-depth", type=int, default=10)
    ap.add_argument("--ab-low", type=float, default=0.20)
    ap.add_argument("--ab-high", type=float, default=0.80)
    ap.add_argument("--include-filtered", action="store_true",
                    help="Include records whose FILTER is not PASS or '.'")
    args = ap.parse_args()

    # 1. Parse Control VCF
    ctrl_names, ctrl_sites, ctrl_filters, c_total, c_filt, c_non_indel = load_vcf_sites(
        args.ctrl_vcf, [args.ctrl_sample], args.include_filtered
    )
    ctrl_sample_name = ctrl_names[0]

    # 2. Parse Query VCF
    query_names, query_sites, query_filters, q_total, q_filt, q_non_indel = load_vcf_sites(
        args.query_vcf, args.query_samples, args.include_filtered
    )

    stats = defaultdict(lambda: defaultdict(int))
    arrays = defaultdict(lambda: defaultdict(list))
    excluded_ctrl_low_quality = 0

    site_path = args.output_prefix + "_INDEL.per_site.tsv"
    summary_path = args.output_prefix + "_INDEL.summary.tsv"

    # 3. Create union of all unique variant site keys
    all_site_keys = sorted(
        set(ctrl_sites.keys()) | set(query_sites.keys()),
        key=lambda x: (x[0], int(x[1]) if x[1].isdigit() else x[1], x[2], x[3])
    )

    with open(site_path, "w", newline="") as site_fh:
        site_fields = [
            "CHROM", "POS", "REF", "ALT", "FILTER",
            "CTRL_GT", "CTRL_DP", "CTRL_GQ", "CTRL_AD", "CTRL_AB",
            "SAMPLE", "QUERY_MIN_DP", "QUERY_GT", "QUERY_DP", "QUERY_GQ", "QUERY_AD", "QUERY_AB",
            "CTRL_CLASS", "QUERY_DEPTH_CLASS", "SITE_OUTCOME",
            "GT_OUTCOME", "ADO_OUTCOME"
        ]
        sw = csv.DictWriter(site_fh, fieldnames=site_fields, delimiter="\t")
        sw.writeheader()

        for site_key in all_site_keys:
            chrom, pos, ref, alt = site_key
            filt = ctrl_filters.get(site_key, query_filters.get(site_key, "."))

            ctrl = ctrl_sites.get(site_key, {}).get(ctrl_sample_name, MISSING_SAMPLE)
            ctrl_callable = callable_gt(ctrl, args.ctrl_min_dp, args.min_gq)

            if not ctrl_callable:
                excluded_ctrl_low_quality += 1
                ctrl_gt = ctrl["gt"]
                ctrl_variant = False
                ctrl_homref = False
                ctrl_het = False
                ctrl_class = "uncallable"
            else:
                ctrl_gt = get_effective_gt(ctrl, args.min_alt, args.min_vaf)
                ctrl_variant = is_nonref(ctrl_gt)
                ctrl_homref = is_homref(ctrl_gt)
                ctrl_het = is_het(ctrl_gt)
                ctrl_class = "het" if ctrl_het else ("hom_alt" if ctrl_variant else "hom_ref")

            for sample_name in query_names:
                q = query_sites.get(site_key, {}).get(sample_name, MISSING_SAMPLE)

                for q_min_dp in args.query_min_dp:
                    key = (sample_name, q_min_dp)
                    st = stats[key]
                    ar = arrays[key]

                    q_callable = callable_gt(q, q_min_dp, args.min_gq)
                    q_gt = get_effective_gt(q, args.min_alt, args.min_vaf)
                    depth_class = classify_depth(q, q_min_dp, args.min_gq)

                    if q_callable and is_nonref(q_gt):
                        st["query_callable_indels"] += 1

                    site_outcome = "not_evaluated"
                    gt_outcome = "not_evaluated"
                    ado_outcome = "not_applicable"

                    if not ctrl_callable:
                        site_outcome = "ctrl_uncallable"
                    else:
                        st["ctrl_confident_sites"] += 1
                        if ctrl_variant:
                            st["ctrl_truth_indels"] += 1
                        elif ctrl_homref:
                            st["ctrl_homref_sites"] += 1

                        if ctrl_variant:
                            if q_callable:
                                st["truth_callable"] += 1
                                if is_nonref(q_gt):
                                    st["TP"] += 1
                                    site_outcome = "TP"
                                elif is_homref(q_gt):
                                    st["FN_homref"] += 1
                                    site_outcome = "FN_homref"

                                if q_gt == ctrl_gt:
                                    st["exact_GT_match_truth"] += 1
                                    gt_outcome = "match"
                                else:
                                    st["exact_GT_mismatch_truth"] += 1
                                    gt_outcome = "mismatch"
                            else:
                                st["FN_not_callable"] += 1
                                site_outcome = "FN_not_callable"
                                if depth_class in ("DP_missing", "DP_zero"):
                                    st["truth_DP_zero_or_missing"] += 1
                                elif depth_class == "low_DP":
                                    st["truth_low_DP"] += 1
                                else:
                                    st["truth_adequate_DP_not_callable"] += 1

                        elif ctrl_homref:
                            if q_callable:
                                st["ctrl_homref_query_callable"] += 1
                                if is_nonref(q_gt):
                                    st["FP"] += 1
                                    site_outcome = "FP"
                                else:
                                    st["TN_within_variant_VCF"] += 1
                                    site_outcome = "TN_within_variant_VCF"
                                if q_gt == ctrl_gt:
                                    st["exact_GT_match_all_callable"] += 1
                                    gt_outcome = "match"
                                else:
                                    st["exact_GT_mismatch_all_callable"] += 1
                                    gt_outcome = "mismatch"
                            else:
                                site_outcome = "ctrl_homref_query_not_callable"

                        if ctrl_variant and q_callable:
                            if q_gt == ctrl_gt:
                                st["exact_GT_match_all_callable"] += 1
                            else:
                                st["exact_GT_mismatch_all_callable"] += 1

                        if ctrl_het:
                            st["ctrl_het_truth"] += 1

                            if q_callable:
                                st["ctrl_het_query_callable"] += 1
                                if q_gt == (0, 1):
                                    st["het_retained"] += 1
                                    ado_outcome = "het_retained"
                                elif q_gt == (0, 0):
                                    st["ADO_ALT_lost"] += 1
                                    ado_outcome = "ALT_lost"
                                elif q_gt == (1, 1):
                                    st["ADO_REF_lost"] += 1
                                    ado_outcome = "REF_lost"
                                else:
                                    st["ADO_other_GT"] += 1
                                    ado_outcome = "other_GT"
                            else:
                                st["ctrl_het_not_callable"] += 1
                                ado_outcome = "not_callable"

                            ctrl_ad_depth = sum(ctrl["ad"][:2]) if ctrl["ad"] and len(ctrl["ad"]) >= 2 else 0
                            q_ad_depth = sum(q["ad"][:2]) if q["ad"] and len(q["ad"]) >= 2 else 0
                            if (
                                ctrl["ab"] is not None
                                and q["ab"] is not None
                                and ctrl_ad_depth >= args.min_ab_depth
                                and q_ad_depth >= args.min_ab_depth
                            ):
                                st["AB_loci"] += 1
                                ar["query_ab"].append(q["ab"])
                                ar["ctrl_ab"].append(ctrl["ab"])
                                ar["abs_ab_from_half"].append(abs(q["ab"] - 0.5))
                                ar["abs_ab_delta_ctrl"].append(abs(q["ab"] - ctrl["ab"]))
                                if q["ab"] < args.ab_low or q["ab"] > args.ab_high:
                                    st["severe_AB"] += 1
                                if q["ad"][1] == 0:
                                    st["zero_ALT_reads"] += 1
                                if q["ad"][0] == 0:
                                    st["zero_REF_reads"] += 1

                    sw.writerow({
                        "CHROM": chrom,
                        "POS": pos,
                        "REF": ref,
                        "ALT": alt,
                        "FILTER": filt,
                        "CTRL_GT": gt_string(ctrl_gt),
                        "CTRL_DP": ctrl["dp"] if ctrl["dp"] is not None else ".",
                        "CTRL_GQ": ctrl["gq"] if ctrl["gq"] is not None else ".",
                        "CTRL_AD": ",".join(map(str, ctrl["ad"])) if ctrl["ad"] is not None else ".",
                        "CTRL_AB": fmt_num(ctrl["ab"]),
                        "SAMPLE": sample_name,
                        "QUERY_MIN_DP": q_min_dp,
                        "QUERY_GT": gt_string(q_gt),
                        "QUERY_DP": q["dp"] if q["dp"] is not None else ".",
                        "QUERY_GQ": q["gq"] if q["gq"] is not None else ".",
                        "QUERY_AD": ",".join(map(str, q["ad"])) if q["ad"] is not None else ".",
                        "QUERY_AB": fmt_num(q["ab"]),
                        "CTRL_CLASS": ctrl_class,
                        "QUERY_DEPTH_CLASS": depth_class,
                        "SITE_OUTCOME": site_outcome,
                        "GT_OUTCOME": gt_outcome,
                        "ADO_OUTCOME": ado_outcome,
                    })

    summary_fields = [
        "sample", "method", "ctrl_min_dp", "query_min_dp", "min_gq", "min_alt", "min_vaf",
        "ctrl_confident_sites", "ctrl_truth_indels", "query_callable_indels", "TP", "FN_homref",
        "FN_not_callable", "sensitivity_recall",
        "ctrl_homref_sites", "ctrl_homref_query_callable", "FP",
        "TN_within_variant_VCF", "precision", "F1",
        "truth_callable", "truth_call_rate",
        "exact_GT_match_truth", "exact_GT_mismatch_truth",
        "exact_GT_concordance_truth_callable",
        "exact_GT_concordance_all_mutually_callable",
        "ctrl_het_truth", "ctrl_het_query_callable", "het_retained",
        "ADO_ALT_lost", "ADO_REF_lost", "ADO_total_rate",
        "ADO_ALT_lost_rate", "ADO_REF_lost_rate",
        "ctrl_het_not_callable",
        "truth_DP_zero_or_missing", "truth_low_DP",
        "truth_adequate_DP_not_callable",
        "AB_loci", "median_query_AB", "mean_query_AB",
        "median_abs_AB_minus_0.5", "median_abs_AB_delta_Ctrl",
        "severe_AB_fraction", "zero_ALT_read_fraction",
        "zero_REF_read_fraction", "AB_Pearson_vs_Ctrl",
        "AB_Spearman_vs_Ctrl"
    ]

    with open(summary_path, "w", newline="") as out:
        w = csv.DictWriter(out, fieldnames=summary_fields, delimiter="\t")
        w.writeheader()
        for sample_name in query_names:
            for q_min_dp in args.query_min_dp:
                key = (sample_name, q_min_dp)
                st = stats[key]
                ar = arrays[key]
                tp, fp = st["TP"], st["FP"]
                recall = ratio(tp, st["ctrl_truth_indels"])
                precision = ratio(tp, tp + fp)
                f1 = None if recall is None or precision is None or recall + precision == 0 else 2 * recall * precision / (recall + precision)
                ado_den = st["ctrl_het_query_callable"]
                all_match = st["exact_GT_match_all_callable"]
                all_mismatch = st["exact_GT_mismatch_all_callable"]

                method = sample_name.split("_", 1)[0] if "_" in sample_name else sample_name

                w.writerow({
                    "sample": sample_name,
                    "method": method,
                    "ctrl_min_dp": args.ctrl_min_dp,
                    "query_min_dp": q_min_dp,
                    "min_gq": args.min_gq,
                    "min_alt": args.min_alt,
                    "min_vaf": args.min_vaf,
                    "ctrl_confident_sites": st["ctrl_confident_sites"],
                    "ctrl_truth_indels": st["ctrl_truth_indels"],
                    "query_callable_indels": st["query_callable_indels"],
                    "TP": tp,
                    "FN_homref": st["FN_homref"],
                    "FN_not_callable": st["FN_not_callable"],
                    "sensitivity_recall": fmt_num(recall),
                    "ctrl_homref_sites": st["ctrl_homref_sites"],
                    "ctrl_homref_query_callable": st["ctrl_homref_query_callable"],
                    "FP": fp,
                    "TN_within_variant_VCF": st["TN_within_variant_VCF"],
                    "precision": fmt_num(precision),
                    "F1": fmt_num(f1),
                    "truth_callable": st["truth_callable"],
                    "truth_call_rate": fmt_num(ratio(st["truth_callable"], st["ctrl_truth_indels"])),
                    "exact_GT_match_truth": st["exact_GT_match_truth"],
                    "exact_GT_mismatch_truth": st["exact_GT_mismatch_truth"],
                    "exact_GT_concordance_truth_callable": fmt_num(
                        ratio(st["exact_GT_match_truth"], st["truth_callable"])
                    ),
                    "exact_GT_concordance_all_mutually_callable": fmt_num(
                        ratio(all_match, all_match + all_mismatch)
                    ),
                    "ctrl_het_truth": st["ctrl_het_truth"],
                    "ctrl_het_query_callable": ado_den,
                    "het_retained": st["het_retained"],
                    "ADO_ALT_lost": st["ADO_ALT_lost"],
                    "ADO_REF_lost": st["ADO_REF_lost"],
                    "ADO_total_rate": fmt_num(
                        ratio(st["ADO_ALT_lost"] + st["ADO_REF_lost"], ado_den)
                    ),
                    "ADO_ALT_lost_rate": fmt_num(ratio(st["ADO_ALT_lost"], ado_den)),
                    "ADO_REF_lost_rate": fmt_num(ratio(st["ADO_REF_lost"], ado_den)),
                    "ctrl_het_not_callable": st["ctrl_het_not_callable"],
                    "truth_DP_zero_or_missing": st["truth_DP_zero_or_missing"],
                    "truth_low_DP": st["truth_low_DP"],
                    "truth_adequate_DP_not_callable": st["truth_adequate_DP_not_callable"],
                    "AB_loci": st["AB_loci"],
                    "median_query_AB": fmt_num(median_or_none(ar["query_ab"])),
                    "mean_query_AB": fmt_num(mean_or_none(ar["query_ab"])),
                    "median_abs_AB_minus_0.5": fmt_num(median_or_none(ar["abs_ab_from_half"])),
                    "median_abs_AB_delta_Ctrl": fmt_num(median_or_none(ar["abs_ab_delta_ctrl"])),
                    "severe_AB_fraction": fmt_num(ratio(st["severe_AB"], st["AB_loci"])),
                    "zero_ALT_read_fraction": fmt_num(ratio(st["zero_ALT_reads"], st["AB_loci"])),
                    "zero_REF_read_fraction": fmt_num(ratio(st["zero_REF_reads"], st["AB_loci"])),
                    "AB_Pearson_vs_Ctrl": fmt_num(pearson(ar["ctrl_ab"], ar["query_ab"])),
                    "AB_Spearman_vs_Ctrl": fmt_num(spearman(ar["ctrl_ab"], ar["query_ab"])),
                })

    print(f"Wrote: {summary_path}")
    print(f"Wrote: {site_path}")
    print(f"Control VCF records read: {c_total} (Excluded FILTER: {c_filt}, Non-INDEL: {c_non_indel})")
    print(f"Query VCF records read:   {q_total} (Excluded FILTER: {q_filt}, Non-INDEL: {q_non_indel})")
    print(f"Ctrl sites failing DP/GQ/GT thresholds (or missing in Query VCF): {excluded_ctrl_low_quality}")

if __name__ == "__main__":
    main()
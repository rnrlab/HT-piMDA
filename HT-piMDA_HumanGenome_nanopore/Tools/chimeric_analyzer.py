#!/usr/bin/env python3
import argparse
import csv
import re
import statistics
from collections import Counter
import pysam


def parse_cigar_ref_len(cigar_str):
    """Calculate how many reference bases are covered by a CIGAR string."""
    ref_ops = set("MDNX=")
    length = 0
    ops = re.findall(r"(\d+)([MIDNSHP=X])", cigar_str)
    for count, op in ops:
        if op in ref_ops:
            length += int(count)
    return length


def parse_sa_tag(sa_str):
    """
    Parse the SAM SA tag string into a list of dictionaries.
    Format per entry: rname, pos, strand, CIGAR, mapQ, NM;
    """
    segments = []
    entries = sa_str.strip(";").split(";")
    for entry in entries:
        if not entry:
            continue
        parts = entry.split(",")
        if len(parts) >= 5:
            rname = parts[0]
            pos = int(parts[1]) - 1  # Convert 1-based SAM coordinate to 0-based
            strand = parts[2]
            cigar = parts[3]
            mapq = int(parts[4])

            ref_len = parse_cigar_ref_len(cigar)
            end = pos + ref_len

            segments.append(
                {
                    "rname": rname,
                    "start": pos,
                    "end": end,
                    "strand": strand,
                    "mapq": mapq,
                }
            )
    return segments


def analyze_chimeric_reads(
    bam_path, min_mapq=0, output_csv=None, summary_csv=None
):
    bam = pysam.AlignmentFile(bam_path, "rb")

    total_mapped = 0
    total_chimeric = 0

    # Metric collections
    part_counts = []
    chimeric_types = Counter()
    intra_distances = []
    per_read_data = []

    for read in bam.fetch(until_eof=True):
        # Process only primary alignments to guarantee 1 evaluation per read
        if read.is_unmapped or read.is_secondary or read.is_supplementary:
            continue

        if read.mapping_quality < min_mapq:
            continue

        total_mapped += 1

        if not read.has_tag("SA"):
            continue

        # Parse primary segment
        primary_seg = {
            "rname": read.reference_name,
            "start": read.reference_start,
            "end": read.reference_end,
            "strand": "-" if read.is_reverse else "+",
            "mapq": read.mapping_quality,
        }

        # Parse supplementary segments from SA tag
        sa_segments = parse_sa_tag(read.get_tag("SA"))

        # Combine all parts (Primary + SA entries)
        all_segments = [primary_seg] + sa_segments
        num_parts = len(all_segments)

        total_chimeric += 1
        part_counts.append(num_parts)

        # 1. Chromosome matching check
        chromosomes = set(s["rname"] for s in all_segments)
        is_inter_chromosomal = len(chromosomes) > 1

        # 2. Strand orientation check
        strands = set(s["strand"] for s in all_segments)
        has_strand_inversion = len(strands) > 1

        # 3. Calculate genomic distance (if intra-chromosomal)
        distances = []
        if not is_inter_chromosomal:
            # Sort segments along the chromosome coordinate
            sorted_segs = sorted(all_segments, key=lambda x: x["start"])
            for i in range(len(sorted_segs) - 1):
                # Gap between adjacent segments
                gap = max(
                    0, sorted_segs[i + 1]["start"] - sorted_segs[i]["end"]
                )
                distances.append(gap)
                intra_distances.append(gap)

        # Categorize chimeric structure
        if is_inter_chromosomal:
            c_type = "Inter-chromosomal"
        elif has_strand_inversion:
            c_type = "Intra-chromosomal (Inverted)"
        else:
            c_type = "Intra-chromosomal (Same Strand)"

        chimeric_types[c_type] += 1

        if output_csv:
            per_read_data.append(
                {
                    "read_id": read.query_name,
                    "num_parts": num_parts,
                    "category": c_type,
                    "chromosomes": ";".join(sorted(chromosomes)),
                    "min_gap_bp": min(distances) if distances else "N/A",
                    "max_gap_bp": max(distances) if distances else "N/A",
                }
            )

    bam.close()

    # --- Write Statistical Summary to CSV ---
    summary_data = []

    # Overview Metrics
    rate = (total_chimeric / total_mapped * 100) if total_mapped > 0 else 0.0
    summary_data.extend(
        [
            {
                "category": "overview",
                "metric": "total_mapped_reads",
                "value": total_mapped,
            },
            {
                "category": "overview",
                "metric": "total_chimeric_reads",
                "value": total_chimeric,
            },
            {
                "category": "overview",
                "metric": "chimerism_rate_pct",
                "value": round(rate, 4),
            },
        ]
    )

    if total_chimeric > 0:
        # 1. Number of Parts Summary & Distribution
        summary_data.extend(
            [
                {
                    "category": "parts_summary",
                    "metric": "mean_parts",
                    "value": round(statistics.mean(part_counts), 4),
                },
                {
                    "category": "parts_summary",
                    "metric": "median_parts",
                    "value": statistics.median(part_counts),
                },
                {
                    "category": "parts_summary",
                    "metric": "max_parts",
                    "value": max(part_counts),
                },
            ]
        )

        for parts, freq in sorted(Counter(part_counts).items()):
            pct = (freq / total_chimeric) * 100
            summary_data.append(
                {
                    "category": "parts_distribution",
                    "metric": f"count_parts_{parts}",
                    "value": freq,
                }
            )
            summary_data.append(
                {
                    "category": "parts_distribution",
                    "metric": f"pct_parts_{parts}",
                    "value": round(pct, 4),
                }
            )

        # 2. Chimeric Classifications
        for ctype, freq in chimeric_types.most_common():
            pct = (freq / total_chimeric) * 100
            metric_key = (
                ctype.lower()
                .replace(" ", "_")
                .replace("(", "")
                .replace(")", "")
            )
            summary_data.append(
                {
                    "category": "chimeric_classification",
                    "metric": f"count_{metric_key}",
                    "value": freq,
                }
            )
            summary_data.append(
                {
                    "category": "chimeric_classification",
                    "metric": f"pct_{metric_key}",
                    "value": round(pct, 4),
                }
            )

        # 3. Genomic Distance Metrics (bp)
        if intra_distances:
            summary_data.extend(
                [
                    {
                        "category": "genomic_distance_bp",
                        "metric": "mean_gap_distance",
                        "value": round(statistics.mean(intra_distances), 4),
                    },
                    {
                        "category": "genomic_distance_bp",
                        "metric": "median_gap_distance",
                        "value": statistics.median(intra_distances),
                    },
                    {
                        "category": "genomic_distance_bp",
                        "metric": "min_gap_distance",
                        "value": min(intra_distances),
                    },
                    {
                        "category": "genomic_distance_bp",
                        "metric": "max_gap_distance",
                        "value": max(intra_distances),
                    },
                ]
            )

    # Export Summary CSV
    if summary_csv:
        with open(summary_csv, "w", newline="") as f:
            writer = csv.DictWriter(
                f, fieldnames=["category", "metric", "value"]
            )
            writer.writeheader()
            writer.writerows(summary_data)
        print(f"Saved summary statistics to: {summary_csv}")

    # Export Per-Read CSV
    if output_csv and per_read_data:
        with open(output_csv, "w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=per_read_data[0].keys())
            writer.writeheader()
            writer.writerows(per_read_data)
        print(f"Saved per-read details to: {output_csv}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="Analyze chimeric ONT alignments from BAM."
    )
    parser.add_argument(
        "-b", "--bam", required=True, help="Path to input sorted BAM file"
    )
    parser.add_argument(
        "-q",
        "--min-mapq",
        type=int,
        default=10,
        help="Minimum MapQ filter (default: 10)",
    )
    parser.add_argument(
        "-o",
        "--output-csv",
        help="Optional CSV file to save per-read details",
    )
    parser.add_argument(
        "-s",
        "--summary-csv",
        help="Optional CSV file to save summary metrics for plotting in R",
    )

    args = parser.parse_args()
    analyze_chimeric_reads(
        args.bam, args.min_mapq, args.output_csv, args.summary_csv
    )
#!/usr/bin/env python3

import argparse
import csv
from collections import defaultdict


def parse_args():
    parser = argparse.ArgumentParser(
        description="Aggregate per-target coverage BED file to per-gene statistics."
    )
    parser.add_argument(
        "--input",
        type=str,
        required=True,
        help="Per-target coverage bedfile (output from gvcf2bed2.py)",
    )
    parser.add_argument(
        "--output",
        type=str,
        required=True,
        help="Output filename with calculations per gene (.bed)",
    )
    return parser.parse_args()


def aggregate_per_gene(input_file: str, output_file: str):
    # Groepeer per (gene, chr)
    genes = defaultdict(
        lambda: {
            "gene_start": float("inf"),
            "gene_stop": float("-inf"),
            "weighted_gq_low": 0.0,
            "weighted_gq_med": 0.0,
            "weighted_gq_high": 0.0,
            "summedDP": 0.0,
            "targetSize": 0,
            "numberBasesDPInCategoryLow": 0,
            "numberBasesZeroCoverage": 0,
        }
    )

    with open(input_file, mode="r", newline="") as infile:
        reader = csv.DictReader(infile, delimiter="\t")

        for row in reader:
            key = (row["gene"], row["chr"])
            g = genes[key]

            start = int(row["start"])
            stop = int(row["stop"])
            target_size = int(row["targetSize"])

            # Strip '%' en zet om naar float
            gq_low = float(row["GQ_low"].rstrip("%"))
            gq_med = float(row["GQ_medium"].rstrip("%"))
            gq_high = float(row["GQ_high"].rstrip("%"))

            # Update min start en max stop per gen
            if start < g["gene_start"]:
                g["gene_start"] = start
            if stop > g["gene_stop"]:
                g["gene_stop"] = stop

            # Tel basen gewogen op voor exacte percentages per gen
            g["weighted_gq_low"] += gq_low * target_size
            g["weighted_gq_med"] += gq_med * target_size
            g["weighted_gq_high"] += gq_high * target_size

            g["summedDP"] += float(row["summedDP"])
            g["targetSize"] += target_size
            g["numberBasesDPInCategoryLow"] += int(row["numberBasesDPInCategoryLow"])
            g["numberBasesZeroCoverage"] += int(row["numberBasesZeroCoverage"])

    # Let op: controleer of je inputbestand 'DP<10' of 'DP<20' gebruikt
    fieldnames = [
        "gene",
        "chr",
        "gene_start",
        "gene_stop",
        "GQ_low",
        "GQ_medium",
        "GQ_high",
        "avgDp",
        "percentage DP<20",
        "percentage DP>20",
        "summedDP",
        "targetSize",
        "numberBasesDPInCategoryLow",
        "numberBasesZeroCoverage",
    ]

    with open(output_file, mode="w", newline="") as outfile:
        writer = csv.DictWriter(outfile, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()

        for (gene, chrom), g in genes.items():
            ts = g["targetSize"]

            if ts > 0:
                gq_low_pct = round(g["weighted_gq_low"] / ts, 2)
                gq_med_pct = round(g["weighted_gq_med"] / ts, 2)
                gq_high_pct = round(g["weighted_gq_high"] / ts, 2)
                avg_dp = round(g["summedDP"] / ts, 2)
                dp_low_pct = round((g["numberBasesDPInCategoryLow"] / ts) * 100, 2)
                dp_high_pct = round(100.0 - dp_low_pct, 2)
            else:
                gq_low_pct = gq_med_pct = gq_high_pct = avg_dp = dp_low_pct = dp_high_pct = 0.0

            writer.writerow(
                {
                    "gene": gene,
                    "chr": chrom,
                    "gene_start": g["gene_start"],
                    "gene_stop": g["gene_stop"],
                    "GQ_low": gq_low_pct,
                    "GQ_medium": gq_med_pct,
                    "GQ_high": gq_high_pct,
                    "avgDp": avg_dp,
                    "percentage DP<20": dp_low_pct,
                    "percentage DP>20": dp_high_pct,
                    "summedDP": int(g["summedDP"]) if g["summedDP"].is_integer() else round(g["summedDP"], 2),
                    "targetSize": ts,
                    "numberBasesDPInCategoryLow": g["numberBasesDPInCategoryLow"],
                    "numberBasesZeroCoverage": g["numberBasesZeroCoverage"],
                }
            )

    print(f"output file: {output_file}")


def main():
    args = parse_args()
    aggregate_per_gene(args.input, args.output)


if __name__ == "__main__":
    main()


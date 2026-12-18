#!/usr/bin/env python3

import argparse
from cyvcf2 import VCF


def get_format_value(record, format_field: str, sample_idx: int):
    """Haalt een FORMAT-waarde (zoals DP of GQ) op uit een cyvcf2-record."""
    try:
        arr = record.format(format_field)
    except KeyError:
        return record.QUAL if record.QUAL is not None else None

    if arr is not None:
        val = arr[sample_idx][0]
        # cyvcf2 gebruikt soms negatieve getallen (bijv. -2147483648) voor missing values ('.')
        if val is not None and val >= 0:
            return int(val) if record.QUAL is not None else val

    return record.QUAL if record.QUAL is not None else None


def get_gq_group(quality_score: float, gq_thresholds: dict) -> str:
    if quality_score < gq_thresholds['low']:
        return 'low'
    elif quality_score > gq_thresholds['medium']:
        return 'high'
    return 'medium'


def get_dp_group(depth: float, dp_thresholds: dict) -> str:
    if depth < dp_thresholds['low']:
        return 'low'
    return 'normal'


def calculate_stats_per_target(
    chrom: str,
    start: str,
    stop: str,
    gvcf: VCF,
    sample_idx: int,
    gq_thresholds: dict,
    dp_thresholds: dict,
):
    """Berekent gemiddelde GQ en DP statistieken voor een gegeven target-regio."""
    summed_dp = 0
    summed_gq = 0
    summed_region_size = 0

    region = f"{chrom}:{start}-{stop}"
    target_start = int(start)
    target_end = int(stop)
    target_size = target_end - target_start
    count_zeros = 0
    has_variants = False

    gq_bases = {'low': 0, 'medium': 0, 'high': 0}
    dp_bases = {'low': 0, 'normal': 0}

    for v in gvcf(region):
        if v is None:
            continue
        has_variants = True

        # Sla gVCF-blokken over die een END-tag in INFO hebben (zoals in het origineel)
        if "END" in v.INFO:
            continue

        region_start = int(v.start)
        region_end = int(v.end)

        # Bepaal de overlap tussen het record en de target-regio
        overlap_start = max(region_start, target_start)
        overlap_end = min(region_end, target_end)
        number_bases = max(0, overlap_end - overlap_start)

        raw_dp = get_format_value(v, 'DP', sample_idx)
        dp_val = int(raw_dp) if raw_dp is not None else 0

        if dp_val == 0:
            count_zeros += number_bases

        summed_dp += dp_val * number_bases

        raw_gq = get_format_value(v, 'GQ', sample_idx)
        if raw_gq is None:
            gq_group = 'low'
            dp_group = 'low'
        else:
            gq_val = int(raw_gq)
            summed_gq += gq_val * number_bases
            summed_region_size += number_bases
            gq_group = get_gq_group(gq_val, gq_thresholds)
            dp_group = get_dp_group(dp_val, dp_thresholds)

        gq_bases[gq_group] += number_bases
        dp_bases[dp_group] += number_bases

    if has_variants and target_size > 0:
        avg_dp = str(summed_dp / target_size)
        pct_gq_low = (gq_bases['low'] / target_size) * 100
        pct_gq_med = (gq_bases['medium'] / target_size) * 100
        pct_gq_high = (gq_bases['high'] / target_size) * 100

        pct_dp_low = (dp_bases['low'] / target_size) * 100
        pct_dp_norm = (dp_bases['normal'] / target_size) * 100
        num_bases_dp_low = dp_bases['low']

        return (
            pct_gq_low,
            pct_gq_med,
            pct_gq_high,
            avg_dp,
            pct_dp_low,
            pct_dp_norm,
            summed_dp,
            summed_region_size,
            num_bases_dp_low,
            count_zeros,
        )
    else:
        return (0, 0, 0, 0, 0, 0, 0, target_size, target_size, target_size)


def read_targets(
    bed_path: str,
    gvcf: VCF,
    output_file: str,
    sample_idx: int,
    gq_thresholds: dict,
    dp_thresholds: dict,
):
    """Leest targets uit een BED-bestand en schrijft de berekende statistieken weg."""
    header = (
        "chr\tstart\tstop\tgene\tGQ_low\tGQ_medium\tGQ_high\tavgDp\t"
        "percentage DP<10\tpercentage DP>10\tsummedDP\ttargetSize\t"
        "numberBasesDPInCategoryLow\tnumberBasesZeroCoverage\n"
    )

    with open(output_file, "w") as ohandle, open(bed_path, "r") as f:
        ohandle.write(header)
        for line in f:
            if not line.strip():
                continue
            content = line.strip().split()
            chrom, start, stop = content[0], content[1], content[2]
            gene_name = content[3] if len(content) > 3 else "unknown"

            res = calculate_stats_per_target(
                chrom, start, stop, gvcf, sample_idx, gq_thresholds, dp_thresholds
            )

            row = (
                f"{chrom}\t{start}\t{stop}\t{gene_name}\t"
                f"{res[0]:.2f}%\t{res[1]:.2f}%\t{res[2]:.2f}%\t"
                f"{res[3]}\t{res[4]}\t{res[5]}\t{res[6]}\t{res[7]}\t{res[8]}\t{res[9]}\n"
            )
            ohandle.write(row)


def main():
    desc = "Create a BED stats file from a gVCF based on target regions."
    parser = argparse.ArgumentParser(description=desc)

    parser.add_argument("-I", "--input", type=str, required=True, help="Input gVCF (.gz + .tbi)")
    parser.add_argument("-O", "--output", type=str, required=True, help="Output bed file")
    parser.add_argument("-s", "--sample", type=str, required=False, help="Sample name in gVCF")
    parser.add_argument(
        "-q", "--qualityThresholds", type=int, nargs=2, default=[20, 50],
        help="Genotype quality thresholds: low medium (default: 20 50)"
    )
    parser.add_argument(
        "-d", "--depthThresholds", type=int, nargs=1, default=[10],
        help="Depth threshold for low coverage (default: 10)"
    )
    parser.add_argument(
        "-b", "--bedfile", type=str, required=True,
        help="Target bedfile (columns: chr, start, stop, gene)"
    )

    args = parser.parse_args()

    gq_thresholds = {
        'low': args.qualityThresholds[0],
        'medium': args.qualityThresholds[1],
    }
    dp_thresholds = {
        'low': args.depthThresholds[0],
    }

    gvcf = VCF(args.input)
    sample_idx = gvcf.samples.index(args.sample) if args.sample else 0

    read_targets(
        bed_path=args.bedfile,
        gvcf=gvcf,
        output_file=args.output,
        sample_idx=sample_idx,
        gq_thresholds=gq_thresholds,
        dp_thresholds=dp_thresholds,
    )


if __name__ == "__main__":
    main()


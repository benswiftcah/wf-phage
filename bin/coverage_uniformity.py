#!/usr/bin/env python3
"""Windowed read-depth uniformity for an assembled genome.

Why this matters: a reference-based completeness estimate cannot tell a genome
that is genuinely short from one where the assembler collapsed a long repeat.
Read depth can. If a region of the assembly really represents two copies, reads
from both pile onto it and that window sits at roughly twice the median.

Flat depth is therefore positive evidence that the assembly is the whole genome
at single copy, independent of any reference database.
"""
import argparse
import statistics
import sys


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--depth", required=True, help="samtools depth -a output")
    ap.add_argument("--sample", required=True)
    ap.add_argument("--window", type=int, default=500)
    ap.add_argument("--high", type=float, default=1.7,
                    help="window/median at or above this looks like a collapsed repeat")
    ap.add_argument("--low", type=float, default=0.3,
                    help="window/median at or below this is a gap or a poorly covered end")
    ap.add_argument("--out", required=True)
    ap.add_argument("--summary", required=True)
    args = ap.parse_args()

    depths = {}
    for line in open(args.depth):
        f = line.split("\t")
        if len(f) < 3:
            continue
        depths.setdefault(f[0], []).append(int(f[2]))

    if not depths:
        with open(args.summary, "w") as fh:
            fh.write(f"{args.sample}\tNA\tNA\tNA\tNA\tno depth data\n")
        open(args.out, "w").close()
        return

    # the genome is the longest contig; the rest are not what we are checking
    contig = max(depths, key=lambda c: len(depths[c]))
    d = depths[contig]
    median = statistics.median(d)

    rows, high, low, within = [], 0, 0, 0
    for start in range(0, len(d), args.window):
        chunk = d[start:start + args.window]
        if not chunk:
            continue
        mean = sum(chunk) / len(chunk)
        ratio = mean / median if median else 0.0
        if ratio >= args.high:
            flag = "high - possible collapsed repeat"
            high += 1
        elif ratio <= args.low:
            flag = "low"
            low += 1
        else:
            flag = "ok"
        if 0.5 <= ratio <= 1.5:
            within += 1
        rows.append((contig, start + 1, min(start + args.window, len(d)),
                     round(mean, 1), round(ratio, 3), flag))

    n = len(rows)
    pct_within = 100.0 * within / n if n else 0.0

    if median == 0:
        verdict = "no coverage"
    elif high == 0 and pct_within >= 95:
        verdict = "uniform - no evidence of a collapsed repeat"
    elif high == 0:
        verdict = f"no high-depth window, but only {pct_within:.0f}% within +/-50% of median"
    else:
        bases = high * args.window
        verdict = (f"{high} window(s) at >={args.high}x median "
                   f"(~{bases:,} bp) - check for a collapsed repeat")

    with open(args.out, "w") as fh:
        fh.write("contig\tstart\tend\tmean_depth\tratio_to_median\tflag\n")
        for r in rows:
            fh.write("\t".join(map(str, r)) + "\n")

    with open(args.summary, "w") as fh:
        fh.write(f"{args.sample}\t{contig}\t{median:.0f}\t{pct_within:.1f}\t{high}\t{verdict}\n")

    print(f"{args.sample}: median depth {median:.0f}x, "
          f"{pct_within:.1f}% of windows within +/-50%, {high} high window(s) - {verdict}")


if __name__ == "__main__":
    sys.exit(main())

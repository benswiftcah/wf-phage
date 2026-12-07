#!/usr/bin/env python3
"""Condense PhageTerm's per-position statistics into one line per sample.

PhageTerm writes <title>_statistics.csv with, per genome position, the starting-
position coverage (SPC) on each strand, T (= SPC / coverage) and an adjusted
p-value. The strongest significant peak on the + strand marks the left end and
on the - strand the right end. The packaging class itself (COS / DTR / headful /
Mu-like) is in the PDF report - this summary is a quick pointer, not a replacement.
"""
import argparse
import csv
import os

ALPHA = 0.05


def to_float(x, default=1.0):
    try:
        return float(x)
    except (TypeError, ValueError):
        return default


def best_peak(rows, t_col, p_col):
    best = None
    for r in rows:
        t = to_float(r.get(t_col), 0.0)
        if best is None or t > to_float(best.get(t_col), 0.0):
            best = r
    if best is None:
        return None, None, None
    return best.get("Position"), to_float(best.get(t_col), 0.0), to_float(best.get(p_col))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sample", required=True)
    ap.add_argument("--stats", required=True)
    ap.add_argument("--log")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    header = ["sample", "left_terminus", "left_T", "left_padj",
              "right_terminus", "right_T", "right_padj", "interpretation"]
    row = [a.sample, "NA", "NA", "NA", "NA", "NA", "NA", ""]

    low_cov = False
    if a.log and os.path.exists(a.log):
        with open(a.log, errors="replace") as fh:
            low_cov = "coverage is low" in fh.read()

    if not os.path.exists(a.stats) or os.path.getsize(a.stats) == 0:
        row[-1] = "PhageTerm produced no statistics (failed or too few reads) - see phageterm log"
    else:
        with open(a.stats, newline="") as fh:
            rows = list(csv.DictReader(fh))
        lpos, lt, lp = best_peak(rows, "T +", "padj +")
        rpos, rt, rp = best_peak(rows, "T -", "padj -")
        row[1:7] = [lpos or "NA", f"{lt:.3g}" if lt is not None else "NA", f"{lp:.3g}" if lp is not None else "NA",
                    rpos or "NA", f"{rt:.3g}" if rt is not None else "NA", f"{rp:.3g}" if rp is not None else "NA"]
        lsig = lp is not None and lp < ALPHA
        rsig = rp is not None and rp < ALPHA
        if lsig and rsig:
            interp = "fixed termini on both strands (cos- or DTR-type) - class and repeat/overhang in PDF"
        elif lsig or rsig:
            interp = "single significant end (consistent with pac-site headful packaging) - see PDF"
        else:
            interp = ("no significant termini (circularly permuted/headful without pac site, "
                      "or too few read ends)")
        if low_cov:
            interp += "; PhageTerm warned coverage is low - treat as indicative"
        row[-1] = interp

    with open(a.out, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(header)
        w.writerow(row)


if __name__ == "__main__":
    main()

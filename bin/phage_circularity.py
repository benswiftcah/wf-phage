#!/usr/bin/env python3
"""Inspect polished phage contigs for circularity, direct terminal repeats (DTRs)
and concatemers. Combines Flye's own circularity call with a sequence-level check.

Output TSV columns:
  sample, contig, length, flye_circular, flye_coverage, terminal_repeat_bp,
  repeat_unit_bp, interpretation
"""
import argparse
import csv
import gzip

KMER = 31
MAX_MISMATCH_FRAC = 0.01   # tolerated substitutions when comparing repeat copies
CONCATEMER_FRAC = 0.30     # a "terminal repeat" longer than this share of the contig is a duplication


def read_fasta(path):
    opener = gzip.open if path.endswith(".gz") else open
    seqs, name, buf = {}, None, []
    with opener(path, "rt") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(buf).upper()
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line)
    if name is not None:
        seqs[name] = "".join(buf).upper()
    return seqs


def read_flye_info(path):
    info = {}
    if not path:
        return info
    with open(path) as fh:
        rows = csv.DictReader(fh, delimiter="\t")
        for r in rows:
            name = r.get("seq_name") or r.get("#seq_name")
            if name:
                info[name] = r
    return info


def similar(a, b):
    if len(a) != len(b) or not a:
        return False
    mism = sum(1 for x, y in zip(a, b) if x != y)
    return mism <= max(1, int(len(a) * MAX_MISMATCH_FRAC))


def terminal_repeat(seq):
    """Longest L such that seq[:L] ~= seq[-L:], found by locating the first k-mer
    later in the contig. Returns (L, position_of_second_copy) or (0, None)."""
    n = len(seq)
    if n < 2 * KMER:
        return 0, None
    seed = seq[:KMER]
    best = (0, None)
    start = 1
    while True:
        p = seq.find(seed, start)
        if p == -1:
            break
        L = n - p
        if L >= KMER and similar(seq[:L], seq[p:]):
            if L > best[0]:
                best = (L, p)
        start = p + 1
    return best


def interpret(length, flye_circ, rep_len, unit):
    if rep_len and rep_len > CONCATEMER_FRAC * length:
        return (f"possible concatemer/duplicated assembly: sequence repeats every ~{unit:,} bp - "
                f"true genome is likely ~{unit:,} bp; trim before submission")
    if rep_len >= KMER:
        return f"linear genome with ~{rep_len:,} bp direct terminal repeat (DTR)"
    if flye_circ == "Y":
        return ("circular contig: genome is circularly permuted, cos-type, or the ends were joined "
                "by the assembler - see PhageTerm for the packaging mode")
    return "linear contig, no terminal repeat detected (could be incomplete; check CheckV)"


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--sample", required=True)
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--flye-info")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    seqs = read_fasta(a.fasta)
    info = read_flye_info(a.flye_info)

    with open(a.out, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["sample", "contig", "length", "flye_circular", "flye_coverage",
                    "terminal_repeat_bp", "repeat_unit_bp", "interpretation"])
        for name, seq in seqs.items():
            fi = info.get(name, {})
            circ = fi.get("circ.", "NA")
            cov = fi.get("cov.", "NA")
            rep_len, pos = terminal_repeat(seq)
            unit = pos if pos else 0
            w.writerow([a.sample, name, len(seq), circ, cov, rep_len, unit,
                        interpret(len(seq), circ, rep_len, unit)])


if __name__ == "__main__":
    main()

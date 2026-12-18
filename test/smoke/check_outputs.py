#!/usr/bin/env python3
"""Check a smoke-test run actually produced correct results.

The workflow deliberately lets one sample fail without stopping the others, so a
run can 'succeed' while quietly producing nothing useful. This asserts on the
output instead, and exits non-zero with a plain list of what went wrong.

Usage:  python3 test/smoke/check_outputs.py <output_dir> [--expect-annotation]
"""
import argparse
import csv
import os
import sys

EXPECTED_PHAGE_LEN = 12_000
LENGTH_TOLERANCE = 0.25        # assemblers leave overhang on circular genomes


def read_tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def fasta_lengths(path):
    lengths, name, n = {}, None, 0
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name:
                    lengths[name] = n
                name, n = line[1:].split()[0], 0
            else:
                n += len(line.strip())
    if name:
        lengths[name] = n
    return lengths


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("output_dir")
    ap.add_argument("--expect-pharokka", action="store_true",
                    help="also require Pharokka annotation (needs the Pharokka database)")
    ap.add_argument("--expect-checkv", action="store_true",
                    help="also require CheckV results (needs the CheckV database)")
    a = ap.parse_args()
    out = a.output_dir
    problems = []

    def need(path, what):
        full = os.path.join(out, path)
        if not os.path.exists(full):
            problems.append(f"missing {what}: {path}")
            return None
        if os.path.getsize(full) == 0:
            problems.append(f"empty {what}: {path}")
            return None
        return full

    report = need("wf-phage-report.html", "report")
    summary = need("wf-phage-summary.tsv", "summary table")
    if not summary:
        print("FAILED\n  " + "\n  ".join(problems))
        return 1

    rows = {r["sample"]: r for r in read_tsv(summary)}
    expected_samples = ["smoke_clean", "smoke_hostmix"]
    for s in expected_samples:
        if s not in rows:
            problems.append(f"sample missing from summary: {s}")

    if report:
        html = open(report, errors="replace").read()
        for s in expected_samples:
            if s not in html:
                problems.append(f"sample missing from report: {s}")
        if "genome size not measured" in html:
            problems.append("genome size measurement failed (report says it was not measured)")

    lo = EXPECTED_PHAGE_LEN * (1 - LENGTH_TOLERANCE)
    hi = EXPECTED_PHAGE_LEN * (1 + LENGTH_TOLERANCE)

    for s in expected_samples:
        r = rows.get(s)
        if not r:
            continue

        if r.get("status", "").startswith("assembly failed"):
            problems.append(f"{s}: assembly failed")
            continue

        # the assembled genome must exist and be about the right length
        genome = need(f"{s}/final/{s}.final.fasta", f"final genome for {s}")
        if genome:
            lengths = fasta_lengths(genome)
            if not lengths:
                problems.append(f"{s}: final genome has no sequences")
            else:
                unpadded = [n for n in lengths
                            if n.startswith("contig_") and not n[7:].isdigit()
                            or (n.startswith("contig_") and n[7:].isdigit() and len(n[7:]) < 4)]
                if unpadded:
                    problems.append(
                        f"{s}: contig names are not zero-padded ({', '.join(sorted(unpadded)[:3])}) "
                        "- Pharokka will crash on duplicate protein ids")
                longest = max(lengths.values())
                if not (lo <= longest <= hi):
                    problems.append(
                        f"{s}: longest contig {longest:,} bp is outside "
                        f"{lo:,.0f}-{hi:,.0f} bp (expected ~{EXPECTED_PHAGE_LEN:,})")

        # the measurement must be sane, not just present
        measured = r.get("measured_genome_size")
        if measured in (None, "", "0"):
            problems.append(f"{s}: genome size was not measured")
        else:
            m = float(measured)
            if not (lo <= m <= hi):
                problems.append(
                    f"{s}: measured genome size {m:,.0f} bp is outside {lo:,.0f}-{hi:,.0f} bp")

        if a.expect_checkv and not r.get("checkv_quality"):
            problems.append(f"{s}: no CheckV result")

        if a.expect_pharokka:
            cds = r.get("cds")
            if not cds or int(float(cds)) < 5:
                problems.append(f"{s}: Pharokka found {cds or 'no'} CDS (expected many)")
            need(f"{s}/pharokka/{s}.gbk", f"GenBank annotation for {s}")

    # filtering must not wipe a sample out
    clean = rows.get("smoke_clean", {})
    try:
        if clean.get("filtered_reads") is not None and int(clean["filtered_reads"]) == 0:
            problems.append("smoke_clean: filtering removed every read")
    except (ValueError, TypeError):
        pass

    check_new_outputs(out, expected_samples, problems)

    if problems:
        print("FAILED")
        for p in problems:
            print(f"  - {p}")
        return 1

    print("PASSED")
    for s in expected_samples:
        r = rows[s]
        print(f"  {s}: {r.get('n_contigs')} contig(s), longest {r.get('genome_length')} bp, "
              f"measured {r.get('measured_genome_size')} bp, "
              f"CheckV {r.get('checkv_quality') or '-'}, CDS {r.get('cds') or '-'}")
    return 0



def check_new_outputs(out, samples, failures):
    """The v0.3.0 additions: one genome per sample, and the depth check."""
    genomes = os.path.join(out, "genomes", "all_genomes.fasta")
    if not os.path.exists(genomes):
        failures.append("genomes/all_genomes.fasta was not produced")
        return
    names = [l[1:].split()[0] for l in open(genomes) if l.startswith(">")]
    if len(names) != len(samples):
        failures.append(
            f"all_genomes.fasta has {len(names)} record(s) for {len(samples)} sample(s): {names}")
    for s in samples:
        if s not in names:
            failures.append(f"{s} is missing from all_genomes.fasta")
    if len(set(names)) != len(names):
        failures.append("all_genomes.fasta has duplicate record names")

    # exactly one record per sample means one sequence, not a concatenation
    seqs, cur = {}, None
    for line in open(genomes):
        if line.startswith(">"):
            cur = line[1:].split()[0]; seqs[cur] = 0
        elif cur:
            seqs[cur] += len(line.strip())
    for s, n in seqs.items():
        if n < 1000:
            failures.append(f"{s}: representative genome is only {n} bp")

    for s in samples:
        cov = os.path.join(out, s, "coverage", f"{s}.coverage_windows.tsv")
        if not os.path.exists(cov):
            failures.append(f"{s}: no coverage window table")
            continue
        rows = open(cov).read().splitlines()
        if len(rows) < 2:
            failures.append(f"{s}: coverage table is empty")

if __name__ == "__main__":
    sys.exit(main())

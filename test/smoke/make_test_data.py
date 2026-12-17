#!/usr/bin/env python3
"""Build the tiny synthetic dataset the smoke test runs on.

One small 'phage' genome with plausible gene density, one small 'host' contig,
and nanopore-like reads with realistic error for two barcodes. Big enough to
exercise every step of the workflow with the real tools, small enough to run in
a couple of minutes and to keep in the repository.

Regenerate with:  python3 test/smoke/make_test_data.py
"""
import gzip
import os
import random
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
# --out <dir> writes elsewhere, so CI can check the generator still runs
# without touching the committed dataset.
OUT = HERE
if "--out" in sys.argv:
    OUT = sys.argv[sys.argv.index("--out") + 1]
    os.makedirs(OUT, exist_ok=True)
SEED = 1234
PHAGE_LEN = 12_000
HOST_LEN = 20_000
ERROR_RATE = 0.03          # nano-hq territory
COVERAGE = 120

random.seed(SEED)
CODE = {"start": "ATG", "stops": ("TAA", "TAG", "TGA")}


def coding_sequence(length_codons):
    """A gene-shaped ORF: start, random sense codons, stop."""
    codons = [CODE["start"]]
    for _ in range(length_codons):
        while True:
            c = "".join(random.choice("ACGT") for _ in range(3))
            if c not in CODE["stops"]:
                codons.append(c)
                break
    codons.append(random.choice(CODE["stops"]))
    return "".join(codons)


def build_genome(total_len):
    """Dense ORFs with short spacers, so a gene caller has something to find."""
    parts = []
    n = 0
    while n < total_len:
        gene = coding_sequence(random.randint(60, 220))
        spacer = "".join(random.choice("ACGT") for _ in range(random.randint(15, 60)))
        parts.append(gene + spacer)
        n += len(gene) + len(spacer)
    return "".join(parts)[:total_len]


def mutate(seq, rate):
    """Nanopore-ish errors: mostly substitutions, some indels, homopolymer-biased."""
    out = []
    for base in seq:
        r = random.random()
        if r < rate * 0.55:
            out.append(random.choice([b for b in "ACGT" if b != base]))
        elif r < rate * 0.80:
            pass                                  # deletion
        elif r < rate:
            out.append(base + base)               # insertion
        else:
            out.append(base)
    return "".join(out)


def revcomp(seq):
    return seq[::-1].translate(str.maketrans("ACGT", "TGCA"))


def write_fasta(path, records, width=70):
    with open(path, "w") as fh:
        for name, seq in records:
            fh.write(f">{name}\n")
            for i in range(0, len(seq), width):
                fh.write(seq[i:i + width] + "\n")


def simulate_reads(fh, genome, coverage, circular, prefix, host=None, host_frac=0.0):
    """Write FASTQ reads covering the genome, plus optional host reads."""
    target = len(genome) * coverage
    produced = 0
    n = 0
    while produced < target:
        source, tag = genome, "phage"
        if host and random.random() < host_frac:
            source, tag = host, "host"
        length = min(len(source) - 1, int(random.lognormvariate(7.9, 0.5)) + 400)
        if circular and source is genome:
            start = random.randrange(len(source))
            piece = (source + source)[start:start + length]
        else:
            start = random.randrange(0, max(1, len(source) - length))
            piece = source[start:start + length]
        piece = mutate(piece, ERROR_RATE)
        if random.random() < 0.5:
            piece = revcomp(piece)
        # quality around Q15, which is what the workflow's default filter expects
        qual = "".join(chr(33 + max(6, min(40, int(random.gauss(16, 3))))) for _ in piece)
        n += 1
        fh.write(f"@{prefix}_{tag}_{n}\n{piece}\n+\n{qual}\n")
        if tag == "phage":
            produced += len(piece)


def main():
    phage = build_genome(PHAGE_LEN)
    host = build_genome(HOST_LEN)

    write_fasta(os.path.join(OUT, "host_reference.fasta"), [("host_chromosome", host)])

    fq_dir = os.path.join(OUT, "fastq_pass")
    for bc, host_frac in (("barcode01", 0.0), ("barcode02", 0.25)):
        d = os.path.join(fq_dir, bc)
        os.makedirs(d, exist_ok=True)
        # two chunks per barcode, so read concatenation is exercised too
        for chunk in (0, 1):
            p = os.path.join(d, f"FAT00000_pass_{bc}_abcdef12_{chunk}.fastq.gz")
            with gzip.open(p, "wt") as fh:
                simulate_reads(fh, phage, COVERAGE // 2, True, f"{bc}_c{chunk}",
                               host=host, host_frac=host_frac)

    with open(os.path.join(OUT, "sample_sheet.csv"), "w") as fh:
        fh.write("barcode,alias\nbarcode01,smoke_clean\nbarcode02,smoke_hostmix\n")

    # what the assertions check against
    with open(os.path.join(OUT, "expected.txt"), "w") as fh:
        fh.write(f"phage_length\t{PHAGE_LEN}\n")
        fh.write(f"host_length\t{HOST_LEN}\n")
        fh.write("samples\tsmoke_clean,smoke_hostmix\n")

    total = sum(
        os.path.getsize(os.path.join(dp, f))
        for dp, _, fs in os.walk(fq_dir) for f in fs
    )
    print(f"phage {PHAGE_LEN:,} bp, host {HOST_LEN:,} bp, reads {total/1e6:.1f} MB")


if __name__ == "__main__":
    main()

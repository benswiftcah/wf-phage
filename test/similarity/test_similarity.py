#!/usr/bin/env python3
"""Known-answer tests for genome_similarity.py.

Each case is a hand-built BLASTn table whose correct answer can be worked out
by hand, so a change in the formula shows up here rather than in a report.
"""
import os
import subprocess
import sys
import tempfile

SCRIPT = os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__)))), "bin", "genome_similarity.py")


def run_case(name, genomes, rows, expect, tol=0.6):
    with tempfile.TemporaryDirectory() as d:
        fa = os.path.join(d, "g.fa")
        with open(fa, "w") as fh:
            for n, length in genomes:
                fh.write(f">{n}\n" + "A" * length + "\n")
        bl = os.path.join(d, "b.tsv")
        with open(bl, "w") as fh:
            for r in rows:
                fh.write("\t".join(map(str, r)) + "\n")
        out = {k: os.path.join(d, k) for k in ("matrix", "pairs", "clusters")}
        subprocess.run([sys.executable, SCRIPT, "--fasta", fa, "--blast", bl,
                        "--matrix", out["matrix"], "--pairs", out["pairs"],
                        "--clusters", out["clusters"]],
                       check=True, capture_output=True)
        got = {}
        for line in open(out["pairs"]).read().splitlines()[1:]:
            f = line.split("\t")
            got[(f[0], f[1])] = float(f[4])
    ok = all(abs(got[k] - v) < tol for k, v in expect.items())
    print(f"{'PASS' if ok else 'FAIL'}  {name}")
    if not ok:
        print(f"      got {dict((k, round(v, 2)) for k, v in got.items())} expected {expect}")
    return ok


# BLAST columns: qseqid sseqid pident length nident qstart qend sstart send evalue bitscore
def hsp(q, s, nident, qs, qe, ss, se, length=None):
    length = length if length is not None else qe - qs + 1
    return [q, s, 100.0 * nident / length, length, nident, qs, qe, ss, se, 0.0, 100]


cases = []

cases.append(run_case(
    "identical genomes -> 100%",
    [("a", 1000), ("b", 1000)],
    [hsp("a", "b", 1000, 1, 1000, 1, 1000), hsp("b", "a", 1000, 1, 1000, 1, 1000)],
    {("a", "b"): 100.0}))

cases.append(run_case(
    "half the genome shared -> 50%",
    [("a", 1000), ("b", 1000)],
    [hsp("a", "b", 500, 1, 500, 1, 500), hsp("b", "a", 500, 1, 500, 1, 500)],
    {("a", "b"): 50.0}))

cases.append(run_case(
    "90% nucleotide identity over full length -> 90%",
    [("a", 1000), ("b", 1000)],
    [hsp("a", "b", 900, 1, 1000, 1, 1000), hsp("b", "a", 900, 1, 1000, 1, 1000)],
    {("a", "b"): 90.0}))

cases.append(run_case(
    "smaller genome fully contained -> 66.7%",
    [("a", 1000), ("b", 500)],
    [hsp("a", "b", 500, 1, 500, 1, 500), hsp("b", "a", 500, 1, 500, 1, 500)],
    {("a", "b"): 66.67}))

cases.append(run_case(
    "overlapping HSPs on the query are not double counted -> 50%",
    [("a", 1000), ("b", 1000)],
    [hsp("a", "b", 500, 1, 500, 1, 500), hsp("a", "b", 500, 1, 500, 501, 1000),
     hsp("b", "a", 500, 1, 500, 1, 500), hsp("b", "a", 500, 1, 500, 501, 1000)],
    {("a", "b"): 50.0}))

# the barcode18/barcode24 case: one genome's repeat maps many times onto the
# other, which must not push the pair above its geometric ceiling
cases.append(run_case(
    "repeat in one genome cannot exceed the length ceiling",
    [("a", 1000), ("b", 400)],
    [hsp("a", "b", 400, 1, 400, 1, 400), hsp("a", "b", 400, 401, 800, 1, 400),
     hsp("b", "a", 400, 1, 400, 1, 400), hsp("b", "a", 400, 1, 400, 401, 800)],
    {("a", "b"): 57.14}))   # ceiling = 2*400/1400*100

cases.append(run_case(
    "no hits -> 0%",
    [("a", 1000), ("b", 1000)], [], {("a", "b"): 0.0}))

cases.append(run_case(
    "minus-strand coordinates handled -> 100%",
    [("a", 1000), ("b", 1000)],
    [hsp("a", "b", 1000, 1000, 1, 1, 1000, length=1000),
     hsp("b", "a", 1000, 1, 1000, 1000, 1, length=1000)],
    {("a", "b"): 100.0}))

print()
if all(cases):
    print(f"all {len(cases)} similarity tests passed")
else:
    print("SIMILARITY TESTS FAILED")
    sys.exit(1)

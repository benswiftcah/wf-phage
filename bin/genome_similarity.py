#!/usr/bin/env python3
"""All-vs-all intergenomic similarity from BLASTn output, VIRIDIC-style.

For a pair of genomes A and B the similarity is

    (identical bases, summed over both BLASTn directions) / (len A + len B) x 100

Each shared base is counted once per direction, so summing the two directions
already supplies the factor of two in the VIRIDIC definition; multiplying again
would double every score. A region that aligns to several places in the other
genome is counted once, on whichever side covers less, so that a repeat cannot
push a pair above what its two lengths allow.

counting each base of each genome at most once, so overlapping HSPs do not
inflate the score. This is the definition VIRIDIC uses for ICTV genus (70%)
and species (95%) demarcation. It is computed here from BLASTn rather than by
VIRIDIC itself, so call it VIRIDIC-style, not VIRIDIC.

Also reports aligned fraction, which is what tells you whether a low
similarity means "related but divergent" or "barely overlaps at all".
"""
import argparse
import sys


def read_lengths(path):
    lengths, name, n = {}, None, 0
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    lengths[name] = n
                name, n = line[1:].split()[0], 0
            elif name is not None:
                n += len(line.strip())
    if name is not None:
        lengths[name] = n
    return lengths


def merged_length(intervals):
    """Total length covered by a set of 1-based inclusive intervals."""
    if not intervals:
        return 0
    intervals = sorted(intervals)
    total = 0
    cur_start, cur_end = intervals[0]
    for start, end in intervals[1:]:
        if start <= cur_end + 1:
            cur_end = max(cur_end, end)
        else:
            total += cur_end - cur_start + 1
            cur_start, cur_end = start, end
    return total + cur_end - cur_start + 1


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--blast", required=True)
    ap.add_argument("--matrix", required=True)
    ap.add_argument("--pairs", required=True)
    ap.add_argument("--clusters", required=True)
    ap.add_argument("--species-threshold", type=float, default=95.0)
    ap.add_argument("--genus-threshold", type=float, default=70.0)
    args = ap.parse_args()

    lengths = read_lengths(args.fasta)
    names = sorted(lengths)
    if len(names) < 2:
        sys.exit("need at least two genomes")

    # For each ordered pair, the query intervals covered, and the identical
    # bases in them. Identity is apportioned by the fraction of each HSP that
    # survives merging, so a repeated region is not counted twice.
    cov = {}       # (q, s) -> list of (qstart, qend, nident, hsp_len)
    for line in open(args.blast):
        f = line.rstrip("\n").split("\t")
        if len(f) < 11:
            continue
        q, s = f[0], f[1]
        if q == s:
            continue
        nident, qstart, qend = int(f[4]), int(f[5]), int(f[6])
        if qstart > qend:
            qstart, qend = qend, qstart
        sstart, send = int(f[7]), int(f[8])
        if sstart > send:
            sstart, send = send, sstart
        cov.setdefault((q, s), []).append(
            (qstart, qend, sstart, send, nident, qend - qstart + 1))

    def pair_stats(a, b):
        ident, aligned = 0, 0
        for q, s in ((a, b), (b, a)):
            hsps = cov.get((q, s), [])
            if not hsps:
                continue
            # count a region once however many places it aligns to, on both
            # sides - otherwise a repeat inside either genome inflates the score
            merged = min(merged_length([(h[0], h[1]) for h in hsps]),
                         merged_length([(h[2], h[3]) for h in hsps]))
            raw = sum(h[5] for h in hsps)
            raw_ident = sum(h[4] for h in hsps)
            # scale down in proportion to how much overlap was removed
            scale = merged / raw if raw else 0.0
            ident += raw_ident * scale
            aligned += merged
        sim = 100.0 * ident / (lengths[a] + lengths[b]) if ident else 0.0
        frac = 100.0 * aligned / (lengths[a] + lengths[b]) if aligned else 0.0
        return min(sim, 100.0), min(frac, 100.0)

    sim = {n: {m: (100.0 if n == m else 0.0) for m in names} for n in names}
    with open(args.pairs, "w") as fh:
        fh.write("genome_a\tgenome_b\tlength_a\tlength_b\t"
                 "similarity_pct\taligned_pct\trelationship\n")
        for i, a in enumerate(names):
            for b in names[i + 1:]:
                s, frac = pair_stats(a, b)
                sim[a][b] = sim[b][a] = s
                if s >= args.species_threshold:
                    rel = "same species"
                elif s >= args.genus_threshold:
                    rel = "same genus"
                elif s > 0:
                    rel = "related, below genus level"
                else:
                    rel = "no detectable similarity"
                fh.write(f"{a}\t{b}\t{lengths[a]}\t{lengths[b]}\t"
                         f"{s:.2f}\t{frac:.2f}\t{rel}\n")

    with open(args.matrix, "w") as fh:
        fh.write("genome\t" + "\t".join(names) + "\n")
        for a in names:
            fh.write(a + "\t" + "\t".join(f"{sim[a][b]:.2f}" for b in names) + "\n")

    # single-linkage clustering at each threshold
    def cluster(threshold):
        parent = {n: n for n in names}

        def find(x):
            while parent[x] != x:
                parent[x] = parent[parent[x]]
                x = parent[x]
            return x

        for i, a in enumerate(names):
            for b in names[i + 1:]:
                if sim[a][b] >= threshold:
                    ra, rb = find(a), find(b)
                    if ra != rb:
                        parent[ra] = rb
        groups = {}
        for n in names:
            groups.setdefault(find(n), []).append(n)
        ordered = sorted(groups.values(), key=lambda g: (-len(g), g[0]))
        return {n: i + 1 for i, g in enumerate(ordered) for n in g}

    species = cluster(args.species_threshold)
    genus = cluster(args.genus_threshold)
    with open(args.clusters, "w") as fh:
        fh.write(f"genome\tlength\tspecies_cluster_ge{args.species_threshold:g}pct"
                 f"\tgenus_cluster_ge{args.genus_threshold:g}pct\n")
        for n in names:
            fh.write(f"{n}\t{lengths[n]}\t{species[n]}\t{genus[n]}\n")

    print(f"{len(names)} genomes, "
          f"{len(set(species.values()))} species cluster(s), "
          f"{len(set(genus.values()))} genus cluster(s)")


if __name__ == "__main__":
    main()

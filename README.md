# wf-phage

Nanopore bacteriophage isolate analysis for EPI2ME Desktop (or the command line):
reads in, an annotated genome with its packaging mode out.

| Step | Tool | Notes |
|---|---|---|
| Concatenate | – | All FASTQ chunks per barcode → one file per sample |
| Host read removal (optional) | minimap2 + samtools | Give the propagation host's genome FASTA |
| Read QC | NanoPlot, SeqKit | Raw and filtered read statistics |
| Filtering | chopper | Min length / mean quality, optional trimming |
| Genome size | Flye (quick probe) | Measures each genome from the reads, so you need not know the size in advance |
| Subsampling | Filtlong | Best reads up to measured size × coverage (default 100×) |
| Assembly | Flye 2.9.5 | `--nano-hq` by default; optional `--meta` |
| Polishing | Racon (0–3 rounds) → Medaka 2.2.2 | Medaka model auto-detected from reads |
| Structure | built-in check | Flye circular flag, direct terminal repeats, concatemer detection |
| Reorientation | dnaapler 1.4 | Genome starts at the terminase large subunit |
| Termini / packaging | PhageTerm (PhageTermVirome 4.3) | Uses all filtered reads, not the subsample |
| Quality | CheckV | Completeness, contamination, quality tier |
| Annotation | Pharokka 1.9.1 | Phanotate gene calls; PHROGs (HMMER + MMseqs2), CARD, VFDB, tRNAs, CRISPRs, INPHARED closest match; optional custom HMMs; genome map |
| Report | – | One HTML report + summary TSV for all samples |

## One-off setup

### 1. Put the workflow on GitHub

```bash
./set_github_owner.sh <your-github-user-or-org>
git init && git add . && git commit -m "wf-phage v0.1.0"
git branch -M main
git remote add origin https://github.com/<owner>/wf-phage.git
git push -u origin main
git tag v0.1.0 && git push --tags
```

The repository must be **public** for EPI2ME Desktop to import it.

### 2. Build the PhageTerm container

PhageTerm is not on Bioconda, so this repo builds its own image. Pushing the repo triggers
**Actions → Build PhageTerm image**, which publishes `ghcr.io/<owner>/wf-phage-phageterm:4.3`.
After the first build, make the package public: GitHub → your profile → **Packages** →
`wf-phage-phageterm` → **Package settings** → **Change visibility** → **Public**.

Without GitHub Actions you can build it locally instead (same tag, so the workflow finds it):

```bash
docker build -t ghcr.io/<owner>/wf-phage-phageterm:4.3 docker/phageterm
```

All other tools use public BioContainers / Seqera community images and download automatically.

### 3. Download the databases (once, ~2 GB CheckV + ~1.5 GB Pharokka)

```bash
mkdir -p ~/phage_dbs && cd ~/phage_dbs
docker run --rm -v "$PWD":/db -w /db community.wave.seqera.io/library/checkv_diamond:49f136fbaa08f899 \
    checkv download_database /db
docker run --rm -v "$PWD":/db -w /db quay.io/biocontainers/pharokka:1.9.1--pyhdfd78af_0 \
    install_databases.py -o /db/pharokka_db
```

Use the Pharokka database installer from the same Pharokka version as the workflow (1.9.1),
or annotation can fail on a database-format mismatch.

### 4. Import into EPI2ME Desktop

**Workflows → Import workflow →** `https://github.com/<owner>/wf-phage`

## Running

In EPI2ME Desktop, fill in:

- **FASTQ**: the run's `fastq_pass` folder (each `barcodeXX` becomes a sample)
- **Sample sheet** (optional): CSV with `barcode,alias`, plus a `genome_size` column if you want to set sizes yourself
- **Approximate genome size**: leave on `auto` unless you already know the size
- **Host genome** (recommended): FASTA of the propagation strain
- **CheckV database**: e.g. `~/phage_dbs/checkv-db-v1.5`
- **Pharokka database**: `~/phage_dbs/pharokka_db`

Command line equivalent:

```bash
nextflow run <owner>/wf-phage -r v0.2.0 \
    --fastq fastq_pass/ --sample_sheet samples.csv --host_reference host.fasta \
    --checkv_db ~/phage_dbs/checkv-db-v1.5 --pharokka_db ~/phage_dbs/pharokka_db \
    --threads 8 --out_dir results
```

Check the wiring without running any tools (no Docker needed):

```bash
nextflow run . -profile test -stub-run
```

## Outputs

```
output/
├── wf-phage-report.html          # start here
├── wf-phage-summary.tsv          # one row per sample
├── software_versions.txt, run_params.json, execution/
└── <sample>/
    ├── nanoplot/                 # raw read QC
    ├── assembly/                 # Flye assembly + graph, Medaka consensus, circularity.tsv
    ├── final/<sample>.final.fasta    # polished, reoriented genome
    ├── phageterm/                # PhageTerm PDF report, statistics, termini-rotated sequence
    ├── checkv/                   # CheckV quality_summary etc.
    └── pharokka/                 # GenBank, GFF, function tables, genome map
```

## Genome size

Leave **Approximate genome size** on `auto`. The workflow assembles a small slice
of each sample's reads just to see how long the genome is, then assembles properly
at the target coverage. That matters because setting the size too low starves the
assembler: a 50 kb setting leaves a 170 kb phage in a dozen pieces.

The measurement ignores contigs under 1 kb and anything below half the top
coverage, so host DNA carried through the prep does not inflate it. If it cannot
tell (too few reads, no assembly), it says so in the report and uses every read
instead. The figure it used appears in the report and in `wf-phage-summary.tsv`.

Override it when you already know the size: put a number in that field for the
whole run, or a `genome_size` column in the sample sheet for one phage at a time.
Sizes accept short forms, so `170k` and `170000` are the same.

## Things to know

- **Racon** defaults to 1 round because it was requested; ONT's current advice is that Medaka
  alone is as good or better on R10.4.1 data. Set **Racon rounds** to 0 to skip it.
- **PhageTerm** was designed for randomly fragmented short-read libraries. Long reads give far
  fewer read ends per position, and the rapid kit's transposase has insertion bias. Treat termini
  calls as indicative and confirm important ones (e.g. for publication) with Illumina or primer walking.
- **Phanotate** runs inside Pharokka (it is Pharokka's default gene caller), so it is not a separate step.
- **PHASTER** is not included: it is a web service for finding prophages *inside bacterial genomes*,
  so it does not apply to isolated phage genomes. Temperate potential is reported from Pharokka's
  integration/excision PHROG category instead.
- **Containers are x86-64.** They run on Apple Silicon through Docker Desktop's Rosetta emulation,
  but more slowly.
- Approximate time: 20–40 min per sample on 8 CPUs, mostly Pharokka and CheckV.

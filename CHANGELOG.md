# Changelog

## v0.1.0
- First release: concatenation, host removal, chopper/NanoPlot QC, Filtlong subsampling, Flye, Racon, Medaka, circularity/DTR/concatemer check, dnaapler, PhageTerm, CheckV, Pharokka, HTML report.

## v0.1.1
- Raw read stats and NanoPlot now describe reads before host removal; host-removal read counts reported separately.
- Default minimum read quality lowered from 10 to 7 (whole-read Q is lower than MinKNOW's trimmed Q; Filtlong already selects the best reads).
- Report explains why an assembly failed and what to change.

## v0.1.2
- A failing sample (e.g. a near-empty barcode) no longer stops the whole run: per-sample steps retry once, then that sample is skipped and flagged in the report.
- Racon keeps the unpolished draft instead of failing when no reads overlap it.
- Report says which stage failed for each sample.

## v0.1.3
- Fix: genome maps were never drawn (wrong Pharokka plotting script name). Multi-contig samples now get a map per contig, with the largest shown in the report.
- Fix: GC shown as a fraction (0.4) instead of a percentage.
- Low-quality failure message no longer assumes Fast basecalling.

## v0.1.4
- Database paths are now validated before the run starts: a wrong --checkv_db or --pharokka_db stops the workflow with a clear message instead of silently skipping that step.
- Sample sheets accept an optional 'genome_size' column, so a set of isolates with different genome sizes each get their own subsampling target.
- Genome-size help text warns that setting it too low fragments assemblies.

## v0.2.0
- Genome size is now measured from the reads by default ('auto'): a quick probe assembly of a small slice of each sample sets the subsampling target, so you no longer need to know the size before running, and isolates of different sizes each get the right coverage.
- The measurement ignores sub-1 kb contigs and anything below half the top coverage, so host DNA does not inflate it; when it cannot tell, all reads are used and the report says so.
- The measured size and the method used appear in the report and the summary table.
- Genome sizes accept short forms (170k, 1.2m) wherever they are given.

## v0.2.1
- Fix: the genome-size probe called filtlong inside the Flye container, which does not contain it, so the measurement failed for every sample and all reads were used. The probe now subsets reads with gzip and awk only.
- The report now says when a genome size could not be measured, instead of leaving the line out.

## v0.2.2
- Fix: Pharokka failed on several samples with "ValueError: Duplicate key". Pharokka 1.9.1 builds protein ids by concatenating the contig name and the gene number with no separator, so contig_1 + gene 48 collides with contig_14 + gene 8. Flye contig numbers are now zero-padded to a fixed width, which makes the collision impossible; the assembly and the Flye info table are renamed together.
- The genome-size probe log is now published to the output folder so a failed measurement can be diagnosed.

## v0.2.3
- Fix: a low genome-size measurement starved the real assembly, because the measured size was used as a hard cap on reads. One sample was given 1.8% of its data and failed to assemble; another got 0.1%. Subsampling now never cuts a sample below min_assembly_bases (default 20 Mb), which is still over 100x for any phage.

## v0.2.4
- Added a smoke test: a tiny synthetic phage dataset (test/smoke) that runs the whole workflow with the real tools in a few minutes, plus assertions on the output (assembly length, measured genome size, contig naming, annotation).
- Added GitHub Actions CI that runs that smoke test with real containers on every push, so a tool missing from a container or crashing on real input is caught before anyone runs real data. Stub runs only check the plumbing and cannot catch those.
- Added a 'smoke' profile so the same check can be run locally as a pre-flight before committing to a long run.

## v0.2.5
- CI no longer demands the committed test data be byte-identical to a fresh run of the generator (gzip output is not reproducible across Python versions); it checks the generator still runs and produces sane reads instead.
- Replaced the Pharokka-database CI job, which depended on a 1.5 GB Zenodo download that returns a corrupt file under CI, with a container contract check: every container is pulled and asserted to provide each command the pipeline calls inside it. That is the check that would have caught the pharokka_plotter.py naming bug.

## v0.2.6
- Corrected the container contract: the pipeline calls `phageterm` and `medaka_consensus`, not `PhageTerm.py` or `medaka` alone. Checked every entry against the process bodies.

## v0.3.0
- New: `genomes/all_genomes.fasta` - the representative (longest) contig of every sample in one file, ready to share, submit or feed to another tool, plus `genomes/<sample>.fasta` individually.
- New: read-depth uniformity across each final genome (`<sample>/coverage/`). A window at about twice the median depth is the signature of a repeat the assembler collapsed - the one failure mode a completeness estimate cannot see. Flat depth is reference-free evidence that the assembly is the whole genome at single copy.
- New: all-vs-all intergenomic similarity across the samples in a run (`similarity/`), VIRIDIC-style, with clustering at the ICTV species (95%) and genus (70%) thresholds. Turn off with `--run_similarity false`.
- Two bugs found and fixed by the new known-answer tests before this code ever ran on real data: the similarity formula applied the factor of two twice, and sequence repeated within a genome was counted once per alignment, which let a pair score above what its two lengths allow.
- Added `test/similarity/test_similarity.py`, run in CI, and extended the smoke-test assertions to cover the new outputs.

## v0.3.1
- Fixed the new coverage and similarity steps, which failed on their first real run: both called a Python script inside a container that has no Python. Each is now split so the tool runs in its own container and the analysis runs in the Python one, matching how the rest of the workflow already works.
- The container contract now reads the module sources and requires an interpreter wherever a process calls a bin/ script, so moving a process to a different container cannot silently lose it again.

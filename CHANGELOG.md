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

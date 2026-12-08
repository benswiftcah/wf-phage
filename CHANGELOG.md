# Changelog

## v0.1.0
- First release: concatenation, host removal, chopper/NanoPlot QC, Filtlong subsampling, Flye, Racon, Medaka, circularity/DTR/concatemer check, dnaapler, PhageTerm, CheckV, Pharokka, HTML report.

## v0.1.1
- Raw read stats and NanoPlot now describe reads before host removal; host-removal read counts reported separately.
- Default minimum read quality lowered from 10 to 7 (whole-read Q is lower than MinKNOW's trimmed Q; Filtlong already selects the best reads).
- Report explains why an assembly failed and what to change.

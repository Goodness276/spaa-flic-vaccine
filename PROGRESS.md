# Project Progress Log: SpaA–FliC Subunit Vaccine (Pipeline v2)

## Day 1 — 2026-12-14 (Phase 0 & Phase 1: Target Survey & Gate 1)
- **Status:** Completed
- **Completed:**
  - Initialized repository layout, `.gitignore`, and pre-registered methodology thresholds (`docs/decisions.md`).
  - Downloaded all 1,923 *Corynebacterium diphtheriae* (taxon 1717) genome assemblies via NCBI Datasets (`--dehydrated` + `rehydrate`).
  - Verified canonical NCTC 13129 pilin references: `SpaA` (`DIP2013` / `Q6NF81`), `SpaD` (`DIP0235` / `Q6NK05`), and `SpaH` (`DIP2223` / `Q6NEP5`), plus diphtheria toxin (`P00588`).
  - Ran parallel `tBLASTn` across all QC-filtered assemblies, checked intact coding regions (90–110% length, no internal stops), clustered at 99% identity (`MMseqs2`), aligned (`MAFFT` + `trimAl`), calculated cluster-weighted mature-region conservation, and built `IQ-TREE` phylogenies.
  - Generated `results/P1/gate1_report.md` and `results/P1/gate1_summary.tsv`.
- **Next Actions:**
  - Review `results/P1/gate1_report.md` with supervisor to confirm Gate 1 decision before starting Phase 2 (Protein Surface Mapping).

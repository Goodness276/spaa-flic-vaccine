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

### Phase 1 Refinement & GitHub Sync — 2026-12-14
- **Completed:**
  - Connected repository to GitHub (`https://github.com/Goodness276/spaa-flic-vaccine.git`).
  - Deduplicated redundant `GCA_`/`GCF_` assembly pairs and fixed country-level filtering for West Africa.
  - Filtered out low-identity (<60%) cross-pilin paralogs (`workflow/scripts/refine_phase1.py`) to compute true ortholog presence and cluster-weighted conservation.
  - Exported Conda environment (`envs/spaa_local.yml`) and pushed all scripts, logs, and refined Gate 1 reports to `main`.

### Phase 1 Final Executive Summary — 2026-12-14
- **Completed:**
  - Compiled `results/P1/PHASE1_SUMMARY.md` summarizing the 1,923 -> 1,918 -> 1,265 QC/deduplication funnel, ortholog conservation (`93.98%` for SpaA across 71 clusters), `tox+`/`tox-` stratification (`78.35%` in `tox-`), `+0.55%` SpaD overlap analysis, and the West Africa/Nigeria sequencing gap.
  - Committed and pushed final Phase 1 documentation to GitHub (`main`).
- **Next Session (Tomorrow — Phase 2: Map the Protein):**
  - Confirm Gate 1 sign-off in `docs/decisions.md`.
  - Map SpaA mature boundaries (SignalP 6.0 / LPXTG anchor), internal isopeptide/disulfide/Ca2+ structural constraints (`3HR6`/`3HTL`), and K190 inter-subunit pilus junctions to isolate exposed B-cell/T-cell target regions.

## Day 2 — 2026-12-15 (Phase 0 Closure & Gate 1 Decision Lock)
- **Status:** Completed
- **Completed:**
  - Created `docs/decisions.md` recording Phase 0 methodology locks and the formal Gate 1 decision advancing **SpaA alone** (`93.98%` weighted conservation, `78.35%` prevalence in `tox-` isolates).
  - Created `config/config.yaml` locking reference IDs (`Q6NF81`, `3HR6`, `3HTL`, `7K7F`, `3V47`) and Gate 1–4 thresholds.
- **Next Actions:**
  - Begin **Phase 2 (Map the Protein)**: fetch `3HR6`, `3HTL`, `7K7F`, and `3V47`, map mature boundaries (`53–486`) and `K190` inter-subunit junctions, and compute pilus surface exposure.

### Documentation Sync — 2026-12-15
- **Completed:** Created `README.md` synchronized with `PROGRESS.md`, `config/config.yaml`, `docs/decisions.md`, and `results/P1/PHASE1_SUMMARY.md`.

### Phase 0 Hardware & Environment Baseline — 2026-12-15
- **Completed:** Exported `envs/spaa_local.yml` and logged local CPU/RAM/GPU hardware baseline in `docs/environment_baseline.md`.

### Phase 0 Close-Out & Phase 1 Supplementary Metadata — 2026-12-15
- **Completed:**
  - Exported exact version-pinned Conda environment lockfile (`envs/spaa_pinned.yml`) and logged external DTU Health Tech / IEDB endpoint reachability in `docs/environment_baseline.md`.
  - Generated full NCBI BioSample and geographic metadata tables (`results/P1/supplementary/Supplementary_Table_S1_Unique_Genomes_1265.tsv`, `Supplementary_Table_S2_All_Retrieved_Assemblies_1923.tsv`, and `Supplementary_Table_S3_Geographic_Distribution.tsv`).
  - Recorded formal Gate 1 sign-off in `docs/decisions.md` approving single-antigen SpaA–FliC progression to Phase 2.

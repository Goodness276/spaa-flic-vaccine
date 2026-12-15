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

### Phase 2: Protein Surface & Pilus-Junction Mapping — 2026-12-15
- **Status:** Completed (`commit ff49f1c`)
- **Completed:**
  - Installed `freesasa 2.2.1` and `dssp 4.4.11` (`mkdssp`) into Conda environment `spaa` and refreshed `envs/spaa_pinned.yml`.
  - Downloaded and archived reference sequence `UniProt Q6NF81` and experimental structures `PDB 3HR6` (1.6 Å native crystal), `PDB 3HTL` (1.8 Å SeMet crystal), and `PDB 7K7F` (NMR crosslinked $^{N}\text{SpaA}$–sorting-signal complex) in `data/refs/`.
  - Executed `workflow/scripts/run_phase2.py`: trimmed Sec signal peptide (`1–52`) and C-terminal sortase CWSS (`487–527`) to retain mature shaft monomer (`53–486`, **434 aa**; `results/P2/mature_region.faa`).
  - Masked **70 pilus-polymerization junction residues** (`AB` latch `63–86`, `Lys190` pilin motif `180–192`, sorting-signal groove `168–179`, C-domain docking loops `372–376`, `449–456`, `483–486`) and classified **184 unmasked surface-exposed residues** ($\text{RSA} \ge 0.20$; `42.4%` of mature SpaA) vs. **180 buried core residues** (`results/P2/spaa_residue_surface_map.tsv`).
  - Domain exposure & 71-cluster conservation (`results/P2/domain_exposure_summary.tsv`): **N-domain** (`53–192`) `36.4%` exposed (`93.67%` conserved), **M-domain** (`193–351`) `47.2%` exposed / `0` masked (`93.25%` conserved), **C-domain** (`352–486`) `43.0%` exposed (`94.79%` conserved, including `100%`-invariant `SpaA_Surf_07` `ESNVMK` at `425–430`).
- **Next Actions:**
  - Run **Phase 3 (Epitope Prediction & Gate 2 Selection)** on `results/P2/mature_region.faa` (`53–486`) and `data/refs/3HR6.pdb`, applying the Phase 2 `Exposed_Candidate` and $\ge 90\%$ cluster-conservation filters.

### Phase 2 Final Refinement (`3HR6` Filament Delta-RSA, DSSP & `3V47` Reference) — 2026-12-15
- **Completed:**
  - Downloaded FliC adjuvant reference structure `PDB 3V47` into `data/refs/3V47.pdb`.
  - Added crystallographic pilus-filament symmetry-mate $\Delta\text{RSA}$ calculation (`3HR6`) alongside NMR crosslinked joint burial (`7K7F`) and `DSSP` (`mkdssp`) secondary structure assignment (`results/P2/cleavage_verification.tsv`, `spaa_residue_surface_map.tsv`).
  - Refined surface partition across mature SpaA (`53–486`, 434 aa): **79 masked pilus-junction residues** (`55` N-domain, `0` M-domain, `24` C-domain), **158 unmasked solvent-exposed residues** (`36.4%`; `39` N-domain, `71` M-domain, `48` C-domain), and **191 buried core residues**.
- **Next Actions:**
  - Install Phase 3 epitope predictors (`MHCflurry` + IEDB/DTU pipelines) and execute **Phase 3 (Epitope Prediction & Gate 2 Selection)**.

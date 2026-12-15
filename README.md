# Pangenome-Guided Design of a SpaA–FliC Anti-Colonization Subunit Vaccine for *Corynebacterium diphtheriae*

Computational vaccinology and structural bioinformatics pipeline developing a mucosal anti-colonization vaccine candidate targeting the conserved major shaft pilin **SpaA (`DIP2013` / UniProt `Q6NF81`)** of *Corynebacterium diphtheriae*, adjuvanted with *Salmonella* **FliC** (TLR5 agonist).

---

## Current Project Status
* **Phase 0 (Setup & Methodology Lock):** Completed (`config/config.yaml`, `docs/decisions.md`)
* **Phase 1 (Pangenome Pilin Conservation & Gate 1 Decision):** Completed (`results/P1/PHASE1_SUMMARY.md`)
* **Phase 2 (Protein Surface & Pilus-Junction Mapping):** Next up
* **Phases 3–8 (Epitope Mapping, Construct Assembly, Structure Prediction, TLR5 Docking & MD):** Pending

---

## Key Phase 1 Findings (Gate 1 Summary)
Across **1,923 public NCBI *C. diphtheriae* assemblies** (1,918 QC-passed; **1,265 unique deduplicated isolates**: 660 `tox+` and 605 `tox-`):

| Pilin | Intact Orthologs (n) | Global Presence (%) | 99% Clusters | Weighted Mature Identity (%) | tox+ Presence (%) | tox- Presence (%) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **SpaA (`DIP2013`)** | **799** | **63.16%** | **71** | **93.98%** | **49.24%** | **78.35%** |
| **SpaD (`DIP0235`)** | 164 | 12.96% | 9 | 88.72% | 16.06% | 9.59% |
| **SpaH (`DIP2223`)** | 213 | 16.84% | 2 | 99.75% | 6.52% | 28.10% |

* **Gate 1 Decision:** Advance **SpaA alone** (`93.98%` mature-region conservation across 71 lineages; `78.35%` prevalence in non-toxigenic `tox-` strains). Adding SpaD increases total strain coverage by only **+0.55%** (+7 genomes) and is excluded.
* **Surveillance Boundary:** Public NCBI records contain **0 Nigerian isolates** and only **2 unique West African isolates** (Niger and Gambia), explicitly noted as a regional sampling gap.


---

## Key Phase 2 Findings (Surface & Pilus-Junction Map)
- **Mature Shaft Monomer (`53–486`, 434 aa):** Trimmed cleaved Sec signal (`1–52`) and sortase `LPLTG` CWSS (`487–527`) from `UniProt Q6NF81`.
- **Surface Accessibility (`3HR6` / `3HTL` / `7K7F`):** Masked **79 head-to-tail pilus-junction residues** (`AB` latch `63–86`, `Lys190` motif `180–192`, C-domain docking loops), isolating **158 unmasked surface-exposed residues (`36.4%`)** across **N-domain** (`27.9%` exposed, `93.67%` conserved), **M-domain** (`44.7%` exposed, `0` masked, `93.25%` conserved), and **C-domain** (`35.6%` exposed, `94.79%` conserved).

---

## Repository Structure
* `config/config.yaml` — Locked reference IDs and Gate 1–4 thresholds
* `data/refs/` — Reference pilin sequences (`SpaA`, `SpaD`, `SpaH`, `tox`)
* `docs/decisions.md` — Formal methodology locks and Gate sign-offs
* `envs/spaa_local.yml` — Reproducible Conda environment specification
* `results/P1/` — Executive Gate 1 summary, refined ortholog tables, and IQ-TREE phylogenies
* `workflow/scripts/` — Reproducible Python/bioinformatics pipelines
* `PROGRESS.md` — Chronological development and milestone log

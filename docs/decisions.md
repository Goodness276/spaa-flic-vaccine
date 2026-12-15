# Project Methodology & Gate Decisions

## Phase 0 Methodology Locks
- **Target Scope:** Anti-colonization / transmission-blocking subunit vaccine targeting *Corynebacterium diphtheriae* surface pilin SpaA (`DIP2013` / UniProt `Q6NF81`), adjuvanted with *Salmonella* FliC (`3V47` TLR5 agonist).
- **Candidate Formats (Phase 4):** Multi-epitope construct (`C1`), folded SpaA domain–FliC fusion (`C2`), and wild-type SpaA + FliC positive control (`C_ctrl`).
- **Thresholds:** Gate 1 (`>=90%` presence & `>=90%` mature identity), Gate 2 (`>=2` epitopes/class, zero `>=8/9` identical human peptide matches), Gate 3 (`FliC pLDDT >=70`, `D1 RMSD <=2.0 Å`), Gate 4 (no backbone steric clashes `<2.5 Å`, `DockQ >=0.49`).

## Gate 1 Decision Sign-Off (2026-12-15)
- **Selected Target:** SpaA (`DIP2013` / UniProt `Q6NF81`) alone.
- **Justification:** Across 1,265 unique QC-filtered *C. diphtheriae* genomes, intact SpaA orthologs show 93.98% weighted mature-region conservation across 71 clusters and 78.35% prevalence in non-toxigenic (`tox-`) strains (63.16% overall). Co-formulating SpaD adds only +0.55% (+7 genomes) and is excluded.

## Gate 1 Formal Sign-Off (2026-12-15)
- **Decision:** **APPROVED — Advance Single-Antigen SpaA (`DIP2013` / `Q6NF81`) + FliC Adjuvant to Phase 2.**
- **Quantitative Evidence ($N = 1,265$ Unique Isolates):**
  - Intact SpaA is present in **63.16% (799/1,265)** of global isolates with **93.98%** cluster-weighted mature-region sequence identity across **71** 99%-identity clusters.
  - **Anti-Colonization Niche (`tox-` Complementarity):** Intact SpaA covers **78.35% (474/605)** of non-toxigenic (`tox-`) isolates—which escape licensed diphtheria toxoid (`DTP`/`Tdap`) immunity—plus **49.24% (325/660)** of toxigenic (`tox+`) isolates, providing mucosal anti-adhesion and transmission-blocking protection.
  - **Single-Antigen Efficiency:** Adding SpaD (`12.96%` intact) increases combined strain coverage from `63.16%` to `63.72%` (`+7` isolates, `+0.55%`), confirming SpaD is largely co-carried in SpaA-positive genomes and does not justify multivalent construct complexity.
- **Documented Limitations & Scope Boundaries:**
  - Frame the construct specifically as a broad-spectrum anti-colonization subunit candidate targeting the dominant SpaA pilus lineage rather than a 100%-universal antigen (~36.8% of global isolates carry truncated/frameshifted `spaA` or alternative pilus clusters).
  - Public NCBI data contains only **2 unique West African isolates** and **0 Nigerian isolates** (`results/P1/supplementary/Supplementary_Table_S3_Geographic_Distribution.tsv`); regional West African clinical isolate sequencing is documented as an essential translational follow-up.

## Phase 2 Structural & Surface Masking Lock — 2026-12-15
- **Mature Monomer Boundaries:** `Q6NF81` residues `53–486` (`434` aa); `1–52` (Sec signal) and `487–527` (`LPLTG` sortase CWSS) excluded.
- **Pilus-Junction Exclusion Mask (`79` aa, literature + `3HR6` filament $\Delta\text{RSA} \ge 0.15$):** `63–86` (`AB` latch), `99–102` (`N-alpha1`), `168–179` (sorting-signal groove), `180–192` (`W181xxxVxVYPK190` pilin motif), `372–376` (`C-PQ` loop), `449–456` (`C-UV` loop), and `483–486` (`C-tail`).
- **Eligible Epitope Pool:** `158` unmasked `Exposed_Candidate` residues ($\text{RSA} \ge 0.20$) in `results/P2/spaa_residue_surface_map.tsv`.
- **Arm C Whole-Domain Candidates:** **M-domain (`193–351`, 159 aa)** and **C-domain (`352–486`, 135 aa)** prioritized for intact-domain fusion due to internal Lys–Asn isopeptide stabilization (`Lys199–Asn321`, `Lys363–Asn482`) and absence of the reactive `Lys190` polymerization pocket.

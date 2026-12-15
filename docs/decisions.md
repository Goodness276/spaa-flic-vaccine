# Project Methodology & Gate Decisions

## Phase 0 Methodology Locks
- **Target Scope:** Anti-colonization / transmission-blocking subunit vaccine targeting *Corynebacterium diphtheriae* surface pilin SpaA (`DIP2013` / UniProt `Q6NF81`), adjuvanted with *Salmonella* FliC (`3V47` TLR5 agonist).
- **Candidate Formats (Phase 4):** Multi-epitope construct (`C1`), folded SpaA domain–FliC fusion (`C2`), and wild-type SpaA + FliC positive control (`C_ctrl`).
- **Thresholds:** Gate 1 (`>=90%` presence & `>=90%` mature identity), Gate 2 (`>=2` epitopes/class, zero `>=8/9` identical human peptide matches), Gate 3 (`FliC pLDDT >=70`, `D1 RMSD <=2.0 Å`), Gate 4 (no backbone steric clashes `<2.5 Å`, `DockQ >=0.49`).

## Gate 1 Decision Sign-Off (2026-12-15)
- **Selected Target:** SpaA (`DIP2013` / UniProt `Q6NF81`) alone.
- **Justification:** Across 1,265 unique QC-filtered *C. diphtheriae* genomes, intact SpaA orthologs show 93.98% weighted mature-region conservation across 71 clusters and 78.35% prevalence in non-toxigenic (`tox-`) strains (63.16% overall). Co-formulating SpaD adds only +0.55% (+7 genomes) and is excluded.

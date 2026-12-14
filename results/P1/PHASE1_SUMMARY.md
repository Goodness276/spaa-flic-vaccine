# Phase 1 Executive Summary: Pilin Target Conservation & Gate 1 Decision
**Date:** December 14, 2026  
**Organism:** *Corynebacterium diphtheriae* (NCBI Taxon 1717)  
**Repository:** `https://github.com/Goodness276/spaa-flic-vaccine`

---

## 1. Dataset & Quality-Control Funnel
* **1,923 total assemblies** retrieved live from NCBI Datasets (`GCA_` GenBank + `GCF_` RefSeq).
* **1,918 QC-filtered assemblies** retained (`1.5–3.5 Mb` genome length, `N50 >= 10 kb`).
* **1,265 unique biological genomes** analyzed after deduplicating mirror `GCA_`/`GCF_` pairs (**660 toxigenic [`tox+`]** and **605 non-toxigenic [`tox-`]**).
* **Ortholog stringency:** Intact full-length orthologs required `>=60%` amino-acid identity to reference NCTC 13129 pilins (`SpaA`: `Q6NF81`; `SpaD`: `Q6NK05`; `SpaH`: `Q6NEP5`), `90–110%` length coverage, and zero premature stop codons—eliminating low-identity (`~28%`) cross-pilin paralog noise.

---

## 2. Quantitative Results Across Unique Genomes ($N = 1,265$)

| Pilin | Intact Orthologs ($n$) | Global Presence (%) | 99% Sequence Clusters | Weighted Mature Identity (%) | `tox+` Presence (%) ($n=660$) | `tox-` Presence (%) ($n=605$) | West Africa ($n=2$) | Nigeria ($n=0$) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **SpaA (`DIP2013`)** | **799** | **63.16%** | **71** | **93.98%** | **49.24%** | **78.35%** | 50.0% (1/2) | N/A |
| **SpaD (`DIP0235`)** | 164 | 12.96% | 9 | 88.72% | 16.06% | 9.59% | 50.0% (1/2) | N/A |
| **SpaH (`DIP2223`)** | 213 | 16.84% | 2 | 99.75% | 6.52% | 28.10% | 0.0% (0/2) | N/A |

### Multi-Antigen Co-Occurrence Analysis
* **SpaA alone:** Covers **799 / 1,265 genomes (63.16%)**.
* **SpaA OR SpaD combined:** Covers **806 / 1,265 genomes (63.72%)**—a net gain of only **7 genomes (+0.55%)** (`157 / 164` SpaD-positive strains already carry intact SpaA).

---

## 3. Key Scientific Conclusions & Gate 1 Recommendation
1. **SpaA is the clear primary vaccine target:** SpaA exceeds the `>=90%` mature-region sequence conservation threshold (**93.98% weighted identity** across 71 global sequence clusters) and is present in **78.35% of non-toxigenic (`tox-`) strains**—the exact epidemiological niche not prevented by standard diphtheria toxoid immunization.
2. **Adding SpaD is biologically and computationally unjustified:** Co-formulating SpaD adds only `+0.55%` strain coverage while doubling construct complexity and simulation overhead.
3. **Critical regional surveillance gap:** Public NCBI repositories contain **0 Nigerian genomes** and only **2 unique West African genomes** (Niger and Gambia), which will be explicitly reported as a regional sampling boundary rather than overstated.
4. **Gate 1 Decision:** Advance **SpaA alone** into **Phase 2 (Protein Surface & Pilus-Junction Mapping)** upon supervisor sign-off.

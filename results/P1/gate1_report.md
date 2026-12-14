# Phase 1 Report: Pilin Target Conservation & Gate 1 Evaluation
**Organism:** *Corynebacterium diphtheriae* (NCBI Taxon 1717)  
**Total Downloaded Assemblies:** 1923  
**QC-Filtered Genomes Evaluated:** 1918 (tox+: 980, tox-: 938)  
**West Africa Genomes:** 4 | **Nigeria Genomes:** 0

## Gate 1 Summary Table
| Pilin   |   Total_QC_Genomes |   Intact_Count |   Global_Presence_% |   99%_Clusters |   Weighted_Mature_Identity_% |   Tox+_Presence_% |   Tox-_Presence_% |   West_Africa_N |   West_Africa_Presence_% |   Nigeria_N |   Nigeria_Presence_% | Gate_1_Pass   |
|:--------|-------------------:|---------------:|--------------------:|---------------:|-----------------------------:|------------------:|------------------:|----------------:|-------------------------:|------------:|---------------------:|:--------------|
| SpaA    |               1918 |           1724 |               89.89 |             86 |                        77.78 |             89.8  |             89.98 |               4 |                      100 |           0 |                  nan | FAIL          |
| SpaD    |               1918 |           1050 |               54.74 |             62 |                        54.65 |             65.2  |             43.82 |               4 |                       75 |           0 |                  nan | FAIL          |
| SpaH    |               1918 |            314 |               16.37 |              2 |                        99.73 |              8.37 |             24.73 |               4 |                        0 |           0 |                  nan | FAIL          |

## Gate 1 Decision
**STOP / REVIEW: None of SpaA, SpaD, or SpaH met both >=90% presence and >=90% weighted identity. Review lineage-specific conservation before proceeding.**

## Regional & Epidemiological Notes
- Where Nigeria / West Africa sample counts (`West_Africa_N`, `Nigeria_N`) are small (<10), regional percentages reflect limited public NCBI sequencing representation rather than true regional prevalence.
- Generated files: `results/P1/pilin_presence_absence.tsv`, `results/P1/gate1_summary.tsv`, `results/P1/aln/*_trim.faa`, `results/P1/trees/*.treefile`.

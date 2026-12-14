# Phase 1 Refined Report: Deduplicated Ortholog Survey & Gate 1 Evaluation
**Unique QC-Filtered Assemblies Evaluated:** 1265 (after deduplicating GCA_/GCF_ pairs; tox+: 660, tox-: 605)  
**West Africa Genomes:** 2 (Niger, Gambia) | **Nigeria Genomes:** 0  
**Ortholog Filter:** >=60% amino-acid identity, 90-110% length coverage, zero internal stop codons (excludes cross-pilin paralogs).

## Refined Gate 1 Summary Table
| Pilin   |   Unique_Assemblies |   Intact_Orthologs |   Global_Presence_% |   99%_Clusters |   Weighted_Mature_Identity_% |   Tox+_Presence_% |   Tox-_Presence_% |   West_Africa_N |   West_Africa_Presence_% |   Nigeria_N |   Nigeria_Presence_% | Gate_1_Pass   |
|:--------|--------------------:|-------------------:|--------------------:|---------------:|-----------------------------:|------------------:|------------------:|----------------:|-------------------------:|------------:|---------------------:|:--------------|
| SpaA    |                1265 |                799 |               63.16 |             71 |                        93.98 |             49.24 |             78.35 |               2 |                       50 |           0 |                  nan | FAIL          |
| SpaD    |                1265 |                164 |               12.96 |              9 |                        88.72 |             16.06 |              9.59 |               2 |                       50 |           0 |                  nan | FAIL          |
| SpaH    |                1265 |                213 |               16.84 |              2 |                        99.75 |              6.52 |             28.1  |               2 |                        0 |           0 |                  nan | FAIL          |

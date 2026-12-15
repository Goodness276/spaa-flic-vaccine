# Phase 0 Hardware & Environment Baseline (Logged 2026-12-15)

- **CPU:** 11th Gen Intel(R) Core(TM) i7-11390H @ 3.40GHz (8 logical cores)
- **RAM:** 15Gi
- **Available Disk:** 194 GB
- **GPU:** None detected (use Google Colab / Kaggle T4/P100 GPU for Phases 5 & 7)
- **Conda Environment:** `spaa` (exported to `envs/spaa_local.yml`)
- **External Academic Web Tools (Phase 3):** DTU Health Tech (`BepiPred-3.0`, `DiscoTope-3.0`, `NetMHCpan-4.1`, `NetMHCIIpan-4.1`) & IEDB Population Coverage.

## External Academic Tool Verification (2026-12-15 17:57 WAT)
| Tool / Endpoint | URL | Status |
| :--- | :--- | :---: |
| DTU BepiPred-3.0 | `https://services.healthtech.dtu.dk/services/BepiPred-3.0/` | HTTP 200 (Reachable) |
| DTU DiscoTope-3.0 | `https://services.healthtech.dtu.dk/services/DiscoTope-3.0/` | HTTP 200 (Reachable) |
| DTU NetMHCpan-4.1 | `https://services.healthtech.dtu.dk/services/NetMHCpan-4.1/` | HTTP 200 (Reachable) |
| DTU NetMHCIIpan-4.1 | `https://services.healthtech.dtu.dk/services/NetMHCIIpan-4.1/` | HTTP 200 (Reachable) |
| IEDB Population Coverage | `http://tools.iedb.org/population/` | HTTP 200 (Reachable) |
| IEDB MHC-I API | `http://tools-cluster-interface.iedb.org/tools_api/mhci/` | Unreachable (HTTPError) |
| IEDB MHC-II API | `http://tools-cluster-interface.iedb.org/tools_api/mhcii/` | Unreachable (HTTPError) |

## Phase 2 Tool Additions — 2026-12-15
- Added `freesasa 2.2.1` (`freesasa-python`) and `dssp 4.4.11` (`mkdssp`) to `spaa` Conda environment; updated `envs/spaa_pinned.yml`.

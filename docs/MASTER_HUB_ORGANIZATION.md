# Master Hub Organization Plan — `HBV_analysis_complete`

This document defines the target directory layout, coding conventions, and safe migration steps for consolidating the HBV Vaccine Study inside `E:\HBV vaccine\R analysis\HBV_analysis_complete`.

> **Key Working Conventions**
> - **Prefer `.qmd` (or `.Rmd`)** for all analysis workflows so everything is easy to inspect, edit, and re-run interactively in RStudio. Avoid standalone `.R` scripts except for small sourced helper functions.
> - **Git safety:** `HBV_analysis_complete` is an active Git repository (`github.com/teamTfh/...`). Large binaries (`*.rds`, `*.RDS`, `*.qs2`, `*.fcs`, `data/scrna_raw/`) and `omnipathr-log/` should **never** be committed to Git.
> - **Configurable external paths:** Flow cytometry data currently lives under `E:\HBV vaccine\Xiaomin Yao\Herati Lab\HBV\FLOW\`, with additional flow files on the NYU `S:\` drive (`\\shares-cifs.nyumc.org\Groups2\NYU-Vaccine-Center\...`) to be plugged in once mounted. Keep paths in a single `params:` / config block at the top of each `.qmd`.

---

## 1. Target Directory Structure

```text
HBV_analysis_complete/
├── HBV_Analysis_complete.Rproj
├── README.md
├── docs/                                # Plans, checklists, data dictionaries
│   ├── bigpurple_shopping_list.md       # Exact HPC files to pull for clean scRNAseq rebuild
│   └── MASTER_HUB_ORGANIZATION.md       # This document
├── 00_cohort_audit/                     # Master participant x modality inventory (.qmd)
├── 01_humoral_and_metadata/             # Serology, chaotropic avidity, demographics, age strata
├── 02_flow_aim/                         # FCS header harmonization + AIM gating/kinetics
├── 03_flow_pheno_and_tetramers/         # Ex vivo pheno, DRB1*01:01/*07:01 tetramers, AIM bridge
├── 04_olink_proteomics/                 # Baseline Olink (48-assay panel) + integration models
├── 05_pbmc_scrnaseq/                    # Clean Seurat v5 rebuild (from CellRanger + Souporcell)
├── 06_ln_biopsy_reference/              # Published/pending LN Tfh & Visium HD reference notebooks
├── archive/                             # Superseded drafts, stub notebooks, ad-hoc scripts
├── data/                                # Local lightweight tables & (gitignored) large objects
│   └── scrna_raw/                       # Target landing folder for BigPurple downloads
├── outs/                                # Clean processed CSV/RDS tables for cross-module joins
└── figs/                                # Publication & exploratory PDFs/PNGs
```

---

## 2. Proposed File Migration Map (Pending Your Confirmation — Nothing Moved Yet)

To avoid breaking existing relative paths (`data/...`, `outs/...`) or surprising Git history on tracked files, **no existing files have been moved yet**. Confirm which moves you want and we will apply them in one clean batch (`git mv` for tracked files, updating any relative `../data/` paths inside moved `.qmd` files):

| Current Location | Proposed Destination | Notes |
| :--- | :--- | :--- |
| `00_cohort_inventory_audit.R` | `00_cohort_audit/` *(convert to `00_cohort_audit.qmd`)* | Matches your RStudio `.qmd` preference. |
| `HBV_Humoral_Analysis.qmd` (+ `.html`, `_files/`) | `01_humoral_and_metadata/` | Tracked in Git — move via `git mv`. |
| `HBVmetadata_explore_xiaomin.qmd` | `01_humoral_and_metadata/` | Tracked in Git. |
| `summarize_hbsab_by_age_strata.R` | `01_humoral_and_metadata/` | Untracked `.R` script (can keep or wrap in `.qmd`). |
| `Flow_AIM.qmd` *(11 KB older draft)* | `archive/Flow_AIM_v0_draft.qmd` | Replace with consolidated `02_flow_aim/02_flow_aim.qmd` ported from `git_HBV/Flow_AIM.qmd` (2,920 lines). |
| `HBV_pheno.qmd` | `03_flow_pheno_and_tetramers/` | Pair with `git_HBV/Flow_pheno_tets.qmd` and `Flow_AIM_Tets_costain.qmd`. |
| `Olink_analysis.qmd` *(830 B empty stub)* | `archive/` | Replace with consolidated `04_olink_proteomics/04_olink_analysis.qmd` ported from `git_HBV/Olink.qmd` (2,399 lines). |
| `HBV_Integration_StatisticalModel.qmd` | `04_olink_proteomics/` | Merge finished baseline Olink + humoral regression/elastic-net workflow here. |
| `Tfh_subclustering.qmd` (+ `.pdf`) | `06_ln_biopsy_reference/` | Keep LN reference neatly separated from peripheral blood analyses. |
| `tonsil.visiumHD.Rmd` | `06_ln_biopsy_reference/` | Reference spatial notebook. |
| `adhoc_plotting.R` | `archive/` | One-off helper. |

---

## 3. Recommended `.gitignore` Additions (Prevent Accidental 10+ GB Commits)

Currently `.gitignore` only ignores `.Rproj.user`, `.Rhistory`, `.RData`, `.Ruserdata`, and `.DS_Store`. Before making any new commits in this repo, consider adding:

```gitignore
# Large omics / flow binaries
*.rds
*.RDS
*.qs
*.qs2
*.fcs
*.h5
*.h5ad
*.loom
data/scrna_raw/

# Logs & temporary files
omnipathr-log/
*.tmp
~$*
```
*(Wait to commit until we confirm whether `outs/*.rds` small metadata RDS files — ~20 KB each — should stay tracked or ignored via `!outs/*.rds`.)*

---

## 4. Reference-Only External Sources (Do Not Duplicate Into `HBV_analysis_complete`)

- **Local Flow Archive:** `E:\HBV vaccine\Xiaomin Yao\Herati Lab\HBV\FLOW\`
- **Network Flow Archive (to add later when VPN/S: mounted):** `S:\NYU-Vaccine-Center\Non-PHI Containing\Lab\Studies folders\20-01782 Hepatitis B Vaccine (HBVx)\`
- **Xiaomin's Git Snapshot (reference to port from):** `E:\HBV vaccine\Xiaomin Yao\Herati Lab\HBV\Analysis\git_HBV\`
- **Elisabeth's Pipeline (reference only):** `E:\HBV vaccine\R analysis\ES_HepB\20260528_hbv_pipeline.R`

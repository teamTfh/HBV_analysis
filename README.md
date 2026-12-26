# HBV Vaccine Study — Master Analysis Hub

Central RStudio / Quarto workspace (`HBV_Analysis_complete.Rproj`) consolidating scripts, notebooks, and documentation across all study arms (`HBVnaive-Alum`, `HBVnaive-CpG`, `HBVimmune-Alum`).

## Working Conventions

- **Notebooks:** Prefer `.qmd` (or `.Rmd`) for all analyses so everything is easy to review and edit in RStudio.
- **RStudio Working Directory:** Existing moved notebooks reference `data/`, `outs/`, and `figs/` relative to the repository root. In RStudio, keep **Project** as the evaluate directory (`Tools → Global Options → R Markdown → Evaluate chunks in directory: Project`). New `.qmd` notebooks use explicit `params:` blocks.
- **GitHub Sync:** Active branch is `hub-reorg` (`https://github.com/teamTfh/HBV_analysis.git`). Commit **scripts, notebooks, and docs only** — large binaries (`*.rds`, `*.qs2`, `*.fcs`, `data/scrna_raw/`) and `omnipathr-log/` are gitignored.

## Directory Map

| Folder | Contents |
| :--- | :--- |
| `00_cohort_audit/` | Master participant × modality inventory notebook (`00_cohort_audit.qmd`) |
| `01_humoral_and_metadata/` | ELISA serology, chaotropic avidity, demographics, age stratification |
| `02_flow_aim/` | *(Next)* FCS header harmonizer + longitudinal AIM gating/kinetics |
| `03_flow_pheno_and_tetramers/` | Ex vivo phenotyping, `DRB1*01:01`/`*07:01` tetramers, AIM bridge |
| `04_olink_proteomics/` | Baseline Olink (48-assay panel) + humoral integration models |
| `05_pbmc_scrnaseq/` | *(Pending BigPurple download)* Clean Seurat v5 rebuild from CellRanger + Souporcell |
| `06_ln_biopsy_reference/` | Lymph node biopsy Tfh & Visium HD reference notebooks |
| `docs/` | [bigpurple_shopping_list.md](docs/bigpurple_shopping_list.md), [MASTER_HUB_ORGANIZATION.md](docs/MASTER_HUB_ORGANIZATION.md) |
| `archive/` | Superseded drafts, stub notebooks, and ad-hoc scripts |
| `data/` | Local input tables & gitignored large objects (`data/scrna_raw/` staging folder) |
| `outs/` | Processed CSV/RDS summary tables |
| `figs/` | Generated plots |

## External Data Sources

- **Local Flow Archive:** `E:\HBV vaccine\Xiaomin Yao\Herati Lab\HBV\FLOW\`
- **Network Flow Archive (future):** `S:\NYU-Vaccine-Center\Non-PHI Containing\Lab\Studies folders\20-01782 Hepatitis B Vaccine (HBVx)\`
- **Xiaomin's Git Reference:** `E:\HBV vaccine\Xiaomin Yao\Herati Lab\HBV\Analysis\git_HBV\`
- **Elisabeth's Pipeline Reference:** `E:\HBV vaccine\R analysis\ES_HepB\20260528_hbv_pipeline.R`

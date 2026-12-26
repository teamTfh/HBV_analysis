# BigPurple (NYU HPC) Shopping List — Clean scRNAseq Rebuild

**Goal:** Download only the **lightweight post-CellRanger / post-Souporcell outputs** (no FASTQs, no re-running SNP demultiplexing, and no relying on opaque 5 GB intermediate `.rds` objects). From these three outputs per 10x lane, we will rebuild the entire peripheral blood scRNAseq + TCR pipeline transparently in a clean `.qmd` notebook in RStudio.

---

## 1. Known HPC Directories (Updated Dec 2026 — `ultraviolet-ln3`)

- Primary HBV shared directory: `/gpfs/data/heratilab/SharedData/HBV/`
- CellRanger HBV directory (contains LN objects + `analysis/`, `objects/`, `resources/`): `/gpfs/data/heratilab/SharedData/HBV/cellranger_hbv/`
- LN B-cell outs (reference only): `/gpfs/data/heratilab/HBV_LN_Bx/outs/`
- Elisabeth's scratch (check quickly in case TNF pilot or VDJ CSVs sit there — note scratch may expire): `/gpfs/scratch/es3967/`

---

## 2. Step A — Bundle Lightweight Inputs Into One Tarball on `ultraviolet-ln3`

All required post-CellRanger matrices (`*.tsv.gz`, `*.mtx.gz`), VDJ contig CSVs, and `HTO_taglist.csv` live in **`/gpfs/data/heratilab/SharedData/HBV/geo/geo/`**.
All Souporcell `*_clusters.tsv` files live in **`/gpfs/data/heratilab/SharedData/HBV/single_cell_data/SNPs/`**.

Run this on `ultraviolet-ln3` to pack **only the tiny matrix / SNP / VDJ / manifest files** (no FASTQs, no BAMs, no 5 GB `.rds` objects) into one archive:

```bash
mkdir -p ~/hbv_bundle/{geo_matrices_vdj,souporcell,manifests}

# 1. Copy Priority 1 + optional LN/BCR matrices, VDJ CSVs, and HTO taglist
cp /gpfs/data/heratilab/SharedData/HBV/geo/geo/*_{barcodes.tsv.gz,features.tsv.gz,matrix.mtx.gz} ~/hbv_bundle/geo_matrices_vdj/
cp /gpfs/data/heratilab/SharedData/HBV/geo/geo/*_filtered_contig_annotations.csv ~/hbv_bundle/geo_matrices_vdj/
cp /gpfs/data/heratilab/SharedData/HBV/geo/geo/HTO_taglist.csv ~/hbv_bundle/manifests/

# 2. Copy Souporcell cluster calls (rename FACS/MACS so filenames stay unique)
cp /gpfs/data/heratilab/SharedData/HBV/single_cell_data/SNPs/souporcell_FACS/clusters.tsv ~/hbv_bundle/souporcell/FACS_clusters.tsv
cp /gpfs/data/heratilab/SharedData/HBV/single_cell_data/SNPs/souporcell_MACS/clusters.tsv ~/hbv_bundle/souporcell/MACS_clusters.tsv
cp /gpfs/data/heratilab/SharedData/HBV/single_cell_data/SNPs/souporcell_HBV1_GEMX_T_re/HBV1_GEMX_T_re_clusters.tsv ~/hbv_bundle/souporcell/
cp /gpfs/data/heratilab/SharedData/HBV/single_cell_data/SNPs/souporcell_HBV1_HT_T_re/HBV1_HT_T_re_clusters.tsv ~/hbv_bundle/souporcell/
cp /gpfs/data/heratilab/SharedData/HBV/single_cell_data/SNPs/souporcell_HBV2_T_re/HBV2_T_re_clusters.tsv ~/hbv_bundle/souporcell/
cp /gpfs/data/heratilab/SharedData/HBV/single_cell_data/SNPs/souporcell_HBV1_LN_re/HBV1_LN_re_clusters.tsv ~/hbv_bundle/souporcell/
cp /gpfs/data/heratilab/SharedData/HBV/single_cell_data/SNPs/HBV2_LN_clusters.tsv ~/hbv_bundle/souporcell/
cp /gpfs/data/heratilab/SharedData/HBV/single_cell_data/SNPs/souporcell_HBV3_LN/HBV3_LN_clusters.tsv ~/hbv_bundle/souporcell/
cp /gpfs/data/heratilab/SharedData/HBV/single_cell_data/SNPs/souporcell_HBV3_ON/HBV3_ON_clusters.tsv ~/hbv_bundle/souporcell/
cp /gpfs/data/heratilab/SharedData/HBV/single_cell_data/SNPs/souporcell_HBV3_DT/HBV3_DT_clusters.tsv ~/hbv_bundle/souporcell/

# 3. Copy manifests & notes (plus small reference tables)
cp /gpfs/data/heratilab/SharedData/HBV/geo/202605_hbv.xlsx ~/hbv_bundle/manifests/
cp /gpfs/data/heratilab/SharedData/HBV/single_cell_data/SNPs/NoteToSelf.txt ~/hbv_bundle/manifests/SNPs_NoteToSelf.txt
cp /gpfs/data/heratilab/SharedData/HBV/HepB/NoteToSelf.txt ~/hbv_bundle/manifests/HepB_NoteToSelf.txt
cp "/gpfs/data/heratilab/SharedData/HBV/cellranger_hbv/objects/AIM objects/hbv_sample_set.csv" ~/hbv_bundle/manifests/
cp "/gpfs/data/heratilab/SharedData/HBV/cellranger_hbv/objects/AIM objects/pseudobulk_20250930final_RNAcounts.csv" ~/hbv_bundle/manifests/
cp /gpfs/data/heratilab/SharedData/HBV/hepb_lymph_node/analysis_han/outs/20260324_tcrb_lymphnodeAIM_overlap_counts.csv ~/hbv_bundle/manifests/
cp /gpfs/data/heratilab/SharedData/HBV/HBV_file_schematic.pptx ~/hbv_bundle/manifests/

# 4. Pack & check size
tar -czf ~/hbv_pbmc_scrna_inputs.tar.gz -C ~/hbv_bundle .
ls -lh ~/hbv_pbmc_scrna_inputs.tar.gz
```

Then from **Windows PowerShell** (replace `<hpc-host>` with your SSH alias/hostname):

```powershell
scp heratr01@<hpc-host>:~/hbv_pbmc_scrna_inputs.tar.gz "E:\HBV vaccine\R analysis\HBV_analysis_complete\data\scrna_raw\"
tar -xzf "E:\HBV vaccine\R analysis\HBV_analysis_complete\data\scrna_raw\hbv_pbmc_scrna_inputs.tar.gz" -C "E:\HBV vaccine\R analysis\HBV_analysis_complete\data\scrna_raw\"
```

---

## 3. Exact Per-Lane Shopping List (3 Small Files/Folders Per Lane)

For each lane below, grab:
1. **`filtered_feature_bc_matrix/`** (contains `barcodes.tsv.gz`, `features.tsv.gz`, `matrix.mtx.gz` — holds GEX + TotalSeq-C ADT + Hashtag HTO counts)
2. **Souporcell `*_clusters.tsv`** (genetic singlet/doublet + donor SNP cluster assignment)
3. **CellRanger VDJ `*_filtered_contig_annotations.csv`** (TCR and/or BCR chains)

### Priority 1 — Peripheral Blood T-Cell / AIM Lanes (Required)

| Lane (`orig.ident`) | Multiplexed Samples (Verify Against Manifest!) | Matrix Folder | Souporcell TSV | VDJ CSV(s) |
| :--- | :--- | :--- | :--- | :--- |
| **`FACS`** *(TNF/AIM pilot reseq `2025-02-20`)* | 12 PBMC samples: `10v3w1`, `20v3w1`, `33v1w1`, `37v3w1`, `38v3w1`, `42v1w1`, `43v3w1`, `45v3w1`, `49v3w1`, `51v3w1`, `55v1w1`, `56v3w1` | `FACS/` (filtered matrix) | `FACS_clusters_2.tsv` | `TCR/FACS_filtered_contig_annotations_2.csv` |
| **`MACS`** *(TNF/AIM pilot reseq `2025-02-20`)* | Same 12 PBMC samples as `FACS` | `MACS/` (filtered matrix) | `MACS_clusters_2.tsv` | `TCR/MACS_filtered_contig_annotations_2.csv` |
| **`HBV1_GEMX_T`** *(reseq)* | 5 PBMC (`0028`, `0044`, `0050`, `0051`, `0057`) + 3 LN (`0033LNa/b/c`) | `HBV1_GEMX_T_re/` | `HBV1_GEMX_T_re_clusters.tsv` | `HBV1_GEMX_T_re_TCR_filtered_contig_annotations.csv` |
| **`HBV1_HT_T`** *(reseq)* | Same 5 PBMC + 3 LN as `HBV1_GEMX_T` | `HBV1_HT_T_re/` | `HBV1_HT_T_re_clusters.tsv` | `HBV1_HT_T_re_TCR_filtered_contig_annotations.csv` |
| **`HBV2_T`** *(reseq)* | 7 PBMC (`0020`, `0033`, `0045`, `0049`, `0051`, `0056`, `0058`) + 3 LN (`0058LNa/b/c`) | `HBV2_T_re/` | `HBV2_T_re_clusters.tsv` | `HBV2_T_re_TCR_filtered_contig_annotations.csv` |

### Priority 2 — Sample Manifests & Metadata (Tiny CSV/XLSX — Required)

- `tnf_sample_set.csv` and `metadata.xlsx` (from TNF pilot folder)
- `sample_timepoints_table.csv` (referenced at line 3984 of `20260528_hbv_pipeline.R`)
- Any HTO-to-donor manifest CSVs used for `HBV1` / `HBV2` / `HBV3`

### Priority 3 — LN Biopsy & `HBV3` Lanes (Optional — Only Needed to Verify TCRβ/BCR Bridge From Raw)

| Lane (`orig.ident`) | Multiplexed Subjects | Needed Files |
| :--- | :--- | :--- |
| **`HBV1_LN`** *(reseq)* | `0028`, `0044`, `0050`, `0051`, `0057`, `0033LNa/b/c` | `HBV1_LN_re/` matrix, `HBV1_LN_re_clusters.tsv`, TCR + BCR contig CSVs |
| **`HBV2_LN`** | `0020`, `0033`, `0045`, `0049`, `0051`, `0056`, `0058`, `0058LNa/b/c` | `HBV2_LN/sample_filtered_feature_bc_matrix/`, `HBV2_LN_clusters.tsv`, TCR + BCR contig CSVs |
| **`HBV3_LN`** | `0022`, `0029`, `0033`, `0036`, `0041`, `0043`, `0063`, `0069`, `0076` | `HBV3_LN/` matrix, `HBV3_LN_clusters.tsv`, TCR + BCR contig CSVs |
| **`HBV3_ON` & `HBV3_DT`** | Same 9 subjects as `HBV3_LN` (BCR lanes) | Matrix, `*_clusters.tsv`, BCR contig CSVs |

> **Skip for now (unless we later want to audit exact differences):**
> Do **not** download huge `*.rds` / `*.qs2` intermediate files (`hbvSNP_line141_azimuth_mergedObject.integrated.sct.rds`, `coi_cd4_v3...rds`, etc.) or raw `*.fastq.gz` / `*.bam` files.

---

## 4. Recommended Local Destination Structure

Place downloaded files under:

```text
E:\HBV vaccine\R analysis\HBV_analysis_complete\data\scrna_raw\
├── manifests\
│   ├── tnf_sample_set.csv
│   ├── metadata.xlsx
│   └── sample_timepoints_table.csv
├── FACS\
│   ├── filtered_feature_bc_matrix\
│   ├── FACS_clusters_2.tsv
│   └── FACS_filtered_contig_annotations_2.csv
├── MACS\
│   ├── filtered_feature_bc_matrix\
│   ├── MACS_clusters_2.tsv
│   └── MACS_filtered_contig_annotations_2.csv
├── HBV1_GEMX_T\
│   ├── filtered_feature_bc_matrix\
│   ├── HBV1_GEMX_T_re_clusters.tsv
│   └── HBV1_GEMX_T_re_TCR_filtered_contig_annotations.csv
├── HBV1_HT_T\
│   └── ...
├── HBV2_T\
│   └── ...
└── (optional LN/BCR lanes: HBV1_LN\, HBV2_LN\, HBV3_LN\, HBV3_ON\, HBV3_DT\)
```

---

## 5. Sanity-Check Flags We Will Verify Upon Rebuild

When we rebuild from these files in RStudio (`.qmd`), we will explicitly check:
1. **HTO × Souporcell SNP concordance matrix** for every lane (confirming no hashtag swaps—especially in `FACS`/`MACS` where `TotalSeq-C0255–C0258` strings were reused in Elisabeth's rename block for Hashtags 9–12, lines 78–81 of `20260528_hbv_pipeline.R`).
2. **Exact string matching** for `Hashtag-1` vs. `Hashtag-10/11/12` (never relying on `grep()` order).
3. **Zero cell-level inflation** in downstream DE/pathway tests (donor-level pseudobulk alongside single-cell visualizations, matching your LN Tfh workflow).

# BigPurple (NYU HPC) Shopping List — Clean scRNAseq Rebuild

**Goal:** Download only the **lightweight post-CellRanger / post-Souporcell outputs** (no FASTQs, no re-running SNP demultiplexing, and no relying on opaque 5 GB intermediate `.rds` objects). From these three outputs per 10x lane, we will rebuild the entire peripheral blood scRNAseq + TCR pipeline transparently in a clean `.qmd` notebook in RStudio.

---

## 1. Known HPC Directories (Updated Dec 2026 — `ultraviolet-ln3`)

- Primary HBV shared directory: `/gpfs/data/heratilab/SharedData/HBV/`
- CellRanger HBV directory (contains LN objects + `analysis/`, `objects/`, `resources/`): `/gpfs/data/heratilab/SharedData/HBV/cellranger_hbv/`
- LN B-cell outs (reference only): `/gpfs/data/heratilab/HBV_LN_Bx/outs/`
- Elisabeth's scratch (check quickly in case TNF pilot or VDJ CSVs sit there — note scratch may expire): `/gpfs/scratch/es3967/`

---

## 2. Step A — Run This Discovery Command on HPC First

On `ultraviolet-ln3`, run this read-only snippet to locate the raw CellRanger matrices, Souporcell TSVs, VDJ CSVs, and manifests:

```bash
ls -lh /gpfs/data/heratilab/SharedData/HBV/
ls -lh /gpfs/data/heratilab/SharedData/HBV/cellranger_hbv/analysis/ /gpfs/data/heratilab/SharedData/HBV/cellranger_hbv/objects/ 2>/dev/null

find /gpfs/data/heratilab/SharedData/HBV /gpfs/data/heratilab/HBV_LN_Bx /gpfs/scratch/es3967 -maxdepth 4 \
  \( -name "*filtered_feature_bc_matrix*" -o -name "*clusters*.tsv" -o -name "*filtered_contig_annotations*.csv" -o -name "*sample*table*.csv" -o -name "*sample_set*.csv" -o -iname "*tnf*pilot*" \) \
  2>/dev/null | sort

# Quick check for peripheral scRNAseq folders named HBV1/HBV2/HBV3/GEMX/HT:
find /gpfs/data/heratilab -maxdepth 4 \( -iname "*HBV1*" -o -iname "*HBV2*" -o -iname "*HBV3*" -o -iname "*GEMX*" \) 2>/dev/null | sort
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

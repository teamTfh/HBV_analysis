# ==============================================================================
# 05b_helpers.R
# Pure, unit-testable helper functions for Phase 2 PBMC CD4 / AIM scRNA-seq +
# TCR analysis:
#   1. Clean HVG selection (excluding TCR/IG VDJ segments so clones don't drive UMAP)
#   2. Broad PBMC lineage gating & purified CD4 extraction
#   3. Harmony CD4 subcluster & OX40+/AIM compartment annotation (separating
#      FOXP3- AIM helper subsets from OX40hi FOXP3+ Tregs)
#   4. Donor-level subset frequency comparisons (Wilcoxon + Spearman, zero-filled)
#   5. Exact sparse-matrix donor-level pseudobulk aggregation & DESeq2 DE
#      (zero single-cell p-value inflation; zero ID mangling)
#   6. Donor-level fgsea pathway enrichment & VST pathway scoring
#   7. PBMC <-> Draining LN TCRbeta clonal bridge (raw LN VDJ + Souporcell
#      singlets, annotated LN CD4/Tfh subsets, autologous vs public sharing,
#      and IEDB Hepatitis B epitope matching)
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(stringr)
  library(Matrix)
})

.STUDY_ARM_LEVELS_05B <- c("HBVnaive-Alum", "HBVimmune-Alum", "HBVnaive-CpG")

#' Select variable features on RNA while excluding clonotypic TCR/BCR V(D)J segments.
select_clean_hvgs <- function(
    seurat_obj,
    nfeatures            = 3000L,
    exclude_receptor_vdj = TRUE,
    exclude_mt_ribo      = FALSE,
    min_hvgs             = 20L
) {
  if (!inherits(seurat_obj, "Seurat") || !("RNA" %in% SeuratObject::Assays(seurat_obj))) {
    stop("seurat_obj must be a Seurat object containing an 'RNA' assay.")
  }
  if (!is.numeric(nfeatures) || length(nfeatures) != 1L || nfeatures < min_hvgs) {
    stop(sprintf("nfeatures must be >= %d.", min_hvgs))
  }

  obj_tmp <- Seurat::FindVariableFeatures(
    seurat_obj,
    assay            = "RNA",
    selection.method = "vst",
    nfeatures        = as.integer(nfeatures),
    verbose          = FALSE
  )
  hvgs <- SeuratObject::VariableFeatures(obj_tmp, assay = "RNA")

  if (isTRUE(exclude_receptor_vdj)) {
    # Exclude variable/diversity/joining TCR & IG segments (keep constant/signaling genes if desired, or strip V/D/J)
    hvgs <- hvgs[!grepl("^(TR[ABDG][VDJ]|IG[HKL][VDJ])", hvgs)]
  }
  if (isTRUE(exclude_mt_ribo)) {
    hvgs <- hvgs[!grepl("^(MT-|RP[SL][0-9])", hvgs)]
  }
  if (length(hvgs) < min_hvgs) {
    stop(sprintf("Only %d HVGs remained after filtering (< %d minimum).", length(hvgs), min_hvgs))
  }
  hvgs
}

#' Compute exact cluster-level mean expression on expm1(data) scale without
#' Seurat AverageExpression's "g"-prefix column-name mangling.
compute_cluster_average_expm1 <- function(seurat_obj, features, cluster_vec, assay = "RNA") {
  if (!inherits(seurat_obj, "Seurat") || !(assay %in% SeuratObject::Assays(seurat_obj))) {
    stop(sprintf("seurat_obj must be a Seurat object containing assay '%s'.", assay))
  }
  if (length(cluster_vec) != ncol(seurat_obj) || anyNA(cluster_vec)) {
    stop("cluster_vec must match ncol(seurat_obj) with no NAs.")
  }
  cl_chr <- as.character(cluster_vec)
  cl_levels <- unique(cl_chr)
  # Sort numerically if all cluster IDs are integers, else lexicographically
  if (all(grepl("^[0-9]+$", cl_levels))) {
    cl_levels <- as.character(sort(as.integer(cl_levels)))
  } else {
    cl_levels <- sort(cl_levels)
  }
  cl_fac <- factor(cl_chr, levels = cl_levels)

  present_feats <- intersect(features, rownames(seurat_obj[[assay]]))
  if (length(present_feats) == 0L) {
    stop("None of the requested features are present in the assay.")
  }

  data_mat <- SeuratObject::LayerData(seurat_obj[[assay]], layer = "data")[present_feats, , drop = FALSE]
  expm1_mat <- expm1(data_mat)

  # Build sparse cell x cluster indicator without intercept mangling
  ind <- Matrix::sparseMatrix(
    i = seq_len(ncol(seurat_obj)),
    j = as.integer(cl_fac),
    x = 1,
    dims = c(ncol(seurat_obj), length(cl_levels)),
    dimnames = list(colnames(seurat_obj), cl_levels)
  )
  cl_sizes <- pmax(as.numeric(Matrix::colSums(ind)), 1)
  avg_mat <- as.matrix(expm1_mat %*% ind)
  avg_mat <- sweep(avg_mat, 2, cl_sizes, FUN = "/")

  # Fill any absent requested features with 0 so downstream rules never subscript-fail
  full_mat <- matrix(
    0,
    nrow = length(features),
    ncol = length(cl_levels),
    dimnames = list(features, cl_levels)
  )
  full_mat[present_feats, ] <- avg_mat[present_feats, , drop = FALSE]
  full_mat
}

#' Deterministic rule-based broad PBMC lineage classification + cell-level CD4 purity filter.
classify_broad_pbmc_clusters <- function(seurat_obj, cluster_col = "seurat_clusters") {
  if (!inherits(seurat_obj, "Seurat")) stop("seurat_obj must be a Seurat object.")
  if (!(cluster_col %in% colnames(seurat_obj@meta.data))) {
    stop(sprintf("Column '%s' not found in seurat_obj@meta.data.", cluster_col))
  }

  req_markers <- c(
    "CD3D", "CD3E", "CD4", "CD40LG", "FOXP3", "TNFRSF4",
    "CD8A", "CD8B", "TRDC", "NCAM1", "NKG7", "GZMB",
    "FCGR3A", "MS4A1", "CD14", "PPBP"
  )
  cl_vec <- as.character(seurat_obj@meta.data[[cluster_col]])
  avg_mat <- compute_cluster_average_expm1(seurat_obj, req_markers, cl_vec, assay = "RNA")
  cl_counts <- table(factor(cl_vec, levels = colnames(avg_mat)))

  cl_tbl <- as_tibble(t(avg_mat), rownames = "cluster") %>%
    mutate(
      n_cells  = as.integer(cl_counts[cluster]),
      cd3_mean = (CD3D + CD3E) / 2,
      cd8_mean = (CD8A + CD8B) / 2,
      broad_lineage = case_when(
        MS4A1 >= 3.0 & cd3_mean < 1.5 ~ "B_cell",
        (CD14 >= 2.0 | PPBP >= 5.0 | FCGR3A >= 1.5) & cd3_mean < 1.5 ~ "Myeloid_Platelet",
        (NCAM1 >= 0.4 | TRDC >= 0.8) & FCGR3A >= 1.0 & NKG7 >= 10.0 & CD8B < 3.5 & CD4 < 0.25 ~ "NK_gdT",
        cd8_mean >= 1.2 & cd8_mean > 2.0 * pmax(CD4, 0.05) ~ "CD8_T",
        cd3_mean >= 1.0 & (CD4 >= 0.30 | FOXP3 >= 1.0 | CD40LG >= 0.25 | TNFRSF4 >= 1.0) & cd8_mean < 2.0 ~ "CD4_T",
        (CD4 + CD40LG + FOXP3) >= cd8_mean & cd3_mean >= 0.5 ~ "CD4_T",
        cd3_mean >= 0.5 ~ "CD8_T",
        TRUE ~ "Other_NonT"
      )
    )

  lin_map <- stats::setNames(cl_tbl$broad_lineage, cl_tbl$cluster)
  cell_lineage <- unname(lin_map[cl_vec])

  # Cell-level purity guard on raw counts to exclude rare non-CD4 hitchhikers inside CD4 clusters
  raw_counts <- SeuratObject::LayerData(seurat_obj[["RNA"]], layer = "counts")
  get_raw <- function(g) {
    if (g %in% rownames(raw_counts)) as.numeric(raw_counts[g, ]) else rep(0, ncol(raw_counts))
  }
  c_ms4a1 <- get_raw("MS4A1")
  c_cd14  <- get_raw("CD14")
  c_ppbp  <- get_raw("PPBP")
  c_cd8a  <- get_raw("CD8A")
  c_cd8b  <- get_raw("CD8B")
  c_cd4   <- get_raw("CD4")

  is_hitchhiker <- (c_ms4a1 > 0) | (c_cd14 > 0) | (c_ppbp > 2) | (c_cd8a > 1 & c_cd8b > 1 & c_cd4 == 0)
  keep_cd4_cells <- (cell_lineage == "CD4_T") & (!is_hitchhiker)

  list(
    cluster_summary = cl_tbl,
    cell_lineage    = cell_lineage,
    keep_cd4_cells  = keep_cd4_cells
  )
}

#' Annotate reclustered CD4 T-cell subclusters into AIM / Treg / Memory compartments
#' and derive cell-level AIM boolean indicators.
annotate_cd4_aim_subclusters <- function(cd4_obj, cluster_col = "seurat_clusters") {
  if (!inherits(cd4_obj, "Seurat")) stop("cd4_obj must be a Seurat object.")
  if (!(cluster_col %in% colnames(cd4_obj@meta.data))) {
    stop(sprintf("Column '%s' not found in cd4_obj@meta.data.", cluster_col))
  }

  markers <- c(
    "TNFRSF4", "TNFRSF9", "CD40LG", "TNF", "IL2", "IFNG", "IL21", "CSF2", "LTA",
    "MIR155HG", "CD69", "ICOS", "PDCD1", "CXCR5", "CXCR3",
    "FOXP3", "IL2RA", "CTLA4", "IKZF2",
    "CCR7", "SELL", "TCF7", "LEF1", "IL7R",
    "GZMB", "NKG7", "MKI67", "HSPA1A"
  )

  cl_vec <- as.character(cd4_obj@meta.data[[cluster_col]])
  avg_mat <- compute_cluster_average_expm1(cd4_obj, markers, cl_vec, assay = "RNA")
  cl_counts <- table(factor(cl_vec, levels = colnames(avg_mat)))

  raw_counts <- SeuratObject::LayerData(cd4_obj[["RNA"]], layer = "counts")
  get_raw <- function(g) {
    if (g %in% rownames(raw_counts)) as.numeric(raw_counts[g, ]) else rep(0, ncol(raw_counts))
  }
  pct_by_cluster <- function(raw_vec) {
    tapply(raw_vec > 0, factor(cl_vec, levels = colnames(avg_mat)), mean)
  }
  pct_mki67 <- as.numeric(pct_by_cluster(get_raw("MKI67")))
  pct_foxp3 <- as.numeric(pct_by_cluster(get_raw("FOXP3")))

  cl_tbl <- as_tibble(t(avg_mat), rownames = "cluster") %>%
    mutate(
      n_cells   = as.integer(cl_counts[cluster]),
      pct_MKI67 = pct_mki67,
      pct_FOXP3 = pct_foxp3,
      cd4_compartment = case_when(
        MKI67 >= 3.0 & pct_MKI67 >= 0.25 ~ "Proliferating_CD4",
        FOXP3 >= 2.5 & pct_FOXP3 >= 0.20 & TNFRSF4 >= 3.0 ~ "AIM_OX40_Treg",
        FOXP3 >= 2.5 & pct_FOXP3 >= 0.20 ~ "Resting_Treg",
        TNFRSF4 >= 5.0 & (TNFRSF9 >= 0.8 | IL2 >= 1.0 | (TNF >= 2.5 & CD40LG >= 1.5) | MIR155HG >= 3.0) ~ "AIM_Polyfunctional_Th",
        TNFRSF4 >= 3.0 ~ "AIM_OX40_Activated_Th",
        TNFRSF4 >= 1.0 ~ "Early_Activated_CD4",
        (CCR7 >= 1.2 | SELL >= 1.5 | TCF7 >= 1.5) ~ "Naive_TCM_CD4",
        TRUE ~ "Resting_Effector_Memory_CD4"
      ),
      cd4_cluster_label = paste0("C", cluster, "_", cd4_compartment)
    )

  comp_levels <- c(
    "AIM_Polyfunctional_Th",
    "AIM_OX40_Activated_Th",
    "AIM_OX40_Treg",
    "Early_Activated_CD4",
    "Resting_Treg",
    "Proliferating_CD4",
    "Resting_Effector_Memory_CD4",
    "Naive_TCM_CD4"
  )

  comp_map  <- stats::setNames(cl_tbl$cd4_compartment, cl_tbl$cluster)
  label_map <- stats::setNames(cl_tbl$cd4_cluster_label, cl_tbl$cluster)

  cell_comp  <- factor(unname(comp_map[cl_vec]), levels = comp_levels)
  cell_label <- unname(label_map[cl_vec])

  # Cluster-free cell-level transcript AIM gate for sensitivity check
  raw_counts <- SeuratObject::LayerData(cd4_obj[["RNA"]], layer = "counts")
  get_raw <- function(g) {
    if (g %in% rownames(raw_counts)) as.numeric(raw_counts[g, ]) else rep(0, ncol(raw_counts))
  }
  c_ox40   <- get_raw("TNFRSF4")
  c_cd40lg <- get_raw("CD40LG")
  c_41bb   <- get_raw("TNFRSF9")
  c_cd69   <- get_raw("CD69")
  c_tnf    <- get_raw("TNF")
  c_il2    <- get_raw("IL2")
  c_ifng   <- get_raw("IFNG")
  c_foxp3  <- get_raw("FOXP3")

  cell_flags <- tibble(
    cell_barcode            = colnames(cd4_obj),
    cd4_compartment         = cell_comp,
    cd4_cluster_label       = cell_label,
    is_aim_th               = as.character(cell_comp) %in% c("AIM_Polyfunctional_Th", "AIM_OX40_Activated_Th"),
    is_polyfunc_aim         = as.character(cell_comp) == "AIM_Polyfunctional_Th",
    is_ox40_treg            = as.character(cell_comp) == "AIM_OX40_Treg",
    is_any_ox40_cluster     = as.character(cell_comp) %in% c("AIM_Polyfunctional_Th", "AIM_OX40_Activated_Th", "AIM_OX40_Treg"),
    is_cell_aim_surface_rna = (c_ox40 > 0) & ((c_cd40lg + c_41bb + c_cd69 + c_tnf + c_il2 + c_ifng) > 0) & (c_foxp3 == 0)
  )

  list(
    cluster_summary = cl_tbl,
    cell_annotations = cell_flags
  )
}

#' Compute complete zero-filled donor x subset percentages, AIM Th : OX40 Treg ratio,
#' and donor-level non-parametric responder & age associations.
compute_donor_subset_frequencies <- function(
    meta_df,
    donor_col  = "participant_id",
    subset_col = "cd4_compartment"
) {
  req <- c(donor_col, subset_col, "Study.arm", "hbsab_over100", "elisa_final", "Age", "Sex")
  if (!is.data.frame(meta_df) || !all(req %in% colnames(meta_df))) {
    stop(sprintf("meta_df missing required columns: %s", paste(setdiff(req, colnames(meta_df)), collapse = ", ")))
  }
  if (nrow(meta_df) == 0L) stop("meta_df must have at least 1 row.")

  df <- meta_df %>%
    mutate(
      .donor  = as.character(.data[[donor_col]]),
      .subset = as.character(.data[[subset_col]])
    )

  subset_levels <- if (is.factor(meta_df[[subset_col]])) {
    # Keep only levels actually observed (or all if desired; keeping observed avoids 0-variance empty tests)
    intersect(levels(meta_df[[subset_col]]), unique(df$.subset))
  } else {
    sort(unique(df$.subset))
  }

  donor_info <- df %>%
    group_by(.donor) %>%
    summarise(
      total_cd4     = n(),
      n_aim_th      = if ("is_aim_th" %in% colnames(df)) sum(is_aim_th, na.rm = TRUE) else NA_integer_,
      n_ox40_treg   = if ("is_ox40_treg" %in% colnames(df)) sum(is_ox40_treg, na.rm = TRUE) else NA_integer_,
      Study.arm     = factor(as.character(dplyr::first(Study.arm)), levels = .STUDY_ARM_LEVELS_05B),
      hbsab_over100 = factor(as.character(dplyr::first(hbsab_over100)), levels = c("Over100", "Under100")),
      elisa_final   = as.numeric(dplyr::first(elisa_final)),
      Age           = as.numeric(dplyr::first(Age)),
      Sex           = as.character(dplyr::first(Sex)),
      BMI           = if ("BMI" %in% colnames(df)) as.numeric(dplyr::first(BMI)) else NA_real_,
      sample_visit  = if ("sample_visit" %in% colnames(df)) as.character(dplyr::first(sample_visit)) else NA_character_,
      .groups       = "drop"
    ) %>%
    mutate(
      log10_elisa_final        = log10(pmax(elisa_final, 0.1)),
      pct_aim_th_total         = ifelse(!is.na(n_aim_th), 100 * n_aim_th / total_cd4, NA_real_),
      pct_ox40_treg_total      = ifelse(!is.na(n_ox40_treg), 100 * n_ox40_treg / total_cd4, NA_real_),
      aim_th_to_ox40_treg_ratio = ifelse(!is.na(n_aim_th) & !is.na(n_ox40_treg), (n_aim_th + 1) / (n_ox40_treg + 1), NA_real_)
    )

  counts_long <- df %>%
    count(.donor, .subset, name = "n_cells")

  grid_df <- tidyr::expand_grid(.donor = donor_info$.donor, .subset = subset_levels) %>%
    left_join(counts_long, by = c(".donor", ".subset")) %>%
    mutate(n_cells = coalesce(n_cells, 0L)) %>%
    left_join(donor_info, by = ".donor") %>%
    mutate(
      pct_of_cd4 = 100 * n_cells / total_cd4,
      subset     = factor(.subset, levels = subset_levels)
    )
  grid_df[[donor_col]] <- grid_df$.donor
  grid_df <- grid_df %>% select(-c(.donor, .subset))

  # Helper to compute Wilcoxon (Over100 vs Under100) + Spearman (titer & age) per subset
  run_stats <- function(sub_grid, scope_label) {
    lapply(subset_levels, function(sb) {
      d <- sub_grid %>% filter(as.character(subset) == sb)
      g_over  <- d$pct_of_cd4[d$hbsab_over100 == "Over100" & !is.na(d$hbsab_over100)]
      g_under <- d$pct_of_cd4[d$hbsab_over100 == "Under100" & !is.na(d$hbsab_over100)]

      w_p <- if (length(g_over) >= 2L && length(g_under) >= 2L) {
        suppressWarnings(stats::wilcox.test(g_over, g_under, exact = FALSE)$p.value)
      } else {
        NA_real_
      }

      sp_elisa <- if (sum(!is.na(d$log10_elisa_final)) >= 4L && stats::sd(d$pct_of_cd4) > 0) {
        suppressWarnings(stats::cor.test(d$pct_of_cd4, d$log10_elisa_final, method = "spearman", exact = FALSE))
      } else {
        NULL
      }
      sp_age <- if (sum(!is.na(d$Age)) >= 4L && stats::sd(d$pct_of_cd4) > 0) {
        suppressWarnings(stats::cor.test(d$pct_of_cd4, d$Age, method = "spearman", exact = FALSE))
      } else {
        NULL
      }

      tibble(
        scope              = scope_label,
        subset             = sb,
        n_donors           = nrow(d),
        n_over100          = length(g_over),
        n_under100         = length(g_under),
        median_pct_over100 = if (length(g_over) > 0L) round(stats::median(g_over), 2) else NA_real_,
        median_pct_under100 = if (length(g_under) > 0L) round(stats::median(g_under), 2) else NA_real_,
        wilcox_p           = w_p,
        spearman_rho_titer = if (!is.null(sp_elisa)) round(unname(sp_elisa$estimate), 3) else NA_real_,
        spearman_p_titer   = if (!is.null(sp_elisa)) sp_elisa$p.value else NA_real_,
        spearman_rho_age   = if (!is.null(sp_age)) round(unname(sp_age$estimate), 3) else NA_real_,
        spearman_p_age     = if (!is.null(sp_age)) sp_age$p.value else NA_real_
      )
    }) %>%
      bind_rows() %>%
      mutate(
        wilcox_padj         = stats::p.adjust(wilcox_p, method = "BH"),
        spearman_padj_titer = stats::p.adjust(spearman_p_titer, method = "BH"),
        spearman_padj_age   = stats::p.adjust(spearman_p_age, method = "BH")
      )
  }

  stats_all <- run_stats(grid_df, "All_Donors")
  naive_grid <- grid_df %>% filter(as.character(Study.arm) == "HBVnaive-Alum")
  stats_naive <- if (nrow(naive_grid) > 0L) run_stats(naive_grid, "HBVnaive_Alum_v3w1") else tibble()

  donor_summary <- donor_info
  donor_summary[[donor_col]] <- donor_summary$.donor
  donor_summary$.donor <- NULL

  list(
    donor_subset_grid = grid_df,
    donor_summary     = donor_summary,
    stats_summary     = bind_rows(stats_naive, stats_all)
  )
}

#' Aggregate raw integer RNA counts strictly by donor via sparse matrix multiplication
#' (avoids Seurat AggregateExpression's "g"-prefix / hyphen-to-underscore mangling).
build_donor_pseudobulk <- function(
    seurat_obj,
    cells_keep           = colnames(seurat_obj),
    donor_col            = "participant_id",
    min_cells_per_donor  = 10L,
    min_gene_count       = 10L,
    min_donors_expressed = 3L
) {
  if (!inherits(seurat_obj, "Seurat") || !("RNA" %in% SeuratObject::Assays(seurat_obj))) {
    stop("seurat_obj must be a Seurat object containing an 'RNA' assay.")
  }
  if (!(donor_col %in% colnames(seurat_obj@meta.data))) {
    stop(sprintf("Column '%s' not found in seurat_obj@meta.data.", donor_col))
  }
  cells_keep <- intersect(as.character(cells_keep), colnames(seurat_obj))
  if (length(cells_keep) == 0L) {
    stop("No valid cells in cells_keep.")
  }

  md_sub <- seurat_obj@meta.data[cells_keep, , drop = FALSE]
  donor_vec <- as.character(md_sub[[donor_col]])
  if (anyNA(donor_vec) || any(!nzchar(donor_vec))) {
    stop("NA or empty donor IDs encountered in cells_keep.")
  }

  donor_counts <- table(donor_vec)
  eligible_donors <- sort(names(donor_counts)[donor_counts >= min_cells_per_donor])
  if (length(eligible_donors) < 3L) {
    stop(sprintf(
      "Fewer than 3 donors meet min_cells_per_donor >= %d (found %d).",
      min_cells_per_donor, length(eligible_donors)
    ))
  }

  keep_idx <- which(donor_vec %in% eligible_donors)
  final_cells <- cells_keep[keep_idx]
  md_elig <- md_sub[keep_idx, , drop = FALSE]
  d_fac <- factor(as.character(md_elig[[donor_col]]), levels = eligible_donors)

  raw_counts <- SeuratObject::LayerData(seurat_obj[["RNA"]], layer = "counts")[, final_cells, drop = FALSE]
  ind <- Matrix::sparseMatrix(
    i = seq_len(length(final_cells)),
    j = as.integer(d_fac),
    x = 1L,
    dims = c(length(final_cells), length(eligible_donors)),
    dimnames = list(final_cells, eligible_donors)
  )
  pb_raw <- as.matrix(raw_counts %*% ind)
  storage.mode(pb_raw) <- "integer"

  # Filter low-count genes
  keep_genes <- rowSums(pb_raw >= min_gene_count) >= min(min_donors_expressed, ncol(pb_raw))
  if (sum(keep_genes) < 5L) {
    stop("Fewer than 5 genes passed pseudobulk expression filtering.")
  }
  pb_filt <- pb_raw[keep_genes, , drop = FALSE]

  # Build 1-row-per-donor aligned metadata
  donor_meta <- md_elig %>%
    mutate(.donor = as.character(.data[[donor_col]])) %>%
    group_by(.donor) %>%
    summarise(
      n_cells_pb       = n(),
      prop_pilot_cells = if ("orig.ident" %in% colnames(md_elig)) mean(orig.ident %in% c("FACS", "MACS")) else 0,
      has_pilot_lane   = factor(ifelse(prop_pilot_cells > 0, "yes", "no"), levels = c("no", "yes")),
      Study.arm        = factor(as.character(dplyr::first(Study.arm)), levels = .STUDY_ARM_LEVELS_05B),
      # Reference level = Under100 so Over100 vs Under100 has positive LFC in Over100
      hbsab_over100    = factor(as.character(dplyr::first(hbsab_over100)), levels = c("Under100", "Over100")),
      elisa_final      = as.numeric(dplyr::first(elisa_final)),
      Age              = as.numeric(dplyr::first(Age)),
      Sex              = factor(as.character(dplyr::first(Sex))),
      BMI              = if ("BMI" %in% colnames(md_elig)) as.numeric(dplyr::first(BMI)) else NA_real_,
      sample_visit     = if ("sample_visit" %in% colnames(md_elig)) as.character(dplyr::first(sample_visit)) else NA_character_,
      .groups          = "drop"
    ) %>%
    mutate(
      log10_elisa_final = log10(pmax(elisa_final, 0.1)),
      Age_decade        = (Age - mean(Age, na.rm = TRUE)) / 10
    ) %>%
    as.data.frame()

  rownames(donor_meta) <- donor_meta$.donor
  donor_meta[[donor_col]] <- donor_meta$.donor
  donor_meta$.donor <- NULL
  donor_meta <- donor_meta[colnames(pb_filt), , drop = FALSE]
  stopifnot(identical(rownames(donor_meta), colnames(pb_filt)))

  list(
    counts_filtered = pb_filt,
    counts_unfiltered = pb_raw,
    donor_meta      = donor_meta,
    dropped_donors  = setdiff(names(donor_counts), eligible_donors)
  )
}

#' Run donor-level DESeq2 differential expression and extract VST donor matrix.
run_pseudobulk_deseq2 <- function(
    pb_counts,
    donor_meta,
    design_formula,
    contrast_spec  = NULL,
    coef_name      = NULL,
    contrast_label = "DESeq2_contrast"
) {
  if (!is.matrix(pb_counts) || ncol(pb_counts) < 3L) {
    stop("pb_counts must be an integer matrix with >= 3 donor columns.")
  }
  if (!is.data.frame(donor_meta) || !identical(rownames(donor_meta), colnames(pb_counts))) {
    stop("rownames(donor_meta) must match colnames(pb_counts) in exact order.")
  }
  if (is.null(contrast_spec) && is.null(coef_name)) {
    stop("Provide either contrast_spec (character vector of length 3) or coef_name.")
  }

  # Drop unused factor levels inside donor_meta for DESeq2 model matrix rank safety,
  # while keeping a copy of full metadata
  dm_fit <- donor_meta
  for (cn in colnames(dm_fit)) {
    if (is.factor(dm_fit[[cn]])) dm_fit[[cn]] <- droplevels(dm_fit[[cn]])
  }

  dds <- DESeq2::DESeqDataSetFromMatrix(
    countData = round(pb_counts),
    colData   = dm_fit,
    design    = design_formula
  )
  dds <- suppressMessages(DESeq2::DESeq(dds, quiet = TRUE))

  res <- if (!is.null(contrast_spec)) {
    DESeq2::results(dds, contrast = contrast_spec)
  } else {
    if (!(coef_name %in% DESeq2::resultsNames(dds))) {
      stop(sprintf(
        "coef_name '%s' not found in resultsNames(dds): %s",
        coef_name, paste(DESeq2::resultsNames(dds), collapse = ", ")
      ))
    }
    DESeq2::results(dds, name = coef_name)
  }

  de_tbl <- as.data.frame(res) %>%
    rownames_to_column("gene") %>%
    as_tibble() %>%
    mutate(contrast = contrast_label) %>%
    arrange(is.na(padj), padj, pvalue)

  vst_obj <- if (nrow(dds) < 1000L) {
    DESeq2::varianceStabilizingTransformation(dds, blind = FALSE)
  } else {
    DESeq2::vst(dds, blind = FALSE)
  }
  vst_mat <- SummarizedExperiment::assay(vst_obj)

  list(
    de_table = de_tbl,
    vst_mat  = vst_mat,
    dds      = dds
  )
}

#' Run fgsea pathway enrichment using donor-level DESeq2 Wald statistics (un-inflated).
run_fgsea_pathways <- function(
    de_tbl,
    pathways_list,
    min_size = 15L,
    max_size = 500L,
    seed     = 42L
) {
  if (!is.data.frame(de_tbl) || !all(c("gene", "stat") %in% colnames(de_tbl))) {
    stop("de_tbl must contain 'gene' and 'stat' columns.")
  }
  if (!is.list(pathways_list) || length(pathways_list) == 0L) {
    stop("pathways_list must be a non-empty named list of gene sets.")
  }

  clean_de <- de_tbl %>%
    filter(!is.na(gene), nzchar(gene), !is.na(stat), is.finite(stat)) %>%
    distinct(gene, .keep_all = TRUE) %>%
    arrange(desc(stat), gene)

  if (nrow(clean_de) < min_size) {
    stop("Fewer ranked genes in de_tbl than min_size.")
  }

  ranks <- stats::setNames(as.numeric(clean_de$stat), clean_de$gene)
  set.seed(seed)
  fg <- suppressWarnings(fgsea::fgseaMultilevel(
    pathways = pathways_list,
    stats    = ranks,
    minSize  = as.integer(min_size),
    maxSize  = as.integer(max_size)
  ))

  if (nrow(fg) == 0L) {
    return(tibble(
      pathway = character(0), pval = numeric(0), padj = numeric(0),
      ES = numeric(0), NES = numeric(0), size = integer(0),
      leading_edge_top10 = character(0)
    ))
  }

  as_tibble(fg) %>%
    mutate(
      leading_edge_top10 = vapply(
        leadingEdge,
        function(g) paste(utils::head(g, 10L), collapse = ";"),
        character(1)
      )
    ) %>%
    select(pathway, pval, padj, ES, NES, size, leading_edge_top10) %>%
    arrange(is.na(padj), padj, pval, desc(abs(NES)))
}

#' Compute donor-level standardized pathway activity scores on a VST matrix.
score_donor_pathways <- function(vst_mat, donor_meta, pathways_list, min_genes = 5L) {
  if (!is.matrix(vst_mat) || ncol(vst_mat) < 3L) {
    stop("vst_mat must be a numeric matrix with >= 3 donor columns.")
  }
  if (!identical(rownames(donor_meta), colnames(vst_mat))) {
    stop("rownames(donor_meta) must match colnames(vst_mat).")
  }

  # Row-standardize genes across donors (drop 0-variance genes safely)
  row_sds <- apply(vst_mat, 1, stats::sd)
  valid_g <- which(!is.na(row_sds) & row_sds > 1e-8)
  z_mat <- t(scale(t(vst_mat[valid_g, , drop = FALSE])))

  kept_sets <- list()
  for (nm in names(pathways_list)) {
    gs <- intersect(unique(pathways_list[[nm]]), rownames(z_mat))
    if (length(gs) >= min_genes) {
      kept_sets[[nm]] <- colMeans(z_mat[gs, , drop = FALSE])
    }
  }
  if (length(kept_sets) == 0L) {
    stop(sprintf("No pathways had >= %d expressed variable genes in vst_mat.", min_genes))
  }

  score_mat <- do.call(rbind, kept_sets)
  colnames(score_mat) <- colnames(vst_mat)

  stats_tbl <- lapply(rownames(score_mat), function(pw) {
    sc <- as.numeric(score_mat[pw, ])
    g_over  <- sc[as.character(donor_meta$hbsab_over100) == "Over100"]
    g_under <- sc[as.character(donor_meta$hbsab_over100) == "Under100"]
    w_p <- if (length(g_over) >= 2L && length(g_under) >= 2L) {
      suppressWarnings(stats::wilcox.test(g_over, g_under, exact = FALSE)$p.value)
    } else {
      NA_real_
    }
    sp_t <- if ("log10_elisa_final" %in% colnames(donor_meta) && sum(!is.na(donor_meta$log10_elisa_final)) >= 4L) {
      suppressWarnings(stats::cor.test(sc, donor_meta$log10_elisa_final, method = "spearman", exact = FALSE))
    } else {
      NULL
    }
    tibble(
      pathway           = pw,
      mean_z_over100    = if (length(g_over) > 0L) round(mean(g_over), 3) else NA_real_,
      mean_z_under100   = if (length(g_under) > 0L) round(mean(g_under), 3) else NA_real_,
      diff_over_vs_under = if (length(g_over) > 0L && length(g_under) > 0L) round(mean(g_over) - mean(g_under), 3) else NA_real_,
      wilcox_p          = w_p,
      spearman_rho_titer = if (!is.null(sp_t)) round(unname(sp_t$estimate), 3) else NA_real_,
      spearman_p_titer  = if (!is.null(sp_t)) sp_t$p.value else NA_real_
    )
  }) %>%
    bind_rows() %>%
    mutate(
      wilcox_padj         = stats::p.adjust(wilcox_p, method = "BH"),
      spearman_padj_titer = stats::p.adjust(spearman_p_titer, method = "BH")
    ) %>%
    arrange(wilcox_p)

  list(
    score_matrix = score_mat,
    stats_table  = stats_tbl
  )
}

#' Extract all valid TCRbeta CDR3 amino-acid sequences in long (cell_id, trb_aa) format,
#' expanding dual-beta ("CASSA;CASSB") cells cleanly.
extract_trb_clonotypes_long <- function(ctaa_vec, cell_ids) {
  if (length(ctaa_vec) != length(cell_ids)) {
    stop("ctaa_vec and cell_ids must have identical length.")
  }
  if (length(cell_ids) == 0L) {
    return(tibble(cell_id = character(0), trb_aa = character(0)))
  }

  ct_chr <- trimws(as.character(ctaa_vec))
  id_chr <- as.character(cell_ids)
  has_us <- !is.na(ct_chr) & nzchar(ct_chr) & ct_chr != "NA" & grepl("_", ct_chr)
  if (!any(has_us)) {
    return(tibble(cell_id = character(0), trb_aa = character(0)))
  }

  trb_part <- trimws(sub("^[^_]*_", "", ct_chr[has_us]))
  keep <- !is.na(trb_part) & nzchar(trb_part) & trb_part != "NA"
  if (!any(keep)) {
    return(tibble(cell_id = character(0), trb_aa = character(0)))
  }

  tibble(cell_id = id_chr[has_us][keep], trb_aa = trb_part[keep]) %>%
    tidyr::separate_rows(trb_aa, sep = ";") %>%
    mutate(trb_aa = toupper(trimws(trb_aa))) %>%
    filter(!is.na(trb_aa), nzchar(trb_aa), trb_aa != "NA", grepl("^[ACDEFGHIKLMNPQRSTVWY]{5,35}$", trb_aa)) %>%
    distinct(cell_id, trb_aa)
}

#' Parse curated/calculated TCRbeta CDR3aa sequences from IEDB Hepatitis B export CSV,
#' dropping the secondary header row ("CDR3 Curated") and non-AA strings.
parse_iedb_hepb_trb <- function(iedb_df) {
  if (!is.data.frame(iedb_df) || nrow(iedb_df) == 0L) {
    stop("iedb_df must be a non-empty data.frame.")
  }
  cand_cols <- intersect(c("Chain.2.11", "Chain.2.12", "Chain 2...53", "Chain 2...54", "TRB", "CDR3b"), colnames(iedb_df))
  if (length(cand_cols) == 0L) {
    stop("No recognized TCRbeta CDR3 column found in iedb_df.")
  }
  vals <- unlist(lapply(cand_cols, function(col) as.character(iedb_df[[col]])), use.names = FALSE)
  vals <- toupper(trimws(vals))
  vals <- vals[!is.na(vals) & nzchar(vals) & !(vals %in% c("CDR3 CURATED", "CDR3 CALCULATED", "NA", "NONE"))]
  vals <- vals[grepl("^[ACDEFGHIKLMNPQRSTVWY]{6,35}$", vals)]
  sort(unique(vals))
}

#' Extract raw post-CellRanger LN TCRbeta CDR3aa sequences filtered strictly to
#' Souporcell genetic singlets across HBV1_LN, HBV2_LN, and HBV3_LN (100% independent
#' of any pre-built intermediate .rds/.qs2 objects).
extract_raw_ln_singlet_trb <- function(
    raw_mat_dir,
    raw_snp_dir,
    ln_specs = tibble(
      ln_lane   = c("HBV1_LN", "HBV2_LN", "HBV3_LN"),
      vdj_file  = c(
        "HBV1_LN_vdj_t_filtered_contig_annotations.csv",
        "HBV2_LN_vdj_t_filtered_contig_annotations.csv",
        "HBV3_LN_vdj_t_filtered_contig_annotations.csv"
      ),
      soup_file = c(
        "HBV1_LN_re_clusters.tsv",
        "HBV2_LN_clusters.tsv",
        "HBV3_LN_clusters.tsv"
      )
    )
) {
  out <- lapply(seq_len(nrow(ln_specs)), function(i) {
    ln   <- ln_specs$ln_lane[i]
    vdj  <- utils::read.csv(file.path(raw_mat_dir, ln_specs$vdj_file[i]), stringsAsFactors = FALSE)
    soup <- utils::read.delim(file.path(raw_snp_dir, ln_specs$soup_file[i]), stringsAsFactors = FALSE)

    singlet_bcs <- unique(as.character(soup$barcode[soup$status == "singlet"]))
    is_prod <- tolower(as.character(vdj$productive)) %in% c("true", "t", "1")
    is_trb  <- toupper(as.character(vdj$chain)) == "TRB"

    vdj_sub <- vdj[is_prod & is_trb & (as.character(vdj$barcode) %in% singlet_bcs), , drop = FALSE]
    trbs <- toupper(trimws(as.character(vdj_sub$cdr3)))
    keep <- !is.na(trbs) & nzchar(trbs) & grepl("^[ACDEFGHIKLMNPQRSTVWY]{5,35}$", trbs)

    tibble(
      ln_lane      = ln,
      cell_barcode = paste0(ln, "_", as.character(vdj_sub$barcode[keep])),
      trb_aa       = trbs[keep]
    ) %>%
      distinct(ln_lane, cell_barcode, trb_aa)
  })
  bind_rows(out)
}

#' Comprehensive PBMC <-> Draining LN & IEDB TCRbeta clonal bridge + subset enrichment.
compute_pbmc_ln_tcrb_bridge <- function(
    pbmc_meta_df,
    normalize_id_fn,
    ln_cd4_meta_df  = NULL,
    ln_tfh_meta_df  = NULL,
    raw_ln_trb_df   = NULL,
    iedb_trb_vec    = NULL,
    ref_overlap_df  = NULL,
    pbmc_subset_col = "cd4_compartment"
) {
  req_pbmc <- c("cell_barcode", "participant_id", "CTaa", "Study.arm", "hbsab_over100", pbmc_subset_col)
  if (!is.data.frame(pbmc_meta_df) || !all(req_pbmc %in% colnames(pbmc_meta_df))) {
    stop(sprintf("pbmc_meta_df missing required columns: %s", paste(setdiff(req_pbmc, colnames(pbmc_meta_df)), collapse = ", ")))
  }

  pbmc_trb <- extract_trb_clonotypes_long(pbmc_meta_df$CTaa, pbmc_meta_df$cell_barcode) %>%
    left_join(
      pbmc_meta_df %>%
        transmute(
          cell_id       = as.character(cell_barcode),
          pbmc_pid      = normalize_id_fn(participant_id),
          Study.arm     = as.character(Study.arm),
          hbsab_over100 = as.character(hbsab_over100),
          pbmc_subset   = as.character(.data[[pbmc_subset_col]])
        ),
      by = "cell_id"
    )

  # 1. Raw LN VDJ + Souporcell singlets
  raw_ln_set <- if (!is.null(raw_ln_trb_df) && nrow(raw_ln_trb_df) > 0L) {
    unique(raw_ln_trb_df$trb_aa)
  } else {
    character(0)
  }

  # 2. Annotated LN CD4 object
  ln_cd4_trb <- if (!is.null(ln_cd4_meta_df) && nrow(ln_cd4_meta_df) > 0L) {
    ln_ids <- if ("cell_barcode" %in% colnames(ln_cd4_meta_df)) ln_cd4_meta_df$cell_barcode else rownames(ln_cd4_meta_df)
    extract_trb_clonotypes_long(ln_cd4_meta_df$CTaa, ln_ids) %>%
      left_join(
        tibble(
          cell_id   = as.character(ln_ids),
          ln_pid    = normalize_id_fn(ln_cd4_meta_df$subject),
          ln_subset = as.character(ln_cd4_meta_df$CD4.subset.annotation)
        ),
        by = "cell_id"
      )
  } else {
    tibble(cell_id = character(0), trb_aa = character(0), ln_pid = character(0), ln_subset = character(0))
  }

  # 3. Annotated LN Tfh subclusters
  ln_tfh_trb <- if (!is.null(ln_tfh_meta_df) && nrow(ln_tfh_meta_df) > 0L) {
    tfh_ids <- if ("cell_barcode" %in% colnames(ln_tfh_meta_df)) ln_tfh_meta_df$cell_barcode else rownames(ln_tfh_meta_df)
    tfh_col <- if ("tfh.subset.annotation" %in% colnames(ln_tfh_meta_df)) "tfh.subset.annotation" else "CD4.subset.annotation"
    extract_trb_clonotypes_long(ln_tfh_meta_df$CTaa, tfh_ids) %>%
      left_join(
        tibble(
          cell_id        = as.character(tfh_ids),
          ln_pid         = normalize_id_fn(ln_tfh_meta_df$subject),
          ln_tfh_subclust = as.character(ln_tfh_meta_df[[tfh_col]])
        ),
        by = "cell_id"
      )
  } else {
    tibble(cell_id = character(0), trb_aa = character(0), ln_pid = character(0), ln_tfh_subclust = character(0))
  }

  ln_cd4_set <- unique(ln_cd4_trb$trb_aa)
  ln_tfh_set <- unique(c(
    ln_cd4_trb$trb_aa[ln_cd4_trb$ln_subset == "Tfh"],
    ln_tfh_trb$trb_aa
  ))
  ln_gng4_set <- unique(ln_tfh_trb$trb_aa[grepl("^GNG4", ln_tfh_trb$ln_tfh_subclust)])
  iedb_set    <- if (!is.null(iedb_trb_vec)) unique(iedb_trb_vec) else character(0)

  # Autologous (same donor) PBMC <-> LN CD4 shared pairs
  autologous_pairs <- if (nrow(ln_cd4_trb) > 0L) {
    inner_join(
      pbmc_trb %>% distinct(pbmc_pid, trb_aa),
      ln_cd4_trb %>% distinct(ln_pid, trb_aa),
      by = c("pbmc_pid" = "ln_pid", "trb_aa" = "trb_aa")
    ) %>%
      rename(participant_id = pbmc_pid)
  } else {
    tibble(participant_id = character(0), trb_aa = character(0))
  }

  # Cell-level flags mapped back to every row of pbmc_meta_df
  cell_bridge_summary <- pbmc_trb %>%
    left_join(
      autologous_pairs %>% mutate(is_autologous_pair = TRUE),
      by = c("pbmc_pid" = "participant_id", "trb_aa" = "trb_aa")
    ) %>%
    group_by(cell_id) %>%
    summarise(
      has_resolved_trb       = TRUE,
      shared_ln_raw_vdj      = any(trb_aa %in% raw_ln_set),
      shared_ln_cd4          = any(trb_aa %in% ln_cd4_set),
      shared_ln_tfh          = any(trb_aa %in% ln_tfh_set),
      shared_ln_gng4_tfh     = any(trb_aa %in% ln_gng4_set),
      shared_ln_autologous   = any(coalesce(is_autologous_pair, FALSE)),
      matches_iedb_hepb      = any(trb_aa %in% iedb_set),
      .groups                = "drop"
    )

  cell_flags <- tibble(cell_barcode = as.character(pbmc_meta_df$cell_barcode)) %>%
    left_join(cell_bridge_summary, by = c("cell_barcode" = "cell_id")) %>%
    mutate(
      across(
        c(has_resolved_trb, shared_ln_raw_vdj, shared_ln_cd4, shared_ln_tfh,
          shared_ln_gng4_tfh, shared_ln_autologous, matches_iedb_hepb),
        ~ coalesce(.x, FALSE)
      )
    )

  # Detailed shared clonotype table (PBMC <-> LN CD4)
  shared_clones_tbl <- if (nrow(ln_cd4_trb) > 0L) {
    pbmc_sum <- pbmc_trb %>%
      filter(trb_aa %in% ln_cd4_set) %>%
      group_by(trb_aa) %>%
      summarise(
        n_pbmc_cells   = n_distinct(cell_id),
        n_pbmc_donors  = n_distinct(pbmc_pid),
        pbmc_donors    = paste(sort(unique(pbmc_pid)), collapse = ";"),
        pbmc_subsets   = paste(sort(unique(pbmc_subset)), collapse = ";"),
        n_aim_th_cells = n_distinct(cell_id[pbmc_subset %in% c("AIM_Polyfunctional_Th", "AIM_OX40_Activated_Th")]),
        .groups        = "drop"
      )
    ln_sum <- ln_cd4_trb %>%
      filter(trb_aa %in% unique(pbmc_trb$trb_aa)) %>%
      group_by(trb_aa) %>%
      summarise(
        n_ln_cd4_cells = n_distinct(cell_id),
        n_ln_donors    = n_distinct(ln_pid),
        ln_donors      = paste(sort(unique(ln_pid)), collapse = ";"),
        ln_cd4_subsets = paste(sort(unique(ln_subset)), collapse = ";"),
        n_ln_tfh_cells = n_distinct(cell_id[ln_subset == "Tfh"]),
        .groups        = "drop"
      )
    tfh_sub_sum <- if (nrow(ln_tfh_trb) > 0L) {
      ln_tfh_trb %>%
        group_by(trb_aa) %>%
        summarise(
          ln_tfh_subclusters = paste(sort(unique(ln_tfh_subclust)), collapse = ";"),
          .groups            = "drop"
        )
    } else {
      tibble(trb_aa = character(0), ln_tfh_subclusters = character(0))
    }

    inner_join(pbmc_sum, ln_sum, by = "trb_aa") %>%
      left_join(tfh_sub_sum, by = "trb_aa") %>%
      mutate(
        sharing_class     = ifelse(trb_aa %in% autologous_pairs$trb_aa, "Autologous (Same-Donor)", "Public (Cross-Donor)"),
        in_raw_ln_vdj     = trb_aa %in% raw_ln_set,
        matches_iedb_hepb = trb_aa %in% iedb_set
      ) %>%
      arrange(desc(sharing_class == "Autologous (Same-Donor)"), desc(n_aim_th_cells), desc(n_ln_tfh_cells), desc(n_pbmc_cells))
  } else {
    tibble()
  }

  # Cross-tabulation matrix: PBMC CD4 compartment x LN CD4 subset (among shared TRBs)
  compartment_ln_cross <- if (nrow(ln_cd4_trb) > 0L) {
    inner_join(
      pbmc_trb %>% distinct(trb_aa, pbmc_subset),
      ln_cd4_trb %>% distinct(trb_aa, ln_subset),
      by = "trb_aa",
      relationship = "many-to-many"
    ) %>%
      count(pbmc_subset, ln_subset, name = "n_shared_clonotypes")
  } else {
    tibble(pbmc_subset = character(0), ln_subset = character(0), n_shared_clonotypes = integer(0))
  }

  # Fisher's exact enrichment of LN-CD4-shared & LN-Tfh-shared TCRB cells per PBMC subset
  # (restricted to PBMC cells with a resolved TRB chain for an unbiased denominator)
  trb_cells_df <- pbmc_meta_df %>%
    select(cell_barcode, all_of(pbmc_subset_col)) %>%
    rename(pbmc_subset = all_of(pbmc_subset_col)) %>%
    mutate(cell_barcode = as.character(cell_barcode), pbmc_subset = as.character(pbmc_subset)) %>%
    inner_join(cell_flags %>% filter(has_resolved_trb), by = "cell_barcode")

  subsets_obs <- sort(unique(trb_cells_df$pbmc_subset))
  enrichment_tbl <- if (nrow(trb_cells_df) > 0L && length(subsets_obs) >= 2L) {
    lapply(subsets_obs, function(sb) {
      in_sb  <- trb_cells_df$pbmc_subset == sb
      sh_cd4 <- trb_cells_df$shared_ln_cd4
      sh_tfh <- trb_cells_df$shared_ln_tfh

      ft_cd4 <- stats::fisher.test(matrix(c(
        sum(in_sb & sh_cd4),  sum(!in_sb & sh_cd4),
        sum(in_sb & !sh_cd4), sum(!in_sb & !sh_cd4)
      ), nrow = 2))
      ft_tfh <- stats::fisher.test(matrix(c(
        sum(in_sb & sh_tfh),  sum(!in_sb & sh_tfh),
        sum(in_sb & !sh_tfh), sum(!in_sb & !sh_tfh)
      ), nrow = 2))

      tibble(
        pbmc_subset         = sb,
        n_trb_cells         = sum(in_sb),
        n_shared_ln_cd4     = sum(in_sb & sh_cd4),
        pct_shared_ln_cd4   = round(100 * mean(sh_cd4[in_sb]), 2),
        or_ln_cd4           = round(unname(ft_cd4$estimate), 2),
        p_ln_cd4            = ft_cd4$p.value,
        n_shared_ln_tfh     = sum(in_sb & sh_tfh),
        pct_shared_ln_tfh   = round(100 * mean(sh_tfh[in_sb]), 2),
        or_ln_tfh           = round(unname(ft_tfh$estimate), 2),
        p_ln_tfh            = ft_tfh$p.value
      )
    }) %>%
      bind_rows() %>%
      mutate(
        padj_ln_cd4 = stats::p.adjust(p_ln_cd4, method = "BH"),
        padj_ln_tfh = stats::p.adjust(p_ln_tfh, method = "BH")
      ) %>%
      arrange(p_ln_cd4)
  } else {
    tibble()
  }

  # Audit against prior 20260324_tcrb_lymphnodeAIM_overlap_counts.csv manifest if supplied
  ref_audit <- if (!is.null(ref_overlap_df) && "TCRB_aa" %in% colnames(ref_overlap_df)) {
    ref_seqs <- toupper(trimws(as.character(ref_overlap_df$TCRB_aa)))
    tibble(
      n_reference_tcrb       = length(ref_seqs),
      n_in_pbmc_trb          = sum(ref_seqs %in% unique(pbmc_trb$trb_aa)),
      n_in_raw_ln_singlet_vdj = sum(ref_seqs %in% raw_ln_set),
      n_in_ln_cd4_obj        = sum(ref_seqs %in% ln_cd4_set),
      n_shared_pbmc_and_ln_raw = sum(ref_seqs %in% intersect(unique(pbmc_trb$trb_aa), raw_ln_set)),
      n_shared_pbmc_and_ln_cd4 = sum(ref_seqs %in% intersect(unique(pbmc_trb$trb_aa), ln_cd4_set))
    )
  } else {
    tibble()
  }

  list(
    cell_flags           = cell_flags,
    shared_clones_tbl    = shared_clones_tbl,
    autologous_pairs     = autologous_pairs,
    compartment_ln_cross = compartment_ln_cross,
    enrichment_tbl       = enrichment_tbl,
    ref_audit            = ref_audit
  )
}

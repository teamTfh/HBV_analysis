# ==============================================================================
# 05a_helpers.R
# Pure, unit-testable helper functions for Phase 1 PBMC/AIM scRNA-seq + TCR
# ingestion, exact sequence-based HTO demultiplexing, Souporcell SNP-cluster
# concordance checking, ADT harmonization, and clinical metadata joining.
#
# Reference conventions: ES_HepB/20260528_hbv_pipeline.R
# Manifest source of truth: data/scrna_raw/manifests/HTO_taglist.csv
#   (NEVER use hbv_sample_set.csv label column — it repeats C0258 for Hashtag 9)
#   (NEVER use substring grep("Hashtag-1") — it collides with Hashtag-10/11/12)
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(stringr)
  library(Matrix)
})

# Exact mapping from lane name (orig.ident) to column in HTO_taglist.csv
.LANE_TO_MANIFEST_COL <- c(
  FACS        = "FACS_MACS",
  MACS        = "FACS_MACS",
  HBV1_GEMX_T = "HBV1",
  HBV1_HT_T   = "HBV1",
  HBV2_T      = "HBV2",
  HBV1_LN     = "HBV1",
  HBV2_LN     = "HBV2",
  HBV3_LN     = "HBV3"
)

# Exact ADT antibody alias harmonization across sequencing batches
.ADT_ALIAS_MAP <- c(
  CD183 = "CXCR3",
  CD279 = "PD1",
  CD197 = "CCR7"
)

# Canonical 3-level study arm factor order
.STUDY_ARM_LEVELS <- c("HBVnaive-Alum", "HBVimmune-Alum", "HBVnaive-CpG")

#' Normalize scRNA-seq / manifest / clinical participant IDs to canonical "hbvx-NNNN".
#'
#' Handles:
#'   - "10v3w1", "33v1w1" (TNF pilot HTO tokens)
#'   - "NLV-HBX-0028" (missing V in HBV1/HBV2 columns of HTO_taglist.csv)
#'   - "NLV-HBVX-0058LNa", "NLV-HBX-0033LNb" (with LN replicate suffix)
#'   - "LN33a", "LN58c" (raw feature IDs for LN hashtags)
#'   - "28", "0058", 58 (bare numeric IDs)
#'   - "hbvx-0008", "hbvx_0043"
#' Returns NA_character_ for empty, NA, non-matching, 0, or negative values.
normalize_scrna_participant_id <- function(x) {
  if (length(x) == 0L) return(character(0))
  vapply(as.character(x), function(val) {
    if (is.na(val)) return(NA_character_)
    s <- tolower(trimws(val))
    if (s == "" || s %in% c("na", "nan", "blank", "negative", "doublet", "unassigned")) {
      return(NA_character_)
    }

    # 1. NLV-HBX-NNNN / NLV-HBVX-NNNN / HBVX-NNNN (optional LN[abc]? suffix)
    m_hbv <- regmatches(s, regexec("^(?:nlv[-_])?hbv?x[-_]?0*([1-9][0-9]{0,3})(?:ln[abc]?)?$", s))[[1]]
    if (length(m_hbv) == 2L && nzchar(m_hbv[2])) {
      return(sprintf("hbvx-%04d", as.integer(m_hbv[2])))
    }

    # 2. TNF pilot token: 10v3w1, 33v1w1
    m_tnf <- regmatches(s, regexec("^0*([1-9][0-9]{0,3})v[0-9]+w[0-9]+$", s))[[1]]
    if (length(m_tnf) == 2L && nzchar(m_tnf[2])) {
      return(sprintf("hbvx-%04d", as.integer(m_tnf[2])))
    }

    # 3. Raw LN feature ID: LN33a, LN58c, LN0033b
    m_ln <- regmatches(s, regexec("^ln0*([1-9][0-9]{0,3})[abc]?$", s))[[1]]
    if (length(m_ln) == 2L && nzchar(m_ln[2])) {
      return(sprintf("hbvx-%04d", as.integer(m_ln[2])))
    }

    # 4. Bare positive integer ID: "28", "0058"
    m_num <- regmatches(s, regexec("^0*([1-9][0-9]{0,3})$", s))[[1]]
    if (length(m_num) == 2L && nzchar(m_num[2])) {
      return(sprintf("hbvx-%04d", as.integer(m_num[2])))
    }

    NA_character_
  }, character(1), USE.NAMES = FALSE)
}

#' Parse a non-empty manifest sample token from HTO_taglist.csv into its expected
#' CellRanger Antibody Capture feature ID, canonical participant_id, tissue, LN
#' replicate, and explicit visit (if encoded in the token).
parse_hto_sample_token <- function(manifest_sample) {
  if (!is.character(manifest_sample) || length(manifest_sample) == 0L) {
    stop("manifest_sample must be a non-empty character vector.")
  }

  rows <- lapply(manifest_sample, function(raw) {
    if (is.na(raw) || !nzchar(trimws(raw))) {
      stop("Empty or NA token passed to parse_hto_sample_token().")
    }
    tok <- trimws(raw)

    # Case 1: TNF pilot format (e.g. 10v3w1, 33v1w1)
    m_tnf <- regmatches(tok, regexec("^([0-9]+)(v[0-9]+w[0-9]+)$", tok, ignore.case = TRUE))[[1]]
    if (length(m_tnf) == 3L) {
      return(tibble(
        manifest_sample     = tok,
        expected_feature_id = tok,
        participant_id      = normalize_scrna_participant_id(tok),
        tissue              = "PBMC",
        ln_replicate        = NA_character_,
        explicit_visit      = tolower(m_tnf[3])
      ))
    }

    # Case 2: LN biopsy replicate format (e.g. NLV-HBX-0033LNa, NLV-HBVX-0058LNc)
    m_ln <- regmatches(
      tok,
      regexec("^(?:NLV[-_])?HBV?X[-_]?0*([1-9][0-9]{0,3})LN([abc])$", tok, ignore.case = TRUE)
    )[[1]]
    if (length(m_ln) == 3L) {
      num <- as.integer(m_ln[2])
      rep_chr <- tolower(m_ln[3])
      return(tibble(
        manifest_sample     = tok,
        expected_feature_id = paste0("LN", num, rep_chr),
        participant_id      = sprintf("hbvx-%04d", num),
        tissue              = "LN",
        ln_replicate        = rep_chr,
        explicit_visit      = "ln_bx"
      ))
    }

    # Case 3: PBMC HBV format (e.g. NLV-HBX-0028, NLV-HBVX-0058)
    m_pbmc <- regmatches(
      tok,
      regexec("^(?:NLV[-_])?HBV?X[-_]?0*([1-9][0-9]{0,3})$", tok, ignore.case = TRUE)
    )[[1]]
    if (length(m_pbmc) == 2L) {
      num <- as.integer(m_pbmc[2])
      return(tibble(
        manifest_sample     = tok,
        expected_feature_id = as.character(num),
        participant_id      = sprintf("hbvx-%04d", num),
        tissue              = "PBMC",
        ln_replicate        = NA_character_,
        explicit_visit      = NA_character_
      ))
    }

    stop(sprintf("Unrecognized HTO manifest sample token: '%s'", tok))
  })

  bind_rows(rows)
}

#' Build a validated exact HTO manifest and HTO/ADT feature split for a single lane.
build_lane_hto_manifest <- function(hto_taglist_df, lane, ab_feature_ids) {
  if (!is.character(lane) || length(lane) != 1L || !(lane %in% names(.LANE_TO_MANIFEST_COL))) {
    stop(sprintf(
      "Unknown lane '%s'. Expected one of: %s",
      as.character(lane),
      paste(names(.LANE_TO_MANIFEST_COL), collapse = ", ")
    ))
  }
  if (!is.data.frame(hto_taglist_df) || !("sequence" %in% colnames(hto_taglist_df))) {
    stop("hto_taglist_df must be a data.frame containing a 'sequence' column.")
  }
  if (!is.character(ab_feature_ids) || length(ab_feature_ids) == 0L || anyNA(ab_feature_ids)) {
    stop("ab_feature_ids must be a non-empty character vector without NAs.")
  }
  if (anyDuplicated(ab_feature_ids) > 0L) {
    stop("ab_feature_ids contains duplicate feature names.")
  }

  seqs <- toupper(trimws(as.character(hto_taglist_df$sequence)))
  if (nrow(hto_taglist_df) != 12L) {
    stop(sprintf("Expected 12 rows in HTO_taglist.csv, found %d.", nrow(hto_taglist_df)))
  }
  if (anyNA(seqs) || any(!grepl("^[ACGT]{15}$", seqs))) {
    stop("All HTO_taglist.csv sequences must be valid 15-bp [ACGT] strings with no NAs.")
  }
  if (anyDuplicated(seqs) > 0L) {
    stop("HTO_taglist.csv contains duplicate oligo sequences.")
  }

  manifest_col <- unname(.LANE_TO_MANIFEST_COL[lane])
  if (!(manifest_col %in% colnames(hto_taglist_df))) {
    stop(sprintf("Column '%s' not found in hto_taglist_df.", manifest_col))
  }

  tag_tbl <- tibble(
    hashtag_num     = seq_len(nrow(hto_taglist_df)),
    hashtag_id      = sprintf("Hashtag-%02d", hashtag_num),
    hto_sequence    = seqs,
    manifest_sample = trimws(as.character(hto_taglist_df[[manifest_col]]))
  ) %>%
    filter(!is.na(manifest_sample), nzchar(manifest_sample))

  if (nrow(tag_tbl) < 2L) {
    stop(sprintf("Lane '%s' must have at least 2 HTO entries in column '%s'.", lane, manifest_col))
  }

  parsed <- parse_hto_sample_token(tag_tbl$manifest_sample)
  manifest <- tag_tbl %>%
    mutate(lane = lane, manifest_col = manifest_col) %>%
    bind_cols(parsed %>% select(-manifest_sample)) %>%
    select(
      lane, manifest_col, hashtag_num, hashtag_id, hto_sequence,
      expected_feature_id, manifest_sample, participant_id, tissue,
      ln_replicate, explicit_visit
    )

  if (anyDuplicated(manifest$expected_feature_id) > 0L) {
    stop(sprintf("Lane '%s' manifest has duplicate expected_feature_id entries.", lane))
  }
  missing_htos <- setdiff(manifest$expected_feature_id, ab_feature_ids)
  if (length(missing_htos) > 0L) {
    stop(sprintf(
      "Lane '%s' is missing expected HTO feature ID(s) from Antibody Capture: %s",
      lane, paste(missing_htos, collapse = ", ")
    ))
  }

  adt_features <- setdiff(ab_feature_ids, manifest$expected_feature_id)
  if (length(adt_features) < 1L) {
    stop(sprintf("Lane '%s' has no non-HTO ADT features remaining after split.", lane))
  }

  # Safety check: ensure no stray numeric or LN-prefixed HTO token leaked into ADT
  stray_hto <- adt_features[grepl("^(?:[0-9]+|LN[0-9]+[abc]?|[0-9]+v[0-9]+w[0-9]+)$", adt_features, ignore.case = TRUE)]
  if (length(stray_hto) > 0L) {
    stop(sprintf(
      "Lane '%s' has unmapped HTO-like feature(s) remaining in ADT: %s",
      lane, paste(stray_hto, collapse = ", ")
    ))
  }

  list(
    manifest     = manifest,
    hto_features = manifest$expected_feature_id,
    adt_features = adt_features
  )
}

#' Harmonize ADT surface protein feature names across batches using exact lookup.
harmonize_adt_names <- function(adt_names) {
  if (!is.character(adt_names) || length(adt_names) == 0L || anyNA(adt_names)) {
    stop("adt_names must be a non-empty character vector without NAs.")
  }
  out <- ifelse(adt_names %in% names(.ADT_ALIAS_MAP), unname(.ADT_ALIAS_MAP[adt_names]), adt_names)
  if (anyDuplicated(out) > 0L) {
    dups <- unique(out[duplicated(out)])
    stop(sprintf("Duplicate ADT feature name(s) produced after harmonization: %s", paste(dups, collapse = ", ")))
  }
  out
}

#' Align raw CellRanger barcodes to Souporcell clusters.tsv by exact barcode match.
align_souporcell_barcodes <- function(raw_barcodes, soup_df, lane, min_overlap = 0.99) {
  if (!is.character(raw_barcodes) || length(raw_barcodes) == 0L || anyNA(raw_barcodes)) {
    stop("raw_barcodes must be a non-empty character vector without NAs.")
  }
  if (anyDuplicated(raw_barcodes) > 0L) {
    stop(sprintf("Lane '%s' raw_barcodes contains duplicates.", lane))
  }
  req_cols <- c("barcode", "status", "assignment")
  if (!is.data.frame(soup_df) || !all(req_cols %in% colnames(soup_df))) {
    stop(sprintf("soup_df must contain columns: %s", paste(req_cols, collapse = ", ")))
  }
  soup_bc <- as.character(soup_df$barcode)
  if (anyNA(soup_bc) || anyDuplicated(soup_bc) > 0L) {
    stop(sprintf("Lane '%s' Souporcell clusters.tsv contains NA or duplicate barcodes.", lane))
  }

  overlap_frac <- mean(raw_barcodes %in% soup_bc)
  if (overlap_frac < min_overlap) {
    stop(sprintf(
      "Lane '%s' barcode overlap with Souporcell is %.2f%% (< %.1f%% threshold).",
      lane, 100 * overlap_frac, 100 * min_overlap
    ))
  }

  idx <- match(raw_barcodes, soup_bc)
  s_status <- as.character(soup_df$status[idx])
  s_assign <- as.character(soup_df$assignment[idx])
  s_assign_int <- suppressWarnings(as.integer(s_assign))

  s_cluster <- ifelse(
    is.na(s_status), "missing",
    ifelse(
      s_status == "singlet" & !is.na(s_assign_int),
      sprintf("S_%02d", s_assign_int),
      s_status
    )
  )

  tibble(
    raw_barcode         = raw_barcodes,
    cell_barcode        = paste0(lane, "_", raw_barcodes),
    soup_status         = ifelse(is.na(s_status), "missing", s_status),
    soup_assignment_raw = s_assign,
    soup_cluster        = s_cluster
  )
}

#' Run exact sequence-standardized HTODemux on active (stained) HTOs in a lane.
#'
#' Unstained batch-reference tags (e.g. LN33a/b/c in HBV1_GEMX_T / HBV1_HT_T,
#' LN58a/b/c in HBV2_T) are retained in `standardized_hto_counts` for full
#' transparency/audit, but excluded from `HTODemux` unless they meet both
#' `min_active_max_umi` and `min_active_argmax_cells`. A +1L pseudocount is
#' added to the active HTOs ONLY if raw HTODemux fails with Seurat's
#' "Cells with zero counts exist as a cluster" error.
demux_lane_hto <- function(
    hto_counts,
    manifest_df,
    positive_quantile       = 0.99,
    min_active_max_umi      = 20L,
    min_active_argmax_cells = 5L,
    seed                    = 42L
) {
  req_cols <- c(
    "lane", "hashtag_id", "hto_sequence", "expected_feature_id",
    "manifest_sample", "participant_id", "tissue", "ln_replicate", "explicit_visit"
  )
  if (!is.data.frame(manifest_df) || !all(req_cols %in% colnames(manifest_df))) {
    stop(sprintf("manifest_df missing required columns: %s", paste(req_cols, collapse = ", ")))
  }
  if (is.null(rownames(hto_counts)) || is.null(colnames(hto_counts))) {
    stop("hto_counts must have both rownames and colnames.")
  }
  if (!setequal(rownames(hto_counts), manifest_df$expected_feature_id)) {
    stop("rownames(hto_counts) must match manifest_df$expected_feature_id exactly.")
  }

  # Reorder strictly to manifest order
  hto_mat <- as(hto_counts[manifest_df$expected_feature_id, , drop = FALSE], "dgCMatrix")
  n_cells <- ncol(hto_mat)
  tot_umi <- as.numeric(Matrix::colSums(hto_mat))

  # Per-HTO stain diagnostics (strictly on cells with total HTO UMI > 0)
  row_totals <- as.numeric(Matrix::rowSums(hto_mat))
  row_max <- apply(hto_mat, 1, max)
  row_med <- apply(hto_mat, 1, stats::median)

  argmax_idx <- rep(NA_integer_, n_cells)
  nonzero_cells <- which(tot_umi > 0)
  if (length(nonzero_cells) > 0L) {
    argmax_idx[nonzero_cells] <- max.col(t(as.matrix(hto_mat[, nonzero_cells, drop = FALSE])), ties.method = "first")
  }
  argmax_counts <- tabulate(argmax_idx[!is.na(argmax_idx)], nbins = nrow(hto_mat))

  active_mask <- (row_max >= min_active_max_umi) & (argmax_counts >= min_active_argmax_cells)
  if (sum(active_mask) < 2L) {
    stop(sprintf(
      "Lane '%s' has fewer than 2 active HTOs (max_umi >= %d & n_argmax >= %d).",
      unique(manifest_df$lane)[1], min_active_max_umi, min_active_argmax_cells
    ))
  }

  # Standardize full HTO matrix rownames to Hashtag-01..Hashtag-12
  std_hto_mat <- hto_mat
  rownames(std_hto_mat) <- manifest_df$hashtag_id

  # Subset to active HTOs for HTODemux
  active_manifest <- manifest_df[active_mask, , drop = FALSE]
  active_mat <- std_hto_mat[active_mask, , drop = FALSE]

  run_htodemux <- function(counts_mat) {
    tmp_obj <- suppressWarnings(SeuratObject::CreateSeuratObject(counts = counts_mat, assay = "HTO"))
    tmp_obj <- Seurat::NormalizeData(
      tmp_obj,
      assay = "HTO",
      normalization.method = "CLR",
      margin = 1,
      verbose = FALSE
    )
    set.seed(seed)
    Seurat::HTODemux(tmp_obj, assay = "HTO", positive.quantile = positive_quantile, verbose = FALSE)
  }

  pseudocount_added <- FALSE
  demux_obj <- tryCatch(
    run_htodemux(active_mat),
    error = function(e) {
      msg <- conditionMessage(e)
      if (grepl("zero counts exist as a cluster", msg, ignore.case = TRUE)) {
        pseudocount_added <<- TRUE
        run_htodemux(active_mat + 1L)
      } else {
        stop(e)
      }
    }
  )

  hto_global <- as.character(demux_obj$HTO_classification.global)
  hto_max_id <- as.character(demux_obj$HTO_maxID)
  hto_class_raw <- as.character(demux_obj$HTO_classification)
  hto_margin <- as.numeric(demux_obj$HTO_margin)

  # Exact lookup map (NEVER substring grep)
  m_idx <- match(hto_max_id, manifest_df$hashtag_id)
  if (anyNA(m_idx)) {
    bad_ids <- unique(hto_max_id[is.na(m_idx)])
    stop(sprintf("HTODemux returned unexpected HTO_maxID(s): %s", paste(bad_ids, collapse = ", ")))
  }

  is_singlet <- hto_global == "Singlet"
  argmax_manifest_sample <- ifelse(!is.na(argmax_idx), manifest_df$manifest_sample[argmax_idx], NA_character_)

  cell_calls <- tibble(
    cell_barcode           = colnames(hto_mat),
    hto_global             = hto_global,
    hto_max_hashtag_id     = hto_max_id,
    hto_classification_raw = hto_class_raw,
    hto_margin             = hto_margin,
    nCount_HTO_raw         = tot_umi,
    argmax_manifest_sample = argmax_manifest_sample,
    manifest_sample        = ifelse(is_singlet, manifest_df$manifest_sample[m_idx], NA_character_),
    hto_raw_feature_id     = ifelse(is_singlet, manifest_df$expected_feature_id[m_idx], NA_character_),
    hto_sequence           = ifelse(is_singlet, manifest_df$hto_sequence[m_idx], NA_character_),
    participant_id         = ifelse(is_singlet, manifest_df$participant_id[m_idx], NA_character_),
    tissue                 = ifelse(is_singlet, manifest_df$tissue[m_idx], NA_character_),
    ln_replicate           = ifelse(is_singlet, manifest_df$ln_replicate[m_idx], NA_character_),
    explicit_visit         = ifelse(is_singlet, manifest_df$explicit_visit[m_idx], NA_character_)
  )

  singlet_counts <- vapply(manifest_df$hashtag_id, function(hid) {
    sum(is_singlet & hto_max_id == hid)
  }, integer(1))

  tag_audit <- manifest_df %>%
    select(
      lane, hashtag_id, hto_sequence, expected_feature_id,
      manifest_sample, participant_id, tissue
    ) %>%
    mutate(
      total_umi         = row_totals,
      max_umi           = row_max,
      median_umi        = row_med,
      n_argmax_cells    = as.integer(argmax_counts),
      included_in_demux = as.logical(active_mask),
      pseudocount_added = pseudocount_added,
      n_called_singlets = as.integer(singlet_counts)
    )

  list(
    standardized_hto_counts = std_hto_mat,
    cell_calls              = cell_calls,
    tag_audit               = tag_audit
  )
}

#' Cross-validate HTO singlet calls against Souporcell genetic SNP clusters.
#'
#' Computes:
#'   - Full contingency table (HTO singlets + HTO_Doublet + HTO_Negative) x soup_cluster
#'   - Per-HTO dominant SNP cluster & purity %
#'   - Shared SNP-cluster audit note (distinguishing same-donor PBMC+LN sharing
#'     vs Souporcell k-cluster under-split like HBV1_GEMX_T S_02)
#'   - Per-cell boolean vector `hto_soup_concordant`
compute_hto_souporcell_concordance <- function(cell_df, lane, min_purity_pct = 90) {
  req_cols <- c(
    "hto_global", "hto_max_hashtag_id", "manifest_sample",
    "participant_id", "tissue", "soup_status", "soup_cluster"
  )
  if (!is.data.frame(cell_df) || !all(req_cols %in% colnames(cell_df))) {
    stop(sprintf("cell_df missing required columns: %s", paste(req_cols, collapse = ", ")))
  }

  hto_display <- ifelse(
    cell_df$hto_global == "Singlet",
    paste0(cell_df$hto_max_hashtag_id, " (", cell_df$manifest_sample, ")"),
    paste0("HTO_", cell_df$hto_global)
  )

  # Full contingency table
  cont_mat <- table(hto_display, cell_df$soup_cluster, useNA = "ifany")
  contingency_tbl <- as.data.frame.matrix(cont_mat) %>%
    rownames_to_column("hto_call") %>%
    as_tibble()

  # Per-HTO purity summary (HTO singlets only)
  sing_df <- cell_df %>% filter(hto_global == "Singlet")
  n_unique_soup_clusters <- length(unique(sing_df$soup_cluster[sing_df$soup_status == "singlet"]))
  n_active_donors <- length(unique(sing_df$participant_id[!is.na(sing_df$participant_id)]))

  purity_tbl <- sing_df %>%
    group_by(hto_max_hashtag_id, manifest_sample, participant_id, tissue) %>%
    summarise(
      n_hto_singlet     = n(),
      n_soup_doublet    = sum(soup_status == "doublet"),
      n_soup_unassigned = sum(soup_status == "unassigned"),
      n_both_singlet    = sum(soup_status == "singlet"),
      dominant_soup_cluster = {
        sc <- soup_cluster[soup_status == "singlet"]
        if (length(sc) == 0L) NA_character_ else names(which.max(table(sc)))
      },
      n_concordant = {
        sc <- soup_cluster[soup_status == "singlet"]
        if (length(sc) == 0L) 0L else as.integer(max(table(sc)))
      },
      .groups = "drop"
    ) %>%
    mutate(
      lane = lane,
      purity_pct = ifelse(n_both_singlet > 0L, round(100 * n_concordant / n_both_singlet, 2), NA_real_)
    ) %>%
    group_by(dominant_soup_cluster) %>%
    mutate(
      n_htos_sharing_cluster   = sum(!is.na(dominant_soup_cluster)),
      n_donors_sharing_cluster = n_distinct(participant_id[!is.na(dominant_soup_cluster)])
    ) %>%
    ungroup() %>%
    mutate(
      shared_cluster_note = case_when(
        is.na(dominant_soup_cluster) ~ "No Souporcell singlets",
        n_htos_sharing_cluster == 1L ~ "Unique 1-to-1 cluster",
        n_donors_sharing_cluster == 1L ~ "Expected: same genetic donor across tissues/replicates",
        n_unique_soup_clusters < n_active_donors ~ "Souporcell k-cluster under-split (merged donors into 1 SNP cluster; verify paired lane)",
        TRUE ~ "WARNING: unexpected shared SNP cluster"
      ),
      concordance_pass = !is.na(purity_pct) & purity_pct >= min_purity_pct
    ) %>%
    arrange(hto_max_hashtag_id) %>%
    select(
      lane, hto_max_hashtag_id, manifest_sample, participant_id, tissue,
      n_hto_singlet, n_soup_doublet, n_soup_unassigned, n_both_singlet,
      dominant_soup_cluster, n_concordant, purity_pct, concordance_pass,
      shared_cluster_note
    )

  # Map each cell to its HTO's dominant SNP cluster
  dom_map <- stats::setNames(purity_tbl$dominant_soup_cluster, purity_tbl$hto_max_hashtag_id)
  expected_cluster <- unname(dom_map[cell_df$hto_max_hashtag_id])
  hto_soup_concordant <- (
    cell_df$hto_global == "Singlet" &
      cell_df$soup_status == "singlet" &
      !is.na(expected_cluster) &
      cell_df$soup_cluster == expected_cluster
  )

  list(
    contingency_tbl     = contingency_tbl,
    purity_tbl          = purity_tbl,
    hto_soup_concordant = hto_soup_concordant
  )
}

#' Combine 10x VDJ TCR contigs using scRepertoire and align to Seurat cell barcodes.
parse_tcr_clonotypes <- function(contig_df, lane, target_cell_barcodes) {
  if (!is.data.frame(contig_df) || nrow(contig_df) == 0L) {
    stop("contig_df must be a non-empty data.frame.")
  }
  if (!is.character(target_cell_barcodes) || length(target_cell_barcodes) == 0L) {
    stop("target_cell_barcodes must be a non-empty character vector.")
  }

  # Some CellRanger outputs (e.g., FACS / MACS) include an extra 'sample' column
  # that causes scRepertoire::combineTCR() to silently return 0 rows.
  if ("sample" %in% colnames(contig_df)) {
    contig_df <- contig_df[, setdiff(colnames(contig_df), "sample"), drop = FALSE]
  }

  combined <- scRepertoire::combineTCR(
    list(contig_df),
    samples     = lane,
    removeNA    = FALSE,
    removeMulti = FALSE,
    filterMulti = FALSE
  )[[1]]

  if (!is.data.frame(combined) || nrow(combined) == 0L) {
    stop(sprintf("scRepertoire::combineTCR() returned 0 rows for lane '%s'.", lane))
  }

  tcr_tbl <- as_tibble(combined) %>%
    distinct(barcode, .keep_all = TRUE)

  # Verify expected "<LANE>_<RAW_BARCODE>" prefix from combineTCR
  expected_prefix <- paste0(lane, "_")
  if (!all(startsWith(tcr_tbl$barcode, expected_prefix))) {
    stop(sprintf(
      "combineTCR barcodes do not all start with expected prefix '%s'.",
      expected_prefix
    ))
  }

  # Split CTaa ("TRA_TRB") cleanly into alpha/beta CDR3 amino acid sequences
  clean_chain <- function(v) {
    v <- trimws(as.character(v))
    ifelse(is.na(v) | v == "" | v == "NA", NA_character_, v)
  }
  split_ctaa <- str_split_fixed(coalesce(as.character(tcr_tbl$CTaa), ""), "_", 2)
  tra_aa <- clean_chain(split_ctaa[, 1])
  trb_aa <- clean_chain(split_ctaa[, 2])
  trb_primary <- ifelse(is.na(trb_aa), NA_character_, sub(";.*$", "", trb_aa))

  tcr_clean <- tibble(
    cell_barcode       = as.character(tcr_tbl$barcode),
    CTgene             = clean_chain(tcr_tbl$CTgene),
    CTnt               = clean_chain(tcr_tbl$CTnt),
    CTaa               = clean_chain(tcr_tbl$CTaa),
    CTstrict           = clean_chain(tcr_tbl$CTstrict),
    TRA_cdr3_aa        = tra_aa,
    TRB_cdr3_aa        = trb_aa,
    TRB_cdr3_aa_primary = trb_primary
  )

  tibble(cell_barcode = target_cell_barcodes) %>%
    left_join(tcr_clean, by = "cell_barcode") %>%
    mutate(has_tcr = !is.na(CTaa))
}

#' Build canonical participant-level and (participant, visit) serology lookup tables
#' preserving all three study arms (HBVnaive-Alum, HBVimmune-Alum, HBVnaive-CpG).
build_participant_clinical_lookup <- function(elisa_df, modality_df) {
  req_elisa <- c("Participant", "Visit", "elisa.HBsAb", "Study.arm")
  if (!is.data.frame(elisa_df) || !all(req_elisa %in% colnames(elisa_df))) {
    stop(sprintf("elisa_df missing required columns: %s", paste(req_elisa, collapse = ", ")))
  }
  req_mod <- c("participant_id", "study_arm", "age", "age_group_50", "sex", "bmi", "elisa_final", "hbsab_response_cat")
  if (!is.data.frame(modality_df) || !all(req_mod %in% colnames(modality_df))) {
    stop(sprintf("modality_df missing required columns: %s", paste(req_mod, collapse = ", ")))
  }

  # Participant-level table (1 row per participant_id)
  participants <- modality_df %>%
    mutate(
      participant_id = normalize_scrna_participant_id(participant_id),
      Study.arm = factor(as.character(study_arm), levels = .STUDY_ARM_LEVELS),
      hbsab_over100 = factor(
        case_when(
          is.na(elisa_final)  ~ NA_character_,
          elisa_final >= 100  ~ "Over100",
          TRUE                ~ "Under100"
        ),
        levels = c("Over100", "Under100")
      )
    ) %>%
    rename(
      StatusAtEnrollment = status_enrollment,
      Age                = age,
      AgeSplit50         = age_group_50,
      Sex                = sex,
      BMI                = bmi
    ) %>%
    select(any_of(c(
      "participant_id", "Study.arm", "StatusAtEnrollment", "Age", "AgeSplit50",
      "Sex", "BMI", "elisa_v1w0", "elisa_final_visit", "elisa_final",
      "hbsab_response_cat", "hbsab_over100",
      "hla_typed", "drb1_0101", "drb1_0102", "drb1_0701", "hla_drb1_alleles"
    ))) %>%
    distinct(participant_id, .keep_all = TRUE)

  # Visit-level ELISA lookup
  visit_elisa <- elisa_df %>%
    mutate(
      participant_id = normalize_scrna_participant_id(Participant),
      visit_clean    = tolower(trimws(as.character(Visit)))
    ) %>%
    filter(!is.na(participant_id), !is.na(visit_clean), !is.na(elisa.HBsAb)) %>%
    group_by(participant_id, visit_clean) %>%
    summarise(elisa_at_sample_visit = dplyr::first(elisa.HBsAb), .groups = "drop")

  list(
    participants = participants,
    visit_elisa  = visit_elisa
  )
}

#' Resolve canonical sample_visit for each cell given tissue, explicit_visit, and Study.arm.
resolve_sample_visit <- function(tissue, explicit_visit, study_arm) {
  arm_chr <- as.character(study_arm)
  case_when(
    tissue == "LN" ~ "ln_bx",
    !is.na(explicit_visit) & nzchar(explicit_visit) ~ tolower(explicit_visit),
    arm_chr == "HBVimmune-Alum" ~ "v1w1",
    arm_chr == "HBVnaive-Alum"  ~ "v3w1",
    arm_chr == "HBVnaive-CpG"   ~ "v2w1",
    TRUE ~ NA_character_
  )
}

# ==============================================================================
# 00_cohort_inventory_audit.R
# Master Participant x Modality Coverage Audit for the NYU HBV Vaccine Study
#
# Purpose:
#   Reconciles participant IDs across all study arms (HBVnaive-Alum,
#   HBVnaive-CpG, HBVimmune-Alum) and modalities present locally in
#   E:\HBV vaccine, plus documents known scRNAseq lane membership from
#   ES_HepB/20260528_hbv_pipeline.R (pending BigPurple download).
#
# Outputs (written to outs/):
#   - master_participant_modality_matrix.csv
#   - cohort_modality_summary_by_arm.csv
#   - cohort_audit_flags.csv
#
# Usage:
#   Rscript "00_cohort_inventory_audit.R"
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(readxl)
  library(stringr)
})

# ------------------------------------------------------------------------------
# Pure helper functions (safe to source for unit testing)
# ------------------------------------------------------------------------------

#' Normalize participant identifiers to canonical lowercase "hbvx-NNNN".
#' Accepts formats such as "hbvx-0007", "hbvx_0007", "NLV-HBVX-0043",
#' "HBVX-43", "43", "0043", or "43LNa". Returns NA_character_ for invalid/empty.
normalize_participant_id <- function(x) {
  if (length(x) == 0) return(character(0))
  vapply(as.character(x), function(val) {
    if (is.na(val)) return(NA_character_)
    s <- str_trim(tolower(val))
    if (s == "" || s == "na" || s == "nan") return(NA_character_)

    # Match NLV-HBVX-NNNN or HBVX[-_]NNNN (with optional LN/visit suffix)
    m_pref <- str_match(s, "(?:nlv[-_])?hbvx[-_]?(\\d{1,4})")
    if (!is.na(m_pref[1, 2])) {
      num <- suppressWarnings(as.integer(m_pref[1, 2]))
      if (!is.na(num) && num > 0) return(sprintf("hbvx-%04d", num))
      return(NA_character_)
    }

    # Match bare numeric IDs (1-4 digits)
    m_num <- str_match(s, "^(\\d{1,4})$")
    if (!is.na(m_num[1, 2])) {
      num <- suppressWarnings(as.integer(m_num[1, 2]))
      if (!is.na(num) && num > 0) return(sprintf("hbvx-%04d", num))
      return(NA_character_)
    }

    NA_character_
  }, character(1), USE.NAMES = FALSE)
}

#' Parse filenames from FLOW/AIM new/exported_clean_AIM/CD4_T_only
#' Example: "A2 27_v1w0_TubeRack_001_Time, FSC-A subset_CD4+.fcs"
parse_aim_new_filename <- function(fname) {
  base <- basename(as.character(fname))
  m <- str_match(base, "^([A-H]\\d+)\\s+(\\d+)_([vV]\\d+[wW]\\d+)_TubeRack_(\\d+)")
  tibble(
    file = base,
    well = m[, 2],
    participant_id = normalize_participant_id(m[, 3]),
    visit = tolower(m[, 4]),
    rack = m[, 5],
    parsed_ok = !is.na(m[, 3]) & !is.na(m[, 4])
  )
}

#' Parse filenames from FLOW/AIM wk1 20250425-0513/CD4_T_only
#' Examples:
#'   "export_07-V2W1.fcs"
#'   "export_07-V2W1_unstim.fcs"
#'   "export_63-v2w1-unstim.fcs"
#'   "export_23.fcs"          (visit omitted in exported name -> "unspecified")
#'   "export_23_unstim.fcs"   (visit omitted in exported name -> "unspecified")
parse_aim_wk1_filename <- function(fname) {
  base <- basename(as.character(fname))
  is_unstim <- str_detect(tolower(base), "[-_]unstim\\.fcs$")
  m_full <- str_match(base, "^export_(\\d+)[-_]([vV]\\d+[wW]\\d+)(?:[-_]unstim)?\\.fcs$")
  m_novisit <- str_match(base, "^export_(\\d+)(?:[-_]unstim)?\\.fcs$")

  raw_id <- ifelse(!is.na(m_full[, 2]), m_full[, 2], m_novisit[, 2])
  visit <- ifelse(
    !is.na(m_full[, 3]),
    tolower(m_full[, 3]),
    ifelse(!is.na(m_novisit[, 2]), "unspecified", NA_character_)
  )

  tibble(
    file = base,
    participant_id = normalize_participant_id(raw_id),
    visit = visit,
    condition = ifelse(is_unstim, "unstim", "stim"),
    parsed_ok = !is.na(raw_id) & !is.na(visit)
  )
}

#' Parse participant_timepoint strings from 20260311_bcells_pheno_pbs_omiq.xlsx
#' Example: "0039_v1w1"
parse_bcell_participant_timepoint <- function(x) {
  s <- str_trim(as.character(x))
  m <- str_match(s, "^(\\d+)_([vV]\\d+[wW]\\d+)$")
  tibble(
    raw = s,
    participant_id = normalize_participant_id(m[, 2]),
    visit = tolower(m[, 3]),
    parsed_ok = !is.na(m[, 2]) & !is.na(m[, 3])
  )
}

#' Join HLA typing map (no-header TSV) with DRB1_summary.tsv
#' Checks DRB1*01:01 and DRB1*07:01 carrier status (2-field match).
parse_hla_tables <- function(hla_map_df, drb1_df) {
  if (ncol(hla_map_df) < 7) {
    stop("HLA typing map must have at least 7 columns.")
  }
  required_drb <- c("Sample", "DRB1_1", "DRB1_2")
  if (!all(required_drb %in% colnames(drb1_df))) {
    stop("DRB1 summary must contain columns: ", paste(required_drb, collapse = ", "))
  }

  # Column 4 = numeric participant ID; Column 5 = lib_XXB
  map_clean <- tibble(
    raw_pid = hla_map_df[[4]],
    lib_raw = as.character(hla_map_df[[5]])
  ) %>%
    mutate(
      participant_id = normalize_participant_id(raw_pid),
      lib_num = str_match(tolower(lib_raw), "lib[_-]?(\\d+)")[, 2]
    ) %>%
    filter(!is.na(participant_id), !is.na(lib_num)) %>%
    distinct(lib_num, .keep_all = TRUE)

  drb_clean <- drb1_df %>%
    mutate(
      lib_num = str_match(tolower(as.character(Sample)), "lib[_-]?(\\d+)")[, 2]
    ) %>%
    filter(!is.na(lib_num)) %>%
    distinct(lib_num, .keep_all = TRUE)

  joined <- map_clean %>%
    left_join(drb_clean %>% select(lib_num, DRB1_1, DRB1_2), by = "lib_num") %>%
    mutate(
      allele_str = paste(coalesce(DRB1_1, ""), coalesce(DRB1_2, ""), sep = ";"),
      hla_typed = !is.na(DRB1_1) & !str_detect(tolower(DRB1_1), "not typed"),
      drb1_0101 = hla_typed & str_detect(allele_str, "DRB1\\*01:01"),
      drb1_0102 = hla_typed & str_detect(allele_str, "DRB1\\*01:02"),
      drb1_0701 = hla_typed & str_detect(allele_str, "DRB1\\*07:01"),
      hla_drb1_alleles = ifelse(hla_typed, paste(DRB1_1, DRB1_2, sep = " / "), NA_character_)
    ) %>%
    select(participant_id, hla_typed, drb1_0101, drb1_0102, drb1_0701, hla_drb1_alleles) %>%
    distinct(participant_id, .keep_all = TRUE)

  joined
}

#' Return documented scRNAseq lane membership extracted from
#' ES_HepB/20260528_hbv_pipeline.R (pending BigPurple download).
get_documented_scrna_lanes <- function() {
  tibble(
    participant_id = normalize_participant_id(c(
      # TNF/AIM Pilot resequenced (FACS & MACS lanes)
      10, 20, 33, 37, 38, 42, 43, 45, 49, 51, 55, 56,
      # HBV1_GEMX_T & HBV1_HT_T (PBMC T + LN33 multiplexed)
      28, 44, 50, 51, 57,
      # HBV2_T (PBMC T + LN58 multiplexed)
      20, 33, 45, 49, 51, 56, 58,
      # LN Biopsy lanes (HBV1_LN, HBV2_LN, HBV3_LN) + HBV3_ON / HBV3_DT
      22, 29, 33, 36, 41, 43, 58, 63, 69, 76
    )),
    modality = c(
      rep("scRNA_PBMC_TNFpilot", 12),
      rep("scRNA_PBMC_HBV1_T", 5),
      rep("scRNA_PBMC_HBV2_T", 7),
      rep("scRNA_LN_biopsy", 10)
    )
  ) %>%
    distinct() %>%
    mutate(present = TRUE) %>%
    pivot_wider(names_from = modality, values_from = present, values_fill = FALSE)
}

#' Aggregate all parsed modality tables into one participant-level master matrix
#' plus a flags table identifying mismatches, missing controls, and unmapped IDs.
build_cohort_audit <- function(
    elisa_df,
    chaotropic_df = NULL,
    olink_df = NULL,
    hla_df = NULL,
    pheno_df = NULL,
    bcell_df = NULL,
    aim_new_df = NULL,
    aim_wk1_df = NULL,
    scrna_df = NULL
) {
  flags <- list()
  add_flag <- function(category, participant_id, detail) {
    flags[[length(flags) + 1]] <<- tibble(
      category = category,
      participant_id = ifelse(is.na(participant_id), "UNKNOWN", as.character(participant_id)),
      detail = as.character(detail)
    )
  }

  # 1. Master serology / metadata
  elisa_clean <- elisa_df %>%
    mutate(
      participant_id = normalize_participant_id(Participant),
      visit_clean = tolower(as.character(Visit))
    )

  if (any(is.na(elisa_clean$participant_id))) {
    add_flag("bad_id_elisa", NA, paste(sum(is.na(elisa_clean$participant_id)), "rows failed ID normalization"))
  }

  elisa_std <- elisa_clean %>%
    filter(!is.na(participant_id), !str_detect(visit_clean, "optional"))

  visit_levels <- c("v1w0", "v1w1", "v1w4", "v2w0", "v2w1", "v2w4", "v3w0", "v3w1", "v3w4")

  master <- elisa_std %>%
    mutate(visit_idx = match(visit_clean, visit_levels)) %>%
    arrange(participant_id, visit_idx) %>%
    group_by(participant_id) %>%
    summarise(
      study_arm = dplyr::first(na.omit(Study.arm)),
      status_enrollment = dplyr::first(na.omit(StatusAtEnrollment)),
      age = dplyr::first(na.omit(Age)),
      age_group_50 = dplyr::first(na.omit(AgeSplit50)),
      sex = dplyr::first(na.omit(Sex)),
      bmi = dplyr::first(na.omit(BMI)),
      ln_biopsy_flag = any(tolower(as.character(LNBx)) %in% c("yes", "true", "1"), na.rm = TRUE),
      elisa_n_visits = sum(!is.na(elisa.HBsAb)),
      elisa_v1w0 = {
        vals <- elisa.HBsAb[visit_clean == "v1w0" & !is.na(elisa.HBsAb)]
        if (length(vals) > 0) vals[1] else NA_real_
      },
      elisa_final_visit = {
        idx <- which(!is.na(elisa.HBsAb))
        if (length(idx) > 0) visit_clean[tail(idx, 1)] else NA_character_
      },
      elisa_final = {
        idx <- which(!is.na(elisa.HBsAb))
        if (length(idx) > 0) elisa.HBsAb[tail(idx, 1)] else NA_real_
      },
      .groups = "drop"
    ) %>%
    mutate(
      in_master_metadata = TRUE,
      hbsab_response_cat = case_when(
        is.na(elisa_final) ~ "Missing",
        elisa_final >= 100 ~ "High (>=100)",
        elisa_final >= 10  ~ "Moderate (10-99)",
        TRUE               ~ "Low (<10)"
      )
    )

  # Track all participant IDs seen across any modality
  all_ids <- master$participant_id

  # 2. Chaotropic avidity
  chao_sum <- NULL
  if (!is.null(chaotropic_df) && nrow(chaotropic_df) > 0) {
    chao_sum <- chaotropic_df %>%
      mutate(participant_id = normalize_participant_id(`Participant ID`)) %>%
      filter(!is.na(participant_id), !is.na(`2M`) | !is.na(`4M`)) %>%
      group_by(participant_id) %>%
      summarise(
        avidity_has_data = TRUE,
        avidity_n_visits = n(),
        .groups = "drop"
      )
    all_ids <- union(all_ids, chao_sum$participant_id)
  }

  # 3. Olink baseline proteomics
  olink_sum <- NULL
  if (!is.null(olink_df) && nrow(olink_df) > 0) {
    ol_s <- olink_df %>% filter(SampleType == "SAMPLE")
    olink_sum <- ol_s %>%
      mutate(participant_id = normalize_participant_id(SampleID)) %>%
      filter(!is.na(participant_id)) %>%
      group_by(participant_id) %>%
      summarise(
        olink_has_v1w0 = TRUE,
        olink_n_assays = n_distinct(Assay),
        olink_n_non_na = sum(!is.na(QuantifiedValue)),
        .groups = "drop"
      )
    if (any(is.na(normalize_participant_id(ol_s$SampleID)))) {
      add_flag("bad_id_olink", NA, "One or more Olink SAMPLE rows failed ID normalization")
    }
    all_ids <- union(all_ids, olink_sum$participant_id)
  }

  # 4. Phenotyping + MHC-II Tetramers table
  pheno_sum <- NULL
  if (!is.null(pheno_df) && nrow(pheno_df) > 0) {
    ph_c <- pheno_df %>%
      mutate(
        participant_id = normalize_participant_id(Participant),
        visit_clean = tolower(as.character(Visit)),
        tets_clean = as.character(Tets)
      ) %>%
      filter(!is.na(participant_id))

    # Flag ambiguous ?HLA entries
    ambig <- ph_c %>% filter(str_detect(coalesce(tets_clean, ""), "\\?HLA")) %>% distinct(participant_id, tets_clean)
    if (nrow(ambig) > 0) {
      for (i in seq_len(nrow(ambig))) {
        add_flag("ambiguous_tetramer_hla", ambig$participant_id[i], paste("Tets coded as", ambig$tets_clean[i]))
      }
    }

    pheno_sum <- ph_c %>%
      group_by(participant_id) %>%
      summarise(
        pheno_has_data = TRUE,
        pheno_n_visits = n_distinct(visit_clean),
        pheno_visits = paste(sort(unique(visit_clean)), collapse = ";"),
        tet_status_table = paste(sort(unique(na.omit(tets_clean))), collapse = ";"),
        tet_hla_matched = any(str_detect(coalesce(tets_clean, ""), "=HLA")),
        tet_hla_mismatched = any(str_detect(coalesce(tets_clean, ""), "≠HLA|!=HLA")),
        tet_hla_unknown = any(str_detect(coalesce(tets_clean, ""), "\\?HLA")),
        .groups = "drop"
      )
    all_ids <- union(all_ids, pheno_sum$participant_id)
  }

  # 5. B-cell pheno OMIQ table
  bcell_sum <- NULL
  if (!is.null(bcell_df) && nrow(bcell_df) > 0) {
    bc_parsed <- parse_bcell_participant_timepoint(bcell_df$participant_timepoint)
    bad_bc <- bc_parsed %>% filter(!parsed_ok)
    if (nrow(bad_bc) > 0) {
      add_flag("unparsed_bcell_id", NA, paste(nrow(bad_bc), "B-cell participant_timepoint entries unparsed"))
    }
    bcell_sum <- bc_parsed %>%
      filter(parsed_ok) %>%
      group_by(participant_id) %>%
      summarise(
        bcell_omiq_has_data = TRUE,
        bcell_omiq_n_visits = n_distinct(visit),
        .groups = "drop"
      )
    all_ids <- union(all_ids, bcell_sum$participant_id)
  }

  # 6. AIM new (Mar 2026 longitudinal timecourse)
  aim_new_sum <- NULL
  if (!is.null(aim_new_df) && nrow(aim_new_df) > 0) {
    bad_an <- aim_new_df %>% filter(!parsed_ok)
    if (nrow(bad_an) > 0) {
      for (f in bad_an$file) add_flag("unparsed_aim_new_file", NA, f)
    }
    aim_new_sum <- aim_new_df %>%
      filter(parsed_ok) %>%
      group_by(participant_id) %>%
      summarise(
        aim_timecourse_has_data = TRUE,
        aim_timecourse_n_visits = n_distinct(visit),
        aim_timecourse_visits = paste(sort(unique(visit)), collapse = ";"),
        aim_timecourse_racks = paste(sort(unique(rack)), collapse = ";"),
        .groups = "drop"
      )
    all_ids <- union(all_ids, aim_new_sum$participant_id)
  }

  # 7. AIM wk1 (Apr-May 2025 stim + unstim)
  aim_wk1_sum <- NULL
  if (!is.null(aim_wk1_df) && nrow(aim_wk1_df) > 0) {
    bad_aw <- aim_wk1_df %>% filter(!parsed_ok)
    if (nrow(bad_aw) > 0) {
      for (f in bad_aw$file) add_flag("unparsed_aim_wk1_file", NA, f)
    }
    unspec <- aim_wk1_df %>% filter(parsed_ok, visit == "unspecified") %>% distinct(participant_id, file)
    if (nrow(unspec) > 0) {
      for (i in seq_len(nrow(unspec))) {
        add_flag("aim_wk1_missing_visit_label", unspec$participant_id[i], unspec$file[i])
      }
    }
    aim_wk1_sum <- aim_wk1_df %>%
      filter(parsed_ok) %>%
      group_by(participant_id) %>%
      summarise(
        aim_wk1_has_data = TRUE,
        aim_wk1_n_stim = sum(condition == "stim"),
        aim_wk1_n_unstim = sum(condition == "unstim"),
        aim_wk1_has_paired_unstim = any(condition == "stim") & any(condition == "unstim"),
        aim_wk1_files_visits = paste(sort(unique(paste0(visit, "_", condition))), collapse = ";"),
        .groups = "drop"
      )
    missing_unstim <- aim_wk1_sum %>% filter(!aim_wk1_has_paired_unstim)
    if (nrow(missing_unstim) > 0) {
      for (pid in missing_unstim$participant_id) {
        add_flag("aim_wk1_no_unstim_control", pid, "Stim file present without paired unstim FCS in CD4_T_only")
      }
    }
    all_ids <- union(all_ids, aim_wk1_sum$participant_id)
  }

  # 8. HLA & scRNAseq lanes
  if (!is.null(hla_df) && nrow(hla_df) > 0) {
    all_ids <- union(all_ids, hla_df$participant_id)
  }
  if (!is.null(scrna_df) && nrow(scrna_df) > 0) {
    all_ids <- union(all_ids, scrna_df$participant_id)
  }

  # Build full outer participant matrix
  out <- tibble(participant_id = sort(unique(na.omit(all_ids)))) %>%
    left_join(master, by = "participant_id") %>%
    mutate(in_master_metadata = coalesce(in_master_metadata, FALSE))

  if (!is.null(chao_sum))   out <- left_join(out, chao_sum, by = "participant_id")
  if (!is.null(olink_sum))  out <- left_join(out, olink_sum, by = "participant_id")
  if (!is.null(hla_df))     out <- left_join(out, hla_df, by = "participant_id")
  if (!is.null(pheno_sum))  out <- left_join(out, pheno_sum, by = "participant_id")
  if (!is.null(bcell_sum))  out <- left_join(out, bcell_sum, by = "participant_id")
  if (!is.null(aim_new_sum)) out <- left_join(out, aim_new_sum, by = "participant_id")
  if (!is.null(aim_wk1_sum)) out <- left_join(out, aim_wk1_sum, by = "participant_id")
  if (!is.null(scrna_df))   out <- left_join(out, scrna_df, by = "participant_id")

  # Coalesce logical flags to FALSE
  bool_cols <- c(
    "ln_biopsy_flag", "avidity_has_data", "olink_has_v1w0", "hla_typed",
    "drb1_0101", "drb1_0102", "drb1_0701", "pheno_has_data",
    "tet_hla_matched", "tet_hla_mismatched", "tet_hla_unknown",
    "bcell_omiq_has_data", "aim_timecourse_has_data", "aim_wk1_has_data",
    "aim_wk1_has_paired_unstim",
    "scRNA_PBMC_TNFpilot", "scRNA_PBMC_HBV1_T", "scRNA_PBMC_HBV2_T", "scRNA_LN_biopsy"
  )
  for (col in intersect(bool_cols, colnames(out))) {
    out[[col]] <- coalesce(out[[col]], FALSE)
  }

  # Flag participants found in assays but missing from master ELISA metadata
  orphans <- out %>% filter(!in_master_metadata)
  if (nrow(orphans) > 0) {
    for (pid in orphans$participant_id) {
      add_flag("missing_from_master_metadata", pid, "Present in downstream assay file(s) but absent from elisa_mergeMeta")
    }
  }

  # Flag HLA vs Tetramer coding discrepancies (e.g., HLA DRB1*07:01 vs pheno Tets)
  if (all(c("drb1_0701", "tet_hla_unknown", "tet_hla_matched", "tet_hla_mismatched") %in% colnames(out))) {
    check_mismatch <- out %>% filter(drb1_0701 & tet_hla_mismatched & !tet_hla_matched)
    if (nrow(check_mismatch) > 0) {
      for (pid in check_mismatch$participant_id) {
        add_flag("hla_vs_tet_mismatch", pid, "HLA typing shows DRB1*07:01 but pheno table labels Tets as mismatched only")
      }
    }
  }

  # Flag multi-modality overlap count
  mod_cols <- intersect(
    c("olink_has_v1w0", "avidity_has_data", "aim_timecourse_has_data", "aim_wk1_has_data",
      "pheno_has_data", "tet_hla_matched", "scRNA_PBMC_TNFpilot", "scRNA_PBMC_HBV1_T",
      "scRNA_PBMC_HBV2_T", "scRNA_LN_biopsy"),
    colnames(out)
  )
  out <- out %>%
    mutate(
      any_pbmc_scrna = coalesce(if ("scRNA_PBMC_TNFpilot" %in% colnames(.)) scRNA_PBMC_TNFpilot else FALSE, FALSE) |
        coalesce(if ("scRNA_PBMC_HBV1_T" %in% colnames(.)) scRNA_PBMC_HBV1_T else FALSE, FALSE) |
        coalesce(if ("scRNA_PBMC_HBV2_T" %in% colnames(.)) scRNA_PBMC_HBV2_T else FALSE, FALSE),
      any_aim_flow = coalesce(if ("aim_timecourse_has_data" %in% colnames(.)) aim_timecourse_has_data else FALSE, FALSE) |
        coalesce(if ("aim_wk1_has_data" %in% colnames(.)) aim_wk1_has_data else FALSE, FALSE),
      n_core_modalities = rowSums(across(all_of(intersect(
        c("olink_has_v1w0", "any_aim_flow", "pheno_has_data", "any_pbmc_scrna", "scRNA_LN_biopsy"),
        colnames(.)
      ))))
    )

  # Summary by study arm (safe even when optional modality tables are NULL)
  safe_sum_col <- function(df, col) {
    if (col %in% colnames(df)) sum(coalesce(df[[col]], FALSE)) else 0L
  }
  arm_summary <- out %>%
    mutate(study_arm_display = coalesce(study_arm, "Not in master metadata")) %>%
    group_by(study_arm_display) %>%
    group_modify(~ tibble(
      n_participants = nrow(.x),
      n_elisa = sum(!is.na(.x$elisa_final)),
      n_avidity = safe_sum_col(.x, "avidity_has_data"),
      n_olink_v1w0 = safe_sum_col(.x, "olink_has_v1w0"),
      n_hla_typed = safe_sum_col(.x, "hla_typed"),
      n_drb1_0701 = safe_sum_col(.x, "drb1_0701"),
      n_drb1_0101 = safe_sum_col(.x, "drb1_0101"),
      n_drb1_0102 = safe_sum_col(.x, "drb1_0102"),
      n_pheno = safe_sum_col(.x, "pheno_has_data"),
      n_tet_matched = safe_sum_col(.x, "tet_hla_matched"),
      n_tet_mismatched = safe_sum_col(.x, "tet_hla_mismatched"),
      n_tet_unknown = safe_sum_col(.x, "tet_hla_unknown"),
      n_bcell_omiq = safe_sum_col(.x, "bcell_omiq_has_data"),
      n_aim_timecourse_2026 = safe_sum_col(.x, "aim_timecourse_has_data"),
      n_aim_wk1_2025 = safe_sum_col(.x, "aim_wk1_has_data"),
      n_aim_wk1_paired_unstim = safe_sum_col(.x, "aim_wk1_has_paired_unstim"),
      n_any_aim_flow = safe_sum_col(.x, "any_aim_flow"),
      n_scrna_pbmc_any = safe_sum_col(.x, "any_pbmc_scrna"),
      n_scrna_pbmc_tnf_pilot = safe_sum_col(.x, "scRNA_PBMC_TNFpilot"),
      n_scrna_pbmc_hbv1_t = safe_sum_col(.x, "scRNA_PBMC_HBV1_T"),
      n_scrna_pbmc_hbv2_t = safe_sum_col(.x, "scRNA_PBMC_HBV2_T"),
      n_scrna_ln_biopsy = safe_sum_col(.x, "scRNA_LN_biopsy")
    )) %>%
    ungroup()

  flags_df <- if (length(flags) > 0) bind_rows(flags) else tibble(category = character(0), participant_id = character(0), detail = character(0))

  list(
    matrix = out,
    summary_by_arm = arm_summary,
    flags = flags_df
  )
}

# ------------------------------------------------------------------------------
# Main execution (runs only when executed directly, not when sourced)
# ------------------------------------------------------------------------------
run_cohort_audit <- function(
    hub_dir = "E:/HBV vaccine/R analysis/HBV_analysis_complete",
    hbv_root = "E:/HBV vaccine"
) {
  elisa_path <- file.path(hub_dir, "outs/elisa_mergeMeta_with_offsetVisitDates.rds")
  olink_path <- file.path(hub_dir, "data/PRL_HC_1849_Extended_Report.csv")
  pheno_path <- file.path(hub_dir, "data/20260320Pheno_cleandata_table_xy.xls")
  bcell_path <- file.path(hub_dir, "data/20260311_bcells_pheno_pbs_omiq.xlsx")
  chao_path  <- file.path(hbv_root, "Xiaomin Yao/Herati Lab/HBV/ELISA/20250706_Mastersheet_meta with ELISA upto 90 v1w0_traditional plus chaotropic.xlsx")
  hla_map_path <- file.path(hbv_root, "HLAtyping_table.tsv")
  drb1_path    <- file.path(hbv_root, "Xiaomin Yao/Herati Lab/HBV/HLA/HLAresult/DRB1_summary.tsv")
  aim_new_dir  <- file.path(hbv_root, "Xiaomin Yao/Herati Lab/HBV/FLOW/AIM new/exported_clean_AIM/CD4_T_only")
  aim_wk1_dir  <- file.path(hbv_root, "Xiaomin Yao/Herati Lab/HBV/FLOW/AIM wk1 20250425-0513/CD4_T_only")

  elisa_df <- readRDS(elisa_path)
  olink_df <- read_csv(olink_path, show_col_types = FALSE)
  pheno_df <- suppressMessages(read_xls(pheno_path))
  bcell_df <- read_excel(bcell_path)
  chao_df  <- read_excel(chao_path)

  hla_map_df <- read_tsv(hla_map_path, col_names = FALSE, show_col_types = FALSE)
  drb1_df    <- read_tsv(drb1_path, show_col_types = FALSE)
  hla_df     <- parse_hla_tables(hla_map_df, drb1_df)

  aim_new_files <- list.files(aim_new_dir, pattern = "\\.fcs$", full.names = FALSE)
  aim_new_df    <- parse_aim_new_filename(aim_new_files)

  aim_wk1_files <- list.files(aim_wk1_dir, pattern = "\\.fcs$", full.names = FALSE)
  aim_wk1_df    <- parse_aim_wk1_filename(aim_wk1_files)

  scrna_df <- get_documented_scrna_lanes()

  res <- build_cohort_audit(
    elisa_df = elisa_df,
    chaotropic_df = chao_df,
    olink_df = olink_df,
    hla_df = hla_df,
    pheno_df = pheno_df,
    bcell_df = bcell_df,
    aim_new_df = aim_new_df,
    aim_wk1_df = aim_wk1_df,
    scrna_df = scrna_df
  )

  out_dir <- file.path(hub_dir, "outs")
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

  write_csv(res$matrix, file.path(out_dir, "master_participant_modality_matrix.csv"))
  write_csv(res$summary_by_arm, file.path(out_dir, "cohort_modality_summary_by_arm.csv"))
  write_csv(res$flags, file.path(out_dir, "cohort_audit_flags.csv"))

  cat("=== COHORT INVENTORY AUDIT COMPLETE ===\n")
  cat("Total unique participants (union across all sources):", nrow(res$matrix), "\n")
  cat("Outputs written to:", out_dir, "\n\n")
  print(as.data.frame(res$summary_by_arm), row.names = FALSE)
  cat("\n=== AUDIT FLAGS SUMMARY ===\n")
  if (nrow(res$flags) > 0) {
    print(as.data.frame(res$flags %>% count(category, name = "count")), row.names = FALSE)
  } else {
    cat("No audit flags raised.\n")
  }
  invisible(res)
}

if (sys.nframe() == 0) {
  run_cohort_audit()
}

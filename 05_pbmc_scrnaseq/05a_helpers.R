# ==============================================================================
# 05a_helpers.R
# Pure, unit-testable data.table helper functions for Phase 1 PBMC/AIM
# scRNA-seq + TCR ingestion, exact sequence-based HTO demultiplexing,
# Souporcell SNP-cluster concordance checking, ADT harmonization, and
# clinical metadata joining.
#
# Reference conventions: ES_HepB/20260528_hbv_pipeline.R
# Manifest source of truth: data/scrna_raw/manifests/HTO_taglist.csv
#   - NEVER use hbv_sample_set.csv label column (repeats C0258 for Hashtag 9).
#   - NEVER use substring grep("Hashtag-1") (collides with Hashtag-10/11/12).
#
# Naming convention:
#   - All helper functions, arguments, internal objects, and working columns
#     use period-separated names (e.g., hto.dt, soup.dt, participant.id).
#   - External file/API/package schemas (e.g., CellRanger/Souporcell columns,
#     HTO_taglist.csv columns, outs/master_participant_modality_matrix.csv,
#     Seurat/HTODemux/scRepertoire outputs) are preserved verbatim at
#     import/export boundaries and noted inline.
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)   # Primary tabular format ([i, j, by], merge, rbindlist)
  library(stringr)      # Consistent regex matching and trimming
  library(Matrix)       # Sparse count matrix operations
})

# Exact mapping from lane name (orig.ident) to column in HTO_taglist.csv
# (boundary column names preserved verbatim from HTO_taglist.csv).
lane.to.manifest.col <- c(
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
adt.alias.map <- c(
  CD183 = "CXCR3",
  CD279 = "PD1",
  CD197 = "CCR7"
)

# Canonical 3-level study arm factor order (keeps HBVnaive-CpG level explicit)
study.arm.levels <- c("HBVnaive-Alum", "HBVimmune-Alum", "HBVnaive-CpG")

# ------------------------------------------------------------------------------
# Standardize scRNA-seq / manifest / clinical participant IDs to "hbvx-NNNN".
# Handles:
#   - "10v3w1", "33v1w1" (TNF pilot HTO tokens)
#   - "NLV-HBX-0028" (missing V in HBV1/HBV2 columns of HTO_taglist.csv)
#   - "NLV-HBVX-0058LNa", "NLV-HBX-0033LNb" (with LN replicate suffix)
#   - "LN33a", "LN58c" (raw feature IDs for LN hashtags)
#   - "28", "0058", 58 (bare positive numeric IDs)
#   - "hbvx-0008", "hbvx_0043"
# Returns NA_character_ for empty, NA, non-matching, 0, or negative values.
# ------------------------------------------------------------------------------
normalize.scrna.participant.id <- function(x) {
  if (length(x) == 0L) return(character(0))
  vapply(as.character(x), function(val) {
    if (is.na(val)) return(NA_character_)
    s <- tolower(trimws(val))
    if (s == "" || s %in% c("na", "nan", "blank", "negative", "doublet", "unassigned")) {
      return(NA_character_)
    }

    # 1. NLV-HBX-NNNN / NLV-HBVX-NNNN / HBVX-NNNN (optional LN[abc]? suffix)
    m.hbv <- regmatches(s, regexec("^(?:nlv[-_])?hbv?x[-_]?0*([1-9][0-9]{0,3})(?:ln[abc]?)?$", s))[[1]]
    if (length(m.hbv) == 2L && nzchar(m.hbv[2])) {
      return(sprintf("hbvx-%04d", as.integer(m.hbv[2])))
    }

    # 2. TNF pilot token: 10v3w1, 33v1w1
    m.tnf <- regmatches(s, regexec("^0*([1-9][0-9]{0,3})v[0-9]+w[0-9]+$", s))[[1]]
    if (length(m.tnf) == 2L && nzchar(m.tnf[2])) {
      return(sprintf("hbvx-%04d", as.integer(m.tnf[2])))
    }

    # 3. Raw LN feature ID: LN33a, LN58c, LN0033b
    m.ln <- regmatches(s, regexec("^ln0*([1-9][0-9]{0,3})[abc]?$", s))[[1]]
    if (length(m.ln) == 2L && nzchar(m.ln[2])) {
      return(sprintf("hbvx-%04d", as.integer(m.ln[2])))
    }

    # 4. Bare positive integer ID: "28", "0058"
    m.num <- regmatches(s, regexec("^0*([1-9][0-9]{0,3})$", s))[[1]]
    if (length(m.num) == 2L && nzchar(m.num[2])) {
      return(sprintf("hbvx-%04d", as.integer(m.num[2])))
    }

    NA_character_
  }, character(1), USE.NAMES = FALSE)
}

# ------------------------------------------------------------------------------
# Parse a non-empty manifest sample token from HTO_taglist.csv into its expected
# CellRanger Antibody Capture feature ID, canonical participant.id, tissue,
# LN replicate letter, and explicit visit (if encoded in the token).
# ------------------------------------------------------------------------------
parse.hto.sample.token <- function(manifest.sample) {
  if (!is.character(manifest.sample) || length(manifest.sample) == 0L) {
    stop("manifest.sample must be a non-empty character vector.")
  }

  rows <- lapply(manifest.sample, function(raw) {
    if (is.na(raw) || !nzchar(trimws(raw))) {
      stop("Empty or NA token passed to parse.hto.sample.token().")
    }
    tok <- trimws(raw)

    # Case 1: TNF pilot format (e.g., 10v3w1, 33v1w1)
    m.tnf <- regmatches(tok, regexec("^([0-9]+)(v[0-9]+w[0-9]+)$", tok, ignore.case = TRUE))[[1]]
    if (length(m.tnf) == 3L) {
      return(data.table(
        manifest.sample     = tok,
        expected.feature.id = tok,
        participant.id      = normalize.scrna.participant.id(tok),
        tissue              = "PBMC",
        ln.replicate        = NA_character_,
        explicit.visit      = tolower(m.tnf[3])
      ))
    }

    # Case 2: LN biopsy replicate format (e.g., NLV-HBX-0033LNa, NLV-HBVX-0058LNc)
    m.ln <- regmatches(
      tok,
      regexec("^(?:NLV[-_])?HBV?X[-_]?0*([1-9][0-9]{0,3})LN([abc])$", tok, ignore.case = TRUE)
    )[[1]]
    if (length(m.ln) == 3L) {
      num <- as.integer(m.ln[2])
      rep.chr <- tolower(m.ln[3])
      return(data.table(
        manifest.sample     = tok,
        expected.feature.id = paste0("LN", num, rep.chr),
        participant.id      = sprintf("hbvx-%04d", num),
        tissue              = "LN",
        ln.replicate        = rep.chr,
        explicit.visit      = "ln_bx"
      ))
    }

    # Case 3: PBMC HBV format (e.g., NLV-HBX-0028, NLV-HBVX-0058)
    m.pbmc <- regmatches(
      tok,
      regexec("^(?:NLV[-_])?HBV?X[-_]?0*([1-9][0-9]{0,3})$", tok, ignore.case = TRUE)
    )[[1]]
    if (length(m.pbmc) == 2L) {
      num <- as.integer(m.pbmc[2])
      return(data.table(
        manifest.sample     = tok,
        expected.feature.id = as.character(num),
        participant.id      = sprintf("hbvx-%04d", num),
        tissue              = "PBMC",
        ln.replicate        = NA_character_,
        explicit.visit      = NA_character_
      ))
    }

    stop(sprintf("Unrecognized HTO manifest sample token: '%s'", tok))
  })

  rbindlist(rows)
}

# ------------------------------------------------------------------------------
# Build a validated exact HTO manifest and HTO/ADT feature split for a lane.
# Verifies all 12 rows of HTO_taglist.csv have unique valid 15-bp [ACGT] oligos
# and prevents any unmapped numeric/LN HTO feature from leaking into ADT.
# ------------------------------------------------------------------------------
build.lane.hto.manifest <- function(hto.taglist.dt, lane, ab.feature.ids) {
  if (!is.character(lane) || length(lane) != 1L || !(lane %in% names(lane.to.manifest.col))) {
    stop(sprintf(
      "Unknown lane '%s'. Expected one of: %s",
      as.character(lane),
      paste(names(lane.to.manifest.col), collapse = ", ")
    ))
  }
  if (!is.data.frame(hto.taglist.dt) || !("sequence" %in% colnames(hto.taglist.dt))) {
    stop("hto.taglist.dt must be a data.frame/data.table containing a 'sequence' column.")
  }
  if (!is.character(ab.feature.ids) || length(ab.feature.ids) == 0L || anyNA(ab.feature.ids)) {
    stop("ab.feature.ids must be a non-empty character vector without NAs.")
  }
  if (anyDuplicated(ab.feature.ids) > 0L) {
    stop("ab.feature.ids contains duplicate feature names.")
  }

  hto.dt <- as.data.table(hto.taglist.dt)
  # Boundary column 'sequence' preserved from HTO_taglist.csv
  seqs <- toupper(trimws(as.character(hto.dt$sequence)))
  if (nrow(hto.dt) != 12L) {
    stop(sprintf("Expected 12 rows in HTO_taglist.csv, found %d.", nrow(hto.dt)))
  }
  if (anyNA(seqs) || any(!grepl("^[ACGT]{15}$", seqs))) {
    stop("All HTO_taglist.csv sequences must be valid 15-bp [ACGT] strings with no NAs.")
  }
  if (anyDuplicated(seqs) > 0L) {
    stop("HTO_taglist.csv contains duplicate oligo sequences.")
  }

  manifest.col <- unname(lane.to.manifest.col[lane])
  if (!(manifest.col %in% colnames(hto.dt))) {
    stop(sprintf("Column '%s' not found in hto.taglist.dt.", manifest.col))
  }

  tag.dt <- data.table(
    hashtag.num     = seq_len(nrow(hto.dt)),
    hashtag.id      = sprintf("Hashtag-%02d", seq_len(nrow(hto.dt))),
    hto.sequence    = seqs,
    manifest.sample = trimws(as.character(hto.dt[[manifest.col]]))
  )
  tag.dt <- tag.dt[!is.na(manifest.sample) & nzchar(manifest.sample)]

  if (nrow(tag.dt) < 2L) {
    stop(sprintf("Lane '%s' must have at least 2 HTO entries in column '%s'.", lane, manifest.col))
  }

  parsed.dt <- parse.hto.sample.token(tag.dt$manifest.sample)
  # Bind parsed fields side-by-side preserving exact Hashtag-01..Hashtag-12 row order
  manifest.dt <- data.table(
    lane                = lane,
    manifest.col        = manifest.col,
    hashtag.num         = tag.dt$hashtag.num,
    hashtag.id          = tag.dt$hashtag.id,
    hto.sequence        = tag.dt$hto.sequence,
    expected.feature.id = parsed.dt$expected.feature.id,
    manifest.sample     = tag.dt$manifest.sample,
    participant.id      = parsed.dt$participant.id,
    tissue              = parsed.dt$tissue,
    ln.replicate        = parsed.dt$ln.replicate,
    explicit.visit      = parsed.dt$explicit.visit
  )

  if (anyDuplicated(manifest.dt$expected.feature.id) > 0L) {
    stop(sprintf("Lane '%s' manifest has duplicate expected.feature.id entries.", lane))
  }
  missing.htos <- setdiff(manifest.dt$expected.feature.id, ab.feature.ids)
  if (length(missing.htos) > 0L) {
    stop(sprintf(
      "Lane '%s' is missing expected HTO feature ID(s) from Antibody Capture: %s",
      lane, paste(missing.htos, collapse = ", ")
    ))
  }

  adt.features <- setdiff(ab.feature.ids, manifest.dt$expected.feature.id)
  if (length(adt.features) < 1L) {
    stop(sprintf("Lane '%s' has no non-HTO ADT features remaining after split.", lane))
  }

  # Safety check: ensure no stray numeric or LN-prefixed HTO token leaked into ADT
  stray.hto <- adt.features[grepl("^(?:[0-9]+|LN[0-9]+[abc]?|[0-9]+v[0-9]+w[0-9]+)$", adt.features, ignore.case = TRUE)]
  if (length(stray.hto) > 0L) {
    stop(sprintf(
      "Lane '%s' has unmapped HTO-like feature(s) remaining in ADT: %s",
      lane, paste(stray.hto, collapse = ", ")
    ))
  }

  list(
    manifest.dt  = manifest.dt,
    hto.features = manifest.dt$expected.feature.id,
    adt.features = adt.features
  )
}

# ------------------------------------------------------------------------------
# Harmonize ADT surface protein feature names across batches using exact lookup.
# ------------------------------------------------------------------------------
harmonize.adt.names <- function(adt.names) {
  if (!is.character(adt.names) || length(adt.names) == 0L || anyNA(adt.names)) {
    stop("adt.names must be a non-empty character vector without NAs.")
  }
  out <- ifelse(adt.names %in% names(adt.alias.map), unname(adt.alias.map[adt.names]), adt.names)
  if (anyDuplicated(out) > 0L) {
    dups <- unique(out[duplicated(out)])
    stop(sprintf("Duplicate ADT feature name(s) produced after harmonization: %s", paste(dups, collapse = ", ")))
  }
  out
}

# ------------------------------------------------------------------------------
# Align raw CellRanger barcodes to Souporcell clusters.tsv by exact barcode match.
# Preserves exact raw.barcodes order and enforces >= min.overlap (default 99%).
# Boundary columns expected in soup.dt: barcode, status, assignment.
# ------------------------------------------------------------------------------
align.souporcell.barcodes <- function(raw.barcodes, soup.dt, lane, min.overlap = 0.99) {
  if (!is.character(raw.barcodes) || length(raw.barcodes) == 0L || anyNA(raw.barcodes)) {
    stop("raw.barcodes must be a non-empty character vector without NAs.")
  }
  if (anyDuplicated(raw.barcodes) > 0L) {
    stop(sprintf("Lane '%s' raw.barcodes contains duplicates.", lane))
  }
  # Boundary schema preserved from Souporcell clusters.tsv
  req.cols <- c("barcode", "status", "assignment")
  if (!is.data.frame(soup.dt) || !all(req.cols %in% colnames(soup.dt))) {
    stop(sprintf("soup.dt must contain columns: %s", paste(req.cols, collapse = ", ")))
  }
  soup.bc <- as.character(soup.dt$barcode)
  if (anyNA(soup.bc) || anyDuplicated(soup.bc) > 0L) {
    stop(sprintf("Lane '%s' Souporcell clusters.tsv contains NA or duplicate barcodes.", lane))
  }

  overlap.frac <- mean(raw.barcodes %in% soup.bc)
  if (overlap.frac < min.overlap) {
    stop(sprintf(
      "Lane '%s' barcode overlap with Souporcell is %.2f%% (< %.1f%% threshold).",
      lane, 100 * overlap.frac, 100 * min.overlap
    ))
  }

  idx <- match(raw.barcodes, soup.bc)
  s.status <- as.character(soup.dt$status[idx])
  s.assign <- as.character(soup.dt$assignment[idx])
  s.assign.int <- suppressWarnings(as.integer(s.assign))

  s.cluster <- fcase(
    is.na(s.status),                                   "missing",
    s.status == "singlet" & !is.na(s.assign.int),      sprintf("S_%02d", s.assign.int),
    default =                                          s.status
  )

  data.table(
    raw.barcode         = raw.barcodes,
    cell.barcode        = paste0(lane, "_", raw.barcodes),
    soup.status         = fcoalesce(s.status, "missing"),
    soup.assignment.raw = s.assign,
    soup.cluster        = s.cluster
  )
}

# ------------------------------------------------------------------------------
# Run exact sequence-standardized HTODemux on active (stained) HTOs in a lane.
#
# Why active-only: unstained batch-reference tags (e.g., LN33a/b/c in HBV1_*_T,
# LN58a/b/c in HBV2_T) have 0 argmax cells. Adding +1L to 0-UMI tags creates
# false LN singlets. All manifest HTOs are retained in standardized.hto.counts
# for audit, while HTODemux runs strictly on tags passing both
# min.active.max.umi and min.active.argmax.cells. A +1L pseudocount is applied
# ONLY if raw HTODemux throws "Cells with zero counts exist as a cluster".
# ------------------------------------------------------------------------------
demux.lane.hto <- function(
    hto.counts,
    manifest.dt,
    positive.quantile       = 0.99,
    min.active.max.umi      = 20L,
    min.active.argmax.cells = 5L,
    seed                    = 42L
) {
  req.cols <- c(
    "lane", "hashtag.id", "hto.sequence", "expected.feature.id",
    "manifest.sample", "participant.id", "tissue", "ln.replicate", "explicit.visit"
  )
  if (!is.data.frame(manifest.dt) || !all(req.cols %in% colnames(manifest.dt))) {
    stop(sprintf("manifest.dt missing required columns: %s", paste(req.cols, collapse = ", ")))
  }
  if (is.null(rownames(hto.counts)) || is.null(colnames(hto.counts))) {
    stop("hto.counts must have both rownames and colnames.")
  }
  manifest.dt <- as.data.table(manifest.dt)
  if (!setequal(rownames(hto.counts), manifest.dt$expected.feature.id)) {
    stop("rownames(hto.counts) must match manifest.dt$expected.feature.id exactly.")
  }

  # Reorder strictly to manifest row order so Hashtag-01..12 stay aligned
  hto.mat <- as(hto.counts[manifest.dt$expected.feature.id, , drop = FALSE], "dgCMatrix")
  n.cells <- ncol(hto.mat)
  tot.umi <- as.numeric(Matrix::colSums(hto.mat))

  # Per-HTO stain diagnostics (argmax evaluated strictly on cells with total HTO UMI > 0)
  row.totals <- as.numeric(Matrix::rowSums(hto.mat))
  row.max <- apply(hto.mat, 1, max)
  row.med <- apply(hto.mat, 1, stats::median)

  argmax.idx <- rep(NA_integer_, n.cells)
  nonzero.cells <- which(tot.umi > 0)
  if (length(nonzero.cells) > 0L) {
    argmax.idx[nonzero.cells] <- max.col(t(as.matrix(hto.mat[, nonzero.cells, drop = FALSE])), ties.method = "first")
  }
  argmax.counts <- tabulate(argmax.idx[!is.na(argmax.idx)], nbins = nrow(hto.mat))

  active.mask <- (row.max >= min.active.max.umi) & (argmax.counts >= min.active.argmax.cells)
  if (sum(active.mask) < 2L) {
    stop(sprintf(
      "Lane '%s' has fewer than 2 active HTOs (max.umi >= %d & n.argmax >= %d).",
      unique(manifest.dt$lane)[1], min.active.max.umi, min.active.argmax.cells
    ))
  }

  # Standardize full HTO matrix rownames to Hashtag-01..Hashtag-12
  std.hto.mat <- hto.mat
  rownames(std.hto.mat) <- manifest.dt$hashtag.id

  # Subset to active (stained) HTOs for HTODemux
  active.mat <- std.hto.mat[active.mask, , drop = FALSE]

  run.htodemux <- function(counts.mat) {
    tmp.obj <- suppressWarnings(SeuratObject::CreateSeuratObject(counts = counts.mat, assay = "HTO"))
    tmp.obj <- Seurat::NormalizeData(
      tmp.obj,
      assay = "HTO",
      normalization.method = "CLR",
      margin = 1,
      verbose = FALSE
    )
    set.seed(seed)
    Seurat::HTODemux(tmp.obj, assay = "HTO", positive.quantile = positive.quantile, verbose = FALSE)
  }

  pseudocount.added <- FALSE
  demux.obj <- tryCatch(
    run.htodemux(active.mat),
    error = function(e) {
      msg <- conditionMessage(e)
      if (grepl("zero counts exist as a cluster", msg, ignore.case = TRUE)) {
        pseudocount.added <<- TRUE
        run.htodemux(active.mat + 1L)
      } else {
        stop(e)
      }
    }
  )

  # Boundary columns preserved from Seurat::HTODemux()
  hto.global <- as.character(demux.obj$HTO_classification.global)
  hto.max.id <- as.character(demux.obj$HTO_maxID)
  hto.class.raw <- as.character(demux.obj$HTO_classification)
  hto.margin <- as.numeric(demux.obj$HTO_margin)

  # Exact lookup map (NEVER substring grep)
  m.idx <- match(hto.max.id, manifest.dt$hashtag.id)
  if (anyNA(m.idx)) {
    bad.ids <- unique(hto.max.id[is.na(m.idx)])
    stop(sprintf("HTODemux returned unexpected HTO_maxID(s): %s", paste(bad.ids, collapse = ", ")))
  }

  is.singlet <- hto.global == "Singlet"
  argmax.manifest.sample <- ifelse(!is.na(argmax.idx), manifest.dt$manifest.sample[argmax.idx], NA_character_)

  cell.calls.dt <- data.table(
    cell.barcode           = colnames(hto.mat),
    hto.global             = hto.global,
    hto.max.hashtag.id     = hto.max.id,
    hto.classification.raw = hto.class.raw,
    hto.margin             = hto.margin,
    n.count.hto.raw        = tot.umi,
    argmax.manifest.sample = argmax.manifest.sample,
    manifest.sample        = ifelse(is.singlet, manifest.dt$manifest.sample[m.idx], NA_character_),
    hto.raw.feature.id     = ifelse(is.singlet, manifest.dt$expected.feature.id[m.idx], NA_character_),
    hto.sequence           = ifelse(is.singlet, manifest.dt$hto.sequence[m.idx], NA_character_),
    participant.id         = ifelse(is.singlet, manifest.dt$participant.id[m.idx], NA_character_),
    tissue                 = ifelse(is.singlet, manifest.dt$tissue[m.idx], NA_character_),
    ln.replicate           = ifelse(is.singlet, manifest.dt$ln.replicate[m.idx], NA_character_),
    explicit.visit         = ifelse(is.singlet, manifest.dt$explicit.visit[m.idx], NA_character_)
  )

  singlet.counts <- vapply(manifest.dt$hashtag.id, function(hid) {
    sum(is.singlet & hto.max.id == hid)
  }, integer(1))

  tag.audit.dt <- manifest.dt[, .(
    lane, hashtag.id, hto.sequence, expected.feature.id,
    manifest.sample, participant.id, tissue
  )]
  tag.audit.dt[, `:=`(
    total.umi         = row.totals,
    max.umi           = row.max,
    median.umi        = row.med,
    n.argmax.cells    = as.integer(argmax.counts),
    included.in.demux = as.logical(active.mask),
    pseudocount.added = pseudocount.added,
    n.called.singlets = as.integer(singlet.counts)
  )]

  list(
    standardized.hto.counts = std.hto.mat,
    cell.calls.dt           = cell.calls.dt,
    tag.audit.dt            = tag.audit.dt
  )
}

# ------------------------------------------------------------------------------
# Cross-validate HTO singlet calls against Souporcell genetic SNP clusters.
# Returns:
#   - contingency.dt: HTO call x Souporcell cluster counts
#   - purity.dt: per-HTO dominant SNP cluster, purity %, and under-split audit
#   - hto.soup.concordant: per-cell logical vector matching input row order
# ------------------------------------------------------------------------------
compute.hto.souporcell.concordance <- function(cell.dt, lane, min.purity.pct = 90) {
  req.cols <- c(
    "hto.global", "hto.max.hashtag.id", "manifest.sample",
    "participant.id", "tissue", "soup.status", "soup.cluster"
  )
  if (!is.data.frame(cell.dt) || !all(req.cols %in% colnames(cell.dt))) {
    stop(sprintf("cell.dt missing required columns: %s", paste(req.cols, collapse = ", ")))
  }

  dt <- as.data.table(cell.dt)
  hto.display <- ifelse(
    dt$hto.global == "Singlet",
    paste0(dt$hto.max.hashtag.id, " (", dt$manifest.sample, ")"),
    paste0("HTO_", dt$hto.global)
  )

  # Full contingency table preserving all Souporcell clusters/statuses
  cont.mat <- table(hto.display, dt$soup.cluster, useNA = "ifany")
  contingency.dt <- as.data.table(as.data.frame.matrix(cont.mat), keep.rownames = "hto.call")

  # Per-HTO purity summary (HTO singlets only)
  sing.dt <- dt[hto.global == "Singlet"]
  n.unique.soup.clusters <- uniqueN(sing.dt[soup.status == "singlet", soup.cluster])
  n.active.donors <- uniqueN(sing.dt[!is.na(participant.id), participant.id])

  purity.dt <- sing.dt[, .(
    n.hto.singlet     = .N,
    n.soup.doublet    = sum(soup.status == "doublet"),
    n.soup.unassigned = sum(soup.status == "unassigned"),
    n.both.singlet    = sum(soup.status == "singlet"),
    dominant.soup.cluster = {
      sc <- soup.cluster[soup.status == "singlet"]
      if (length(sc) == 0L) NA_character_ else names(which.max(table(sc)))
    },
    n.concordant = {
      sc <- soup.cluster[soup.status == "singlet"]
      if (length(sc) == 0L) 0L else as.integer(max(table(sc)))
    }
  ), by = .(hto.max.hashtag.id, manifest.sample, participant.id, tissue)]

  purity.dt[, `:=`(
    lane       = lane,
    purity.pct = ifelse(n.both.singlet > 0L, round(100 * n.concordant / n.both.singlet, 2), NA_real_)
  )]

  # Flag SNP clusters shared by multiple HTOs (expected for same-donor PBMC+LN
  # vs Souporcell k-cluster under-split such as HBV1_GEMX_T S_02)
  purity.dt[, `:=`(
    n.htos.sharing.cluster   = sum(!is.na(dominant.soup.cluster)),
    n.donors.sharing.cluster = uniqueN(participant.id[!is.na(participant.id)])
  ), by = dominant.soup.cluster]

  purity.dt[, `:=`(
    shared.cluster.note = fcase(
      is.na(dominant.soup.cluster),                "No Souporcell singlets",
      n.htos.sharing.cluster == 1L,                "Unique 1-to-1 cluster",
      n.donors.sharing.cluster == 1L,              "Expected: same genetic donor across tissues/replicates",
      n.unique.soup.clusters < n.active.donors,    "Souporcell k-cluster under-split (merged donors into 1 SNP cluster; verify paired lane)",
      default =                                    "WARNING: unexpected shared SNP cluster"
    ),
    concordance.pass = !is.na(purity.pct) & purity.pct >= min.purity.pct
  )]

  setorder(purity.dt, hto.max.hashtag.id)
  purity.dt <- purity.dt[, .(
    lane, hto.max.hashtag.id, manifest.sample, participant.id, tissue,
    n.hto.singlet, n.soup.doublet, n.soup.unassigned, n.both.singlet,
    dominant.soup.cluster, n.concordant, purity.pct, concordance.pass,
    shared.cluster.note
  )]

  # Map each cell back to its HTO's dominant SNP cluster in exact input order
  dom.map <- stats::setNames(purity.dt$dominant.soup.cluster, purity.dt$hto.max.hashtag.id)
  expected.cluster <- unname(dom.map[dt$hto.max.hashtag.id])
  hto.soup.concordant <- (
    dt$hto.global == "Singlet" &
      dt$soup.status == "singlet" &
      !is.na(expected.cluster) &
      dt$soup.cluster == expected.cluster
  )

  list(
    contingency.dt      = contingency.dt,
    purity.dt           = purity.dt,
    hto.soup.concordant = hto.soup.concordant
  )
}

# ------------------------------------------------------------------------------
# Combine 10x VDJ TCR contigs using scRepertoire and align to Seurat barcodes.
# Preserves exact scRepertoire output columns CTgene/CTnt/CTaa/CTstrict at the
# package boundary, and restores exact target.cell.barcodes row order.
# ------------------------------------------------------------------------------
parse.tcr.clonotypes <- function(contig.dt, lane, target.cell.barcodes) {
  if (!is.data.frame(contig.dt) || nrow(contig.dt) == 0L) {
    stop("contig.dt must be a non-empty data.frame/data.table.")
  }
  if (!is.character(target.cell.barcodes) || length(target.cell.barcodes) == 0L) {
    stop("target.cell.barcodes must be a non-empty character vector.")
  }

  # Some CellRanger outputs (FACS / MACS) include an extra 'sample' column
  # that causes scRepertoire::combineTCR() to silently return 0 rows.
  contig.df <- as.data.frame(contig.dt)
  if ("sample" %in% colnames(contig.df)) {
    contig.df <- contig.df[, setdiff(colnames(contig.df), "sample"), drop = FALSE]
  }

  combined <- scRepertoire::combineTCR(
    list(contig.df),
    samples     = lane,
    removeNA    = FALSE,
    removeMulti = FALSE,
    filterMulti = FALSE
  )[[1]]

  if (!is.data.frame(combined) || nrow(combined) == 0L) {
    stop(sprintf("scRepertoire::combineTCR() returned 0 rows for lane '%s'.", lane))
  }

  tcr.dt <- unique(as.data.table(combined), by = "barcode")

  # Verify expected "<LANE>_<RAW_BARCODE>" prefix from combineTCR
  expected.prefix <- paste0(lane, "_")
  if (!all(startsWith(tcr.dt$barcode, expected.prefix))) {
    stop(sprintf(
      "combineTCR barcodes do not all start with expected prefix '%s'.",
      expected.prefix
    ))
  }

  clean.chain <- function(v) {
    v <- trimws(as.character(v))
    ifelse(is.na(v) | v == "" | v == "NA", NA_character_, v)
  }

  # Split CTaa ("TRA_TRB") cleanly into alpha/beta CDR3 amino acid sequences
  split.ctaa <- str_split_fixed(fcoalesce(as.character(tcr.dt$CTaa), ""), "_", 2)
  tra.aa <- clean.chain(split.ctaa[, 1])
  trb.aa <- clean.chain(split.ctaa[, 2])
  trb.primary <- ifelse(is.na(trb.aa), NA_character_, sub(";.*$", "", trb.aa))

  # Preserve scRepertoire boundary columns CTgene, CTnt, CTaa, CTstrict
  tcr.clean.dt <- data.table(
    cell.barcode        = as.character(tcr.dt$barcode),
    CTgene              = clean.chain(tcr.dt$CTgene),
    CTnt                = clean.chain(tcr.dt$CTnt),
    CTaa                = clean.chain(tcr.dt$CTaa),
    CTstrict            = clean.chain(tcr.dt$CTstrict),
    tra.cdr3.aa         = tra.aa,
    trb.cdr3.aa         = trb.aa,
    trb.cdr3.aa.primary = trb.primary
  )

  # Left-join onto target cell barcodes and explicitly restore exact order
  out.dt <- merge(
    data.table(cell.barcode = target.cell.barcodes),
    tcr.clean.dt,
    by    = "cell.barcode",
    all.x = TRUE,
    sort  = FALSE
  )
  out.dt <- out.dt[match(target.cell.barcodes, cell.barcode)]
  out.dt[, has.tcr := !is.na(CTaa)]
  stopifnot(identical(out.dt$cell.barcode, target.cell.barcodes))
  out.dt
}

# ------------------------------------------------------------------------------
# Build canonical participant-level and (participant, visit) serology lookups,
# preserving all three study arms (HBVnaive-Alum, HBVimmune-Alum, HBVnaive-CpG).
# Boundary schemas preserved on input:
#   - elisa.dt: Participant, Visit, elisa.HBsAb, Study.arm
#   - modality.dt: participant_id, study_arm, status_enrollment, age,
#                  age_group_50, sex, bmi, elisa_final, hbsab_response_cat
# ------------------------------------------------------------------------------
build.participant.clinical.lookup <- function(elisa.dt, modality.dt) {
  req.elisa <- c("Participant", "Visit", "elisa.HBsAb", "Study.arm")
  if (!is.data.frame(elisa.dt) || !all(req.elisa %in% colnames(elisa.dt))) {
    stop(sprintf("elisa.dt missing required columns: %s", paste(req.elisa, collapse = ", ")))
  }
  req.mod <- c("participant_id", "study_arm", "age", "age_group_50", "sex", "bmi", "elisa_final", "hbsab_response_cat")
  if (!is.data.frame(modality.dt) || !all(req.mod %in% colnames(modality.dt))) {
    stop(sprintf("modality.dt missing required columns: %s", paste(req.mod, collapse = ", ")))
  }

  mod.dt <- copy(as.data.table(modality.dt))
  # Map external underscore schema from master_participant_modality_matrix.csv
  # to working period-separated columns immediately after import.
  participants.dt <- data.table(
    participant.id     = normalize.scrna.participant.id(mod.dt$participant_id),
    study.arm          = factor(as.character(mod.dt$study_arm), levels = study.arm.levels),
    status.enrollment  = if ("status_enrollment" %in% names(mod.dt)) mod.dt$status_enrollment else NA_character_,
    age                = mod.dt$age,
    age.split.50       = mod.dt$age_group_50,
    sex                = mod.dt$sex,
    bmi                = mod.dt$bmi,
    elisa.v1w0         = if ("elisa_v1w0" %in% names(mod.dt)) mod.dt$elisa_v1w0 else NA_real_,
    elisa.final.visit  = if ("elisa_final_visit" %in% names(mod.dt)) mod.dt$elisa_final_visit else NA_character_,
    elisa.final        = mod.dt$elisa_final,
    hbsab.response.cat = mod.dt$hbsab_response_cat,
    hbsab.over100      = factor(
      fcase(
        is.na(mod.dt$elisa_final), NA_character_,
        mod.dt$elisa_final >= 100, "Over100",
        default =                  "Under100"
      ),
      levels = c("Over100", "Under100")
    ),
    hla.typed          = if ("hla_typed" %in% names(mod.dt)) mod.dt$hla_typed else NA,
    drb1.0101          = if ("drb1_0101" %in% names(mod.dt)) mod.dt$drb1_0101 else NA,
    drb1.0102          = if ("drb1_0102" %in% names(mod.dt)) mod.dt$drb1_0102 else NA,
    drb1.0701          = if ("drb1_0701" %in% names(mod.dt)) mod.dt$drb1_0701 else NA,
    hla.drb1.alleles   = if ("hla_drb1_alleles" %in% names(mod.dt)) mod.dt$hla_drb1_alleles else NA_character_
  )
  participants.dt <- unique(participants.dt, by = "participant.id")

  # Visit-level ELISA lookup (first non-NA measurement per participant x visit)
  el.dt <- copy(as.data.table(elisa.dt))
  el.dt[, `:=`(
    participant.id = normalize.scrna.participant.id(Participant),
    visit.clean    = tolower(trimws(as.character(Visit)))
  )]
  visit.elisa.dt <- el.dt[
    !is.na(participant.id) & !is.na(visit.clean) & !is.na(elisa.HBsAb),
    .(elisa.at.sample.visit = elisa.HBsAb[1L]),
    by = .(participant.id, visit.clean)
  ]

  list(
    participants.dt = participants.dt,
    visit.elisa.dt  = visit.elisa.dt
  )
}

# ------------------------------------------------------------------------------
# Resolve canonical sample.visit for each cell from tissue, explicit.visit,
# and study.arm (PBMC HBVnaive-Alum -> v3w1, HBVimmune-Alum -> v1w1, CpG -> v2w1).
# ------------------------------------------------------------------------------
resolve.sample.visit <- function(tissue, explicit.visit, study.arm) {
  arm.chr <- as.character(study.arm)
  fcase(
    tissue == "LN",                                "ln_bx",
    !is.na(explicit.visit) & nzchar(explicit.visit), tolower(explicit.visit),
    arm.chr == "HBVimmune-Alum",                   "v1w1",
    arm.chr == "HBVnaive-Alum",                    "v3w1",
    arm.chr == "HBVnaive-CpG",                     "v2w1",
    default =                                      NA_character_
  )
}

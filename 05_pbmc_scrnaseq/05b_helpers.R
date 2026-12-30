# ==============================================================================
# 05b_helpers.R
# Pure, unit-testable data.table helper functions for Phase 2 PBMC CD4 / AIM
# scRNA-seq + TCR analysis:
#   1. Clean HVG selection (excluding TCR/IG V(D)J segments)
#   2. Broad PBMC lineage gating & purified CD4 extraction
#   3. Harmony CD4 subcluster & OX40+/AIM compartment annotation (separating
#      FOXP3- AIM helper subsets from OX40hi FOXP3+ Tregs)
#   4. Donor-level subset frequency comparisons (Wilcoxon + Spearman, zero-filled)
#   5. Exact sparse-matrix donor-level pseudobulk aggregation & DESeq2 DE
#      (zero single-cell p-value inflation; zero ID mangling)
#   6. Donor-level fgsea pathway enrichment & VST pathway z-scores
#   7. PBMC <-> Draining LN TCRbeta clonal bridge (raw LN VDJ + Souporcell
#      singlets, annotated LN CD4/Tfh subsets, autologous vs public sharing,
#      and IEDB Hepatitis B epitope matching)
#
# Naming convention:
#   - All helper functions, arguments, internal objects, and working columns
#     use period-separated names.
#   - External package/file schemas (Seurat, DESeq2, fgsea, CellRanger VDJ,
#     Souporcell, IEDB CSV, LN reference objects) are preserved verbatim at
#     boundaries and documented inline.
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)   # Primary tabular format ([i, j, by], CJ, merge, rbindlist)
  library(stringr)      # Consistent regex helpers
  library(Matrix)       # Sparse count matrix algebra
})

study.arm.levels.05b <- c("HBVnaive-Alum", "HBVimmune-Alum", "HBVnaive-CpG")

# ------------------------------------------------------------------------------
# Select variable features on RNA while excluding clonotypic TCR/BCR V(D)J
# segments so expanded T-cell clones never distort PCA/Harmony/UMAP geometry.
# ------------------------------------------------------------------------------
select.clean.hvgs <- function(
    seurat.obj,
    n.features           = 3000L,
    exclude.receptor.vdj = TRUE,
    exclude.mt.ribo      = FALSE,
    min.hvgs             = 20L
) {
  if (!inherits(seurat.obj, "Seurat") || !("RNA" %in% SeuratObject::Assays(seurat.obj))) {
    stop("seurat.obj must be a Seurat object containing an 'RNA' assay.")
  }
  if (!is.numeric(n.features) || length(n.features) != 1L || n.features < min.hvgs) {
    stop(sprintf("n.features must be >= %d.", min.hvgs))
  }

  obj.tmp <- Seurat::FindVariableFeatures(
    seurat.obj,
    assay            = "RNA",
    selection.method = "vst",
    nfeatures        = as.integer(n.features),
    verbose          = FALSE
  )
  hvgs <- SeuratObject::VariableFeatures(obj.tmp, assay = "RNA")

  if (isTRUE(exclude.receptor.vdj)) {
    # Strip variable/diversity/joining TCR and IG segments
    hvgs <- hvgs[!grepl("^(TR[ABDG][VDJ]|IG[HKL][VDJ])", hvgs)]
  }
  if (isTRUE(exclude.mt.ribo)) {
    hvgs <- hvgs[!grepl("^(MT-|RP[SL][0-9])", hvgs)]
  }
  if (length(hvgs) < min.hvgs) {
    stop(sprintf("Only %d HVGs remained after filtering (< %d minimum).", length(hvgs), min.hvgs))
  }
  hvgs
}

# ------------------------------------------------------------------------------
# Compute exact cluster-level mean expression on expm1(data) scale via sparse
# matrix multiplication (avoids Seurat AverageExpression's "g"-prefix mangling).
# ------------------------------------------------------------------------------
compute.cluster.average.expm1 <- function(seurat.obj, features, cluster.vec, assay = "RNA") {
  if (!inherits(seurat.obj, "Seurat") || !(assay %in% SeuratObject::Assays(seurat.obj))) {
    stop(sprintf("seurat.obj must be a Seurat object containing assay '%s'.", assay))
  }
  if (length(cluster.vec) != ncol(seurat.obj) || anyNA(cluster.vec)) {
    stop("cluster.vec must match ncol(seurat.obj) with no NAs.")
  }
  cl.chr <- as.character(cluster.vec)
  cl.levels <- unique(cl.chr)
  # Sort numerically when all cluster IDs are integers; otherwise lexicographically
  if (all(grepl("^[0-9]+$", cl.levels))) {
    cl.levels <- as.character(sort(as.integer(cl.levels)))
  } else {
    cl.levels <- sort(cl.levels)
  }
  cl.fac <- factor(cl.chr, levels = cl.levels)

  present.feats <- intersect(features, rownames(seurat.obj[[assay]]))
  if (length(present.feats) == 0L) {
    stop("None of the requested features are present in the assay.")
  }

  data.mat <- SeuratObject::LayerData(seurat.obj[[assay]], layer = "data")[present.feats, , drop = FALSE]
  expm1.mat <- expm1(data.mat)

  ind <- Matrix::sparseMatrix(
    i = seq_len(ncol(seurat.obj)),
    j = as.integer(cl.fac),
    x = 1,
    dims = c(ncol(seurat.obj), length(cl.levels)),
    dimnames = list(colnames(seurat.obj), cl.levels)
  )
  cl.sizes <- pmax(as.numeric(Matrix::colSums(ind)), 1)
  avg.mat <- as.matrix(expm1.mat %*% ind)
  avg.mat <- sweep(avg.mat, 2, cl.sizes, FUN = "/")

  # Fill any absent requested features with 0 so downstream rules never fail
  full.mat <- matrix(
    0,
    nrow = length(features),
    ncol = length(cl.levels),
    dimnames = list(features, cl.levels)
  )
  full.mat[present.feats, ] <- avg.mat[present.feats, , drop = FALSE]
  full.mat
}

# ------------------------------------------------------------------------------
# Deterministic rule-based broad PBMC lineage classification plus a cell-level
# raw-count purity guard excluding rare B/myeloid/platelet/CD8 hitchhikers.
# Default cluster.col = "seurat_clusters" matches Seurat's built-in column.
# ------------------------------------------------------------------------------
classify.broad.pbmc.clusters <- function(seurat.obj, cluster.col = "seurat_clusters") {
  if (!inherits(seurat.obj, "Seurat")) stop("seurat.obj must be a Seurat object.")
  if (!(cluster.col %in% colnames(seurat.obj@meta.data))) {
    stop(sprintf("Column '%s' not found in seurat.obj@meta.data.", cluster.col))
  }

  req.markers <- c(
    "CD3D", "CD3E", "CD4", "CD40LG", "FOXP3", "TNFRSF4",
    "CD8A", "CD8B", "TRDC", "NCAM1", "NKG7", "GZMB",
    "FCGR3A", "MS4A1", "CD14", "PPBP"
  )
  cl.vec <- as.character(seurat.obj@meta.data[[cluster.col]])
  avg.mat <- compute.cluster.average.expm1(seurat.obj, req.markers, cl.vec, assay = "RNA")
  cl.counts <- table(factor(cl.vec, levels = colnames(avg.mat)))

  cl.dt <- as.data.table(t(avg.mat), keep.rownames = "cluster")
  cl.dt[, `:=`(
    n.cells  = as.integer(cl.counts[cluster]),
    cd3.mean = (CD3D + CD3E) / 2,
    cd8.mean = (CD8A + CD8B) / 2
  )]
  cl.dt[, broad.lineage := fcase(
    MS4A1 >= 3.0 & cd3.mean < 1.5,                                                      "B_cell",
    (CD14 >= 2.0 | PPBP >= 5.0 | FCGR3A >= 1.5) & cd3.mean < 1.5,                       "Myeloid_Platelet",
    (NCAM1 >= 0.4 | TRDC >= 0.8) & FCGR3A >= 1.0 & NKG7 >= 10.0 & CD8B < 3.5 & CD4 < 0.25, "NK_gdT",
    cd8.mean >= 1.2 & cd8.mean > 2.0 * pmax(CD4, 0.05),                                 "CD8_T",
    cd3.mean >= 1.0 & (CD4 >= 0.30 | FOXP3 >= 1.0 | CD40LG >= 0.25 | TNFRSF4 >= 1.0) & cd8.mean < 2.0, "CD4_T",
    (CD4 + CD40LG + FOXP3) >= cd8.mean & cd3.mean >= 0.5,                               "CD4_T",
    cd3.mean >= 0.5,                                                                    "CD8_T",
    default =                                                                           "Other_NonT"
  )]

  lin.map <- stats::setNames(cl.dt$broad.lineage, cl.dt$cluster)
  cell.lineage <- unname(lin.map[cl.vec])

  # Cell-level raw-count purity guard to exclude non-CD4 hitchhikers inside CD4 clusters
  raw.counts <- SeuratObject::LayerData(seurat.obj[["RNA"]], layer = "counts")
  get.raw <- function(g) {
    if (g %in% rownames(raw.counts)) as.numeric(raw.counts[g, ]) else rep(0, ncol(raw.counts))
  }
  c.ms4a1 <- get.raw("MS4A1")
  c.cd14  <- get.raw("CD14")
  c.ppbp  <- get.raw("PPBP")
  c.cd8a  <- get.raw("CD8A")
  c.cd8b  <- get.raw("CD8B")
  c.cd4   <- get.raw("CD4")

  is.hitchhiker <- (c.ms4a1 > 0) | (c.cd14 > 0) | (c.ppbp > 2) | (c.cd8a > 1 & c.cd8b > 1 & c.cd4 == 0)
  keep.cd4.cells <- (cell.lineage == "CD4_T") & (!is.hitchhiker)

  list(
    cluster.summary.dt = cl.dt,
    cell.lineage       = cell.lineage,
    keep.cd4.cells     = keep.cd4.cells
  )
}

# ------------------------------------------------------------------------------
# Annotate reclustered CD4 T-cell subclusters into AIM / Treg / Memory
# compartments and compute cluster-free transcript AIM indicator flags.
# ------------------------------------------------------------------------------
annotate.cd4.aim.subclusters <- function(cd4.obj, cluster.col = "seurat_clusters") {
  if (!inherits(cd4.obj, "Seurat")) stop("cd4.obj must be a Seurat object.")
  if (!(cluster.col %in% colnames(cd4.obj@meta.data))) {
    stop(sprintf("Column '%s' not found in cd4.obj@meta.data.", cluster.col))
  }

  markers <- c(
    "TNFRSF4", "TNFRSF9", "CD40LG", "TNF", "IL2", "IFNG", "IL21", "CSF2", "LTA",
    "MIR155HG", "CD69", "ICOS", "PDCD1", "CXCR5", "CXCR3",
    "FOXP3", "IL2RA", "CTLA4", "IKZF2",
    "CCR7", "SELL", "TCF7", "LEF1", "IL7R",
    "GZMB", "NKG7", "MKI67", "HSPA1A"
  )

  cl.vec <- as.character(cd4.obj@meta.data[[cluster.col]])
  avg.mat <- compute.cluster.average.expm1(cd4.obj, markers, cl.vec, assay = "RNA")
  cl.counts <- table(factor(cl.vec, levels = colnames(avg.mat)))

  raw.counts <- SeuratObject::LayerData(cd4.obj[["RNA"]], layer = "counts")
  get.raw <- function(g) {
    if (g %in% rownames(raw.counts)) as.numeric(raw.counts[g, ]) else rep(0, ncol(raw.counts))
  }
  pct.by.cluster <- function(raw.vec) {
    tapply(raw.vec > 0, factor(cl.vec, levels = colnames(avg.mat)), mean)
  }
  pct.mki67 <- as.numeric(pct.by.cluster(get.raw("MKI67")))
  pct.foxp3 <- as.numeric(pct.by.cluster(get.raw("FOXP3")))

  cl.dt <- as.data.table(t(avg.mat), keep.rownames = "cluster")
  cl.dt[, `:=`(
    n.cells   = as.integer(cl.counts[cluster]),
    pct.mki67 = pct.mki67,
    pct.foxp3 = pct.foxp3
  )]
  # Rule order matters: separate FOXP3+ Tregs from conventional FOXP3- AIM helpers
  cl.dt[, cd4.compartment := fcase(
    MKI67 >= 3.0 & pct.mki67 >= 0.25,                                                              "Proliferating_CD4",
    FOXP3 >= 2.5 & pct.foxp3 >= 0.20 & TNFRSF4 >= 3.0,                                             "AIM_OX40_Treg",
    FOXP3 >= 2.5 & pct.foxp3 >= 0.20,                                                              "Resting_Treg",
    TNFRSF4 >= 5.0 & (TNFRSF9 >= 0.8 | IL2 >= 1.0 | (TNF >= 2.5 & CD40LG >= 1.5) | MIR155HG >= 3.0), "AIM_Polyfunctional_Th",
    TNFRSF4 >= 3.0,                                                                                "AIM_OX40_Activated_Th",
    TNFRSF4 >= 1.0,                                                                                "Early_Activated_CD4",
    CCR7 >= 1.2 | SELL >= 1.5 | TCF7 >= 1.5,                                                       "Naive_TCM_CD4",
    default =                                                                                      "Resting_Effector_Memory_CD4"
  )]
  cl.dt[, cd4.cluster.label := paste0("C", cluster, "_", cd4.compartment)]

  comp.levels <- c(
    "AIM_Polyfunctional_Th",
    "AIM_OX40_Activated_Th",
    "AIM_OX40_Treg",
    "Early_Activated_CD4",
    "Resting_Treg",
    "Proliferating_CD4",
    "Resting_Effector_Memory_CD4",
    "Naive_TCM_CD4"
  )

  comp.map  <- stats::setNames(cl.dt$cd4.compartment, cl.dt$cluster)
  label.map <- stats::setNames(cl.dt$cd4.cluster.label, cl.dt$cluster)

  cell.comp  <- factor(unname(comp.map[cl.vec]), levels = comp.levels)
  cell.label <- unname(label.map[cl.vec])

  # Cluster-free cell-level transcript AIM gate for sensitivity check
  c.ox40   <- get.raw("TNFRSF4")
  c.cd40lg <- get.raw("CD40LG")
  c.41bb   <- get.raw("TNFRSF9")
  c.cd69   <- get.raw("CD69")
  c.tnf    <- get.raw("TNF")
  c.il2    <- get.raw("IL2")
  c.ifng   <- get.raw("IFNG")
  c.foxp3  <- get.raw("FOXP3")

  cell.annotations.dt <- data.table(
    cell.barcode            = colnames(cd4.obj),
    cd4.compartment         = cell.comp,
    cd4.cluster.label       = cell.label,
    is.aim.th               = as.character(cell.comp) %in% c("AIM_Polyfunctional_Th", "AIM_OX40_Activated_Th"),
    is.polyfunc.aim         = as.character(cell.comp) == "AIM_Polyfunctional_Th",
    is.ox40.treg            = as.character(cell.comp) == "AIM_OX40_Treg",
    is.any.ox40.cluster     = as.character(cell.comp) %in% c("AIM_Polyfunctional_Th", "AIM_OX40_Activated_Th", "AIM_OX40_Treg"),
    is.cell.aim.surface.rna = (c.ox40 > 0) & ((c.cd40lg + c.41bb + c.cd69 + c.tnf + c.il2 + c.ifng) > 0) & (c.foxp3 == 0)
  )

  list(
    cluster.summary.dt  = cl.dt,
    cell.annotations.dt = cell.annotations.dt
  )
}

# ------------------------------------------------------------------------------
# Compute complete zero-filled donor x subset percentages using data.table::CJ(),
# donor AIM Th : OX40 Treg ratio, and non-parametric responder/age tests.
# Boundary columns expected in meta.df (from 05a checkpoint schema):
#   Study.arm, hbsab_over100, elisa_final, Age, Sex (optional: BMI, sample_visit)
# ------------------------------------------------------------------------------
compute.donor.subset.frequencies <- function(
    meta.df,
    donor.col  = "participant_id",
    subset.col = "cd4_compartment"
) {
  req <- c(donor.col, subset.col, "Study.arm", "hbsab_over100", "elisa_final", "Age", "Sex")
  if (!is.data.frame(meta.df) || !all(req %in% colnames(meta.df))) {
    stop(sprintf("meta.df missing required columns: %s", paste(setdiff(req, colnames(meta.df)), collapse = ", ")))
  }
  if (nrow(meta.df) == 0L) stop("meta.df must have at least 1 row.")

  dt <- as.data.table(meta.df)
  dt[, `:=`(
    .donor  = as.character(dt[[donor.col]]),
    .subset = as.character(dt[[subset.col]])
  )]

  subset.levels <- if (is.factor(meta.df[[subset.col]])) {
    intersect(levels(meta.df[[subset.col]]), unique(dt$.subset))
  } else {
    sort(unique(dt$.subset))
  }

  has.aim.col  <- "is_aim_th" %in% names(dt)
  has.treg.col <- "is_ox40_treg" %in% names(dt)
  has.bmi.col  <- "BMI" %in% names(dt)
  has.vis.col  <- "sample_visit" %in% names(dt)

  donor.info.dt <- dt[, .(
    total.cd4    = .N,
    n.aim.th     = if (has.aim.col) sum(is_aim_th, na.rm = TRUE) else NA_integer_,
    n.ox40.treg  = if (has.treg.col) sum(is_ox40_treg, na.rm = TRUE) else NA_integer_,
    study.arm    = factor(as.character(Study.arm[1L]), levels = study.arm.levels.05b),
    hbsab.over100 = factor(as.character(hbsab_over100[1L]), levels = c("Over100", "Under100")),
    elisa.final  = as.numeric(elisa_final[1L]),
    age          = as.numeric(Age[1L]),
    sex          = as.character(Sex[1L]),
    bmi          = if (has.bmi.col) as.numeric(BMI[1L]) else NA_real_,
    sample.visit = if (has.vis.col) as.character(sample_visit[1L]) else NA_character_
  ), by = .donor]

  setorder(donor.info.dt, .donor)
  donor.info.dt[, `:=`(
    log10.elisa.final         = log10(pmax(elisa.final, 0.1)),
    pct.aim.th.total          = ifelse(!is.na(n.aim.th), 100 * n.aim.th / total.cd4, NA_real_),
    pct.ox40.treg.total       = ifelse(!is.na(n.ox40.treg), 100 * n.ox40.treg / total.cd4, NA_real_),
    aim.th.to.ox40.treg.ratio = ifelse(!is.na(n.aim.th) & !is.na(n.ox40.treg), (n.aim.th + 1) / (n.ox40.treg + 1), NA_real_)
  )]

  counts.long.dt <- dt[, .(n.cells = .N), by = .(.donor, .subset)]

  # Complete zero-filled donor x subset grid via CJ()
  grid.dt <- CJ(.donor = donor.info.dt$.donor, .subset = subset.levels, sorted = FALSE)
  grid.dt <- merge(grid.dt, counts.long.dt, by = c(".donor", ".subset"), all.x = TRUE, sort = FALSE)
  grid.dt[, n.cells := fcoalesce(n.cells, 0L)]
  grid.dt <- merge(grid.dt, donor.info.dt, by = ".donor", all.x = TRUE, sort = FALSE)
  grid.dt[, `:=`(
    pct.of.cd4 = 100 * n.cells / total.cd4,
    subset     = factor(.subset, levels = subset.levels)
  )]
  setnames(grid.dt, ".donor", donor.col)
  grid.dt[, .subset := NULL]

  # Helper for Wilcoxon (Over100 vs Under100) and Spearman (titer & age) tests
  run.stats <- function(sub.grid.dt, scope.label) {
    out.list <- lapply(subset.levels, function(sb) {
      d <- sub.grid.dt[as.character(subset) == sb]
      g.over  <- d[hbsab.over100 == "Over100" & !is.na(hbsab.over100), pct.of.cd4]
      g.under <- d[hbsab.over100 == "Under100" & !is.na(hbsab.over100), pct.of.cd4]

      w.p <- if (length(g.over) >= 2L && length(g.under) >= 2L) {
        suppressWarnings(stats::wilcox.test(g.over, g.under, exact = FALSE)$p.value)
      } else {
        NA_real_
      }

      sp.elisa <- if (sum(!is.na(d$log10.elisa.final)) >= 4L && stats::sd(d$pct.of.cd4) > 0) {
        suppressWarnings(stats::cor.test(d$pct.of.cd4, d$log10.elisa.final, method = "spearman", exact = FALSE))
      } else {
        NULL
      }
      sp.age <- if (sum(!is.na(d$age)) >= 4L && stats::sd(d$pct.of.cd4) > 0) {
        suppressWarnings(stats::cor.test(d$pct.of.cd4, d$age, method = "spearman", exact = FALSE))
      } else {
        NULL
      }

      data.table(
        scope               = scope.label,
        subset              = sb,
        n.donors            = nrow(d),
        n.over100           = length(g.over),
        n.under100          = length(g.under),
        median.pct.over100  = if (length(g.over) > 0L) round(stats::median(g.over), 2) else NA_real_,
        median.pct.under100 = if (length(g.under) > 0L) round(stats::median(g.under), 2) else NA_real_,
        wilcox.p            = w.p,
        spearman.rho.titer  = if (!is.null(sp.elisa)) round(unname(sp.elisa$estimate), 3) else NA_real_,
        spearman.p.titer    = if (!is.null(sp.elisa)) sp.elisa$p.value else NA_real_,
        spearman.rho.age    = if (!is.null(sp.age)) round(unname(sp.age$estimate), 3) else NA_real_,
        spearman.p.age      = if (!is.null(sp.age)) sp.age$p.value else NA_real_
      )
    })
    res.dt <- rbindlist(out.list)
    res.dt[, `:=`(
      wilcox.padj         = stats::p.adjust(wilcox.p, method = "BH"),
      spearman.padj.titer = stats::p.adjust(spearman.p.titer, method = "BH"),
      spearman.padj.age   = stats::p.adjust(spearman.p.age, method = "BH")
    )]
    res.dt
  }

  stats.all.dt <- run.stats(grid.dt, "All_Donors")
  naive.grid.dt <- grid.dt[as.character(study.arm) == "HBVnaive-Alum"]
  stats.naive.dt <- if (nrow(naive.grid.dt) > 0L) run.stats(naive.grid.dt, "HBVnaive_Alum_v3w1") else data.table()

  setnames(donor.info.dt, ".donor", donor.col)

  list(
    donor.subset.grid.dt = grid.dt,
    donor.summary.dt     = donor.info.dt,
    stats.summary.dt     = rbindlist(list(stats.naive.dt, stats.all.dt), use.names = TRUE, fill = TRUE)
  )
}

# ------------------------------------------------------------------------------
# Aggregate raw integer RNA counts strictly by donor via sparse matrix algebra
# (avoids Seurat AggregateExpression's "g"-prefix / hyphen-to-underscore mangling).
# Returned donor.meta is a data.frame with rownames matching colnames(counts.filtered)
# because DESeq2::DESeqDataSetFromMatrix() requires exact colData rownames.
# ------------------------------------------------------------------------------
build.donor.pseudobulk <- function(
    seurat.obj,
    cells.keep           = colnames(seurat.obj),
    donor.col            = "participant_id",
    min.cells.per.donor  = 10L,
    min.gene.count       = 10L,
    min.donors.expressed = 3L
) {
  if (!inherits(seurat.obj, "Seurat") || !("RNA" %in% SeuratObject::Assays(seurat.obj))) {
    stop("seurat.obj must be a Seurat object containing an 'RNA' assay.")
  }
  if (!(donor.col %in% colnames(seurat.obj@meta.data))) {
    stop(sprintf("Column '%s' not found in seurat.obj@meta.data.", donor.col))
  }
  cells.keep <- intersect(as.character(cells.keep), colnames(seurat.obj))
  if (length(cells.keep) == 0L) {
    stop("No valid cells in cells.keep.")
  }

  md.sub <- seurat.obj@meta.data[cells.keep, , drop = FALSE]
  donor.vec <- as.character(md.sub[[donor.col]])
  if (anyNA(donor.vec) || any(!nzchar(donor.vec))) {
    stop("NA or empty donor IDs encountered in cells.keep.")
  }

  donor.counts <- table(donor.vec)
  eligible.donors <- sort(names(donor.counts)[donor.counts >= min.cells.per.donor])
  if (length(eligible.donors) < 3L) {
    stop(sprintf(
      "Fewer than 3 donors meet min.cells.per.donor >= %d (found %d).",
      min.cells.per.donor, length(eligible.donors)
    ))
  }

  keep.idx <- which(donor.vec %in% eligible.donors)
  final.cells <- cells.keep[keep.idx]
  md.elig.dt <- as.data.table(md.sub[keep.idx, , drop = FALSE])
  md.elig.dt[, .donor := as.character(md.elig.dt[[donor.col]])]
  d.fac <- factor(md.elig.dt$.donor, levels = eligible.donors)

  raw.counts <- SeuratObject::LayerData(seurat.obj[["RNA"]], layer = "counts")[, final.cells, drop = FALSE]
  ind <- Matrix::sparseMatrix(
    i = seq_len(length(final.cells)),
    j = as.integer(d.fac),
    x = 1L,
    dims = c(length(final.cells), length(eligible.donors)),
    dimnames = list(final.cells, eligible.donors)
  )
  pb.raw <- as.matrix(raw.counts %*% ind)
  storage.mode(pb.raw) <- "integer"

  # Filter lowly expressed genes across donors
  keep.genes <- rowSums(pb.raw >= min.gene.count) >= min(min.donors.expressed, ncol(pb.raw))
  if (sum(keep.genes) < 5L) {
    stop("Fewer than 5 genes passed pseudobulk expression filtering.")
  }
  pb.filt <- pb.raw[keep.genes, , drop = FALSE]

  # Build 1-row-per-donor metadata aligned strictly to colnames(pb.filt)
  has.orig <- "orig.ident" %in% names(md.elig.dt)
  has.bmi  <- "BMI" %in% names(md.elig.dt)
  has.vis  <- "sample_visit" %in% names(md.elig.dt)

  dm.dt <- md.elig.dt[, .(
    n.cells.pb       = .N,
    prop.pilot.cells = if (has.orig) mean(orig.ident %in% c("FACS", "MACS")) else 0,
    Study.arm        = factor(as.character(Study.arm[1L]), levels = study.arm.levels.05b),
    # Reference level = Under100 so Over100 vs Under100 yields positive LFC in Over100
    hbsab_over100    = factor(as.character(hbsab_over100[1L]), levels = c("Under100", "Over100")),
    elisa.final      = as.numeric(elisa_final[1L]),
    Age              = as.numeric(Age[1L]),
    Sex              = factor(as.character(Sex[1L])),
    BMI              = if (has.bmi) as.numeric(BMI[1L]) else NA_real_,
    sample.visit     = if (has.vis) as.character(sample_visit[1L]) else NA_character_
  ), by = .donor]

  dm.dt[, `:=`(
    has.pilot.lane    = factor(ifelse(prop.pilot.cells > 0, "yes", "no"), levels = c("no", "yes")),
    log10.elisa.final = log10(pmax(elisa.final, 0.1)),
    age.decade        = (Age - mean(Age, na.rm = TRUE)) / 10
  )]

  # Convert to data.frame with exact rownames for DESeq2 colData boundary
  donor.meta <- as.data.frame(dm.dt)
  rownames(donor.meta) <- donor.meta$.donor
  donor.meta[[donor.col]] <- donor.meta$.donor
  donor.meta$.donor <- NULL
  donor.meta <- donor.meta[colnames(pb.filt), , drop = FALSE]
  stopifnot(identical(rownames(donor.meta), colnames(pb.filt)))

  list(
    counts.filtered   = pb.filt,
    counts.unfiltered = pb.raw,
    donor.meta        = donor.meta,
    dropped.donors    = setdiff(names(donor.counts), eligible.donors)
  )
}

# ------------------------------------------------------------------------------
# Run donor-level DESeq2 differential expression and extract VST matrix.
# Preserves DESeq2 output columns verbatim (baseMean, log2FoldChange, lfcSE,
# stat, pvalue, padj) at the package boundary.
# ------------------------------------------------------------------------------
run.pseudobulk.deseq2 <- function(
    pb.counts,
    donor.meta,
    design.formula,
    contrast.spec  = NULL,
    coef.name      = NULL,
    contrast.label = "DESeq2_contrast"
) {
  if (!is.matrix(pb.counts) || ncol(pb.counts) < 3L) {
    stop("pb.counts must be an integer matrix with >= 3 donor columns.")
  }
  if (!is.data.frame(donor.meta) || !identical(rownames(donor.meta), colnames(pb.counts))) {
    stop("rownames(donor.meta) must match colnames(pb.counts) in exact order.")
  }
  if (is.null(contrast.spec) && is.null(coef.name)) {
    stop("Provide either contrast.spec (character vector of length 3) or coef.name.")
  }

  # Drop unused factor levels (e.g., empty HBVnaive-CpG) for model-matrix rank safety
  dm.fit <- donor.meta
  for (cn in colnames(dm.fit)) {
    if (is.factor(dm.fit[[cn]])) dm.fit[[cn]] <- droplevels(dm.fit[[cn]])
  }

  dds <- DESeq2::DESeqDataSetFromMatrix(
    countData = round(pb.counts),
    colData   = dm.fit,
    design    = design.formula
  )
  dds <- suppressMessages(DESeq2::DESeq(dds, quiet = TRUE))

  res <- if (!is.null(contrast.spec)) {
    DESeq2::results(dds, contrast = contrast.spec)
  } else {
    if (!(coef.name %in% DESeq2::resultsNames(dds))) {
      stop(sprintf(
        "coef.name '%s' not found in resultsNames(dds): %s",
        coef.name, paste(DESeq2::resultsNames(dds), collapse = ", ")
      ))
    }
    DESeq2::results(dds, name = coef.name)
  }

  # Preserve exact DESeq2 column schema (baseMean, log2FoldChange, lfcSE, stat, pvalue, padj)
  de.dt <- as.data.table(as.data.frame(res), keep.rownames = "gene")
  de.dt[, contrast := contrast.label]
  de.dt[, .na.padj := is.na(padj)]
  setorder(de.dt, .na.padj, padj, pvalue)
  de.dt[, .na.padj := NULL]

  # DESeq2::vst() requires >= 1000 genes; fall back to varianceStabilizingTransformation on small synthetic sets
  vst.obj <- if (nrow(dds) < 1000L) {
    DESeq2::varianceStabilizingTransformation(dds, blind = FALSE)
  } else {
    DESeq2::vst(dds, blind = FALSE)
  }
  vst.mat <- SummarizedExperiment::assay(vst.obj)

  list(
    de.dt   = de.dt,
    vst.mat = vst.mat,
    dds     = dds
  )
}

# ------------------------------------------------------------------------------
# Run fgsea pathway enrichment using donor-level DESeq2 Wald statistics.
# Uses setorder(clean.dt, -stat, gene) for deterministic tie-breaking matching
# dplyr::arrange(desc(stat), gene). Preserves fgsea boundary columns:
#   pathway, pval, padj, ES, NES, size.
# ------------------------------------------------------------------------------
run.fgsea.pathways <- function(
    de.dt,
    pathways.list,
    min.size = 15L,
    max.size = 500L,
    seed     = 42L
) {
  if (!is.data.frame(de.dt) || !all(c("gene", "stat") %in% colnames(de.dt))) {
    stop("de.dt must contain 'gene' and 'stat' columns.")
  }
  if (!is.list(pathways.list) || length(pathways.list) == 0L) {
    stop("pathways.list must be a non-empty named list of gene sets.")
  }

  clean.dt <- as.data.table(de.dt)[!is.na(gene) & nzchar(gene) & !is.na(stat) & is.finite(stat)]
  clean.dt <- unique(clean.dt, by = "gene")
  setorder(clean.dt, -stat, gene)

  if (nrow(clean.dt) < min.size) {
    stop("Fewer ranked genes in de.dt than min.size.")
  }

  ranks <- stats::setNames(as.numeric(clean.dt$stat), clean.dt$gene)
  set.seed(seed)
  fg <- suppressWarnings(fgsea::fgseaMultilevel(
    pathways = pathways.list,
    stats    = ranks,
    minSize  = as.integer(min.size),
    maxSize  = as.integer(max.size)
  ))

  if (nrow(fg) == 0L) {
    return(data.table(
      pathway = character(0), pval = numeric(0), padj = numeric(0),
      ES = numeric(0), NES = numeric(0), size = integer(0),
      leading.edge.top10 = character(0)
    ))
  }

  fg.dt <- as.data.table(fg)
  fg.dt[, leading.edge.top10 := vapply(
    leadingEdge,
    function(g) paste(utils::head(g, 10L), collapse = ";"),
    character(1)
  )]
  fg.dt <- fg.dt[, .(pathway, pval, padj, ES, NES, size, leading.edge.top10)]
  fg.dt[, `:=`(.na.padj = is.na(padj), .neg.abs.nes = -abs(NES))]
  setorder(fg.dt, .na.padj, padj, pval, .neg.abs.nes)
  fg.dt[, c(".na.padj", ".neg.abs.nes") := NULL]
  fg.dt
}

# ------------------------------------------------------------------------------
# Compute donor-level standardized pathway activity z-scores on a VST matrix.
# ------------------------------------------------------------------------------
score.donor.pathways <- function(vst.mat, donor.meta, pathways.list, min.genes = 5L) {
  if (!is.matrix(vst.mat) || ncol(vst.mat) < 3L) {
    stop("vst.mat must be a numeric matrix with >= 3 donor columns.")
  }
  if (!identical(rownames(donor.meta), colnames(vst.mat))) {
    stop("rownames(donor.meta) must match colnames(vst.mat).")
  }

  # Row-standardize genes across donors (drop 0-variance genes safely)
  row.sds <- apply(vst.mat, 1, stats::sd)
  valid.g <- which(!is.na(row.sds) & row.sds > 1e-8)
  z.mat <- t(scale(t(vst.mat[valid.g, , drop = FALSE])))

  kept.sets <- list()
  for (nm in names(pathways.list)) {
    gs <- intersect(unique(pathways.list[[nm]]), rownames(z.mat))
    if (length(gs) >= min.genes) {
      kept.sets[[nm]] <- colMeans(z.mat[gs, , drop = FALSE])
    }
  }
  if (length(kept.sets) == 0L) {
    stop(sprintf("No pathways had >= %d expressed variable genes in vst.mat.", min.genes))
  }

  score.mat <- do.call(rbind, kept.sets)
  colnames(score.mat) <- colnames(vst.mat)

  stats.list <- lapply(rownames(score.mat), function(pw) {
    sc <- as.numeric(score.mat[pw, ])
    g.over  <- sc[as.character(donor.meta$hbsab_over100) == "Over100"]
    g.under <- sc[as.character(donor.meta$hbsab_over100) == "Under100"]
    w.p <- if (length(g.over) >= 2L && length(g.under) >= 2L) {
      suppressWarnings(stats::wilcox.test(g.over, g.under, exact = FALSE)$p.value)
    } else {
      NA_real_
    }
    sp.t <- if ("log10.elisa.final" %in% colnames(donor.meta) && sum(!is.na(donor.meta$log10.elisa.final)) >= 4L) {
      suppressWarnings(stats::cor.test(sc, donor.meta$log10.elisa.final, method = "spearman", exact = FALSE))
    } else {
      NULL
    }
    data.table(
      pathway            = pw,
      mean.z.over100     = if (length(g.over) > 0L) round(mean(g.over), 3) else NA_real_,
      mean.z.under100    = if (length(g.under) > 0L) round(mean(g.under), 3) else NA_real_,
      diff.over.vs.under = if (length(g.over) > 0L && length(g.under) > 0L) round(mean(g.over) - mean(g.under), 3) else NA_real_,
      wilcox.p           = w.p,
      spearman.rho.titer = if (!is.null(sp.t)) round(unname(sp.t$estimate), 3) else NA_real_,
      spearman.p.titer   = if (!is.null(sp.t)) sp.t$p.value else NA_real_
    )
  })
  stats.dt <- rbindlist(stats.list)
  stats.dt[, `:=`(
    wilcox.padj         = stats::p.adjust(wilcox.p, method = "BH"),
    spearman.padj.titer = stats::p.adjust(spearman.p.titer, method = "BH")
  )]
  setorder(stats.dt, wilcox.p)

  list(
    score.matrix = score.mat,
    stats.dt     = stats.dt
  )
}

# ------------------------------------------------------------------------------
# Extract all valid TCRbeta CDR3aa sequences in long (cell.id, trb.aa) format,
# expanding dual-beta ("CASSA;CASSB") cells cleanly via data.table.
# ------------------------------------------------------------------------------
extract.trb.clonotypes.long <- function(ctaa.vec, cell.ids) {
  if (length(ctaa.vec) != length(cell.ids)) {
    stop("ctaa.vec and cell.ids must have identical length.")
  }
  if (length(cell.ids) == 0L) {
    return(data.table(cell.id = character(0), trb.aa = character(0)))
  }

  ct.chr <- trimws(as.character(ctaa.vec))
  id.chr <- as.character(cell.ids)
  has.us <- !is.na(ct.chr) & nzchar(ct.chr) & ct.chr != "NA" & grepl("_", ct.chr)
  if (!any(has.us)) {
    return(data.table(cell.id = character(0), trb.aa = character(0)))
  }

  trb.part <- trimws(sub("^[^_]*_", "", ct.chr[has.us]))
  keep <- !is.na(trb.part) & nzchar(trb.part) & trb.part != "NA"
  if (!any(keep)) {
    return(data.table(cell.id = character(0), trb.aa = character(0)))
  }

  # Expand semicolon-delimited dual-TRB strings without tidyr::separate_rows()
  pieces <- strsplit(trb.part[keep], ";", fixed = TRUE)
  out.dt <- data.table(
    cell.id = rep(id.chr[has.us][keep], lengths(pieces)),
    trb.aa  = toupper(trimws(unlist(pieces, use.names = FALSE)))
  )
  out.dt <- out.dt[!is.na(trb.aa) & nzchar(trb.aa) & trb.aa != "NA" & grepl("^[ACDEFGHIKLMNPQRSTVWY]{5,35}$", trb.aa)]
  unique(out.dt, by = c("cell.id", "trb.aa"))
}

# ------------------------------------------------------------------------------
# Parse curated/calculated TCRbeta CDR3aa sequences from IEDB Hepatitis B CSV,
# dropping the secondary header row ("CDR3 Curated") and non-AA strings.
# Boundary column names preserved from IEDB export.
# ------------------------------------------------------------------------------
parse.iedb.hepb.trb <- function(iedb.dt) {
  if (!is.data.frame(iedb.dt) || nrow(iedb.dt) == 0L) {
    stop("iedb.dt must be a non-empty data.frame/data.table.")
  }
  cand.cols <- intersect(
    c("Chain.2.11", "Chain.2.12", "Chain 2...53", "Chain 2...54", "TRB", "CDR3b"),
    colnames(iedb.dt)
  )
  if (length(cand.cols) == 0L) {
    stop("No recognized TCRbeta CDR3 column found in iedb.dt.")
  }
  vals <- unlist(lapply(cand.cols, function(col) as.character(iedb.dt[[col]])), use.names = FALSE)
  vals <- toupper(trimws(vals))
  vals <- vals[!is.na(vals) & nzchar(vals) & !(vals %in% c("CDR3 CURATED", "CDR3 CALCULATED", "NA", "NONE"))]
  vals <- vals[grepl("^[ACDEFGHIKLMNPQRSTVWY]{6,35}$", vals)]
  sort(unique(vals))
}

# ------------------------------------------------------------------------------
# Extract raw post-CellRanger LN TCRbeta CDR3aa sequences filtered strictly to
# Souporcell genetic singlets across HBV1_LN, HBV2_LN, and HBV3_LN.
# Boundary columns preserved from CellRanger VDJ (productive, chain, barcode,
# cdr3) and Souporcell clusters.tsv (barcode, status).
# ------------------------------------------------------------------------------
extract.raw.ln.singlet.trb <- function(
    raw.mat.dir,
    raw.snp.dir,
    ln.specs.dt = data.table(
      ln.lane   = c("HBV1_LN", "HBV2_LN", "HBV3_LN"),
      vdj.file  = c(
        "HBV1_LN_vdj_t_filtered_contig_annotations.csv",
        "HBV2_LN_vdj_t_filtered_contig_annotations.csv",
        "HBV3_LN_vdj_t_filtered_contig_annotations.csv"
      ),
      soup.file = c(
        "HBV1_LN_re_clusters.tsv",
        "HBV2_LN_clusters.tsv",
        "HBV3_LN_clusters.tsv"
      )
    )
) {
  out <- lapply(seq_len(nrow(ln.specs.dt)), function(i) {
    ln   <- ln.specs.dt$ln.lane[i]
    vdj  <- fread(file.path(raw.mat.dir, ln.specs.dt$vdj.file[i]))
    soup <- fread(file.path(raw.snp.dir, ln.specs.dt$soup.file[i]))

    singlet.bcs <- unique(as.character(soup[status == "singlet", barcode]))
    is.prod <- tolower(as.character(vdj$productive)) %in% c("true", "t", "1")
    is.trb  <- toupper(as.character(vdj$chain)) == "TRB"

    vdj.sub <- vdj[is.prod & is.trb & (as.character(barcode) %in% singlet.bcs)]
    trbs <- toupper(trimws(as.character(vdj.sub$cdr3)))
    keep <- !is.na(trbs) & nzchar(trbs) & grepl("^[ACDEFGHIKLMNPQRSTVWY]{5,35}$", trbs)

    res.dt <- data.table(
      ln.lane      = ln,
      cell.barcode = paste0(ln, "_", as.character(vdj.sub$barcode[keep])),
      trb.aa       = trbs[keep]
    )
    unique(res.dt, by = c("ln.lane", "cell.barcode", "trb.aa"))
  })
  rbindlist(out)
}

# ------------------------------------------------------------------------------
# Comprehensive PBMC <-> Draining LN & IEDB TCRbeta clonal bridge plus Fisher's
# exact enrichment across PBMC CD4 compartments.
# Boundary columns preserved:
#   - pbmc.meta.df: cell_barcode, participant_id, CTaa, Study.arm, hbsab_over100
#   - ln.cd4.meta.df / ln.tfh.meta.df: subject, CTaa, CD4.subset.annotation,
#                                      tfh.subset.annotation
#   - ref.overlap.dt: TCRB_aa
# ------------------------------------------------------------------------------
compute.pbmc.ln.tcrb.bridge <- function(
    pbmc.meta.df,
    normalize.id.fn,
    ln.cd4.meta.df  = NULL,
    ln.tfh.meta.df  = NULL,
    raw.ln.trb.dt   = NULL,
    iedb.trb.vec    = NULL,
    ref.overlap.dt  = NULL,
    pbmc.subset.col = "cd4_compartment"
) {
  req.pbmc <- c("cell_barcode", "participant_id", "CTaa", "Study.arm", "hbsab_over100", pbmc.subset.col)
  if (!is.data.frame(pbmc.meta.df) || !all(req.pbmc %in% colnames(pbmc.meta.df))) {
    stop(sprintf("pbmc.meta.df missing required columns: %s", paste(setdiff(req.pbmc, colnames(pbmc.meta.df)), collapse = ", ")))
  }

  pbmc.dt <- as.data.table(pbmc.meta.df)
  pbmc.trb.dt <- extract.trb.clonotypes.long(pbmc.dt$CTaa, pbmc.dt$cell_barcode)
  pbmc.info.dt <- data.table(
    cell.id       = as.character(pbmc.dt$cell_barcode),
    pbmc.pid      = normalize.id.fn(pbmc.dt$participant_id),
    study.arm     = as.character(pbmc.dt$Study.arm),
    hbsab.over100 = as.character(pbmc.dt$hbsab_over100),
    pbmc.subset   = as.character(pbmc.dt[[pbmc.subset.col]])
  )
  pbmc.trb.dt <- merge(pbmc.trb.dt, pbmc.info.dt, by = "cell.id", all.x = TRUE, sort = FALSE)

  # 1. Raw LN VDJ + Souporcell singlets
  raw.ln.set <- if (!is.null(raw.ln.trb.dt) && nrow(raw.ln.trb.dt) > 0L) {
    unique(as.data.table(raw.ln.trb.dt)$trb.aa)
  } else {
    character(0)
  }

  # 2. Annotated LN CD4 object (boundary columns: subject, CD4.subset.annotation)
  ln.cd4.trb.dt <- if (!is.null(ln.cd4.meta.df) && nrow(ln.cd4.meta.df) > 0L) {
    ln.ids <- if ("cell_barcode" %in% colnames(ln.cd4.meta.df)) ln.cd4.meta.df$cell_barcode else rownames(ln.cd4.meta.df)
    l.trb <- extract.trb.clonotypes.long(ln.cd4.meta.df$CTaa, ln.ids)
    l.info <- data.table(
      cell.id   = as.character(ln.ids),
      ln.pid    = normalize.id.fn(ln.cd4.meta.df$subject),
      ln.subset = as.character(ln.cd4.meta.df$CD4.subset.annotation)
    )
    merge(l.trb, l.info, by = "cell.id", all.x = TRUE, sort = FALSE)
  } else {
    data.table(cell.id = character(0), trb.aa = character(0), ln.pid = character(0), ln.subset = character(0))
  }

  # 3. Annotated LN Tfh subclusters (boundary column: tfh.subset.annotation)
  ln.tfh.trb.dt <- if (!is.null(ln.tfh.meta.df) && nrow(ln.tfh.meta.df) > 0L) {
    tfh.ids <- if ("cell_barcode" %in% colnames(ln.tfh.meta.df)) ln.tfh.meta.df$cell_barcode else rownames(ln.tfh.meta.df)
    tfh.col <- if ("tfh.subset.annotation" %in% colnames(ln.tfh.meta.df)) "tfh.subset.annotation" else "CD4.subset.annotation"
    t.trb <- extract.trb.clonotypes.long(ln.tfh.meta.df$CTaa, tfh.ids)
    t.info <- data.table(
      cell.id         = as.character(tfh.ids),
      ln.pid          = normalize.id.fn(ln.tfh.meta.df$subject),
      ln.tfh.subclust = as.character(ln.tfh.meta.df[[tfh.col]])
    )
    merge(t.trb, t.info, by = "cell.id", all.x = TRUE, sort = FALSE)
  } else {
    data.table(cell.id = character(0), trb.aa = character(0), ln.pid = character(0), ln.tfh.subclust = character(0))
  }

  ln.cd4.set  <- unique(ln.cd4.trb.dt$trb.aa)
  ln.tfh.set  <- unique(c(ln.cd4.trb.dt[ln.subset == "Tfh", trb.aa], ln.tfh.trb.dt$trb.aa))
  ln.gng4.set <- unique(ln.tfh.trb.dt[grepl("^GNG4", ln.tfh.subclust), trb.aa])
  iedb.set    <- if (!is.null(iedb.trb.vec)) unique(iedb.trb.vec) else character(0)

  # Autologous (same donor) PBMC <-> LN CD4 shared TCRbeta pairs
  autologous.pairs.dt <- if (nrow(ln.cd4.trb.dt) > 0L) {
    ap <- merge(
      unique(pbmc.trb.dt[, .(participant.id = pbmc.pid, trb.aa)]),
      unique(ln.cd4.trb.dt[, .(participant.id = ln.pid, trb.aa)]),
      by = c("participant.id", "trb.aa")
    )
    ap[, is.autologous.pair := TRUE]
    ap
  } else {
    data.table(participant.id = character(0), trb.aa = character(0), is.autologous.pair = logical(0))
  }

  # Cell-level bridge flags mapped back to every PBMC cell in exact input order
  pbmc.trb.flagged <- merge(
    pbmc.trb.dt,
    autologous.pairs.dt,
    by.x = c("pbmc.pid", "trb.aa"),
    by.y = c("participant.id", "trb.aa"),
    all.x = TRUE,
    sort  = FALSE
  )
  cell.bridge.sum <- pbmc.trb.flagged[, .(
    has.resolved.trb     = TRUE,
    shared.ln.raw.vdj    = any(trb.aa %in% raw.ln.set),
    shared.ln.cd4        = any(trb.aa %in% ln.cd4.set),
    shared.ln.tfh        = any(trb.aa %in% ln.tfh.set),
    shared.ln.gng4.tfh   = any(trb.aa %in% ln.gng4.set),
    shared.ln.autologous = any(fcoalesce(is.autologous.pair, FALSE)),
    matches.iedb.hepb    = any(trb.aa %in% iedb.set)
  ), by = cell.id]

  target.bcs <- as.character(pbmc.dt$cell_barcode)
  cell.flags.dt <- merge(
    data.table(cell.barcode = target.bcs),
    cell.bridge.sum,
    by.x  = "cell.barcode",
    by.y  = "cell.id",
    all.x = TRUE,
    sort  = FALSE
  )
  cell.flags.dt <- cell.flags.dt[match(target.bcs, cell.barcode)]
  flag.cols <- c(
    "has.resolved.trb", "shared.ln.raw.vdj", "shared.ln.cd4",
    "shared.ln.tfh", "shared.ln.gng4.tfh", "shared.ln.autologous", "matches.iedb.hepb"
  )
  for (fc in flag.cols) {
    set(cell.flags.dt, i = which(is.na(cell.flags.dt[[fc]])), j = fc, value = FALSE)
  }
  stopifnot(identical(cell.flags.dt$cell.barcode, target.bcs))

  # Detailed shared clonotype table (PBMC <-> LN CD4)
  shared.clones.dt <- if (nrow(ln.cd4.trb.dt) > 0L) {
    pbmc.sum <- pbmc.trb.dt[trb.aa %in% ln.cd4.set, .(
      n.pbmc.cells   = uniqueN(cell.id),
      n.pbmc.donors  = uniqueN(pbmc.pid),
      pbmc.donors    = paste(sort(unique(pbmc.pid)), collapse = ";"),
      pbmc.subsets   = paste(sort(unique(pbmc.subset)), collapse = ";"),
      n.aim.th.cells = uniqueN(cell.id[pbmc.subset %in% c("AIM_Polyfunctional_Th", "AIM_OX40_Activated_Th")])
    ), by = trb.aa]

    pbmc.trb.set <- unique(pbmc.trb.dt$trb.aa)
    ln.sum <- ln.cd4.trb.dt[trb.aa %in% pbmc.trb.set, .(
      n.ln.cd4.cells = uniqueN(cell.id),
      n.ln.donors    = uniqueN(ln.pid),
      ln.donors      = paste(sort(unique(ln.pid)), collapse = ";"),
      ln.cd4.subsets = paste(sort(unique(ln.subset)), collapse = ";"),
      n.ln.tfh.cells = uniqueN(cell.id[ln.subset == "Tfh"])
    ), by = trb.aa]

    tfh.sub.sum <- if (nrow(ln.tfh.trb.dt) > 0L) {
      ln.tfh.trb.dt[, .(
        ln.tfh.subclusters = paste(sort(unique(ln.tfh.subclust)), collapse = ";")
      ), by = trb.aa]
    } else {
      data.table(trb.aa = character(0), ln.tfh.subclusters = character(0))
    }

    sc.dt <- merge(pbmc.sum, ln.sum, by = "trb.aa", sort = FALSE)
    sc.dt <- merge(sc.dt, tfh.sub.sum, by = "trb.aa", all.x = TRUE, sort = FALSE)
    sc.dt[, `:=`(
      sharing.class     = ifelse(trb.aa %in% autologous.pairs.dt$trb.aa, "Autologous (Same-Donor)", "Public (Cross-Donor)"),
      in.raw.ln.vdj     = trb.aa %in% raw.ln.set,
      matches.iedb.hepb = trb.aa %in% iedb.set
    )]
    sc.dt[, .is.auto := sharing.class == "Autologous (Same-Donor)"]
    setorder(sc.dt, -.is.auto, -n.aim.th.cells, -n.ln.tfh.cells, -n.pbmc.cells)
    sc.dt[, .is.auto := NULL]
    sc.dt
  } else {
    data.table()
  }

  # Cross-tabulation matrix: PBMC CD4 compartment x LN CD4 subset (unique shared TRBs)
  compartment.ln.cross.dt <- if (nrow(ln.cd4.trb.dt) > 0L) {
    cross.dt <- merge(
      unique(pbmc.trb.dt[, .(trb.aa, pbmc.subset)]),
      unique(ln.cd4.trb.dt[, .(trb.aa, ln.subset)]),
      by = "trb.aa",
      allow.cartesian = TRUE
    )
    cross.dt[, .(n.shared.clonotypes = .N), by = .(pbmc.subset, ln.subset)]
  } else {
    data.table(pbmc.subset = character(0), ln.subset = character(0), n.shared.clonotypes = integer(0))
  }

  # Fisher's exact enrichment of LN-shared TCRbeta cells per PBMC subset
  # (denominator restricted to PBMC cells with a resolved TRB chain)
  trb.cells.dt <- merge(
    data.table(
      cell.barcode = as.character(pbmc.dt$cell_barcode),
      pbmc.subset  = as.character(pbmc.dt[[pbmc.subset.col]])
    ),
    cell.flags.dt[has.resolved.trb == TRUE],
    by = "cell.barcode",
    sort = FALSE
  )

  subsets.obs <- sort(unique(trb.cells.dt$pbmc.subset))
  enrichment.dt <- if (nrow(trb.cells.dt) > 0L && length(subsets.obs) >= 2L) {
    enr.list <- lapply(subsets.obs, function(sb) {
      in.sb  <- trb.cells.dt$pbmc.subset == sb
      sh.cd4 <- trb.cells.dt$shared.ln.cd4
      sh.tfh <- trb.cells.dt$shared.ln.tfh

      ft.cd4 <- stats::fisher.test(matrix(c(
        sum(in.sb & sh.cd4),  sum(!in.sb & sh.cd4),
        sum(in.sb & !sh.cd4), sum(!in.sb & !sh.cd4)
      ), nrow = 2))
      ft.tfh <- stats::fisher.test(matrix(c(
        sum(in.sb & sh.tfh),  sum(!in.sb & sh.tfh),
        sum(in.sb & !sh.tfh), sum(!in.sb & !sh.tfh)
      ), nrow = 2))

      data.table(
        pbmc.subset       = sb,
        n.trb.cells       = sum(in.sb),
        n.shared.ln.cd4   = sum(in.sb & sh.cd4),
        pct.shared.ln.cd4 = round(100 * mean(sh.cd4[in.sb]), 2),
        or.ln.cd4         = round(unname(ft.cd4$estimate), 2),
        p.ln.cd4          = ft.cd4$p.value,
        n.shared.ln.tfh   = sum(in.sb & sh.tfh),
        pct.shared.ln.tfh = round(100 * mean(sh.tfh[in.sb]), 2),
        or.ln.tfh         = round(unname(ft.tfh$estimate), 2),
        p.ln.tfh          = ft.tfh$p.value
      )
    })
    e.dt <- rbindlist(enr.list)
    e.dt[, `:=`(
      padj.ln.cd4 = stats::p.adjust(p.ln.cd4, method = "BH"),
      padj.ln.tfh = stats::p.adjust(p.ln.tfh, method = "BH")
    )]
    setorder(e.dt, p.ln.cd4)
    e.dt
  } else {
    data.table()
  }

  # Audit against prior 20260324_tcrb_lymphnodeAIM_overlap_counts.csv (boundary column: TCRB_aa)
  ref.audit.dt <- if (!is.null(ref.overlap.dt) && "TCRB_aa" %in% colnames(ref.overlap.dt)) {
    ref.seqs <- toupper(trimws(as.character(ref.overlap.dt$TCRB_aa)))
    pbmc.trb.set <- unique(pbmc.trb.dt$trb.aa)
    data.table(
      n.reference.tcrb         = length(ref.seqs),
      n.in.pbmc.trb            = sum(ref.seqs %in% pbmc.trb.set),
      n.in.raw.ln.singlet.vdj  = sum(ref.seqs %in% raw.ln.set),
      n.in.ln.cd4.obj          = sum(ref.seqs %in% ln.cd4.set),
      n.shared.pbmc.and.ln.raw = sum(ref.seqs %in% intersect(pbmc.trb.set, raw.ln.set)),
      n.shared.pbmc.and.ln.cd4 = sum(ref.seqs %in% intersect(pbmc.trb.set, ln.cd4.set))
    )
  } else {
    data.table()
  }

  # Drop internal helper column before returning autologous.pairs.dt
  autologous.out.dt <- autologous.pairs.dt[, .(participant.id, trb.aa)]

  list(
    cell.flags.dt           = cell.flags.dt,
    shared.clones.dt        = shared.clones.dt,
    autologous.pairs.dt     = autologous.out.dt,
    compartment.ln.cross.dt = compartment.ln.cross.dt,
    enrichment.dt           = enrichment.dt,
    ref.audit.dt            = ref.audit.dt
  )
}

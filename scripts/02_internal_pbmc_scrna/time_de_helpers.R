# Shared paired time-course analysis for Figure 5e and Supplementary Table 8.
figure5_time_samples <- c("L204127_T1", "L204127_T4", "L204185_T1", "L204185_T4")

fit_time_de <- function(pseudobulk, participants, samples = figure5_time_samples) {
  countData_list <- lapply(pseudobulk, function(x) {
    if (!all(samples %in% colnames(x))) return(NULL)
    x <- as.matrix(x[, samples, drop = FALSE])
    stopifnot(!anyNA(x), all(x >= 0), all(x == round(x)),
              !anyDuplicated(rownames(x)))
    # Preserve the original analysis universe, including all-zero features.
    # Removing them here changes DESeq2's independent filtering/p-value adjustment.
    x
  })
  countData_list <- Filter(Negate(is.null), countData_list)
  metadata <- as.data.frame(participants)
  metadata <- metadata[match(samples, metadata$sample), c("sample", "Subject_ID", "time")]
  stopifnot(!anyNA(metadata), identical(as.character(metadata$sample), samples))
  metadata$Subject_ID <- factor(metadata$Subject_ID)
  metadata$time <- relevel(factor(metadata$time), ref = "T4")
  rownames(metadata) <- metadata$sample
  colData_list <- lapply(countData_list, function(x) metadata)
  fits <- lapply(names(countData_list), function(cell) {
    message("Fitting ", cell)
    DESeq2::DESeq(DESeq2::DESeqDataSetFromMatrix(
      countData = countData_list[[cell]], colData = metadata,
      design = ~ Subject_ID + time
    ), quiet = TRUE)
  })
  names(fits) <- names(countData_list)
  results <- do.call(rbind, lapply(names(fits), function(cell) {
    x <- as.data.frame(DESeq2::results(
      fits[[cell]], contrast = c("time", "T1", "T4"), alpha = 0.1
    ))
    data.frame(cell = cell, ID = rownames(x), x, row.names = NULL)
  }))
  eligibility <- do.call(rbind, lapply(names(countData_list), function(cell) {
    x <- countData_list[[cell]]
    data.frame(cell = cell, ID = rownames(x),
               nonzero_every_sample = rowSums(x > 0) == length(samples),
               row.names = NULL)
  }))
  list(results = results, eligibility = eligibility, time = fits,
       countData_list = countData_list, colData_list = colData_list)
}

select_time_de_hits <- function(results, eligibility) {
  key <- function(x) paste(x$cell, x$ID, sep = "\r")
  stopifnot(!anyDuplicated(key(eligibility)))
  eligible <- eligibility$nonzero_every_sample[match(key(results), key(eligibility))]
  stopifnot(!anyNA(eligible))
  # Apply the count rule after fitting; it does not change p-value adjustment.
  hits <- results[eligible & !is.na(results$padj) & results$padj <= 0.05, , drop = FALSE]
  # Preserve separate annotations; remove only repeated identical annotation rows.
  annotation_columns <- intersect(c("cell", "ID", "gene", "role"), names(hits))
  hits <- hits[!duplicated(hits[annotation_columns]), , drop = FALSE]
  # Original ST8 lists both HGNC annotations for this single measured feature.
  # Keep them as separate rows with the same fitted statistics in table and plot.
  shared <- hits$ID == "ENSG00000276085"
  if (any(shared) && all(c("gene", "role") %in% names(hits))) {
    original_keys <- key(hits)
    anchors <- hits[shared, , drop = FALSE]
    anchors <- anchors[!duplicated(key(anchors)), , drop = FALSE]
    annotations <- anchors[rep(seq_len(nrow(anchors)), each = 2), , drop = FALSE]
    annotations$gene <- rep(c("CCL3L1", "CCL3L3"), times = nrow(anchors))
    annotations$role <- rep(c("C-C motif chemokine ligand 3 like 1",
                              "C-C motif chemokine ligand 3 like 3"),
                            times = nrow(anchors))
    hits <- rbind(hits[!shared, , drop = FALSE], annotations)
    hits <- hits[order(match(key(hits), original_keys)), , drop = FALSE]
  }
  rownames(hits) <- NULL
  hits
}

time_de_table <- function(hits) {
  # The manuscript table reports T4/T1; fitted results above report T1/T4.
  data.frame(
    cell = hits$cell, ensembl_id = hits$ID, gene_symbol = hits$gene,
    gene_name = hits$role, adjusted_p_value = hits$padj,
    mean_expression = hits$baseMean, log2_fold_change = -hits$log2FoldChange,
    lfc_standard_error = hits$lfcSE, wald_statistic = -hits$stat,
    p_value = hits$pvalue, row.names = NULL
  )
}

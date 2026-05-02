#iNs vs fibros tp 336 only
  #interaction term will answer (IR−CTL)iN−(IR−CTL)fibro
  #iN is the main interaction, fibro is the base


#summary


base_dir <- "C:/Users/jwbre/Documents/Campisi/J_series_exps_all fastqs/"
setwd(base_dir)

# .libPaths(c("C:/Users/jwbre/Rlibs_clean", .libPaths()))
library(readr)
library(dplyr)

results_root <- file.path(getwd(), "results_iNs_vs_fibros")
geo_root <- file.path(results_root, "GEO_output")

dir.create(results_root, recursive = TRUE, showWarnings = FALSE)
dir.create(geo_root, recursive = TRUE, showWarnings = FALSE)


f1 <- "J_series_exps_results/salmon.merged.gene_counts.tsv"
f2 <- "J_series_exps_Duncan_results/salmon.merged.gene_counts.tsv"

J_series_data <- read_tsv(f1)
J_series_data_Duncan <- read_tsv(f2)

J_series_counts <- full_join(
  J_series_data,
  J_series_data_Duncan,
  by = c("gene_id", "gene_name")
)

# if any NAs introduced for genes missing in one set, set to 0
J_series_counts[is.na(J_series_counts)] <- 0

dim(J_series_counts)                 # should be 78428 x (213+22-2) = 78428 x 233
any(duplicated(names(J_series_counts)))  # should be FALSE

# This preserves Ensembl -> gene symbol mapping for volcano labels + CSVs later
gene_annot <- J_series_counts %>%
  select(gene_id, gene_name) %>%
  distinct()

counts_mat <- as.data.frame(J_series_counts)
rownames(counts_mat) <- counts_mat$gene_id
counts_mat$gene_id <- NULL
counts_mat$gene_name <- NULL

#read in metadata
J_series_metadata <- read.csv("J_series_metadata_J_series_exps_combined_metadata.csv", stringsAsFactors = FALSE)

head(colnames(J_series_metadata))
head(J_series_metadata, 2)

head(colnames(counts_mat))
tail(colnames(counts_mat))

#match metadata to counts
meta <- J_series_metadata
meta <- meta[match(colnames(counts_mat), meta$tube_folder_label), ]

stopifnot(all(meta$tube_folder_label == colnames(counts_mat)))

meta <- J_series_metadata
meta <- meta[match(colnames(counts_mat), meta$tube_folder_label), ]

stopifnot(all(meta$tube_folder_label == colnames(counts_mat)))

# ============================================================
# Export full metadata for ALL samples in the combined counts file
# ============================================================

# Optional: keep column types clean/consistent
meta_all <- meta %>%
  mutate(
    batch     = as.character(batch),
    condition = as.character(condition),
    cell.type = as.character(cell.type)
  )

# Write full metadata as TSV aligned to all columns in counts_mat
out_meta_all_tsv   <- file.path(geo_root, "J_series_metadata_ALL_samples.tsv")

readr::write_tsv(meta_all, out_meta_all_tsv)

cat("Wrote full metadata TSV:\n", out_meta_all_tsv, "\n")


# ============================================================
# GEO helper output: raw files + key characteristics
# ============================================================

geo_raw_files <- meta_all %>%
  mutate(
    # Clean genotype
    ApoE_clean = ifelse(is.na(ApoE) | ApoE == "", "unknown", ApoE),
    
    # Time
    time_clean = as.character(timepoint),
    
    # Extract sample (a / b) across all naming styles
    sample_clean = dplyr::case_when(
      grepl("_[ab]$", tube_folder_label, ignore.case = TRUE) ~ sub("^.*_([ab])$", "\\1", tube_folder_label, ignore.case = TRUE),
      grepl("_J[0-9]+[ab]$", tube_folder_label, ignore.case = TRUE) ~ sub("^.*_J[0-9]+([ab])$", "\\1", tube_folder_label, ignore.case = TRUE),
      grepl("_[0-9]+[ab]$", tube_folder_label, ignore.case = TRUE) ~ sub("^.*_[0-9]+([ab])$", "\\1", tube_folder_label, ignore.case = TRUE),
      TRUE ~ ""
    ),
    
    # Title/description helpers
    sample_title = ifelse(sample_clean == "", "", paste("sample", sample_clean)),
    sample_desc  = ifelse(sample_clean == "", "", paste0("; sample: ", sample_clean))
  ) %>%
  rowwise() %>%
  transmute(
    # ===== TITLE (clean, no double commas) =====
    title = paste(
      c(
        cell.type,
        condition,
        paste("time", time_clean),
        sample_title,
        paste("donor", cell_label),
        paste("batch", batch)
      )[c(
        cell.type,
        condition,
        paste("time", time_clean),
        sample_title,
        paste("donor", cell_label),
        paste("batch", batch)
      ) != ""],
      collapse = ", "
    ),
    
    # ===== DESCRIPTION =====
    description = paste0(
      "Donor ID: ", cell_label,
      "; condition: ", condition,
      "; cell type: ", cell.type,
      "; time: ", time_clean,
      sample_desc
    ),
    
    # ===== FILES =====
    `*raw file`                  = paste0(tube_folder_label, "_1.fq.gz"),
    `raw file`                   = paste0(tube_folder_label, "_2.fq.gz"),
    
    # ===== GEO CHARACTERISTICS =====
    `characteristics: batch`     = batch,
    `characteristics: cell type` = cell.type,
    `characteristics: genotype`  = ApoE_clean,
    `characteristics: treatment` = condition,
    `characteristics: timepoint` = time_clean,
    `characteristics: sample`    = ifelse(sample_clean == "", "unknown", sample_clean)
  ) %>%
  ungroup()

out_geo_raw_path <- file.path(geo_root, "geo_output_raw_files.tsv")

readr::write_tsv(geo_raw_files, out_geo_raw_path)

cat("Wrote GEO raw file helper TSV:\n", out_geo_raw_path, "\n")


# ============================================================
# Export full counts matrix for ALL samples
# ============================================================

out_counts_all_tsv <- file.path(geo_root, "salmon.merged.gene_counts_ALL_samples.tsv")
readr::write_tsv(
  tibble::tibble(gene_id = rownames(counts_mat)) %>%
    dplyr::bind_cols(as.data.frame(counts_mat)),
  out_counts_all_tsv
)

cat("Wrote full counts TSV:\n", out_counts_all_tsv, "\n")

#filter metadata and counts only for normal iNs and fibroblast at timepoint 336

#filter metadata and counts only for normal iNs and fibroblast at timepoint 336
## edit this in the future to keep fibros at tp0!!!

meta_336_normal <- meta %>%
  filter(
    timepoint == 336,
    disease == "normal",
    cell.type %in% c("fibroblast", "iN"),
    (cell.type == "fibroblast" & serum == "FS") | (cell.type == "iN" & is.na(serum))
  )



counts_336_normal <- counts_mat[, meta_336_normal$tube_folder_label]

#deseq and PCA checks
library(DESeq2)

dds_tmp <- DESeqDataSetFromMatrix(
  countData = round(as.matrix(counts_336_normal)),
  colData   = meta_336_normal,
  design    = ~ batch + condition + cell.type
)


dds_tmp <- dds_tmp[rowSums(counts(dds_tmp)) >= 10, ]
vsd <- vst(dds_tmp, blind = FALSE)


# ============================================================
# Universal output helpers: <plot_root>/PNG and <plot_root>/SVG
# ============================================================

mk_plot_dirs <- function(plot_root) {
  png_dir <- file.path(plot_root, "PNG")
  svg_dir <- file.path(plot_root, "SVG")
  dir.create(png_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(svg_dir, recursive = TRUE, showWarnings = FALSE)
  list(root = plot_root, png = png_dir, svg = svg_dir)
}

save_plot_dual <- function(p, plot_root, filename_base,
                           width = 8, height = 6, dpi = 300, ...) {
  dirs <- mk_plot_dirs(plot_root)
  
  # PNG
  ggsave(
    filename = file.path(dirs$png, paste0(filename_base, ".png")),
    plot = p, width = width, height = height, dpi = dpi, ...
  )
  
  # SVG (dpi ignored by svg device, but harmless if passed)
  ggsave(
    filename = file.path(dirs$svg, paste0(filename_base, ".svg")),
    plot = p, width = width, height = height, ...
  )
  
  invisible(dirs)
}


##### PCAs
##### PCAs (stable folders, no run tags)
# ============================================================
# PCA DESIGN DIAGNOSTICS (interpretable export set)
# Saves to: results_iNs_vs_fibros/PCA/...
# ============================================================

library(DESeq2)
library(ggplot2)
library(ggrepel)
library(limma)
library(dplyr)

# -------------------------------
# 0) SUBSET (TP336, normal, iN + fibro)
# -------------------------------
meta <- meta %>%
  mutate(timepoint_original = timepoint)

meta <- meta %>%
  mutate(
    timepoint = ifelse(
      cell.type == "fibroblast" & timepoint == 0,
      336,
      timepoint
    )
  )

meta_sub <- meta %>%
  filter(
    timepoint == 336,
    disease == "normal",
    cell.type %in% c("iN", "fibroblast")
  )

counts_sub <- counts_mat[, meta_sub$tube_folder_label]
meta_sub <- meta_sub[match(colnames(counts_sub), meta_sub$tube_folder_label), ]
stopifnot(all(meta_sub$tube_folder_label == colnames(counts_sub)))

# Make key columns factors
meta_sub <- meta_sub %>%
  mutate(
    batch     = factor(batch),
    condition = factor(condition),
    cell.type = factor(cell.type)
  ) %>%
  droplevels()

# Quick sanity
print(table(meta_sub$cell.type))
print(table(meta_sub$condition))
print(table(meta_sub$batch))

# -------------------------------
# 1) OUTPUT FOLDERS (stable, interpretable)
# -------------------------------
pca_root     <- file.path(results_root, "PCA")

pca_dir_combined <- file.path(pca_root, "combined")
pca_dir_iN       <- file.path(pca_root, "iN_only")
pca_dir_fib      <- file.path(pca_root, "fibro_only")

dir.create(pca_dir_combined, recursive = TRUE, showWarnings = FALSE)
dir.create(pca_dir_iN,       recursive = TRUE, showWarnings = FALSE)
dir.create(pca_dir_fib,      recursive = TRUE, showWarnings = FALSE)

# -------------------------------
# 2) Helpers
# -------------------------------
make_pca_plot <- function(df, percentVar, title,
                          color_var,
                          shape_var = NULL,
                          label_var = NULL) {
  
  aes_args <- list(
    x = df$PC1,
    y = df$PC2,
    color = df[[color_var]]
  )
  if (!is.null(shape_var)) aes_args$shape <- df[[shape_var]]
  
  p <- ggplot(df, do.call(aes, aes_args)) +
    geom_point(size = 3) +
    xlab(paste0("PC1: ", percentVar[1], "% variance")) +
    ylab(paste0("PC2: ", percentVar[2], "% variance")) +
    ggtitle(title) +
    theme_bw()
  
  if (!is.null(label_var)) {
    p <- p + ggrepel::geom_text_repel(
      aes(label = df[[label_var]]),
      size = 3,
      show.legend = FALSE,
      max.overlaps = 200
    )
  }
  
  p
}

pca_from_mat <- function(mat, meta_df) {
  pca <- prcomp(t(mat), scale. = FALSE)
  percentVar <- round(100 * (pca$sdev^2 / sum(pca$sdev^2))[1:2])
  
  df <- data.frame(
    PC1 = pca$x[, 1],
    PC2 = pca$x[, 2],
    name = rownames(pca$x),
    meta_df[match(rownames(pca$x), meta_df$tube_folder_label), , drop = FALSE]
  )
  list(df = df, percentVar = percentVar)
}

save_plot <- function(p, out_dir, filename_base, dpi = 250) {
  save_plot_dual(
    p = p,
    plot_root = out_dir,
    filename_base = filename_base,
    width = 9, height = 8, dpi = dpi
  )
}


export_combined_extras <- function(p_obj, out_dir, prefix, tag) {
  # tag: "RAW" or "BC"
  
  df <- p_obj$df
  pv <- p_obj$percentVar
  
  # (A) no labels: color=condition, shape=cell.type
  p1 <- make_pca_plot(
    df = df, percentVar = pv,
    title = paste0(prefix, " | ", tag, " | color=condition shape=cell.type"),
    color_var = "condition",
    shape_var = "cell.type",
    label_var = NULL
  )
  save_plot(p1, out_dir, paste0("PCA_", tag, "_color-condition_shape-cell.type_NOLABELS"))
  
  # (B) labels = batch: color=condition, shape=cell.type
  p2 <- make_pca_plot(
    df = df, percentVar = pv,
    title = paste0(prefix, " | ", tag, " | color=condition shape=cell.type | labels=batch"),
    color_var = "condition",
    shape_var = "cell.type",
    label_var = "batch"
  )
  save_plot(p2, out_dir, paste0("PCA_", tag, "_color-condition_shape-cell.type_LABELS-batch"))
}

export_small_set <- function(vsd, out_dir, prefix, do_extras = FALSE) {
  
  # RAW
  p_raw <- pca_from_mat(assay(vsd), as.data.frame(colData(vsd)))
  
  # Batch-corrected (visualization only)
  assay_bc <- removeBatchEffect(assay(vsd), batch = vsd$batch)
  p_bc <- pca_from_mat(assay_bc, as.data.frame(colData(vsd)))
  
  # Small core set (keeps your prior behavior)
  core_specs <- list(
    list(obj = p_raw, tag = "RAW", color = "condition", shape = "batch",
         title = paste0(prefix, " | RAW VST | color=condition shape=batch"), label = NULL,
         file = "PCA_RAW_color-condition_shape-batch"),
    list(obj = p_raw, tag = "RAW", color = "cell.type", shape = "batch",
         title = paste0(prefix, " | RAW VST | color=cell.type shape=batch"), label = NULL,
         file = "PCA_RAW_color-cell.type_shape-batch"),
    list(obj = p_raw, tag = "RAW", color = "batch", shape = NULL,
         title = paste0(prefix, " | RAW VST | color=batch"), label = NULL,
         file = "PCA_RAW_color-batch"),
    
    list(obj = p_bc, tag = "BC", color = "condition", shape = "batch",
         title = paste0(prefix, " | Batch-corrected | color=condition shape=batch"), label = NULL,
         file = "PCA_BC_color-condition_shape-batch"),
    list(obj = p_bc, tag = "BC", color = "cell.type", shape = "batch",
         title = paste0(prefix, " | Batch-corrected | color=cell.type shape=batch"), label = NULL,
         file = "PCA_BC_color-cell.type_shape-batch"),
    list(obj = p_bc, tag = "BC", color = "batch", shape = NULL,
         title = paste0(prefix, " | Batch-corrected | color=batch"), label = NULL,
         file = "PCA_BC_color-batch")
  )
  
  # Export core (no labels)
  for (sp in core_specs) {
    p <- make_pca_plot(
      df = sp$obj$df,
      percentVar = sp$obj$percentVar,
      title = sp$title,
      color_var = sp$color,
      shape_var = sp$shape,
      label_var = sp$label
    )
    save_plot(p, out_dir, sp$file)
  }
  
  # Optional extras: combined only
  if (do_extras) {
    export_combined_extras(p_raw, out_dir, prefix, tag = "RAW")
    export_combined_extras(p_bc,  out_dir, prefix, tag = "BC")
  }
}

# -------------------------------
# 3) Build VST once (blind=TRUE best for structure)
# -------------------------------
dds_tmp <- DESeqDataSetFromMatrix(
  countData = round(as.matrix(counts_sub)),
  colData   = meta_sub,
  design    = ~ 1
)
vsd <- vst(dds_tmp, blind = TRUE)

# Export combined (core + extras requested)
export_small_set(vsd, pca_dir_combined, "TP336 | normal | iN + fibro", do_extras = TRUE)

# -------------------------------
# 4) Export iN-only and fibro-only (core only)
# -------------------------------
meta_iN <- meta_sub %>% filter(cell.type == "iN") %>% droplevels()
counts_iN <- counts_sub[, meta_iN$tube_folder_label]
dds_iN <- DESeqDataSetFromMatrix(round(as.matrix(counts_iN)), meta_iN, design = ~ 1)
vsd_iN <- vst(dds_iN, blind = TRUE)
export_small_set(vsd_iN, pca_dir_iN, "TP336 | normal | iN only", do_extras = FALSE)

meta_fib <- meta_sub %>% filter(cell.type == "fibroblast") %>% droplevels()
counts_fib <- counts_sub[, meta_fib$tube_folder_label]
dds_fib <- DESeqDataSetFromMatrix(round(as.matrix(counts_fib)), meta_fib, design = ~ 1)
vsd_fib <- vst(dds_fib, blind = TRUE)
export_small_set(vsd_fib, pca_dir_fib, "TP336 | normal | fibro only", do_extras = FALSE)

cat("\nSaved PCA outputs to:\n", pca_root, "\n")

#build combined metadata and counts files
# ============================================================
# Build combined counts + combined metadata (iN + fibro)
# ============================================================

stopifnot(exists("counts_iN"), exists("counts_fib"))
stopifnot(exists("meta_iN"), exists("meta_fib"))

# Ensure gene rows align (same gene_id order)
common_genes <- intersect(rownames(counts_iN), rownames(counts_fib))
counts_iN2   <- counts_iN[common_genes, , drop = FALSE]
counts_fib2  <- counts_fib[common_genes, , drop = FALSE]

# Combine counts (columns = samples)
counts_combined <- cbind(counts_iN2, counts_fib2)

# Combine metadata
meta_combined <- dplyr::bind_rows(meta_iN, meta_fib)

# Reorder metadata to match counts columns
meta_combined <- meta_combined[match(colnames(counts_combined), meta_combined$tube_folder_label), ]
stopifnot(all(meta_combined$tube_folder_label == colnames(counts_combined)))

# (Optional but recommended) enforce factors for DESeq design
meta_combined <- meta_combined %>%
  mutate(
    batch     = factor(batch),
    condition = factor(condition),
    cell.type = factor(cell.type)
  ) %>%
  droplevels()

# Write files
out_counts_path <- file.path(getwd(), "salmon.merged.gene_counts_COMBINED_iN_fibro.tsv")
out_meta_path   <- file.path(getwd(), "J_series_metadata_COMBINED_iN_fibro_TP336_normal.csv")

readr::write_tsv(
  tibble::tibble(gene_id = rownames(counts_combined)) %>%
    dplyr::bind_cols(as.data.frame(counts_combined)),
  out_counts_path
)

write.csv(meta_combined, out_meta_path, row.names = FALSE)

cat("Wrote:\n", out_counts_path, "\n", out_meta_path, "\n")


####filtering and deseq and shrink

library(DESeq2)
library(apeglm)

prefilter_dds <- function(dds, min_count = 5, min_samples = 9) {
  keep <- rowSums(counts(dds) >= min_count) >= min_samples
  dds <- dds[keep, ]
  dds <- dds[rowSums(counts(dds)) > 0, ]
  dds
}


# Fit + shrink safely (no guessing coef names)
fit_and_shrink <- function(dds,
                           contrast = NULL,
                           coef_name = NULL,
                           shrink_type = "apeglm") {
  
  dds <- DESeq(dds)
  
  # Get unshrunken results
  if (!is.null(contrast)) {
    res <- results(dds, contrast = contrast)
  } else if (!is.null(coef_name)) {
    res <- results(dds, name = coef_name)
  } else {
    stop("Provide either 'contrast' or 'coef_name'")
  }
  
  # Pick coef for shrinkage
  if (is.null(coef_name)) {
    # For contrast-based results, we need the matching coefficient name
    # Most of the time this is "condition_IR_vs_CTL", but we’ll infer it:
    rn <- resultsNames(dds)
    if ("condition_IR_vs_CTL" %in% rn) {
      coef_name <- "condition_IR_vs_CTL"
    } else {
      stop("Could not infer coef_name automatically. Available: ", paste(rn, collapse = ", "))
    }
  } else {
    # Validate coef exists
    rn <- resultsNames(dds)
    if (!coef_name %in% rn) {
      stop("coef_name not found in resultsNames(dds). Available: ", paste(rn, collapse = ", "))
    }
  }
  
  # Shrink
  res_shr <- lfcShrink(dds, coef = coef_name, res = res, type = shrink_type)
  
  list(dds = dds, res = res, res_shr = res_shr, coef = coef_name, results_names = resultsNames(dds))
}


#iN only deseq
dds_iN <- DESeqDataSetFromMatrix(
  countData = round(as.matrix(counts_iN)),
  colData   = meta_iN,
  design    = ~ batch + condition
)

dds_iN <- prefilter_dds(dds_iN, min_count = 5, min_samples = 9)
dds_iN <- DESeq(dds_iN)

res_iN <- results(dds_iN, contrast = c("condition", "IR", "CTL"))
res_iN_shrunk <- lfcShrink(dds_iN, coef = "condition_IR_vs_CTL", res = res_iN, type = "apeglm")
summary(res_iN_shrunk)




#fibro only deseq
dds_fib <- DESeqDataSetFromMatrix(
  countData = round(as.matrix(counts_fib)),
  colData   = meta_fib,
  design    = ~ batch + condition
)

dds_fib <- prefilter_dds(dds_fib, min_count = 5, min_samples = 6)
dds_fib <- DESeq(dds_fib)

res_fib <- results(dds_fib, contrast = c("condition", "IR", "CTL"))
res_fib_shrunk <- lfcShrink(dds_fib, coef = "condition_IR_vs_CTL", res = res_fib, type = "apeglm")
summary(res_fib_shrunk)




#combined interaction model
dds_int <- DESeqDataSetFromMatrix(
  countData = round(as.matrix(counts_combined)),
  colData   = meta_combined,
  design    = ~ batch + cell.type * condition
)

dds_int <- prefilter_dds(dds_int, min_count = 5, min_samples = 9)
dds_int <- DESeq(dds_int)

# shared (averaged) IR effect
res_shared_IR <- results(dds_int, name = "condition_IR_vs_CTL")
res_shared_IR_shrunk <- lfcShrink(dds_int, coef = "condition_IR_vs_CTL", res = res_shared_IR, type = "apeglm")

# interaction term name (difference-in-differences)
rn <- resultsNames(dds_int)
int_name <- rn[grepl("cell.type.*conditionIR", rn)]
stopifnot(length(int_name) == 1)

res_interaction_iN_vs_fib <- results(dds_int, name = int_name)
res_interaction_iN_vs_fib_shrunk <- lfcShrink(dds_int, coef = int_name, res = res_interaction_iN_vs_fib, type = "apeglm")

cat("Interaction coef name:", int_name, "\n")
summary(res_interaction_iN_vs_fib_shrunk)

# ------------------------------------------------------------
# Convert interaction from (fibro - iN) to (iN - fibro)
# ------------------------------------------------------------
res_interaction_iN_minus_fib_shrunk <- res_interaction_iN_vs_fib_shrunk

# flip sign for effect-size-like columns
res_interaction_iN_minus_fib_shrunk$log2FoldChange <- -res_interaction_iN_minus_fib_shrunk$log2FoldChange

# flip Wald stat too (if present; usually is)
if ("stat" %in% colnames(as.data.frame(res_interaction_iN_minus_fib_shrunk))) {
  res_interaction_iN_minus_fib_shrunk$stat <- -res_interaction_iN_minus_fib_shrunk$stat
}

# pvalue / padj DO NOT change (they are symmetric to sign)
# res_interaction_iN_minus_fib_shrunk$pvalue unchanged
# res_interaction_iN_minus_fib_shrunk$padj unchanged

cat("Made flipped interaction: (IR-CTL)_iN - (IR-CTL)_fibro\n")
summary(res_interaction_iN_minus_fib_shrunk)




# ============================================================
# EXPORT: DESeq2 tables + DEG lists into stable folders
# ============================================================

library(dplyr)
library(tibble)

results_root <- file.path(getwd(), "results_iNs_vs_fibros")
dir.create(results_root, recursive = TRUE, showWarnings = FALSE)

mk <- function(...) dir.create(file.path(...), recursive = TRUE, showWarnings = FALSE)

res_to_df <- function(res, gene_annot = NULL) {
  df <- as.data.frame(res) %>% rownames_to_column("gene_id")
  if (!is.null(gene_annot)) {
    df <- df %>%
      left_join(gene_annot, by = "gene_id") %>%
      relocate(gene_name, .after = gene_id)
  }
  df
}

write_deg_bundle <- function(df, out_base, prefix,
                             padj_cutoff = 0.05, lfc_cutoff = 0) {
  
  tables_dir     <- file.path(out_base, "tables")
  deg_tables_dir <- file.path(out_base, "deg_tables")
  deg_lists_dir  <- file.path(out_base, "deg_lists")
  mk(tables_dir); mk(deg_tables_dir); mk(deg_lists_dir)
  
  df_full <- df %>% arrange(padj, pvalue)
  write.csv(df_full, file.path(tables_dir, paste0(prefix, "_ALL.csv")), row.names = FALSE)
  
  df_sig <- df_full %>%
    filter(!is.na(padj), padj < padj_cutoff) %>%
    filter(!is.na(log2FoldChange), abs(log2FoldChange) > lfc_cutoff)
  
  write.csv(df_sig,
            file.path(deg_tables_dir,
                      paste0(prefix, "_SIG_padj", padj_cutoff, "_lfc", lfc_cutoff, ".csv")),
            row.names = FALSE)
  
  cols_for_list <- intersect(c("gene_id", "gene_name"), colnames(df_sig))
  if (length(cols_for_list) == 0) cols_for_list <- "gene_id"
  
  df_up <- df_sig %>% filter(log2FoldChange > 0)
  df_dn <- df_sig %>% filter(log2FoldChange < 0)
  
  write.csv(df_up[, cols_for_list, drop = FALSE],
            file.path(deg_lists_dir,
                      paste0(prefix, "_UP_padj", padj_cutoff, "_lfc", lfc_cutoff, ".csv")),
            row.names = FALSE)
  
  write.csv(df_dn[, cols_for_list, drop = FALSE],
            file.path(deg_lists_dir,
                      paste0(prefix, "_DOWN_padj", padj_cutoff, "_lfc", lfc_cutoff, ".csv")),
            row.names = FALSE)
  
  invisible(list(full=df_full, sig=df_sig, up=df_up, down=df_dn))
}

# README once
mk(results_root, "DEGs")
readme_path <- file.path(results_root, "DEGs", "README.txt")
if (!file.exists(readme_path)) {
  writeLines(c(
    "DEGs folder guide:",
    "- iN/IR_vs_CTL: IR vs CTL within iNs (design ~ batch + condition)",
    "- fibro/IR_vs_CTL: IR vs CTL within fibroblasts (design ~ batch + condition)",
    "- interaction/shared_IR_effect: shared condition effect across cell types (from ~ batch + cell.type*condition)",
    "- interaction/iN_vs_fibro_interaction: differential response term ( (IR-CTL)_iN - (IR-CTL)_fibro )",
    "",
    "All outputs here use LFC-shrunk results (apeglm) for log2FoldChange.",
    "padj/pvalue columns are used for thresholding."
  ), readme_path)
}

# Base dirs
base_iN   <- file.path(results_root, "DEGs", "iN", "IR_vs_CTL")
base_fib  <- file.path(results_root, "DEGs", "fibro", "IR_vs_CTL")
base_sh   <- file.path(results_root, "DEGs", "interaction", "shared_IR_effect")
base_int  <- file.path(results_root, "DEGs", "interaction", "iN_minus_fibro_interaction")

# Convert + annotate (SHRUNK objects)
df_iN  <- res_to_df(res_iN_shrunk, gene_annot)
df_fib <- res_to_df(res_fib_shrunk, gene_annot)
df_sh  <- res_to_df(res_shared_IR_shrunk, gene_annot)
df_int <- res_to_df(res_interaction_iN_minus_fib_shrunk, gene_annot)

# Write bundles
write_deg_bundle(df_iN,  base_iN,  "iN_IR_vs_CTL",              padj_cutoff = 0.05, lfc_cutoff = 0)
write_deg_bundle(df_fib, base_fib, "fibro_IR_vs_CTL",           padj_cutoff = 0.05, lfc_cutoff = 0)
write_deg_bundle(df_sh,  base_sh,  "shared_IR_effect",          padj_cutoff = 0.05, lfc_cutoff = 0)
write_deg_bundle(df_int, base_int, "interaction_iN_minus_fibro",   padj_cutoff = 0.05, lfc_cutoff = 0)

cat("\nWrote DEG outputs under:\n", file.path(results_root, "DEGs"), "\n")



#volcano plot loop

library(ggplot2)
library(dplyr)
library(tibble)
library(ggrepel)

# ----------------------------
# Volcano plot function (style)
# ----------------------------
make_volcano_style <- function(df,
                               title,
                               out_png,
                               p_cut = 0.05,
                               lfc_cut = 0.5,
                               label_n = 10,
                               xlim = c(-5, 5)) {
  
  stopifnot(all(c("log2FoldChange", "padj") %in% colnames(df)))
  
  # handle padj == 0 safely
  pvals <- df$padj
  pvals[pvals == 0] <- .Machine$double.xmin
  
  plot_df <- df %>%
    mutate(
      p_to_plot = pvals,
      neglog10p = -log10(p_to_plot),
      sig_class = case_when(
        !is.na(p_to_plot) & p_to_plot < p_cut & log2FoldChange <= -lfc_cut ~ "Down",
        !is.na(p_to_plot) & p_to_plot < p_cut & log2FoldChange >=  lfc_cut ~ "Up",
        TRUE ~ "Not Sig"
      ),
      label = if ("gene_label" %in% colnames(df)) gene_label else NA_character_
    )
  
  label_df <- plot_df %>%
    filter(sig_class != "Not Sig", !is.na(p_to_plot)) %>%
    arrange(p_to_plot) %>%
    head(label_n)
  
  p <- ggplot(plot_df, aes(x = log2FoldChange, y = neglog10p, color = sig_class)) +
    geom_point(size = 2, alpha = 0.9) +
    scale_color_manual(values = c(
      "Down" = "dodgerblue3",
      "Not Sig" = "grey75",
      "Up" = "firebrick3"
    )) +
    labs(title = title, x = "log2FC (apeglm-shrunk)", y = "-log10(padj)") +
    theme_classic(base_size = 12) +
    theme(
      legend.title = element_blank(),
      plot.title = element_text(face = "bold")
    ) +
    ggrepel::geom_text_repel(
      data = label_df,
      aes(label = label),
      size = 6.25,
      show.legend = FALSE,
      max.overlaps = 50
    ) +
    coord_cartesian(xlim = xlim)
  
  # cfg$out_dir is your plot_root
  save_plot_dual(
    p = p,
    plot_root = dirname(out_png),              # or just cfg$out_dir
    filename_base = tools::file_path_sans_ext(basename(out_png)),
    width = 7.5, height = 6.5, dpi = 300
  )
  
  p
}

# ----------------------------
# Figure-friendly gene labels
#   - prefer gene_name
#   - do not show ENSG IDs on figures
# ----------------------------
clean_gene_label <- function(gene_name, gene_id) {
  out <- ifelse(!is.na(gene_name) & gene_name != "", gene_name, NA_character_)
  out[grepl("^ENSG", out)] <- NA_character_
  out
}

# ----------------------------
# Build annotated result df
# ----------------------------
res_to_annot_df <- function(res_shrunk, gene_annot) {
  as.data.frame(res_shrunk) %>%
    rownames_to_column("gene_id") %>%
    left_join(gene_annot, by = "gene_id") %>%
    mutate(gene_label = clean_gene_label(gene_name, gene_id)) %>%
    filter(!is.na(log2FoldChange), !is.na(padj))
}

# ----------------------------
# Volcano configs (3 analyses)
# ----------------------------
volcano_configs <- list(
  list(
    key = "iN",
    res = res_iN_shrunk,
    out_dir = file.path(getwd(), "results_iNs_vs_fibros", "volcano", "iN", "IR_vs_CTL"),
    title = "iNs | Normal | TP336 | IR vs CTL"
  ),
  list(
    key = "fibro",
    res = res_fib_shrunk,
    out_dir = file.path(getwd(), "results_iNs_vs_fibros", "volcano", "fibro", "IR_vs_CTL"),
    title = "Fibroblasts | Normal | TP336 | IR vs CTL"
  ),
  list(
    key = "interaction",
    res = res_interaction_iN_minus_fib_shrunk,
    out_dir = file.path(getwd(), "results_iNs_vs_fibros", "volcano", "interaction", "iN_vs_fibro_IR_response"),
    title = "Interaction | (IR-CTL) iN - (IR-CTL) fibro (difference-in-differences)"
  )
)

# ----------------------------
# Run loop
# ----------------------------
for (cfg in volcano_configs) {
  dir.create(cfg$out_dir, recursive = TRUE, showWarnings = FALSE)
  
  df <- res_to_annot_df(cfg$res, gene_annot)
  
  out_png <- file.path(cfg$out_dir, paste0("Volcano_", cfg$key, "_cap-5_5.png"))
  
  make_volcano_style(
    df = df,
    title = cfg$title,
    out_png = out_png,
    p_cut = 0.05,
    lfc_cut = 0.5,
    label_n = 10,
    xlim = c(-5, 5)
  )
  
  cat("Saved volcano:", out_png, "\n")
}



#figuring out how many unique donors are in each group
library(dplyr)

meta %>%
  filter(
    timepoint == 336,
    disease == "normal",
    cell.type %in% c("iN", "fibroblast")
  ) %>%
  group_by(cell.type, condition) %>%
  summarise(
    n_donors = n_distinct(cell_label),
    .groups = "drop"
  )


#go and kegg enrichment
# =========================================================
# Enrichment analysis (GO BP + KEGG) with bubble plots
#   - UP = red palette, DOWN = blue palette
#   - ordered by Count (most at top)
#   - CSV output for all pathways
# =========================================================

# =========================================================
# Loop: GO BP + KEGG enrichment (UP/DOWN) for:
#   1) iN IR vs CTL
#   2) fibro IR vs CTL
#   3) interaction: (IR-CTL)iN - (IR-CTL)fibro
#
# Uses: res_iN_shrunk, res_fib_shrunk, res_interaction_iN_minus_fib_shrunk, gene_annot
# Writes CSV + bubble plots into:
#   results_iNs_vs_fibros/enrichment/<analysis_key>/
# =========================================================

library(dplyr)
library(tibble)
library(clusterProfiler)
library(org.Hs.eg.db)
library(ggplot2)
library(stringr)

# ----------------------------
# Thresholds
# ----------------------------
padj_cut <- 0.05
lfc_cut  <- 0.5
showCategory <- 10

# ----------------------------
# Helpers
# ----------------------------
res_to_annot_df <- function(res_shrunk, gene_annot) {
  as.data.frame(res_shrunk) %>%
    rownames_to_column("gene_id") %>%
    left_join(gene_annot, by = "gene_id") %>%
    mutate(gene_symbol = gene_name) %>%
    filter(!is.na(log2FoldChange), !is.na(padj))
}

geneRatio_to_numeric <- function(x) {
  sapply(strsplit(as.character(x), "/"),
         function(z) as.numeric(z[1]) / as.numeric(z[2]))
}

palette_by_direction <- function(direction = c("UP", "DOWN")) {
  direction <- match.arg(direction)
  if (direction == "UP") list(low = "#FEE0D2", high = "#99000D")
  else list(low = "#DEEBF7", high = "#08519C")
}

bubble_enrich <- function(enrich_obj, title, direction,
                          showCategory = 20, wrap_width = 40) {
  df <- as.data.frame(enrich_obj)
  if (nrow(df) == 0) return(NULL)
  
  df <- df[order(df$p.adjust), ]
  df <- head(df, showCategory)
  df <- df[order(df$Count, decreasing = TRUE), ]
  
  df$GeneRatio_num <- geneRatio_to_numeric(df$GeneRatio)
  df$Description_wrapped <- str_wrap(df$Description, wrap_width)
  df$Description_wrapped <- factor(df$Description_wrapped, levels = rev(df$Description_wrapped))
  
  pal <- palette_by_direction(direction)
  
  ggplot(df, aes(GeneRatio_num, Description_wrapped)) +
    geom_point(aes(size = Count, color = p.adjust), alpha = 0.9) +
    scale_color_gradient(name = "p.adjust", trans = "log10", low = pal$low, high = pal$high) +
    scale_size_continuous(name = "Count") +
    labs(x = "GeneRatio", y = NULL, title = title) +
    theme_bw() +
    theme(
      plot.title = element_text(face = "bold", size = 20),
      axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 16),
      axis.text.y = element_text(size = 16),
      axis.title = element_text(size = 12),
      legend.title = element_text(size = 12),
      legend.text = element_text(size = 12),
      panel.grid.major = element_line(color = "grey85"),
      panel.grid.minor = element_blank()
    )
}

sym_to_entrez <- function(symbols) {
  df <- bitr(symbols, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
  unique(df$ENTREZID)
}

# Safe wrapper: return empty result if no genes
run_go_bp <- function(genes, universe, suffix, out_dir, title_prefix, showCategory = 20) {
  if (length(genes) < 3) {
    message("Skipping GO BP ", suffix, " (too few genes: ", length(genes), ")")
    return(list(result = NULL, plot = NULL))
  }
  
  ego <- enrichGO(
    gene          = genes,
    universe      = universe,
    OrgDb         = org.Hs.eg.db,
    keyType       = "SYMBOL",
    ont           = "BP",
    pAdjustMethod = "BH",
    qvalueCutoff  = 0.05,
    readable      = TRUE
  )
  
  write.csv(as.data.frame(ego),
            file = file.path(out_dir, paste0("GO_BP_", suffix, ".csv")),
            row.names = FALSE)
  
  p <- bubble_enrich(
    ego,
    title = paste0(title_prefix, " | GO BP (", suffix, ")"),
    direction = suffix,
    showCategory = showCategory
  )
  
  if (!is.null(p)) {
    save_plot_dual(
      p = p,
      plot_root = out_dir,
      filename_base = paste0("GO_BP_", suffix, "_bubble"),
      width = 10,
      height = 0.35 * min(showCategory, nrow(as.data.frame(ego))) + 2,
      dpi = 300
    )
    
  }
  
  list(result = ego, plot = p)
}

run_kegg <- function(genes_entrez, universe_entrez, suffix, out_dir, title_prefix, showCategory = 20) {
  if (length(genes_entrez) < 3) {
    message("Skipping KEGG ", suffix, " (too few genes: ", length(genes_entrez), ")")
    return(list(result = NULL, plot = NULL))
  }
  
  ekk <- enrichKEGG(
    gene          = genes_entrez,
    universe      = universe_entrez,
    organism      = "hsa",
    pAdjustMethod = "BH",
    qvalueCutoff  = 0.05
  )
  
  write.csv(as.data.frame(ekk),
            file = file.path(out_dir, paste0("KEGG_", suffix, ".csv")),
            row.names = FALSE)
  
  p <- bubble_enrich(
    ekk,
    title = paste0(title_prefix, " | KEGG (", suffix, ")"),
    direction = suffix,
    showCategory = showCategory
  )
  
  if (!is.null(p)) {
    save_plot_dual(
      p = p,
      plot_root = out_dir,
      filename_base = paste0("KEGG_", suffix, "_bubble"),
      width = 10,
      height = 0.35 * min(showCategory, nrow(as.data.frame(ekk))) + 2,
      dpi = 300
    )
    
  }
  
  list(result = ekk, plot = p)
}

# ----------------------------
# Configs (3 analyses)
# ----------------------------
results_root <- file.path(getwd(), "results_iNs_vs_fibros", "enrichment")

enrich_configs <- list(
  list(
    key = "iN_IR_vs_CTL",
    res = res_iN_shrunk,
    title = "iNs | IR vs CTL"
  ),
  list(
    key = "fibro_IR_vs_CTL",
    res = res_fib_shrunk,
    title = "Fibroblasts | IR vs CTL"
  ),
  list(
    key = "interaction_iN_minus_fibro",
    res = res_interaction_iN_minus_fib_shrunk,
    title = "Interaction | (IR-CTL)iN - (IR-CTL)fibro"
  )
)

# ----------------------------
# Loop
# ----------------------------
for (cfg in enrich_configs) {
  
  out_dir <- file.path(results_root, cfg$key)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  
  df <- res_to_annot_df(cfg$res, gene_annot)
  
  sig <- df %>%
    filter(padj < padj_cut, abs(log2FoldChange) > lfc_cut) %>%
    arrange(padj)
  
  up   <- sig %>% filter(log2FoldChange > 0)
  down <- sig %>% filter(log2FoldChange < 0)
  
  genes_up_symbols   <- unique(na.omit(up$gene_symbol))
  genes_down_symbols <- unique(na.omit(down$gene_symbol))
  bg_symbols         <- unique(na.omit(df$gene_symbol))
  
  # GO BP (SYMBOL-based)
  go_up   <- run_go_bp(genes_up_symbols,   bg_symbols, "UP",   out_dir, cfg$title, showCategory = showCategory)
  go_down <- run_go_bp(genes_down_symbols, bg_symbols, "DOWN", out_dir, cfg$title, showCategory = showCategory)
  
  # KEGG (ENTREZ-based)
  up_entrez   <- sym_to_entrez(genes_up_symbols)
  down_entrez <- sym_to_entrez(genes_down_symbols)
  bg_entrez   <- sym_to_entrez(bg_symbols)
  
  kegg_up   <- run_kegg(up_entrez,   bg_entrez, "UP",   out_dir, cfg$title, showCategory = showCategory)
  kegg_down <- run_kegg(down_entrez, bg_entrez, "DOWN", out_dir, cfg$title, showCategory = showCategory)
  
  cat("Wrote enrichment outputs to:", out_dir, "\n")
}


#venns comparing to senescence associated genesets
# =========================================================
# Venn diagrams (2-set AND 3-set) for:
#   - iN UP/DOWN DEGs (IR vs CTL) vs each geneset (2-set)
#   - fibro UP/DOWN DEGs (IR vs CTL) vs each geneset (2-set)
#   - iN UP/DOWN DEGs vs SenMayo vs WP3391_SASP (3-set)
#   - fibro UP/DOWN DEGs vs SenMayo vs WP3391_SASP (3-set)
#
# Uses:
#   res_iN_shrunk, res_fib_shrunk, gene_annot
# Reads:
#   <wd>/genesets/SenMayo_Geneset.csv
#   <wd>/genesets/WP3391_SASP_HGNC.csv
#
# Output:
#   results_iNs_vs_fibros/genesets/Venn/<celltype>/<geneset>/<UP|DOWN>/ (2-set)
#   results_iNs_vs_fibros/genesets/Venn/<celltype>/TRIPLE/<UP|DOWN>/   (3-set)
#
# NOTE: DEG sets are SIGNIFICANT ONLY:
#   padj < p_cut AND abs(log2FC) >= lfc_cut (direction-specific)
# =========================================================

library(dplyr)
library(readr)
library(tibble)
library(ggplot2)
library(ggvenn)
library(stringr)

# ----------------------------
# Thresholds (match volcano)
# ----------------------------
p_cut   <- 0.05
lfc_cut <- 0.5

# ----------------------------
# Paths
# ----------------------------
geneset_dir <- file.path(getwd(), "genesets")
venn_root   <- file.path(getwd(), "results_iNs_vs_fibros", "genesets", "Venn")
dir.create(venn_root, recursive = TRUE, showWarnings = FALSE)

# ----------------------------
# Read genesets (robust)
# ----------------------------
read_geneset <- function(path) {
  gs <- readr::read_csv(path, show_col_types = FALSE)
  
  candidates <- c("gene", "Gene", "gene_symbol", "symbol", "hgnc_symbol", "HGNC", "genes")
  col <- candidates[candidates %in% colnames(gs)][1]
  if (is.na(col)) col <- colnames(gs)[1]
  
  vec <- as.character(gs[[col]])
  vec <- vec[!is.na(vec) & vec != ""]
  unique(vec)
}

genesets <- list(
  SenMayo     = read_geneset(file.path(geneset_dir, "SenMayo_Geneset.csv")),
  WP3391_SASP = read_geneset(file.path(geneset_dir, "WP3391_SASP_HGNC.csv"))
)

# ----------------------------
# DEG helper for geneset overlap
#   - returns a SYMBOL-only DEG set (HGNC symbols)
#   - plus the filtered DEG table for exporting overlap mappings
# ----------------------------
get_deg_symbols_and_table <- function(res,
                                      gene_annot,
                                      direction = c("up", "down"),
                                      p_col = "padj",
                                      p_cut = 0.05,
                                      lfc_cut = 0.5) {
  direction <- match.arg(direction)
  
  stopifnot(!is.null(gene_annot))
  stopifnot(all(c("gene_id", "gene_name") %in% colnames(gene_annot)))
  
  df <- as.data.frame(res) %>%
    tibble::rownames_to_column("gene_id") %>%
    left_join(gene_annot, by = "gene_id") %>%
    mutate(gene_symbol = na_if(as.character(gene_name), ""))
  
  df <- df %>%
    filter(
      !is.na(.data[[p_col]]),
      .data[[p_col]] < p_cut,
      !is.na(log2FoldChange)
    )
  
  if (direction == "up") {
    df <- df %>% filter(log2FoldChange >= lfc_cut)
  } else {
    df <- df %>% filter(log2FoldChange <= -lfc_cut)
  }
  
  # SYMBOL-only set for venn/intersections with genesets
  deg_symbols <- df %>%
    filter(!is.na(gene_symbol)) %>%
    distinct(gene_symbol) %>%
    pull(gene_symbol) %>%
    unique()
  
  list(symbols = deg_symbols, table = df)
}

# ----------------------------
# Venn plot helpers
# ----------------------------
make_ggvenn2 <- function(A, B,
                         A_name = "DEGs", B_name = "Gene set",
                         fill = c("#b2182b", "#f4a6a6"),
                         title = "") {
  venn_data <- setNames(list(unique(A), unique(B)), c(A_name, B_name))
  
  ggvenn(
    data = venn_data,
    fill_color = fill,
    stroke_size = 0.6,
    set_name_size = 5,
    text_size = 4,
    show_percentage = TRUE,
    show_elements = FALSE
  ) +
    ggtitle(title) +
    theme_void(base_size = 12) +
    theme(
      plot.title = element_text(face = "bold", size = 13, hjust = 0.5),
      plot.margin = margin(8, 8, 8, 8)
    )
}

make_ggvenn3 <- function(A, B, C,
                         A_name = "DEGs",
                         B_name = "GeneSet1",
                         C_name = "GeneSet2",
                         fill = c("#bdbdbd", "#f4a6a6", "#b2df8a"),
                         title = "") {
  venn_data <- setNames(list(unique(A), unique(B), unique(C)), c(A_name, B_name, C_name))
  
  ggvenn(
    data = venn_data,
    fill_color = fill,
    stroke_size = 0.6,
    set_name_size = 5,
    text_size = 4,
    show_percentage = TRUE,
    show_elements = FALSE
  ) +
    ggtitle(title) +
    theme_void(base_size = 12) +
    theme(
      plot.title = element_text(face = "bold", size = 13, hjust = 0.5),
      plot.margin = margin(8, 8, 8, 8)
    )
}

# ----------------------------
# Analyses to run (shrunk results)
# ----------------------------
analyses <- list(
  list(key = "iN",    res = res_iN_shrunk),
  list(key = "fibro", res = res_fib_shrunk)
)

master_counts <- list()

# ----------------------------
# MAIN LOOP: 2-set AND 3-set
#   Key change: overlaps are SYMBOL-space and exported explicitly
# ----------------------------
for (an in analyses) {
  
  deg_up_obj   <- get_deg_symbols_and_table(an$res, gene_annot, "up",   p_cut = p_cut, lfc_cut = lfc_cut)
  deg_down_obj <- get_deg_symbols_and_table(an$res, gene_annot, "down", p_cut = p_cut, lfc_cut = lfc_cut)
  
  deg_up_symbols   <- deg_up_obj$symbols
  deg_down_symbols <- deg_down_obj$symbols
  
  # ------------------------
  # 2-set Venns (DEGs vs each geneset)
  # ------------------------
  for (gs_name in names(genesets)) {
    
    gs <- unique(as.character(genesets[[gs_name]]))
    
    for (dir in c("UP", "DOWN")) {
      
      deg_symbols <- if (dir == "UP") deg_up_symbols else deg_down_symbols
      deg_table   <- if (dir == "UP") deg_up_obj$table else deg_down_obj$table
      
      out_dir <- file.path(venn_root, an$key, gs_name, dir)
      dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
      
      # THE THING YOU WANT:
      # overlap = genes in BOTH (intersection)
      overlap_symbols <- intersect(deg_symbols, gs)
      
      # Optional: union (not required, but sometimes useful)
      union_symbols <- union(deg_symbols, gs)
      
      # --------------------
      # Export EXACT overlap genes (intersection) — symbols only
      # --------------------
      write_csv(tibble(gene_symbol = overlap_symbols),
                file.path(out_dir, paste0("INTERSECTION_", dir, "_", an$key, "_x_", gs_name, "_SYMBOLS_ONLY.csv")))
      
      # Also export the overlap as a table mapping back to Ensembl IDs + stats
      # (only includes DEGs that had gene_symbol, by construction)
      overlap_table <- deg_table %>%
        filter(!is.na(gene_symbol), gene_symbol %in% overlap_symbols) %>%
        arrange(padj, pvalue)
      
      write_csv(overlap_table,
                file.path(out_dir, paste0("INTERSECTION_", dir, "_", an$key, "_x_", gs_name, "_MAPPED_TABLE.csv")))
      
      # (Optional) export the DEG symbols and geneset symbols for reference
      write_csv(tibble(gene_symbol = deg_symbols),
                file.path(out_dir, paste0("DEG_", dir, "_", an$key, "_SYMBOLS.csv")))
      write_csv(tibble(gene_symbol = gs),
                file.path(out_dir, paste0("GENESET_", gs_name, "_SYMBOLS.csv")))
      
      # (Optional) export union if you still want it
      write_csv(tibble(gene_symbol = union_symbols),
                file.path(out_dir, paste0("UNION_", dir, "_", an$key, "_plus_", gs_name, "_SYMBOLS.csv")))
      
      # Counts summary
      counts_tbl <- tibble(
        celltype   = an$key,
        geneset    = gs_name,
        direction  = dir,
        n_deg_sym  = length(deg_symbols),
        n_gs       = length(gs),
        n_overlap  = length(overlap_symbols),
        n_union    = length(union_symbols)
      )
      write_csv(counts_tbl, file.path(out_dir, "counts.csv"))
      master_counts[[paste(an$key, gs_name, dir, sep = "_")]] <- counts_tbl
      
      # Plot
      fill_cols <- if (dir == "UP") c("#b2182b", "#f4a6a6") else c("#08519c", "#bdd7e7")
      
      p2 <- make_ggvenn2(
        deg_symbols, gs,
        A_name = paste0(an$key, " ", dir, " DEGs (symbols)"),
        B_name = gs_name,
        fill = fill_cols,
        title = paste0(an$key, " ", dir, " DEGs vs ", gs_name, " | IR vs CTL")
      )
      
      save_plot_dual(p2, out_dir, "Venn_2set", width = 6, height = 5, dpi = 300)
    }
  }
  
  # ------------------------
  # 3-set Venns (DEGs vs BOTH genesets together)
  #   Also export the 3-way intersection explicitly
  # ------------------------
  stopifnot(all(c("SenMayo", "WP3391_SASP") %in% names(genesets)))
  
  gs1_name <- "SenMayo"
  gs2_name <- "WP3391_SASP"
  gs1 <- unique(as.character(genesets[[gs1_name]]))
  gs2 <- unique(as.character(genesets[[gs2_name]]))
  
  for (dir in c("UP", "DOWN")) {
    
    deg_symbols <- if (dir == "UP") deg_up_symbols else deg_down_symbols
    
    out_dir <- file.path(venn_root, an$key, "TRIPLE", dir)
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    
    # Useful explicit gene lists:
    # - DEGs ∩ (gs1 ∪ gs2): “hits any”
    hits_any <- intersect(deg_symbols, union(gs1, gs2))
    # - DEGs ∩ gs1 only
    hits_gs1 <- intersect(deg_symbols, gs1)
    # - DEGs ∩ gs2 only
    hits_gs2 <- intersect(deg_symbols, gs2)
    # - DEGs ∩ gs1 ∩ gs2 (3-way intersection)
    hits_both <- intersect(deg_symbols, intersect(gs1, gs2))
    
    write_csv(tibble(gene_symbol = hits_any),
              file.path(out_dir, paste0("INTERSECTION_", dir, "_", an$key, "_x_ANYGENESET_SYMBOLS.csv")))
    write_csv(tibble(gene_symbol = hits_gs1),
              file.path(out_dir, paste0("INTERSECTION_", dir, "_", an$key, "_x_", gs1_name, "_SYMBOLS.csv")))
    write_csv(tibble(gene_symbol = hits_gs2),
              file.path(out_dir, paste0("INTERSECTION_", dir, "_", an$key, "_x_", gs2_name, "_SYMBOLS.csv")))
    write_csv(tibble(gene_symbol = hits_both),
              file.path(out_dir, paste0("INTERSECTION_", dir, "_", an$key, "_x_", gs1_name, "_x_", gs2_name, "_3WAY_SYMBOLS.csv")))
    
    # Plot colors
    fill3 <- if (dir == "UP") c("#bdbdbd", "#f4a6a6", "#fdd0a2") else c("#bdbdbd", "#bdd7e7", "#c6dbef")
    
    p3 <- make_ggvenn3(
      A = deg_symbols, B = gs1, C = gs2,
      A_name = paste0(an$key, " ", dir, " DEGs (symbols)"),
      B_name = gs1_name,
      C_name = gs2_name,
      fill   = fill3,
      title  = paste0(an$key, " ", dir, " DEGs vs ", gs1_name, " vs ", gs2_name, " | IR vs CTL")
    )
    
    save_plot_dual(p3, out_dir, paste0("Venn_3set_", an$key, "_", dir),
                   width = 7, height = 6, dpi = 300)
    
  }
}

# Master summary across everything
if (length(master_counts) > 0) {
  master_tbl <- bind_rows(master_counts)
  write_csv(master_tbl, file.path(venn_root, "venn_counts_summary_ALL.csv"))
}

cat("\nAll 2-set + 3-set Venns saved under:\n", venn_root, "\n")

# =========================================================
# Direct Venns: iN vs fibro DEGs
#   - one Venn for UP DEGs
#   - one Venn for DOWN DEGs
# =========================================================

direct_venn_root <- file.path(venn_root, "iN_vs_fibro_direct")
dir.create(direct_venn_root, recursive = TRUE, showWarnings = FALSE)

# Recompute DEG symbol sets using same thresholds as the geneset Venn section
iN_up_obj <- get_deg_symbols_and_table(
  res_iN_shrunk, gene_annot,
  direction = "up",
  p_cut = p_cut,
  lfc_cut = lfc_cut
)

iN_down_obj <- get_deg_symbols_and_table(
  res_iN_shrunk, gene_annot,
  direction = "down",
  p_cut = p_cut,
  lfc_cut = lfc_cut
)

fibro_up_obj <- get_deg_symbols_and_table(
  res_fib_shrunk, gene_annot,
  direction = "up",
  p_cut = p_cut,
  lfc_cut = lfc_cut
)

fibro_down_obj <- get_deg_symbols_and_table(
  res_fib_shrunk, gene_annot,
  direction = "down",
  p_cut = p_cut,
  lfc_cut = lfc_cut
)

direct_pairs <- list(
  list(
    dir = "UP",
    a_symbols = iN_up_obj$symbols,
    b_symbols = fibro_up_obj$symbols,
    fill = c("#b2182b", "#f4a6a6")
  ),
  list(
    dir = "DOWN",
    a_symbols = iN_down_obj$symbols,
    b_symbols = fibro_down_obj$symbols,
    fill = c("#08519c", "#bdd7e7")
  )
)

direct_counts <- list()

for (cfg in direct_pairs) {
  
  out_dir <- file.path(direct_venn_root, cfg$dir)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  
  overlap_symbols <- intersect(cfg$a_symbols, cfg$b_symbols)
  union_symbols   <- union(cfg$a_symbols, cfg$b_symbols)
  
  # export symbol lists
  write_csv(
    tibble(gene_symbol = cfg$a_symbols),
    file.path(out_dir, paste0("iN_", cfg$dir, "_SYMBOLS.csv"))
  )
  
  write_csv(
    tibble(gene_symbol = cfg$b_symbols),
    file.path(out_dir, paste0("fibro_", cfg$dir, "_SYMBOLS.csv"))
  )
  
  write_csv(
    tibble(gene_symbol = overlap_symbols),
    file.path(out_dir, paste0("INTERSECTION_iN_vs_fibro_", cfg$dir, "_SYMBOLS.csv"))
  )
  
  write_csv(
    tibble(gene_symbol = union_symbols),
    file.path(out_dir, paste0("UNION_iN_plus_fibro_", cfg$dir, "_SYMBOLS.csv"))
  )
  
  # counts summary
  counts_tbl <- tibble(
    direction   = cfg$dir,
    n_iN_deg    = length(cfg$a_symbols),
    n_fibro_deg = length(cfg$b_symbols),
    n_overlap   = length(overlap_symbols),
    n_union     = length(union_symbols)
  )
  
  write_csv(counts_tbl, file.path(out_dir, "counts.csv"))
  direct_counts[[cfg$dir]] <- counts_tbl
  
  # plot
  p_direct <- make_ggvenn2(
    A = cfg$a_symbols,
    B = cfg$b_symbols,
    A_name = paste0("iN ", cfg$dir, " DEGs"),
    B_name = paste0("fibro ", cfg$dir, " DEGs"),
    fill = cfg$fill,
    title = paste0("iN vs fibro ", cfg$dir, " DEGs | IR vs CTL")
  )
  
  save_plot_dual(
    p = p_direct,
    plot_root = out_dir,
    filename_base = paste0("Venn_iN_vs_fibro_", cfg$dir),
    width = 6,
    height = 5,
    dpi = 300
  )
}

write_csv(
  bind_rows(direct_counts),
  file.path(direct_venn_root, "iN_vs_fibro_direct_counts_summary.csv")
)

cat("\nDirect iN-vs-fibro DEG Venns saved under:\n", direct_venn_root, "\n")


#####GSEA which is better for ranking gene lists across others
# ============================================================
# GSEA for custom genesets (SenMayo + WP3391_SASP)
#   - Runs on *ranked* DESeq2 results (shrunk LFC by default)
#   - Outputs: CSV tables + enrichment plots (dotplot + gseaplot)
#   - Runs for: iN + fibro (UP and DOWN interpretation via NES sign)
# ============================================================

library(dplyr)
library(tibble)
library(readr)
library(stringr)
library(clusterProfiler)
library(enrichplot)
library(org.Hs.eg.db)
library(ggplot2)

# ----------------------------
# Paths
# ----------------------------
geneset_dir <- file.path(getwd(), "genesets")
gsea_root   <- file.path(getwd(), "results_iNs_vs_fibros", "genesets", "GSEA")
dir.create(gsea_root, recursive = TRUE, showWarnings = FALSE)

# ----------------------------
# Read genesets (robust)
# ----------------------------
read_geneset <- function(path) {
  gs <- readr::read_csv(path, show_col_types = FALSE)
  candidates <- c("gene", "Gene", "gene_symbol", "symbol", "hgnc_symbol", "HGNC", "genes")
  col <- candidates[candidates %in% colnames(gs)][1]
  if (is.na(col)) col <- colnames(gs)[1]
  vec <- as.character(gs[[col]])
  vec <- vec[!is.na(vec) & vec != ""]
  unique(vec)
}

genesets <- list(
  SenMayo     = read_geneset(file.path(geneset_dir, "SenMayo_Geneset.csv")),
  WP3391_SASP = read_geneset(file.path(geneset_dir, "WP3391_SASP_HGNC.csv"))
)

# TERM2GENE for clusterProfiler::GSEA
term2gene <- bind_rows(lapply(names(genesets), function(nm) {
  tibble(term = nm, gene = unique(as.character(genesets[[nm]])))
}))

# ----------------------------
# Make a SYMBOL-ranked vector for GSEA
#   - uses shrunk log2FoldChange by default
#   - collapses duplicate symbols (keeps max |stat|)
#   - requires: gene_annot has gene_id, gene_name (symbol)
# ----------------------------
make_ranked_symbol_vector <- function(res,
                                      gene_annot,
                                      score = c("stat", "log2FoldChange"),
                                      min_non_na = 50) {
  score <- match.arg(score)
  
  stopifnot(!is.null(gene_annot))
  stopifnot(all(c("gene_id", "gene_name") %in% colnames(gene_annot)))
  
  df <- as.data.frame(res) %>%
    rownames_to_column("gene_id") %>%
    left_join(gene_annot, by = "gene_id") %>%
    mutate(symbol = na_if(as.character(gene_name), "")) %>%
    filter(!is.na(symbol))
  
  if (!score %in% colnames(df)) {
    stop("Column '", score, "' not found in results. Available: ",
         paste(colnames(df), collapse = ", "))
  }
  
  df <- df %>%
    filter(!is.na(.data[[score]]))
  
  if (nrow(df) < min_non_na) {
    warning("Very few non-NA rows after mapping to symbols: n=", nrow(df))
  }
  
  # collapse duplicates: keep entry with largest absolute score per symbol
  df <- df %>%
    group_by(symbol) %>%
    slice_max(order_by = abs(.data[[score]]), n = 1, with_ties = FALSE) %>%
    ungroup()
  
  rnk <- df[[score]]
  names(rnk) <- df$symbol
  
  # IMPORTANT: ranks must be decreasing for clusterProfiler GSEA
  rnk <- sort(rnk, decreasing = TRUE)
  
  rnk
}

# ----------------------------
# Run GSEA + export helpers
# ----------------------------
run_gsea_one <- function(ranks,
                         term2gene,
                         out_dir,
                         prefix,
                         p_cut = 0.05,
                         minGSSize = 10,
                         maxGSSize = 500,
                         seed = 1,
                         nPermSimple = 10000) {
  
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  
  set.seed(seed)
  
  g <- GSEA(
    geneList      = ranks,
    TERM2GENE     = term2gene,
    pAdjustMethod = "BH",
    pvalueCutoff  = 1,          # we’ll filter after (so we can always write the full table)
    minGSSize     = minGSSize,
    maxGSSize     = maxGSSize,
    verbose       = FALSE,
    seed          = TRUE,
    # for small custom sets, simple permutation is often more stable:
    # (clusterProfiler will use fgsea backend if available; nPermSimple helps)
    nPermSimple   = nPermSimple
  )
  
  g_df <- as.data.frame(g)
  
  # Write full table
  write_csv(g_df, file.path(out_dir, paste0(prefix, "_GSEA_full.csv")))
  
  # Filtered table
  g_sig <- g_df %>% filter(!is.na(p.adjust), p.adjust < p_cut)
  write_csv(g_sig, file.path(out_dir, paste0(prefix, "_GSEA_sig_padj", p_cut, ".csv")))
  
  # Dotplot (top categories)
  if (nrow(g_df) > 0) {
    p_dot <- dotplot(g, showCategory = min(20, nrow(g_df))) +
      ggtitle(paste0(prefix, " | GSEA dotplot")) +
      theme(plot.title = element_text(hjust = 0.5, face = "bold"))
    save_plot_dual(
      p = p_dot,
      plot_root = out_dir,
      filename_base = paste0(prefix, "_GSEA_dotplot"),
      width = 9, height = 6, dpi = 300
    )
    
  } else {
    p_dot <- NULL
  }
  
  # Enrichment curve for each geneset term (SenMayo, WP3391_SASP)
  if (nrow(g_df) > 0) {
    for (term in unique(g_df$ID)) {
      p_curve <- gseaplot2(g, geneSetID = term, title = paste0(prefix, " | ", term))
      save_plot_dual(
        p = p_curve,
        plot_root = out_dir,
        filename_base = paste0(prefix, "_GSEA_curve_", make.names(term)),
        width = 8, height = 5, dpi = 300
      )
      
    }
  }
  
  invisible(list(gsea_obj = g, table = g_df, dotplot = p_dot))
}

# ----------------------------
# ANALYSES: iN + fibro (shrunk results)
#   - these objects should already exist in your environment:
#     res_iN_shrunk, res_fib_shrunk, gene_annot
# ----------------------------
analyses <- list(
  iN = res_iN_shrunk,
  fibro = res_fib_shrunk,
  interaction_iN_minus_fibro = res_interaction_iN_minus_fib_shrunk
)

rank_score <- "log2FoldChange"   # or "stat"

for (key in names(analyses)) {
  res_obj <- analyses[[key]]
  
  out_dir <- file.path(gsea_root, key, "IR_vs_CTL")
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  
  ranks <- make_ranked_symbol_vector(
    res = res_obj,
    gene_annot = gene_annot,
    score = rank_score
  )
  
  write_csv(
    tibble(gene_symbol = names(ranks), rank = as.numeric(ranks)),
    file.path(out_dir, paste0("ranks_", key, "_", rank_score, ".csv"))
  )
  
  run_gsea_one(
    ranks     = ranks,
    term2gene = term2gene,
    out_dir   = out_dir,
    prefix    = paste0(key, "_IR_vs_CTL_", rank_score),
    p_cut     = 0.05,
    minGSSize = 10,
    maxGSSize = 500,
    seed      = 1,
    nPermSimple = 10000
  )
}

cat("\nGSEA outputs written under:\n", gsea_root, "\n")



##### TF enrichment (CollecTRI + decoupleR ULM)

# ----------------------------
# Build network from TSV
# ----------------------------
suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tibble)
  library(decoupleR)
  library(ggplot2)
  library(ggrepel)
  library(AnnotationDbi)
  library(org.Hs.eg.db)
})

tmp2 <- readr::read_tsv("CollecTRI_source.tsv", skip = 1, show_col_types = FALSE)

collectri_net <- tmp2 %>%
  transmute(
    source = as.character(`Transcription Factor (Associated Gene Name)`),
    target = as.character(`Target Gene (Associated Gene Name)`),
    mor = case_when(
      `[DoRothEA_A] Effect` == "Stimulate" ~  1,
      `[DoRothEA_A] Effect` == "Inhibit"   ~ -1,
      TRUE ~ NA_real_
    )
  ) %>%
  filter(
    !is.na(source), source != "",
    !is.na(target), target != "",
    !is.na(mor)
  ) %>%
  distinct()

table(collectri_net$mor)
head(collectri_net)

# Ensure you have: gene_annot + shrunk DESeq2 results
stopifnot(exists("gene_annot"))
stopifnot(exists("res_iN_shrunk"), exists("res_fib_shrunk"), exists("res_interaction_iN_minus_fib_shrunk"))

# ---------------------------------------------------------------------------
# 1) Gene ID -> symbol mapper
# ---------------------------------------------------------------------------
strip_ens_version <- function(x) sub("\\.\\d+$", "", x)

map_ids_to_symbols <- function(gene_ids, gene_annot) {
  gene_ids2 <- strip_ens_version(gene_ids)
  
  m1 <- tibble(gene_id = gene_ids2) %>%
    left_join(
      gene_annot %>% mutate(gene_id = strip_ens_version(gene_id)),
      by = "gene_id"
    )
  
  missing <- is.na(m1$gene_name) | m1$gene_name == ""
  if (any(missing)) {
    fb <- AnnotationDbi::select(
      org.Hs.eg.db,
      keys = unique(m1$gene_id[missing]),
      columns = c("SYMBOL"),
      keytype = "ENSEMBL"
    ) %>%
      distinct(ENSEMBL, SYMBOL)
    
    m1 <- m1 %>%
      left_join(fb, by = c("gene_id" = "ENSEMBL")) %>%
      mutate(gene_name = ifelse(is.na(gene_name) | gene_name == "", SYMBOL, gene_name)) %>%
      dplyr::select(gene_id, gene_name)
  } else {
    m1 <- m1 %>% dplyr::select(gene_id, gene_name)
  }
  m1
}

# ---------------------------------------------------------------------------
# 2) TF activity runner (ULM)
# ---------------------------------------------------------------------------
run_tf_ulm <- function(res_obj, net, gene_annot,
                       score_col = c("stat", "log2FoldChange"),
                       min_targets = 5) {
  
  score_col <- match.arg(score_col)
  
  df <- as.data.frame(res_obj) %>%
    tibble::rownames_to_column("gene_id") %>%
    mutate(gene_id = strip_ens_version(gene_id))
  
  v <- df[[score_col]]
  names(v) <- df$gene_id
  v <- v[is.finite(v)]
  
  map_tbl <- map_ids_to_symbols(names(v), gene_annot)
  
  v_tbl <- tibble(gene_id = names(v), score_gene = as.numeric(v)) %>%
    left_join(map_tbl, by = "gene_id") %>%
    filter(!is.na(gene_name), gene_name != "") %>%
    group_by(gene_name) %>%
    summarize(score_gene = mean(score_gene), .groups = "drop")
  
  m <- matrix(v_tbl$score_gene, ncol = 1)
  rownames(m) <- v_tbl$gene_name
  colnames(m) <- "contrast"
  
  acts <- run_ulm(
    mat = m,
    network = net,
    .source = "source",
    .target = "target",
    .mor = "mor",
    minsize = min_targets
  ) %>%
    mutate(
      padj = p.adjust(p_value, method = "BH"),
      direction = ifelse(score >= 0, "Activated", "Repressed")
    ) %>%
    arrange(padj, p_value)
  
  acts
}

# ---------------------------------------------------------------------------
# 3A) Original barplot: top N by |score|
# ---------------------------------------------------------------------------
make_tf_barplot_signed <- function(acts, title, out_png, top_n = 20) {
  
  df <- acts %>%
    filter(is.finite(score)) %>%
    mutate(abs_score = abs(score)) %>%
    arrange(desc(abs_score)) %>%
    head(top_n) %>%
    mutate(
      source = factor(source, levels = source[order(score)]),
      direction = ifelse(score >= 0, "Activated", "Repressed")
    )
  
  p <- ggplot(df, aes(x = source, y = score, fill = direction)) +
    geom_col(color = "black", linewidth = 0.3) +
    coord_flip() +
    scale_fill_manual(values = c(Activated = "firebrick3", Repressed = "dodgerblue3")) +
    labs(title = title, x = "TFs", y = "TF activity score") +
    theme_classic(base_size = 12) +
    theme(plot.title = element_text(face = "bold"),
          legend.title = element_blank())
  
  save_plot_dual(
    p = p,
    plot_root = dirname(out_png),
    filename_base = tools::file_path_sans_ext(basename(out_png)),
    width = 8, height = 5.5, dpi = 300
  )
  
  p
}

# ---------------------------------------------------------------------------
# 3B) NEW barplot: top N Activated + top N Repressed (separately)
# ---------------------------------------------------------------------------
make_tf_barplot_topN_by_direction <- function(acts, title, out_png,
                                              top_n_each = 10) {
  
  df <- acts %>%
    dplyr::filter(is.finite(score)) %>%
    dplyr::mutate(
      direction = ifelse(score >= 0, "Activated", "Repressed"),
      abs_score = abs(score)
    )
  
  df_top <- df %>%
    dplyr::group_by(direction) %>%
    dplyr::slice_max(order_by = abs_score, n = top_n_each, with_ties = FALSE) %>%
    dplyr::ungroup()
  
  # Put activated first, then repressed
  df_top <- df_top %>%
    mutate(direction = factor(direction, levels = c("Repressed", "Activated"))) %>%
    arrange(direction, score) %>%   # Repressed (neg) first, Activated last
    mutate(source = factor(source, levels = unique(source)))
  
  p <- ggplot(df_top, aes(x = source, y = score, fill = direction)) +
    geom_col(color = "black", linewidth = 0.3) +
    coord_flip() +
    scale_fill_manual(values = c(Activated = "firebrick3", Repressed = "dodgerblue3")) +
    labs(title = title, x = "TFs", y = "TF activity score") +
    theme_classic(base_size = 12) +
    theme(
      plot.title = element_text(face = "bold"),
      legend.title = element_blank()
    )
  
  save_plot_dual(
    p = p,
    plot_root = dirname(out_png),
    filename_base = tools::file_path_sans_ext(basename(out_png)),
    width = 8, height = 5.8, dpi = 300
  )
  
  p
}

# ---------------------------------------------------------------------------
# 4) Choose top TF automatically (min padj, tie-break by abs(score))
# ---------------------------------------------------------------------------
pick_top_tf <- function(acts) {
  df <- acts %>%
    filter(is.finite(score), !is.na(padj)) %>%
    arrange(padj, desc(abs(score)))
  
  if (nrow(df) == 0) return(NA_character_)
  df$source[1]
}

# ---------------------------------------------------------------------------
# 5) TF-target plot
# ---------------------------------------------------------------------------
make_tf_target_plot <- function(tf, res_obj, net, gene_annot,
                                title, out_png, out_csv,
                                label_n = 25,
                                lfc_col = "log2FoldChange",
                                p_col = "padj") {
  
  tf_net <- net %>%
    dplyr::filter(source == tf) %>%
    dplyr::select(source, target, mor)
  
  if (nrow(tf_net) == 0) {
    warning("No targets found in CollecTRI for TF: ", tf)
    return(invisible(NULL))
  }
  
  deg <- as.data.frame(res_obj) %>%
    tibble::rownames_to_column("gene_id") %>%
    mutate(gene_id = strip_ens_version(gene_id)) %>%
    left_join(gene_annot %>% mutate(gene_id = strip_ens_version(gene_id)),
              by = "gene_id") %>%
    mutate(
      gene_label = clean_gene_label(gene_name, gene_id),
      gene = ifelse(!is.na(gene_label), gene_label, gene_id)
    ) %>%
    filter(!is.na(.data[[lfc_col]]))
  
  deg2 <- deg %>%
    group_by(gene) %>%
    summarize(
      logfc   = mean(.data[[lfc_col]], na.rm = TRUE),
      p_value = suppressWarnings(min(pvalue, na.rm = TRUE)),
      padj    = suppressWarnings(min(padj, na.rm = TRUE)),
      .groups = "drop"
    ) %>%
    mutate(
      p_value = ifelse(is.infinite(p_value) | is.na(p_value), 1, p_value),
      padj    = ifelse(is.infinite(padj)    | is.na(padj),    1, padj)
    )
  
  df <- tf_net %>%
    inner_join(deg2, by = c("target" = "gene"))
  
  if (nrow(df) == 0) {
    warning("No overlap between TF targets and DESeq2 genes for TF: ", tf)
    return(invisible(NULL))
  }
  
  df <- df %>%
    mutate(
      p_plot = if (p_col %in% c("pvalue", "p_value")) p_value else padj,
      p_plot = ifelse(p_plot == 0, .Machine$double.xmin, p_plot),
      neglog10p = -log10(p_plot),
      category = case_when(
        mor > 0 & logfc > 0 ~ "Consistent (Act)",
        mor < 0 & logfc < 0 ~ "Consistent (Rep)",
        TRUE ~ "Inconsistent/Unknown"
      )
    )
  
  readr::write_csv(df %>% arrange(p_plot), out_csv)
  
  lab <- df %>%
    dplyr::filter(category != "Inconsistent/Unknown", !grepl("^ENSG", target)) %>%
    dplyr::arrange(p_plot) %>%
    dplyr::slice_head(n = label_n)
  
  if (nrow(lab) < label_n) {
    need <- label_n - nrow(lab)
    lab2 <- df %>%
      dplyr::filter(category == "Inconsistent/Unknown", !grepl("^ENSG", target)) %>%
      dplyr::arrange(p_plot) %>%
      dplyr::slice_head(n = need)
    lab <- dplyr::bind_rows(lab, lab2)
  }
  
  p <- ggplot(df, aes(x = logfc, y = neglog10p)) +
    geom_point(aes(size = abs(mor), color = category), alpha = 0.9) +
    geom_vline(xintercept = 0, linetype = "dotted") +
    geom_hline(yintercept = 0, linetype = "dotted") +
    scale_color_manual(values = c(
      "Consistent (Act)" = "firebrick3",
      "Consistent (Rep)" = "dodgerblue3",
      "Inconsistent/Unknown" = "grey60"
    )) +
    ggrepel::geom_label_repel(
      data = lab,
      aes(label = target),
      size = 3,
      max.overlaps = 50,
      show.legend = FALSE
    ) +
    labs(title = title, x = "log2FC (DESeq2)", y = paste0("-log10(", p_col, ")")) +
    theme_minimal(base_size = 12) +
    theme(legend.title = element_blank())
  
  save_plot_dual(
    p = p,
    plot_root = dirname(out_png),
    filename_base = tools::file_path_sans_ext(basename(out_png)),
    width = 8.5, height = 6.5, dpi = 300
  )
  
  p
}

# ---------------------------------------------------------------------------
# 6) Run TF activity + BOTH barplots + auto top-TF target plot (3 analyses)
# ---------------------------------------------------------------------------
tf_root <- file.path(getwd(), "results_iNs_vs_fibros", "TF_activity_decoupleR")
dir.create(tf_root, recursive = TRUE, showWarnings = FALSE)

analyses <- list(
  iN          = res_iN_shrunk,
  fibro       = res_fib_shrunk,
  interaction = res_interaction_iN_minus_fib_shrunk
)

for (nm in names(analyses)) {
  res_shr <- analyses[[nm]]
  
  out_dir <- file.path(tf_root, nm, "log2FC_shrunk")
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  
  # TF activities
  acts_lfc <- run_tf_ulm(res_shr, collectri_net, gene_annot,
                         score_col = "log2FoldChange", min_targets = 5)
  
  readr::write_csv(acts_lfc, file.path(out_dir, paste0("TF_ULM_", nm, "_log2FC.csv")))
  
  # Barplot 1: original (top 20 by abs score)
  make_tf_barplot_signed(
    acts_lfc,
    title   = paste0("Top TFs: ", nm, " (log2FC shrunk)"),
    out_png = file.path(out_dir, paste0("TF_bar_", nm, "_log2FC_topAbs20.png")),
    top_n   = 20
  )
  
  # Barplot 2: NEW (top 10 activated + top 10 repressed)
  make_tf_barplot_topN_by_direction(
    acts_lfc,
    title   = paste0("Top TFs: ", nm, " (Top 10 Activated + Top 10 Repressed)"),
    out_png = file.path(out_dir, paste0("TF_bar_", nm, "_log2FC_top10_each_direction.png")),
    top_n_each = 10
  )
  
  # Auto-pick top TF
  top_tf <- pick_top_tf(acts_lfc)
  cat("Top TF for ", nm, ": ", top_tf, "\n", sep = "")
  
  if (!is.na(top_tf)) {
    tgt_dir <- file.path(out_dir, "TF_target_plots_autoTopTF")
    dir.create(tgt_dir, recursive = TRUE, showWarnings = FALSE)
    
    make_tf_target_plot(
      tf        = top_tf,
      res_obj   = res_shr,
      net       = collectri_net,
      gene_annot = gene_annot,
      title     = paste0(top_tf, " targets: ", nm, " (auto top TF)"),
      out_png   = file.path(tgt_dir, paste0("TFtargets_", top_tf, "_", nm, ".png")),
      out_csv   = file.path(tgt_dir, paste0("TFtargets_", top_tf, "_", nm, ".csv")),
      label_n   = 25,
      p_col     = "padj"
    )
  }
}

cat("TF activity inference complete. Outputs under:\n", tf_root, "\n")


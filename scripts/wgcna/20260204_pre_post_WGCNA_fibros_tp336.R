#pre and post WGCNA script for fibros at tp336
  #building in saving SVGs, PNGs, and PDFs in subfolders


# ----------------------------
# Setup
# ----------------------------
base_dir <- "C:/Users/jwbre/Documents/Campisi/J_series_exps_all fastqs/WGCNA_fibros_tp336/"
setwd(base_dir)


library(readr)
library(dplyr)
library(svglite)

f1 <- "C:/Users/jwbre/Documents/Campisi/J_series_exps_all fastqs/J_series_exps_results/salmon.merged.gene_counts.tsv"
f2 <- "C:/Users/jwbre/Documents/Campisi/J_series_exps_all fastqs/J_series_exps_Duncan_results/salmon.merged.gene_counts.tsv"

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
J_series_metadata <- read.csv(
  "../J_series_metadata_J_series_exps_combined_metadata.csv",
  stringsAsFactors = FALSE
)

head(colnames(J_series_metadata))
head(J_series_metadata, 2)

head(colnames(counts_mat))
tail(colnames(counts_mat))

#match metadata to counts
meta <- J_series_metadata
meta <- meta[match(colnames(counts_mat), meta$tube_folder_label), ]

stopifnot(all(meta$tube_folder_label == colnames(counts_mat)))

# ---- Preserve original timepoint, and create an "effective" one for analysis ----
#fibroblasts at tp0 need to be relabeled to tp336
meta <- meta %>%
  mutate(
    timepoint_original = timepoint,
    timepoint_effective = ifelse(cell.type == "fibroblast" & timepoint == 0, 336, timepoint)
  )

# ---- Now filter using timepoint_effective (not the original) ----
meta_fibroblast_336 <- meta %>%
  filter(
    cell.type == "fibroblast",
    timepoint_effective == 336,
    disease == "normal"
  ) %>%
  mutate(
    batch = factor(batch),
    condition = factor(condition)
  ) %>%
  droplevels()

# sanity checks
table(meta_fibroblast_336$timepoint_original, useNA = "ifany")
table(meta_fibroblast_336$timepoint_effective, useNA = "ifany")
table(meta_fibroblast_336$condition, useNA = "ifany")
table(meta_fibroblast_336$batch, useNA = "ifany")

# subset counts
counts_fibroblast_336 <- counts_mat[, meta_fibroblast_336$tube_folder_label]

#deseq and PCA checks
library(DESeq2)

dds <- DESeqDataSetFromMatrix(
  countData = round(as.matrix(counts_fibroblast_336)),
  colData   = meta_fibroblast_336,
  design    = ~ batch + condition
)

dds$condition <- relevel(dds$condition, ref = "CTL")


# # ---- PRE-FILTER (your rule) ----
# keep <- rowSums(counts(dds) >= 5) >= 9
# dds <- dds[keep, ]
# 
# # (optional but recommended) also remove all-zero just in case
# dds <- dds[rowSums(counts(dds)) > 0, ]

dds <- DESeq(dds)



# normalized counts for WGCNA -------------------------------------------------------


###### new block
library(DESeq2)
library(matrixStats)
library(limma)

# ---- Build meta_v2 from the SAME subset used in dds ----
meta_v2 <- meta_fibroblast_336 %>%
  mutate(sample = tube_folder_label) %>%
  relocate(sample, .before = 1)

#make sure tp0 is changed to tp 336 in the output metadata
meta_v2 <- meta_v2 %>%
  mutate(
    timepoint_original = timepoint,         # keep what was in the CSV
    timepoint = timepoint_effective         # make the main column the corrected one
  ) %>%
  select(-timepoint_effective)              # optional: drop to avoid redundancy


# ---- VST (n > 30 total is fine; 34 qualifies) ----
vsd <- vst(dds, blind = FALSE)
vst_mat <- assay(vsd)  # genes x samples

# Ensure columns are in the same order as meta_v2
vst_mat <- vst_mat[, meta_v2$sample]
stopifnot(identical(colnames(vst_mat), meta_v2$sample))

# ---- Remove batch effect (keep biological signal for condition) ----
# batch should be a factor; same for condition
meta_v2$batch <- factor(meta_v2$batch)
meta_v2$condition <- factor(meta_v2$condition)

design_cond <- model.matrix(~ condition, data = meta_v2)

vst_mat_batchcorrected <- limma::removeBatchEffect(
  vst_mat,
  batch  = meta_v2$batch,
  design = design_cond
)

# ---- Variance filter (top 75%) on batch-corrected VST ----
rv <- matrixStats::rowVars(vst_mat_batchcorrected)

q75 <- quantile(rv, 0.75, na.rm = TRUE)
expr_wgcna <- vst_mat_batchcorrected[rv > q75, ]

dim(expr_wgcna)



# ---- Export for WGCNA ----
write.csv(
  meta_v2,
  file = file.path(base_dir, "J_series_exps_metadata_modified2.csv"),
  row.names = FALSE
)

write.csv(
  expr_wgcna,
  file = file.path(base_dir, "J_series_exps_RNAseq_DEseq2norm_diffNames_vstTyler_q75.csv"),
  row.names = TRUE
)




# post WGCNA gene list and heatmap comparisons ----------------------------

### add in GO enrichment from lists here, not from WGCNA package
### make so the bubble plot format is matching from previous code

base_dir <- "C:/Users/jwbre/Documents/Campisi/J_series_exps_all fastqs/WGCNA_fibros_tp336/"
setwd(base_dir)

#new loop
# ============================================================
# Single DEG vs WGCNA module overlaps (simple + robust)
# Outputs:
#   results/DEG_vs_Module_overlaps/
#     - <DEGname>__<module>__overlap.csv
#     - overlap_summary.csv
# ============================================================

# ============================================================
# Single DEG vs WGCNA module overlaps (drop-in, namespace-safe)
# ============================================================

library(tidyverse)
library(AnnotationDbi)
library(org.Hs.eg.db)

# ---------------------------
# Paths
# ---------------------------
deg_file <- "C:/Users/jwbre/Documents/Campisi/J_series_exps_all fastqs/results_iNs_vs_fibros/DEGs/fibro/IR_vs_CTL/tables/fibro_IR_vs_CTL_ALL.csv"

wgcna_root <- "C:/Users/jwbre/Documents/Campisi/J_series_exps_all fastqs/WGCNA_fibros_tp336/J_series_exps_count_DEseq2_nonzero_50mod_0.4thresh_robustZ_diffNames"

out_overlap_dir <- file.path(getwd(), "results", "DEG_vs_Module_overlaps")
dir.create(out_overlap_dir, recursive = TRUE, showWarnings = FALSE)

# ---------------------------
# Parameters
# ---------------------------
direction <- "either"  # "up", "down", "either"
p_cut <- 0.05
lfc_cut <- 0.5

# ---------------------------
# Helpers
# ---------------------------
strip_ensembl_version <- function(x) sub("\\.\\d+$", "", x)

module_name_from_file <- function(x) {
  nm <- basename(x)
  nm <- sub("\\.csv$", "", nm)
  
  m <- sub(
    ".*?(chocolate|coral|gainsboro|lightgrey|seashell|sienna|salmon|dimgrey|red|turquoise|blue|brown|yellow|green|black|pink|purple|magenta|tan|cyan|midnightblue).*",
    "\\1",
    nm,
    ignore.case = TRUE
  )
  if (identical(m, nm)) nm else tolower(m)
}

# ---------------------------
# Plot saving helper: PNG + SVG
# ---------------------------
save_plot_png_svg <- function(plot_obj, png_file, svg_file,
                              width = 6, height = 4.5, dpi = 300,
                              bg = "white") {
  
  ggsave(
    filename = png_file,
    plot = plot_obj,
    width = width,
    height = height,
    dpi = dpi,
    bg = bg
  )
  
  ggsave(
    filename = svg_file,
    plot = plot_obj,
    device = svglite::svglite,
    width = width,
    height = height,
    bg = bg
  )
}

# ENS -> SYMBOL mapping (ONLY place we use AnnotationDbi::select)
ens2sym_tbl <- function(keys) {
  keys <- strip_ensembl_version(keys)
  keys <- unique(keys)
  keys <- keys[!is.na(keys) & keys != ""]
  keys <- keys[grepl("^ENSG\\d+$", keys)]
  
  if (length(keys) == 0) {
    return(tibble(ENSEMBL = character(), SYMBOL = character()))
  }
  
  valid <- keys %in% keys(org.Hs.eg.db, keytype = "ENSEMBL")
  keys_valid <- keys[valid]
  
  if (length(keys_valid) == 0) {
    return(tibble(ENSEMBL = character(), SYMBOL = character()))
  }
  
  suppressMessages(
    AnnotationDbi::select(
      org.Hs.eg.db,
      keys     = keys_valid,
      keytype  = "ENSEMBL",
      columns  = c("ENSEMBL", "SYMBOL")
    )
  ) %>%
    tibble::as_tibble() %>%
    dplyr::distinct(ENSEMBL, .keep_all = TRUE)
}

read_deg_sig_df <- function(csv_path, p_cut = 0.05, lfc_cut = 0.5,
                            direction = c("up","down","either")) {
  direction <- match.arg(direction)
  
  df <- read.csv(csv_path, stringsAsFactors = FALSE, check.names = FALSE)
  
  gene_candidates <- c("gene_id","gene","ensembl","ENSEMBL","X","X1")
  gene_col <- gene_candidates[gene_candidates %in% names(df)]
  if (length(gene_col) == 0) stop("Couldn't find a gene id column in: ", basename(csv_path))
  gene_col <- gene_col[1]
  
  if (!("padj" %in% names(df))) stop("padj column not found in: ", basename(csv_path))
  if (!("log2FoldChange" %in% names(df))) stop("log2FoldChange column not found in: ", basename(csv_path))
  
  df <- df %>%
    dplyr::mutate(ensembl = strip_ensembl_version(as.character(.data[[gene_col]]))) %>%
    dplyr::filter(!is.na(padj), padj < p_cut, !is.na(log2FoldChange))
  
  if (direction == "up") {
    df <- df %>% dplyr::filter(log2FoldChange >= lfc_cut)
  } else if (direction == "down") {
    df <- df %>% dplyr::filter(log2FoldChange <= -lfc_cut)
  } else {
    df <- df %>% dplyr::filter(abs(log2FoldChange) >= lfc_cut)
  }
  
  df %>%
    dplyr::select(ensembl, log2FoldChange, padj) %>%
    dplyr::distinct(ensembl, .keep_all = TRUE)
}

read_module_df <- function(module_csv_path) {
  
  mdf <- read.csv(module_csv_path, stringsAsFactors = FALSE, check.names = FALSE)
  
  # Fix bad/blank/NA column names
  cn <- colnames(mdf)
  cn[is.na(cn) | cn == ""] <- paste0("X", which(is.na(cn) | cn == ""))
  colnames(mdf) <- make.unique(cn)
  
  # Pick gene id column
  gene_candidates <- c("ensembl","ENSEMBL","gene_id","var_names","id","Unnamed: 0","X","X1")
  gene_col <- gene_candidates[gene_candidates %in% colnames(mdf)]
  if (length(gene_col) == 0) gene_col <- colnames(mdf)[1] else gene_col <- gene_col[1]
  
  mdf <- mdf %>%
    dplyr::mutate(ensembl = strip_ensembl_version(as.character(.data[[gene_col]])))
  
  # Connectivity column (auto-detect)
  conn_candidates <- c("kTotal","kWithin","connectivity","kME","intramodularConnectivity")
  conn_col <- conn_candidates[conn_candidates %in% colnames(mdf)]
  if (length(conn_col) == 0) {
    mdf$connectivity <- NA_real_
  } else {
    mdf$connectivity <- suppressWarnings(as.numeric(mdf[[conn_col[1]]]))
  }
  
  # NEW: connectivity z-score (your file has connectivity_zscore)
  z_candidates <- c("connectivity_zscore","connectivity_z_score","connectivity.zscore")
  z_col <- z_candidates[z_candidates %in% colnames(mdf)]
  if (length(z_col) == 0) {
    mdf$connectivity_zscore <- NA_real_
  } else {
    mdf$connectivity_zscore <- suppressWarnings(as.numeric(mdf[[z_col[1]]]))
  }
  
  # Module p-value column (auto-detect)
  pval_candidates <- c("p-val","pval","p_val","p.value","P.Value","PVAL","pvalue","p_value","PValue")
  pval_col <- pval_candidates[pval_candidates %in% colnames(mdf)]
  if (length(pval_col) == 0) {
    mdf$module_pval <- NA_real_
  } else {
    mdf$module_pval <- suppressWarnings(as.numeric(mdf[[pval_col[1]]]))
  }
  
  mdf %>%
    dplyr::select(ensembl, connectivity, connectivity_zscore, module_pval) %>%
    dplyr::distinct(ensembl, .keep_all = TRUE)
}


# ---------------------------
# Locate module gene CSVs
# ---------------------------
module_files <- list.files(
  wgcna_root,
  pattern = "module.*genes.*\\.csv$|module_genes.*\\.csv$",
  full.names = TRUE,
  recursive = TRUE
)
stopifnot(length(module_files) > 0)

modules <- tibble::tibble(
  module_file = module_files,
  module = purrr::map_chr(module_files, module_name_from_file)
) %>%
  dplyr::distinct(module, module_file)

cat("Found module files:", nrow(modules), "\n")

# ---------------------------
# Read modules + DEG
# ---------------------------
module_df_list <- stats::setNames(
  lapply(modules$module_file, read_module_df),
  modules$module
)

deg_name <- tools::file_path_sans_ext(basename(deg_file))
deg_sig <- read_deg_sig_df(deg_file, p_cut = p_cut, lfc_cut = lfc_cut, direction = direction)
cat("Significant DEGs:", nrow(deg_sig), "\n")

# ENS -> SYMBOL mapping
all_module_ens <- unlist(lapply(module_df_list, function(x) x$ensembl), use.names = FALSE)
ens2sym <- ens2sym_tbl(c(all_module_ens, deg_sig$ensembl))

# ---------------------------
# Overlaps
# ---------------------------
overlap_summary <- list()

for (mod in names(module_df_list)) {
  
  moddf <- module_df_list[[mod]]
  inter_ens <- intersect(deg_sig$ensembl, moddf$ensembl)
  
  out_tbl <- tibble::tibble(ensembl = inter_ens) %>%
    dplyr::left_join(ens2sym, by = c("ensembl" = "ENSEMBL")) %>%
    dplyr::rename(symbol = SYMBOL) %>%
    dplyr::left_join(moddf, by = "ensembl") %>%
    dplyr::left_join(deg_sig, by = "ensembl") %>%
    dplyr::select(ensembl, symbol, connectivity, connectivity_zscore, module_pval, log2FoldChange, padj) %>%
    dplyr::arrange(dplyr::desc(connectivity_zscore))
  
  out_csv <- file.path(out_overlap_dir, paste0(deg_name, "__", mod, "__overlap.csv"))
  write.csv(out_tbl, out_csv, row.names = FALSE)
  
  overlap_summary[[mod]] <- tibble::tibble(
    deg = deg_name,
    module = mod,
    n_deg_sig = nrow(deg_sig),
    n_module = nrow(moddf),
    n_overlap = length(inter_ens),
    overlap_file = out_csv
  )
}

overlap_summary_df <- dplyr::bind_rows(overlap_summary) %>%
  dplyr::arrange(dplyr::desc(n_overlap))

write.csv(overlap_summary_df,
          file.path(out_overlap_dir, "overlap_summary.csv"),
          row.names = FALSE)

overlap_summary_df


#####venn diagram overlap

library(ggvenn)

# ---------------------------
# Output folder for venns
# ---------------------------
out_venn_dir <- file.path(getwd(), "results", "DEG_vs_Module_venns")
out_venn_png_dir <- file.path(out_venn_dir, "PNG")
out_venn_svg_dir <- file.path(out_venn_dir, "SVG")

dir.create(out_venn_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(out_venn_png_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(out_venn_svg_dir, recursive = TRUE, showWarnings = FALSE)

# ---------------------------
# Venn plot helper
# ---------------------------
make_ggvenn2 <- function(A, B,
                         A_name = "DEG (sig)", B_name = "Module",
                         fill = c("#b2182b", "#2166ac"),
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
    theme_void() +
    theme(
      plot.title = element_text(face = "bold", size = 13, hjust = 0.5),
      plot.margin = margin(8, 8, 8, 8)
    )
}

# ---------------------------
# Build DEG set from your ONE deg_file
# ---------------------------
deg_name <- tools::file_path_sans_ext(basename(deg_file))

# Use the exact same filtering params you used above
deg_set <- read_deg_sig_df(
  deg_file,
  p_cut = p_cut,
  lfc_cut = lfc_cut,
  direction = direction
)$ensembl

if (length(deg_set) == 0) {
  stop("0 significant genes for ", deg_name, " with your current thresholds.")
}

# ---------------------------
# Loop modules and save venns
# ---------------------------
for (mod in names(module_df_list)) {
  
  # Reuse already-loaded module genes (fast + consistent)
  mod_set <- module_df_list[[mod]]$ensembl
  
  p <- make_ggvenn2(
    A = deg_set,
    B = mod_set,
    A_name = "DEG (sig)",
    B_name = paste0("Module: ", mod),
    title = paste0(deg_name, " vs ", mod)
  )
  
  out_png <- file.path(out_venn_png_dir, paste0(deg_name, "__", mod, "__venn.png"))
  out_svg <- file.path(out_venn_svg_dir, paste0(deg_name, "__", mod, "__venn.svg"))
  
  save_plot_png_svg(
    plot_obj = p,
    png_file = out_png,
    svg_file = out_svg,
    width = 6.0,
    height = 4.5,
    dpi = 300
  )
}

message("Saved venn diagrams to: ", out_venn_dir,
        " | PNG: ", out_venn_png_dir,
        " | SVG: ", out_venn_svg_dir)



##### GO enrichment for modules

library(tidyverse)
library(AnnotationDbi)
library(org.Hs.eg.db)
library(clusterProfiler)
library(enrichplot)
library(stringr)
library(ggplot2)

# ---------------------------
# Output folder
# ---------------------------
go_out_dir <- file.path(getwd(), "results", "GO_by_module")
go_png_dir <- file.path(go_out_dir, "PNG")
go_svg_dir <- file.path(go_out_dir, "SVG")
go_png_dir_top10 <- file.path(go_out_dir, "PNG_top10")
go_svg_dir_top10 <- file.path(go_out_dir, "SVG_top10")

dir.create(go_out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(go_png_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(go_svg_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(go_png_dir_top10, recursive = TRUE, showWarnings = FALSE)
dir.create(go_svg_dir_top10, recursive = TRUE, showWarnings = FALSE)

# ---------------------------
# Your plotting helpers (unchanged)
# ---------------------------
geneRatio_to_numeric <- function(x) {
  sapply(strsplit(as.character(x), "/"),
         function(z) as.numeric(z[1]) / as.numeric(z[2]))
}

palette_by_direction <- function(direction = c("UP", "DOWN")) {
  direction <- match.arg(direction)
  if (direction == "UP") {
    list(low = "#FEE0D2", high = "#99000D")
  } else {
    list(low = "#DEEBF7", high = "#08519C")
  }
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
  
  df$Description_wrapped <- factor(
    df$Description_wrapped,
    levels = rev(df$Description_wrapped)
  )
  
  pal <- palette_by_direction(direction)
  
  ggplot(df, aes(GeneRatio_num, Description_wrapped)) +
    geom_point(aes(size = Count, color = p.adjust), alpha = 0.9) +
    scale_color_gradient(
      name = "p.adjust",
      trans = "log10",
      low = pal$low,
      high = pal$high
    ) +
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

# ---------------------------
# NEW: Ensembl -> (SYMBOL, ENTREZID) mapper
# ---------------------------
ens_to_symbol_entrez_tbl <- function(ens) {
  ens <- strip_ensembl_version(ens)
  ens <- unique(ens[!is.na(ens) & ens != ""])
  ens <- ens[grepl("^ENSG\\d+$", ens)]
  
  if (length(ens) == 0) {
    return(tibble(ENSEMBL = character(), SYMBOL = character(), ENTREZID = character()))
  }
  
  valid <- ens %in% keys(org.Hs.eg.db, keytype = "ENSEMBL")
  ens_valid <- ens[valid]
  if (length(ens_valid) == 0) {
    return(tibble(ENSEMBL = character(), SYMBOL = character(), ENTREZID = character()))
  }
  
  suppressMessages(
    AnnotationDbi::select(
      org.Hs.eg.db,
      keys     = ens_valid,
      keytype  = "ENSEMBL",
      columns  = c("ENSEMBL", "SYMBOL", "ENTREZID")
    )
  ) %>%
    tibble::as_tibble() %>%
    dplyr::distinct(ENSEMBL, .keep_all = TRUE)
}

# ---------------------------
# Sanity check: make sure overlap objects exist
# ---------------------------
stopifnot(exists("modules"))
stopifnot(exists("module_df_list"))
stopifnot(is.list(module_df_list))
stopifnot(length(module_df_list) > 0)

# ---------------------------
# Run GO per module using the same module_df_list
# ---------------------------
ontologies <- c("BP", "CC", "MF")
summary_rows <- list()

for (mod in names(module_df_list)) {
  
  moddf <- module_df_list[[mod]]  # has ensembl, connectivity, module_pval (maybe NA)
  ens <- unique(moddf$ensembl)
  
  # annotate genes: add SYMBOL + ENTREZID
  map_tbl <- ens_to_symbol_entrez_tbl(ens)
  
  annotated_genes <- moddf %>%
    left_join(map_tbl, by = c("ensembl" = "ENSEMBL")) %>%
    rename(symbol = SYMBOL, entrezid = ENTREZID)
  
  # save annotated gene list (useful for downstream)
  out_gene_csv <- file.path(go_out_dir, paste0("module_", mod, "__genes_annotated.csv"))
  write.csv(annotated_genes, out_gene_csv, row.names = FALSE)
  
  entrez <- annotated_genes %>%
    filter(!is.na(entrezid) & entrezid != "") %>%
    pull(entrezid) %>%
    unique()
  
  if (length(entrez) < 10) {
    message("Skipping module ", mod, ": too few Entrez IDs (", length(entrez), ")")
    next
  }
  
  for (ont in ontologies) {
    
    ego <- enrichGO(
      gene          = entrez,
      OrgDb         = org.Hs.eg.db,
      keyType       = "ENTREZID",
      ont           = ont,
      pAdjustMethod = "BH",
      pvalueCutoff  = 0.05,
      qvalueCutoff  = 0.2,
      readable      = TRUE
    )
    
    res_df <- as.data.frame(ego)
    out_csv <- file.path(go_out_dir, paste0("GO_", ont, "__module_", mod, ".csv"))
    write.csv(res_df, out_csv, row.names = FALSE)
    
    # modules aren't UP/DOWN; choose one palette consistently
    # modules aren't UP/DOWN; choose one palette consistently
    p <- bubble_enrich(
      enrich_obj   = ego,
      title        = paste0("GO-", ont, " enrichment: module ", mod),
      direction    = "UP",
      showCategory = 20
    )
    
    if (!is.null(p)) {
      out_png <- file.path(go_png_dir, paste0("GO_", ont, "__module_", mod, "__bubble.png"))
      out_svg <- file.path(go_svg_dir, paste0("GO_", ont, "__module_", mod, "__bubble.svg"))
      
      n_show <- 20
      height_in <- max(6, 0.35 * n_show + 2)  # tweak 0.35 if needed
      
      save_plot_png_svg(
        plot_obj = p,
        png_file = out_png,
        svg_file = out_svg,
        width = 9,
        height = height_in,
        dpi = 300
      )
    }
    
    p_top10 <- bubble_enrich(
      enrich_obj   = ego,
      title        = paste0("GO-", ont, " enrichment: module ", mod, " (top 10)"),
      direction    = "UP",
      showCategory = 10
    )
    
    if (!is.null(p_top10)) {
      out_png_top10 <- file.path(go_png_dir_top10, paste0("GO_", ont, "__module_", mod, "__bubble_top10.png"))
      out_svg_top10 <- file.path(go_svg_dir_top10, paste0("GO_", ont, "__module_", mod, "__bubble_top10.svg"))
      
      n_show_top10 <- 10
      height_in_top10 <- max(6, 0.35 * n_show_top10 + 2)
      
      save_plot_png_svg(
        plot_obj = p_top10,
        png_file = out_png_top10,
        svg_file = out_svg_top10,
        width = 9,
        height = height_in_top10,
        dpi = 300
      )
    }
    
    summary_rows[[length(summary_rows) + 1]] <- tibble(
      module = mod,
      ontology = ont,
      n_input_entrez = length(entrez),
      n_terms = nrow(res_df),
      genes_annotated_csv = out_gene_csv,
      results_csv = out_csv
    )
  }
}

go_summary <- bind_rows(summary_rows) %>% arrange(module, ontology)
write.csv(go_summary, file.path(go_out_dir, "GO_module_summary.csv"), row.names = FALSE)

go_summary

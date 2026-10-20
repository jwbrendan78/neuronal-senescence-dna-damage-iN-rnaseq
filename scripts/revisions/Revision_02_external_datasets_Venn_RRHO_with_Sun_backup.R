# ==============================================================================
# Revision 02: External dataset comparisons
#
# Anchor dataset:
#   Updated bulk iN IR vs CTL: iN_IR_vs_CTL_ALL.csv
#
# External datasets:
#   1) Sun et al., Science 2024
#      - Published LOAD vs old-HC DEG list (Table S5) for UP/DOWN Venns
#      - Deposited all-gene CPM matrix for a complete LOAD-vs-HC ranking and RRHO
#
#   2) Russo et al., Nature Communications 2025
#      - Deposited all-gene TPM matrices for five brain-cell models
#      - BrdU-vs-DMSO rankings and RRHO for:
#          neurons, astrocytes, endothelial cells, microglia,
#          oligodendrocyte precursor cells
#
# Important analysis conventions:
#   - Gene-level comparisons are performed at HGNC-symbol level.
#   - Sun published DEG Venns respect the authors' published DEG table as-is.
#   - External RRHO comparisons use fold-change-style ranking on BOTH sides:
#       bulk iN: DESeq2 log2FoldChange
#       Sun:     mean donor-level log2(CPM+1) in LOAD minus old HC
#       Russo:   mean log2(TPM+1) in BrdU minus DMSO
#   - No p-value weighting is used for external RRHO comparisons.
#   - Sun replicate spheroids are first averaged within donor line so each of
#     the five LOAD and five old-HC donor lines receives equal weight.
#   - Russo genes with zero TPM in all six samples of a cell type are excluded.
#
# IMPORTANT:
#   Open the J_series_revisions R Project before running this script.
#   The script assumes getwd() is the project root.
# ==============================================================================

options(stringsAsFactors = FALSE)
set.seed(42)

# ==============================================================================
# 0. Libraries
# ==============================================================================

library(RRHO2)
library(readr)
library(readxl)
library(dplyr)
library(tidyr)
library(tibble)
library(ggplot2)
library(ggvenn)
library(openxlsx)
library(svglite)

# AnnotationDbi and org.Hs.eg.db are NOT attached here.
# They are called explicitly with package namespaces below
# to avoid masking dplyr functions such as select(), slice(), and desc().

# ==============================================================================
# 1. Project paths
# ==============================================================================

project_root <- getwd()

bulk_file <- file.path(
  project_root,
  "input",
  "DEG_tables",
  "iN_IR_vs_CTL_ALL.csv"
)

sun_dir <- file.path(
  project_root,
  "input",
  "external_datasets",
  "Sun_2024_Science"
)

sun_s5_file <- file.path(
  sun_dir,
  "science.adl2992_table_s5.xlsx"
)

sun_cpm_file <- file.path(
  sun_dir,
  "GSE252932_LOAD_vs_Old_HC_all.gene_CPM.txt.gz"
)

russo_dir <- file.path(
  project_root,
  "input",
  "external_datasets",
  "Russo_2025_NatCommun",
  "E-MTAB-15005_processed"
)

russo_file_config <- tribble(
  ~key,                ~label,                            ~filename,
  "russo_neuron",      "Russo neurons",                  "SKNMC_Neurons_TPM_values.csv",
  "russo_astrocyte",   "Russo astrocytes",               "SVGA_Astrocytes_TPM_values.csv",
  "russo_endothelial", "Russo endothelial cells",        "HBEC5i_Endothelial_Cells_TPM_values.csv",
  "russo_microglia",   "Russo microglia",                "HMC3_Microglia_TPM_values.csv",
  "russo_oligo",       "Russo oligodendrocyte precursor","HOG_OligodendrocytePrecursor_TPM_values.csv"
)

results_root <- file.path(
  project_root,
  "results",
  "Revision_02_external_datasets"
)

# Start each run clean so stale outputs cannot remain.
if (dir.exists(results_root)) {
  unlink(results_root, recursive = TRUE, force = TRUE)
}

qc_dir         <- file.path(results_root, "00_QC")
sun_venn_dir   <- file.path(results_root, "01_Sun_published_Venn")
sun_rrho_dir   <- file.path(results_root, "02_Sun_RRHO")
russo_rrho_dir <- file.path(results_root, "03_Russo_RRHO")
tables_dir     <- file.path(results_root, "04_tables")

for (d in c(
  results_root,
  qc_dir,
  sun_venn_dir,
  sun_rrho_dir,
  russo_rrho_dir,
  tables_dir
)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

required_files <- c(
  bulk_file,
  sun_s5_file,
  sun_cpm_file,
  file.path(russo_dir, russo_file_config$filename)
)

missing_files <- required_files[!file.exists(required_files)]

if (length(missing_files) > 0) {
  stop(
    "Missing required input file(s):\n",
    paste(missing_files, collapse = "\n")
  )
}

bulk_padj_cut <- 0.05
bulk_lfc_cut  <- 0.5

# ==============================================================================
# 2. Plot-saving helpers
# ==============================================================================

save_gg_dual <- function(
  plot,
  plot_root,
  filename_base,
  width = 7,
  height = 6,
  dpi = 300
) {

  png_dir <- file.path(plot_root, "PNG")
  svg_dir <- file.path(plot_root, "SVG")

  dir.create(png_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(svg_dir, recursive = TRUE, showWarnings = FALSE)

  ggsave(
    filename = file.path(png_dir, paste0(filename_base, ".png")),
    plot = plot,
    width = width,
    height = height,
    dpi = dpi,
    bg = "white"
  )

  ggsave(
    filename = file.path(svg_dir, paste0(filename_base, ".svg")),
    plot = plot,
    width = width,
    height = height,
    bg = "white"
  )
}

save_draw_dual <- function(
  draw_fun,
  plot_root,
  filename_base,
  width = 7,
  height = 6,
  dpi = 300
) {

  png_dir <- file.path(plot_root, "PNG")
  svg_dir <- file.path(plot_root, "SVG")

  dir.create(png_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(svg_dir, recursive = TRUE, showWarnings = FALSE)

  png(
    filename = file.path(png_dir, paste0(filename_base, ".png")),
    width = width,
    height = height,
    units = "in",
    res = dpi,
    bg = "white"
  )
  draw_fun()
  dev.off()

  svglite::svglite(
    file = file.path(svg_dir, paste0(filename_base, ".svg")),
    width = width,
    height = height,
    bg = "white"
  )
  draw_fun()
  dev.off()
}

# ==============================================================================
# 3. Bulk iN DEG table
# ==============================================================================

bulk_raw <- read_csv(
  bulk_file,
  show_col_types = FALSE
)

required_bulk_cols <- c("gene_name", "log2FoldChange", "padj")

if (!all(required_bulk_cols %in% colnames(bulk_raw))) {
  stop(
    "Bulk file is missing required columns. Expected: ",
    paste(required_bulk_cols, collapse = ", ")
  )
}

bulk_duplicate_rows <- bulk_raw %>%
  transmute(
    source_row = row_number(),
    symbol = trimws(as.character(gene_name)),
    log2FoldChange = suppressWarnings(as.numeric(log2FoldChange)),
    padj = suppressWarnings(as.numeric(padj))
  ) %>%
  filter(!is.na(symbol), symbol != "") %>%
  group_by(symbol) %>%
  filter(n() > 1) %>%
  ungroup()

bulk_std <- bulk_raw %>%
  transmute(
    source_row = row_number(),
    symbol = trimws(as.character(gene_name)),
    log2FoldChange = suppressWarnings(as.numeric(log2FoldChange)),
    padj = suppressWarnings(as.numeric(padj))
  ) %>%
  filter(!is.na(symbol), symbol != "") %>%
  mutate(
    padj_sort = ifelse(is.na(padj), Inf, padj),
    abs_lfc = abs(log2FoldChange)
  ) %>%
  arrange(
    symbol,
    padj_sort,
    dplyr::desc(abs_lfc),
    source_row
  ) %>%
  group_by(symbol) %>%
  dplyr::slice(1) %>%
  ungroup() %>%
  dplyr::select(-padj_sort, -abs_lfc) %>%
  mutate(
    sig_class = case_when(
      !is.na(padj) &
        padj < bulk_padj_cut &
        log2FoldChange > bulk_lfc_cut ~ "UP",

      !is.na(padj) &
        padj < bulk_padj_cut &
        log2FoldChange < -bulk_lfc_cut ~ "DOWN",

      TRUE ~ "Not Sig"
    )
  )

write_csv(
  bulk_duplicate_rows,
  file.path(qc_dir, "bulk_duplicate_symbol_rows.csv")
)

bulk_qc <- tibble(
  dataset = "Bulk iN",
  raw_rows = nrow(bulk_raw),
  unique_symbols = nrow(bulk_std),
  missing_log2FC = sum(is.na(bulk_std$log2FoldChange)),
  missing_padj = sum(is.na(bulk_std$padj)),
  significant_UP = sum(bulk_std$sig_class == "UP"),
  significant_DOWN = sum(bulk_std$sig_class == "DOWN")
)

# ==============================================================================
# 4. Sun 2024 published DEG table (Table S5)
# ==============================================================================

sun_s5 <- read_excel(
  sun_s5_file,
  sheet = "DEGs (old HC vs LOAD)",
  skip = 1
) %>%
  transmute(
    symbol = trimws(as.character(Genesymbol)),
    baseMean = suppressWarnings(as.numeric(baseMean)),
    log2FoldChange = suppressWarnings(as.numeric(log2FoldChange)),
    pvalue = suppressWarnings(as.numeric(pvalue))
  ) %>%
  filter(!is.na(symbol), symbol != "", !is.na(log2FoldChange)) %>%
  mutate(
    published_direction = case_when(
      log2FoldChange > 0 ~ "UP",
      log2FoldChange < 0 ~ "DOWN",
      TRUE ~ "ZERO"
    )
  )

# Positive values in Table S5 correspond to genes upregulated in LOAD.
# The paper identifies MMP1/MMP3 as among the most upregulated LOAD genes.
sun_direction_check <- sun_s5 %>%
  filter(symbol %in% c("MMP1", "MMP3"))

if (
  nrow(sun_direction_check) == 0 ||
  any(sun_direction_check$log2FoldChange <= 0)
) {
  warning(
    "Sun Table S5 direction sanity check did not behave as expected. ",
    "Inspect MMP1/MMP3 before interpreting UP/DOWN."
  )
}

sun_s5_qc <- tibble(
  dataset = "Sun published Table S5",
  raw_or_input_rows = nrow(sun_s5),
  unique_symbols = n_distinct(sun_s5$symbol),
  UP = sum(sun_s5$published_direction == "UP"),
  DOWN = sum(sun_s5$published_direction == "DOWN")
)

write_csv(
  sun_s5,
  file.path(tables_dir, "Sun_2024_published_Table_S5_DEGs.csv")
)

# ==============================================================================
# 5. Sun 2024 published DEG Venns
# ==============================================================================

get_bulk_sig <- function(direction = c("UP", "DOWN")) {
  direction <- match.arg(direction)

  bulk_std %>%
    filter(sig_class == direction) %>%
    pull(symbol) %>%
    unique()
}

get_sun_sig <- function(direction = c("UP", "DOWN")) {
  direction <- match.arg(direction)

  sun_s5 %>%
    filter(published_direction == direction) %>%
    pull(symbol) %>%
    unique()
}

sun_venn_summary_list <- list()
sun_overlap_gene_list <- list()

for (direction in c("UP", "DOWN")) {

  bulk_set <- get_bulk_sig(direction)
  sun_set  <- get_sun_sig(direction)

  overlap <- intersect(bulk_set, sun_set)
  bulk_only <- setdiff(bulk_set, sun_set)
  sun_only <- setdiff(sun_set, bulk_set)
  union_set <- union(bulk_set, sun_set)

  set_list <- list(
    "Bulk iN" = bulk_set,
    "Sun LOAD" = sun_set
  )

  fill_cols <- if (direction == "UP") {
    c("#b2182b", "#ef8a62")
  } else {
    c("#2166ac", "#67a9cf")
  }

  p <- ggvenn::ggvenn(
    set_list,
    fill_color = fill_cols,
    fill_alpha = 0.55,
    stroke_size = 0.6,
    set_name_size = 5,
    text_size = 4.5
  ) +
    ggtitle(
      paste0(
        direction,
        " DEGs: bulk iN vs Sun 2024 LOAD neurons"
      )
    ) +
    theme(
      plot.title = element_text(
        hjust = 0.5,
        face = "bold"
      )
    )

  save_gg_dual(
    plot = p,
    plot_root = sun_venn_dir,
    filename_base = paste0(
      "Sun_2024_",
      direction,
      "_Bulk_iN_vs_LOAD"
    ),
    width = 7,
    height = 6
  )

  sun_venn_summary_list[[direction]] <- tibble(
    direction = direction,
    n_bulk = length(bulk_set),
    n_sun_published = length(sun_set),
    n_overlap = length(overlap),
    n_union = length(union_set),
    pct_bulk_shared = ifelse(
      length(bulk_set) > 0,
      100 * length(overlap) / length(bulk_set),
      NA_real_
    ),
    pct_sun_shared = ifelse(
      length(sun_set) > 0,
      100 * length(overlap) / length(sun_set),
      NA_real_
    ),
    jaccard = ifelse(
      length(union_set) > 0,
      length(overlap) / length(union_set),
      NA_real_
    )
  )

  sun_overlap_gene_list[[paste0(direction, "_overlap")]] <- tibble(
    direction = direction,
    membership = "overlap",
    symbol = overlap
  )

  sun_overlap_gene_list[[paste0(direction, "_bulk_only")]] <- tibble(
    direction = direction,
    membership = "bulk_only",
    symbol = bulk_only
  )

  sun_overlap_gene_list[[paste0(direction, "_sun_only")]] <- tibble(
    direction = direction,
    membership = "sun_only",
    symbol = sun_only
  )
}

sun_venn_summary <- bind_rows(sun_venn_summary_list)
sun_overlap_genes <- bind_rows(sun_overlap_gene_list)

write_csv(
  sun_venn_summary,
  file.path(tables_dir, "Sun_2024_published_DEG_Venn_summary.csv")
)

write_csv(
  sun_overlap_genes,
  file.path(tables_dir, "Sun_2024_published_DEG_overlap_genes.csv")
)

cat("\n================ SUN PUBLISHED DEG VENN SUMMARY ================\n")
print(sun_venn_summary)

# ==============================================================================
# 6. Sun 2024 full CPM ranking
# ==============================================================================

sun_cpm_raw <- read_tsv(
  sun_cpm_file,
  show_col_types = FALSE
)

sun_sample_cols <- grep(
  "^sample\\.",
  colnames(sun_cpm_raw),
  value = TRUE
)

if (length(sun_sample_cols) == 0) {
  stop("No Sun sample columns beginning with 'sample.' were found.")
}

sun_sample_meta <- tibble(
  sample = sun_sample_cols
) %>%
  mutate(
    condition = case_when(
      grepl("ad", sample, ignore.case = TRUE) ~ "LOAD",
      grepl("hc", sample, ignore.case = TRUE) ~ "HC",
      TRUE ~ NA_character_
    ),
    donor_pair = sub(
      "^sample\\.g([0-9]+).*$",
      "g\\1",
      sample
    )
  )

if (any(is.na(sun_sample_meta$condition))) {
  stop(
    "Could not classify all Sun sample columns as LOAD or HC:\n",
    paste(
      sun_sample_meta$sample[is.na(sun_sample_meta$condition)],
      collapse = "\n"
    )
  )
}

sun_sample_counts <- sun_sample_meta %>%
  count(condition, donor_pair, name = "n_replicates")

write_csv(
  sun_sample_meta,
  file.path(qc_dir, "Sun_2024_CPM_sample_metadata.csv")
)

write_csv(
  sun_sample_counts,
  file.path(qc_dir, "Sun_2024_CPM_replicates_per_donor.csv")
)

sun_cpm_mat <- as.matrix(
  sun_cpm_raw[, sun_sample_cols]
)

storage.mode(sun_cpm_mat) <- "numeric"

sun_log2_mat <- log2(sun_cpm_mat + 1)

# Equal-weight donor-line summary:
# 1) average replicate spheroids within each donor line
# 2) average the five donor-line values per disease group
sun_group_ids <- paste(
  sun_sample_meta$condition,
  sun_sample_meta$donor_pair,
  sep = "_"
)

sun_group_levels <- unique(sun_group_ids)

sun_donor_means <- sapply(
  sun_group_levels,
  function(g) {

    idx <- which(sun_group_ids == g)

    rowMeans(
      sun_log2_mat[, idx, drop = FALSE],
      na.rm = TRUE
    )
  }
)

if (is.null(dim(sun_donor_means))) {
  sun_donor_means <- matrix(
    sun_donor_means,
    ncol = 1
  )
}

colnames(sun_donor_means) <- sun_group_levels

load_donor_cols <- grep("^LOAD_", colnames(sun_donor_means))
hc_donor_cols   <- grep("^HC_", colnames(sun_donor_means))

if (
  length(load_donor_cols) != 5 ||
  length(hc_donor_cols) != 5
) {
  warning(
    "Expected five LOAD and five HC donor-line summaries in Sun CPM data. ",
    "Observed LOAD=", length(load_donor_cols),
    ", HC=", length(hc_donor_cols), "."
  )
}

sun_score <- rowMeans(
  sun_donor_means[, load_donor_cols, drop = FALSE],
  na.rm = TRUE
) -
  rowMeans(
    sun_donor_means[, hc_donor_cols, drop = FALSE],
    na.rm = TRUE
  )

sun_mean_log2cpm <- rowMeans(
  sun_log2_mat,
  na.rm = TRUE
)

sun_detected <- rowSums(
  sun_cpm_mat > 0,
  na.rm = TRUE
) > 0

sun_rank_raw <- tibble(
  ensembl = as.character(sun_cpm_raw$ensembl_gene_id),
  symbol = trimws(as.character(sun_cpm_raw$external_gene_name)),
  gene_biotype = as.character(sun_cpm_raw$gene_biotype),
  external_score = sun_score,
  mean_log2_expression = sun_mean_log2cpm,
  detected = sun_detected
)

sun_rank <- sun_rank_raw %>%
  filter(
    detected,
    !is.na(symbol),
    symbol != "",
    !is.na(external_score),
    is.finite(external_score)
  ) %>%
  arrange(
    symbol,
    dplyr::desc(mean_log2_expression),
    dplyr::desc(abs(external_score)),
    ensembl
  ) %>%
  group_by(symbol) %>%
  dplyr::slice(1) %>%
  ungroup() %>%
  arrange(dplyr::desc(external_score), symbol)

sun_rank_qc <- tibble(
  dataset = "Sun LOAD vs old HC CPM",
  raw_gene_rows = nrow(sun_cpm_raw),
  detected_gene_rows = sum(sun_detected),
  rankable_unique_symbols = nrow(sun_rank),
  LOAD_sample_columns = sum(sun_sample_meta$condition == "LOAD"),
  HC_sample_columns = sum(sun_sample_meta$condition == "HC"),
  LOAD_donor_lines = length(load_donor_cols),
  HC_donor_lines = length(hc_donor_cols)
)

write_csv(
  sun_rank,
  file.path(tables_dir, "Sun_2024_LOAD_vs_HC_complete_ranking.csv")
)

# ==============================================================================
# 7. Russo 2025 TPM rankings
# ==============================================================================

prepare_russo_ranking <- function(path, dataset_key, dataset_label) {

  x <- read_csv(
    path,
    show_col_types = FALSE
  )

  if (ncol(x) < 3) {
    stop("Russo TPM file has too few columns: ", path)
  }

  ensembl <- as.character(x[[1]])

  sample_cols <- colnames(x)[-1]

  brdu_cols <- sample_cols[
    grepl("BrdU", sample_cols, ignore.case = TRUE)
  ]

  dmso_cols <- sample_cols[
    grepl("DMSO", sample_cols, ignore.case = TRUE)
  ]

  if (
    length(brdu_cols) != 3 ||
    length(dmso_cols) != 3
  ) {
    stop(
      "Expected 3 BrdU and 3 DMSO samples in ",
      basename(path),
      ". Found BrdU=", length(brdu_cols),
      ", DMSO=", length(dmso_cols)
    )
  }

  expr_mat <- as.matrix(
    x[, c(brdu_cols, dmso_cols)]
  )

  storage.mode(expr_mat) <- "numeric"

  log2_mat <- log2(expr_mat + 1)

  brdu_idx <- match(brdu_cols, colnames(log2_mat))
  dmso_idx <- match(dmso_cols, colnames(log2_mat))

  score <- rowMeans(
    log2_mat[, brdu_idx, drop = FALSE],
    na.rm = TRUE
  ) -
    rowMeans(
      log2_mat[, dmso_idx, drop = FALSE],
      na.rm = TRUE
    )

  mean_log2_expression <- rowMeans(
    log2_mat,
    na.rm = TRUE
  )

  detected <- rowSums(
    expr_mat > 0,
    na.rm = TRUE
  ) > 0

  ensembl_clean <- sub(
    "\\.[0-9]+$",
    "",
    ensembl
  )

  symbols <- AnnotationDbi::mapIds(
    org.Hs.eg.db::org.Hs.eg.db,
    keys = unique(ensembl_clean),
    column = "SYMBOL",
    keytype = "ENSEMBL",
    multiVals = "first"
  )

  symbol_vec <- unname(
    symbols[ensembl_clean]
  )

  raw_rank <- tibble(
    dataset_key = dataset_key,
    dataset_label = dataset_label,
    ensembl = ensembl_clean,
    symbol = trimws(as.character(symbol_vec)),
    external_score = score,
    mean_log2_expression = mean_log2_expression,
    detected = detected
  )

  rank <- raw_rank %>%
    filter(
      detected,
      !is.na(symbol),
      symbol != "",
      !is.na(external_score),
      is.finite(external_score)
    ) %>%
    arrange(
      symbol,
      dplyr::desc(mean_log2_expression),
      dplyr::desc(abs(external_score)),
      ensembl
    ) %>%
    group_by(symbol) %>%
    dplyr::slice(1) %>%
    ungroup() %>%
    arrange(dplyr::desc(external_score), symbol)

  qc <- tibble(
    dataset = dataset_label,
    raw_gene_rows = nrow(x),
    detected_gene_rows = sum(detected),
    mapped_symbol_rows = sum(
      !is.na(symbol_vec) &
        trimws(symbol_vec) != ""
    ),
    rankable_unique_symbols = nrow(rank),
    BrdU_samples = length(brdu_cols),
    DMSO_samples = length(dmso_cols)
  )

  sample_metadata <- tibble(
    dataset = dataset_label,
    sample = c(brdu_cols, dmso_cols),
    condition = c(
      rep("BrdU", length(brdu_cols)),
      rep("DMSO", length(dmso_cols))
    )
  )

  list(
    rank = rank,
    qc = qc,
    sample_metadata = sample_metadata
  )
}

russo_rank_list <- list()
russo_qc_list <- list()
russo_sample_meta_list <- list()

for (i in seq_len(nrow(russo_file_config))) {

  cfg <- russo_file_config[i, ]

  obj <- prepare_russo_ranking(
    path = file.path(russo_dir, cfg$filename),
    dataset_key = cfg$key,
    dataset_label = cfg$label
  )

  russo_rank_list[[cfg$key]] <- obj$rank
  russo_qc_list[[cfg$key]] <- obj$qc
  russo_sample_meta_list[[cfg$key]] <- obj$sample_metadata
}

russo_qc <- bind_rows(russo_qc_list)
russo_sample_metadata <- bind_rows(russo_sample_meta_list)

write_csv(
  russo_qc,
  file.path(qc_dir, "Russo_2025_TPM_ranking_QC.csv")
)

write_csv(
  russo_sample_metadata,
  file.path(qc_dir, "Russo_2025_sample_metadata.csv")
)

for (key in names(russo_rank_list)) {

  write_csv(
    russo_rank_list[[key]],
    file.path(
      tables_dir,
      paste0(key, "_BrdU_vs_DMSO_complete_ranking.csv")
    )
  )
}

cat("\n================ RUSSO RANKING QC ================\n")
print(russo_qc)

# ==============================================================================
# 8. Fold-change-only RRHO helper functions
# ==============================================================================

format_pair_for_rrho_fc <- function(
  bulk_df,
  external_df
) {

  common_symbols <- intersect(
    bulk_df$symbol[
      !is.na(bulk_df$log2FoldChange) &
        is.finite(bulk_df$log2FoldChange)
    ],
    external_df$symbol[
      !is.na(external_df$external_score) &
        is.finite(external_df$external_score)
    ]
  )

  common_symbols <- unique(common_symbols)

  bulk_rank <- bulk_df %>%
    filter(symbol %in% common_symbols) %>%
    transmute(
      gene_symbol = symbol,
      weight = log2FoldChange
    ) %>%
    arrange(dplyr::desc(weight), gene_symbol) %>%
    as.data.frame(stringsAsFactors = FALSE)

  external_rank <- external_df %>%
    filter(symbol %in% common_symbols) %>%
    transmute(
      gene_symbol = symbol,
      weight = external_score
    ) %>%
    arrange(dplyr::desc(weight), gene_symbol) %>%
    as.data.frame(stringsAsFactors = FALSE)

  stopifnot(
    anyDuplicated(bulk_rank$gene_symbol) == 0,
    anyDuplicated(external_rank$gene_symbol) == 0,
    setequal(
      bulk_rank$gene_symbol,
      external_rank$gene_symbol
    ),
    nrow(bulk_rank) == nrow(external_rank)
  )

  list(
    rank1 = bulk_rank,
    rank2 = external_rank,
    common_symbols = common_symbols
  )
}

extract_rrho_overlap <- function(
  rrho_obj,
  quadrant = c("uu", "dd")
) {

  quadrant <- match.arg(quadrant)

  obj_name <- paste0("genelist_", quadrant)
  overlap_name <- paste0(
    "gene_list_overlap_",
    quadrant
  )

  quadrant_obj <- rrho_obj[[obj_name]]

  if (is.null(quadrant_obj)) {
    return(character(0))
  }

  if (!overlap_name %in% names(quadrant_obj)) {
    return(character(0))
  }

  vals <- as.character(
    quadrant_obj[[overlap_name]]
  )

  unique(
    vals[
      !is.na(vals) &
        vals != ""
    ]
  )
}

run_rrho_comparison <- function(
  external_key,
  external_label,
  external_rank_df,
  output_dir
) {

  cat(
    "\nRRHO comparison: Bulk iN vs ",
    external_label,
    "\n",
    sep = ""
  )

  rrho_input <- format_pair_for_rrho_fc(
    bulk_std,
    external_rank_df
  )

  bulk_rank <- rrho_input$rank1
  external_rank <- rrho_input$rank2
  n_common <- length(
    rrho_input$common_symbols
  )

  pair_dir <- file.path(
    output_dir,
    external_key
  )

  dir.create(
    pair_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )

  write_csv(
    as_tibble(bulk_rank),
    file.path(
      pair_dir,
      "Bulk_iN_RRHO_ranked_input.csv"
    )
  )

  write_csv(
    as_tibble(external_rank),
    file.path(
      pair_dir,
      paste0(
        external_key,
        "_RRHO_ranked_input.csv"
      )
    )
  )

  rrho_obj <- RRHO2_initialize(
    bulk_rank,
    external_rank,
    labels = c(
      "Bulk iN",
      external_label
    ),
    log10.ind = TRUE
  )

  save_draw_dual(
    draw_fun = function() {
      RRHO2_heatmap(rrho_obj)
    },
    plot_root = pair_dir,
    filename_base = paste0(
      "RRHO2_Bulk_iN_vs_",
      external_key
    ),
    width = 7,
    height = 6
  )

  save_draw_dual(
    draw_fun = function() {
      RRHO2_vennDiagram(
        rrho_obj,
        type = "uu"
      )
    },
    plot_root = pair_dir,
    filename_base = paste0(
      "RRHO2_UU_Bulk_iN_vs_",
      external_key
    ),
    width = 7,
    height = 6
  )

  save_draw_dual(
    draw_fun = function() {
      RRHO2_vennDiagram(
        rrho_obj,
        type = "dd"
      )
    },
    plot_root = pair_dir,
    filename_base = paste0(
      "RRHO2_DD_Bulk_iN_vs_",
      external_key
    ),
    width = 7,
    height = 6
  )

  uu_genes <- extract_rrho_overlap(
    rrho_obj,
    "uu"
  )

  dd_genes <- extract_rrho_overlap(
    rrho_obj,
    "dd"
  )

  summary <- tibble(
    comparison_key = external_key,
    comparison_label = external_label,
    n_common_rankable_symbols = n_common,
    bulk_fraction_zero_weight = mean(
      bulk_rank$weight == 0
    ),
    external_fraction_zero_weight = mean(
      external_rank$weight == 0
    ),
    RRHO_uu_overlap_n = length(uu_genes),
    RRHO_dd_overlap_n = length(dd_genes),
    RRHO_uu_fraction_common = ifelse(
      n_common > 0,
      length(uu_genes) / n_common,
      NA_real_
    ),
    RRHO_dd_fraction_common = ifelse(
      n_common > 0,
      length(dd_genes) / n_common,
      NA_real_
    )
  )

  overlap_long <- bind_rows(
    tibble(
      comparison_key = external_key,
      comparison_label = external_label,
      quadrant = "uu",
      symbol = uu_genes
    ),
    tibble(
      comparison_key = external_key,
      comparison_label = external_label,
      quadrant = "dd",
      symbol = dd_genes
    )
  )

  list(
    object = rrho_obj,
    summary = summary,
    overlap_genes = overlap_long
  )
}

# ==============================================================================
# 9. Sun RRHO
# ==============================================================================

sun_rrho <- run_rrho_comparison(
  external_key = "sun_LOAD",
  external_label = "Sun LOAD neurons",
  external_rank_df = sun_rank,
  output_dir = sun_rrho_dir
)

# ==============================================================================
# 10. Russo RRHOs
# ==============================================================================

russo_rrho_objects <- list()
russo_rrho_summary_list <- list()
russo_rrho_overlap_list <- list()

for (i in seq_len(nrow(russo_file_config))) {

  cfg <- russo_file_config[i, ]

  obj <- run_rrho_comparison(
    external_key = cfg$key,
    external_label = cfg$label,
    external_rank_df = russo_rank_list[[cfg$key]],
    output_dir = russo_rrho_dir
  )

  russo_rrho_objects[[cfg$key]] <- obj$object
  russo_rrho_summary_list[[cfg$key]] <- obj$summary
  russo_rrho_overlap_list[[cfg$key]] <- obj$overlap_genes
}

# ==============================================================================
# 11. RRHO summary tables
# ==============================================================================

rrho_summary <- bind_rows(
  sun_rrho$summary,
  bind_rows(russo_rrho_summary_list)
)

rrho_overlap_genes <- bind_rows(
  sun_rrho$overlap_genes,
  bind_rows(russo_rrho_overlap_list)
)

write_csv(
  rrho_summary,
  file.path(tables_dir, "RRHO_summary.csv")
)

write_csv(
  rrho_overlap_genes,
  file.path(tables_dir, "RRHO_overlap_genes.csv")
)

saveRDS(
  list(
    sun = sun_rrho$object,
    russo = russo_rrho_objects
  ),
  file.path(results_root, "RRHO_objects.rds")
)

cat("\n================ EXTERNAL RRHO SUMMARY ================\n")
print(rrho_summary)

# ==============================================================================
# 12. Master gene-level table
# ==============================================================================

master_gene_table <- bulk_std %>%
  transmute(
    symbol,
    bulk_iN_log2FC = log2FoldChange,
    bulk_iN_padj = padj,
    bulk_iN_sig_class = sig_class
  )

sun_master_piece <- sun_rank %>%
  transmute(
    symbol,
    Sun_LOAD_delta_log2CPM = external_score,
    Sun_mean_log2CPM = mean_log2_expression
  )

master_gene_table <- full_join(
  master_gene_table,
  sun_master_piece,
  by = "symbol"
)

sun_published_piece <- sun_s5 %>%
  transmute(
    symbol,
    Sun_published_log2FC = log2FoldChange,
    Sun_published_pvalue = pvalue,
    Sun_published_DEG_direction = published_direction
  )

master_gene_table <- full_join(
  master_gene_table,
  sun_published_piece,
  by = "symbol"
)

for (i in seq_len(nrow(russo_file_config))) {

  cfg <- russo_file_config[i, ]

  piece <- russo_rank_list[[cfg$key]] %>%
    transmute(
      symbol,
      score = external_score,
      mean_expr = mean_log2_expression
    )

  score_name <- paste0(
    cfg$key,
    "_delta_log2TPM"
  )

  mean_name <- paste0(
    cfg$key,
    "_mean_log2TPM"
  )

  colnames(piece)[
    colnames(piece) == "score"
  ] <- score_name

  colnames(piece)[
    colnames(piece) == "mean_expr"
  ] <- mean_name

  master_gene_table <- full_join(
    master_gene_table,
    piece,
    by = "symbol"
  )
}

master_gene_table <- master_gene_table %>%
  arrange(symbol)

bulk_deg_external <- master_gene_table %>%
  filter(
    bulk_iN_sig_class %in% c(
      "UP",
      "DOWN"
    )
  ) %>%
  arrange(
    factor(
      bulk_iN_sig_class,
      levels = c("UP", "DOWN")
    ),
    dplyr::desc(abs(bulk_iN_log2FC))
  )

write_csv(
  master_gene_table,
  file.path(tables_dir, "Master_external_gene_table.csv")
)

write_csv(
  bulk_deg_external,
  file.path(tables_dir, "Bulk_iN_DEGs_across_external_comparisons.csv")
)

# ==============================================================================
# 13. Excel workbook
# ==============================================================================

wb <- createWorkbook()

add_table_sheet <- function(
  wb,
  sheet_name,
  df,
  freeze = TRUE
) {

  addWorksheet(
    wb,
    sheet_name
  )

  if (nrow(df) == 0) {
    writeData(
      wb,
      sheet_name,
      "No rows"
    )
    return(invisible(NULL))
  }

  writeDataTable(
    wb,
    sheet_name,
    df,
    tableStyle = "TableStyleMedium2"
  )

  if (freeze) {
    freezePane(
      wb,
      sheet_name,
      firstRow = TRUE
    )
  }

  setColWidths(
    wb,
    sheet_name,
    cols = 1:ncol(df),
    widths = "auto"
  )
}

readme_tbl <- tibble(
  item = c(
    "Purpose",
    "Bulk iN DEG threshold",
    "Sun Venn input",
    "Sun published DEG direction",
    "Sun RRHO input",
    "Sun RRHO ranking",
    "Sun replicate handling",
    "Russo RRHO input",
    "Russo RRHO ranking",
    "Russo zero-expression handling",
    "RRHO ranking rule",
    "Gene identifier level"
  ),
  value = c(
    "Revision 02 external comparison of the updated bulk iN IR-vs-CTL signature with Sun 2024 LOAD neurons and Russo 2025 brain-cell senescence models",
    paste0(
      "padj < ",
      bulk_padj_cut,
      " and |log2FoldChange| > ",
      bulk_lfc_cut
    ),
    "Published Sun et al. Table S5 LOAD-vs-old-HC DEG list; no new DEG threshold is imposed on Sun",
    "Positive published log2FoldChange corresponds to LOAD-upregulated genes; MMP1/MMP3 serve as a direction sanity check",
    "GSE252932 submitter-supplied LOAD-vs-old-HC all-gene CPM matrix",
    "Mean donor-level log2(CPM+1) in LOAD minus mean donor-level log2(CPM+1) in old HC",
    "Replicate spheroids are averaged within donor line first, then the five LOAD and five old-HC donor lines are weighted equally",
    "E-MTAB-15005 deposited all-gene TPM matrices, one matrix per cell type",
    "Mean log2(TPM+1) in BrdU minus mean log2(TPM+1) in DMSO",
    "Genes with TPM=0 in all six samples of a Russo cell type are excluded from that cell type's RRHO ranking",
    "External RRHO uses fold-change-style ranking only on both sides: bulk DESeq2 log2FC versus external expression-derived directional score",
    "HGNC gene symbols; Russo Ensembl IDs are mapped with org.Hs.eg.db and duplicate mappings are resolved by highest mean expression"
  )
)

input_qc <- bind_rows(
  bulk_qc %>%
    mutate(
      note = "Updated bulk iN IR vs CTL"
    ) %>%
    dplyr::select(
      dataset,
      everything()
    ),
  sun_s5_qc %>%
    transmute(
      dataset,
      raw_rows = raw_or_input_rows,
      unique_symbols,
      missing_log2FC = NA_integer_,
      missing_padj = NA_integer_,
      significant_UP = UP,
      significant_DOWN = DOWN,
      note = "Published significant DEG list"
    )
)

add_table_sheet(
  wb,
  "README",
  readme_tbl,
  freeze = FALSE
)

add_table_sheet(
  wb,
  "Input_QC",
  input_qc
)

add_table_sheet(
  wb,
  "Sun_sample_counts",
  sun_sample_counts
)

add_table_sheet(
  wb,
  "Sun_Venn_summary",
  sun_venn_summary
)

add_table_sheet(
  wb,
  "Sun_overlap_genes",
  sun_overlap_genes
)

add_table_sheet(
  wb,
  "Sun_published_DEGs",
  sun_s5
)

add_table_sheet(
  wb,
  "Sun_CPM_ranking",
  sun_rank
)

add_table_sheet(
  wb,
  "Russo_QC",
  russo_qc
)

add_table_sheet(
  wb,
  "RRHO_summary",
  rrho_summary
)

add_table_sheet(
  wb,
  "RRHO_overlap_genes",
  rrho_overlap_genes
)

add_table_sheet(
  wb,
  "Bulk_DEGs_external",
  bulk_deg_external
)

add_table_sheet(
  wb,
  "Master_gene_table",
  master_gene_table
)

# Add each Russo ranking as its own lookup sheet.
russo_sheet_names <- c(
  russo_neuron = "Russo_neuron_rank",
  russo_astrocyte = "Russo_astro_rank",
  russo_endothelial = "Russo_endo_rank",
  russo_microglia = "Russo_micro_rank",
  russo_oligo = "Russo_oligo_rank"
)

for (key in names(russo_rank_list)) {

  add_table_sheet(
    wb,
    russo_sheet_names[[key]],
    russo_rank_list[[key]]
  )
}

xlsx_path <- file.path(
  tables_dir,
  "Revision_02_external_dataset_gene_comparisons.xlsx"
)

saveWorkbook(
  wb,
  xlsx_path,
  overwrite = TRUE
)

# ==============================================================================
# 14. Save QC parameters and session information
# ==============================================================================

parameters_tbl <- tibble(
  parameter = c(
    "bulk_padj_cut",
    "bulk_abs_log2FC_cut",
    "Sun_Venn_threshold",
    "Sun_RRHO_bulk_rank",
    "Sun_RRHO_external_rank",
    "Russo_RRHO_bulk_rank",
    "Russo_RRHO_external_rank",
    "RRHO_gene_identifier"
  ),
  value = c(
    as.character(bulk_padj_cut),
    as.character(bulk_lfc_cut),
    "Published Table S5 membership",
    "bulk DESeq2 log2FoldChange",
    "donor-balanced LOAD minus HC mean log2(CPM+1)",
    "bulk DESeq2 log2FoldChange",
    "BrdU minus DMSO mean log2(TPM+1)",
    "HGNC symbol"
  )
)

write_csv(
  parameters_tbl,
  file.path(qc_dir, "analysis_parameters.csv")
)

capture.output(
  sessionInfo(),
  file = file.path(qc_dir, "sessionInfo.txt")
)

cat("\n============================================================\n")
cat("Revision 02 analysis completed.\n")
cat("Results root:\n", normalizePath(results_root), "\n", sep = "")
cat("Excel workbook:\n", normalizePath(xlsx_path), "\n", sep = "")
cat("============================================================\n")

# ==============================================================================
# Revision 02: Bulk iN vs Russo 2025 brain-cell senescence signatures
#
# Anchor dataset:
#   Updated bulk iN IR vs CTL: iN_IR_vs_CTL_ALL.csv
#
# External dataset:
#   Russo et al., Nature Communications 2025
#   Deposited all-gene TPM matrices for five human brain-cell models:
#     - neurons
#     - astrocytes
#     - endothelial cells
#     - microglia
#     - oligodendrocyte precursor cells
#
# Analysis:
#   1) Calculate BrdU-vs-DMSO directional expression scores for every
#      rankable gene in each Russo cell type:
#
#         mean log2(TPM + 1) BrdU - mean log2(TPM + 1) DMSO
#
#   2) Compare each complete Russo ranked signature with the updated
#      bulk iN IR-vs-CTL ranked signature using RRHO2.
#
#   3) Generate a paper-facing table restricted to the significant
#      bulk iN DEGs, showing the direction of change in each Russo cell type.
#
# Important conventions:
#   - Comparisons are performed at HGNC-symbol level.
#   - External RRHO uses fold-change-style ranking on BOTH sides:
#       bulk iN: DESeq2 log2FoldChange
#       Russo:   BrdU-vs-DMSO delta log2(TPM+1)
#   - No p-value weighting is used for these external RRHO comparisons.
#   - Russo TPM-derived scores are directional rankings, NOT new DEG calls.
#   - Genes with TPM = 0 in all six samples of a Russo cell type are excluded.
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
library(dplyr)
library(tidyr)
library(tibble)
library(openxlsx)
library(svglite)

# AnnotationDbi and org.Hs.eg.db are called explicitly with package
# namespaces below to avoid masking dplyr functions.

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

russo_dir <- file.path(
  project_root,
  "input",
  "external_datasets",
  "Russo_2025_NatCommun",
  "E-MTAB-15005_processed"
)

russo_file_config <- tribble(
  ~key,                ~label,                             ~filename,
  "russo_neuron",      "Russo neurons",                   "SKNMC_Neurons_TPM_values.csv",
  "russo_astrocyte",   "Russo astrocytes",                "SVGA_Astrocytes_TPM_values.csv",
  "russo_endothelial", "Russo endothelial cells",         "HBEC5i_Endothelial_Cells_TPM_values.csv",
  "russo_microglia",   "Russo microglia",                 "HMC3_Microglia_TPM_values.csv",
  "russo_oligo",       "Russo oligodendrocyte precursor", "HOG_OligodendrocytePrecursor_TPM_values.csv"
)

results_root <- file.path(
  project_root,
  "results",
  "Revision_02_external_datasets"
)

# Start each run clean so old Sun outputs or earlier test files cannot remain.
if (dir.exists(results_root)) {
  unlink(results_root, recursive = TRUE, force = TRUE)
}

qc_dir         <- file.path(results_root, "00_QC")
russo_rrho_dir <- file.path(results_root, "01_Russo_RRHO")
tables_dir     <- file.path(results_root, "02_tables")

for (d in c(
  results_root,
  qc_dir,
  russo_rrho_dir,
  tables_dir
)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

required_files <- c(
  bulk_file,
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
# 4. Russo 2025 TPM rankings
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
# 6. Russo RRHOs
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
# 7. Russo RRHO summary tables
# ==============================================================================

rrho_summary <- bind_rows(
  russo_rrho_summary_list
)

rrho_overlap_genes <- bind_rows(
  russo_rrho_overlap_list
)

write_csv(
  rrho_summary,
  file.path(tables_dir, "Russo_RRHO_summary.csv")
)

write_csv(
  rrho_overlap_genes,
  file.path(tables_dir, "Russo_RRHO_overlap_genes.csv")
)

saveRDS(
  russo_rrho_objects,
  file.path(results_root, "Russo_RRHO_objects.rds")
)

cat("\n================ RUSSO RRHO SUMMARY ================\n")
print(rrho_summary)

# ==============================================================================
# 8. Bulk iN DEG-centered Russo comparison table
# ==============================================================================

# Start with ONLY the significant bulk iN DEGs.
# This is the paper-facing gene table.
bulk_deg_russo <- bulk_std %>%
  filter(
    sig_class %in% c("UP", "DOWN")
  ) %>%
  transmute(
    symbol,
    bulk_iN_log2FC = log2FoldChange,
    bulk_iN_padj = padj,
    bulk_iN_direction = sig_class
  )

# Add the continuous Russo BrdU-vs-DMSO score for each cell type.
for (i in seq_len(nrow(russo_file_config))) {
  
  cfg <- russo_file_config[i, ]
  
  score_col <- paste0(
    cfg$key,
    "_delta_log2TPM"
  )
  
  direction_col <- paste0(
    cfg$key,
    "_direction"
  )
  
  concordance_col <- paste0(
    cfg$key,
    "_concordance"
  )
  
  piece <- russo_rank_list[[cfg$key]] %>%
    transmute(
      symbol,
      score = external_score
    )
  
  colnames(piece)[
    colnames(piece) == "score"
  ] <- score_col
  
  bulk_deg_russo <- left_join(
    bulk_deg_russo,
    piece,
    by = "symbol"
  )
  
  # Direction is based ONLY on the sign of the deposited TPM-derived score.
  # This is not a significance call.
  bulk_deg_russo[[direction_col]] <- dplyr::case_when(
    is.na(bulk_deg_russo[[score_col]]) ~ "Unavailable",
    bulk_deg_russo[[score_col]] > 0 ~ "UP in BrdU",
    bulk_deg_russo[[score_col]] < 0 ~ "DOWN in BrdU",
    TRUE ~ "No directional change"
  )
  
  bulk_deg_russo[[concordance_col]] <- dplyr::case_when(
    is.na(bulk_deg_russo[[score_col]]) ~ "Unavailable",
    
    bulk_deg_russo[[score_col]] == 0 ~
      "No directional change",
    
    bulk_deg_russo$bulk_iN_direction == "UP" &
      bulk_deg_russo[[score_col]] > 0 ~
      "Same direction",
    
    bulk_deg_russo$bulk_iN_direction == "DOWN" &
      bulk_deg_russo[[score_col]] < 0 ~
      "Same direction",
    
    TRUE ~ "Opposite direction"
  )
}

bulk_deg_russo <- bulk_deg_russo %>%
  arrange(
    factor(
      bulk_iN_direction,
      levels = c("UP", "DOWN")
    ),
    dplyr::desc(abs(bulk_iN_log2FC))
  )

write_csv(
  bulk_deg_russo,
  file.path(
    tables_dir,
    "Bulk_iN_DEGs_vs_Russo_cell_types.csv"
  )
)

# ==============================================================================
# 9. Excel workbook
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
    "Bulk iN DEG definition",
    "Russo dataset",
    "Russo cell types",
    "Russo external score",
    "RRHO bulk ranking",
    "RRHO Russo ranking",
    "Russo direction columns",
    "Russo concordance columns",
    "Russo zero-expression handling",
    "Gene identifier level",
    "Important interpretation note"
  ),
  value = c(
    "Revision 02 comparison of the updated bulk iN IR-vs-CTL signature with Russo 2025 brain-cell senescence signatures",
    paste0(
      "padj < ",
      bulk_padj_cut,
      " and |log2FoldChange| > ",
      bulk_lfc_cut
    ),
    "E-MTAB-15005 deposited all-gene TPM matrices",
    "Neurons, astrocytes, endothelial cells, microglia, and oligodendrocyte precursor cells",
    "Mean log2(TPM+1) in BrdU minus mean log2(TPM+1) in DMSO",
    "Bulk iN DESeq2 log2FoldChange",
    "Russo BrdU-vs-DMSO delta log2(TPM+1)",
    "UP in BrdU / DOWN in BrdU reflects only the sign of the TPM-derived score and is not a significance call",
    "Same direction means the sign of the Russo score agrees with the significant bulk iN DEG direction",
    "Genes with TPM=0 in all six samples of a Russo cell type are excluded from that cell type's RRHO ranking",
    "HGNC symbols; Russo Ensembl IDs mapped with org.Hs.eg.db",
    "Russo TPM-derived scores are used for directional ranking and RRHO; they are not treated as newly called DEGs"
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
  "Bulk_iN_QC",
  bulk_qc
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
  "Bulk_iN_DEGs_vs_Russo",
  bulk_deg_russo
)

# Keep the complete Russo ranking tables for transparency and gene lookup.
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
  "Revision_02_bulk_iN_vs_Russo_gene_comparisons.xlsx"
)

saveWorkbook(
  wb,
  xlsx_path,
  overwrite = TRUE
)

# ==============================================================================
# 10. Save QC parameters and session information
# ==============================================================================

parameters_tbl <- tibble(
  parameter = c(
    "bulk_padj_cut",
    "bulk_abs_log2FC_cut",
    "Russo_RRHO_bulk_rank",
    "Russo_RRHO_external_rank",
    "Russo_expression_transform",
    "Russo_zero_expression_rule",
    "RRHO_gene_identifier"
  ),
  value = c(
    as.character(bulk_padj_cut),
    as.character(bulk_lfc_cut),
    "bulk DESeq2 log2FoldChange",
    "BrdU minus DMSO mean log2(TPM+1)",
    "log2(TPM+1)",
    "Exclude genes with TPM=0 in all six samples of that cell type",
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
cat("Revision 02 Russo analysis completed.\n")
cat("Results root:\n", normalizePath(results_root), "\n", sep = "")
cat("Excel workbook:\n", normalizePath(xlsx_path), "\n", sep = "")
cat("============================================================\n")

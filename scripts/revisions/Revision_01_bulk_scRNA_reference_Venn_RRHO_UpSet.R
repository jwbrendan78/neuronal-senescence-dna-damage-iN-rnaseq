# ==============================================================================
# Revision 01: Updated bulk iN vs scRNA comparisons
#
# Analyses:
#   1) Pairwise thresholded UP and DOWN DEG Venn diagrams
#   2) Pairwise RRHO2 comparisons using full ranked gene lists
#   3) Combined UP and DOWN UpSet plots across all five datasets
#   4) One Excel workbook containing gene-level results and overlap tables
#
# Anchor dataset:
#   New bulk iN IR vs CTL: iN_IR_vs_CTL_ALL.csv
#
# Comparator datasets:
#   J080 sc pseudobulk IR vs control
#   J080 sc neuron cluster IR vs control
#   J080 sc intermediate cluster IR vs control
#   J080 sc fibroblast cluster IR vs control
#
# DEG threshold:
#   padj < 0.05 AND log2FoldChange > 0.5  => UP
#   padj < 0.05 AND log2FoldChange < -0.5 => DOWN
#
# RRHO ranking:
#   log2FoldChange * -log10(padj)
#   Genes with missing padj are excluded from RRHO only.
#
# IMPORTANT:
#   Open the J_series_revisions R Project before running this script.
#   The script assumes getwd() is the project root.
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(tidyr)
  library(tibble)
  library(ggplot2)
  library(ggvenn)
  library(RRHO2)
  library(UpSetR)
  library(openxlsx)
  library(svglite)
})

options(stringsAsFactors = FALSE)
set.seed(42)

# ==============================================================================
# 0. Project paths and parameters
# ==============================================================================

project_root <- getwd()
input_dir <- file.path(project_root, "input", "DEG_tables")
dir.create(input_dir, recursive = TRUE, showWarnings = FALSE)

results_root <- file.path(
  project_root,
  "results",
  "Revision_01_bulk_scRNA"
)

# Start each run with a clean analysis-output folder so stale figures/tables
# from earlier versions of Script 1 cannot remain.
if (dir.exists(results_root)) {
  unlink(results_root, recursive = TRUE, force = TRUE)
}

qc_dir      <- file.path(results_root, "00_QC")
venn_dir    <- file.path(results_root, "01_pairwise_Venn")
rrho_dir    <- file.path(results_root, "02_RRHO")
upset_dir   <- file.path(results_root, "03_UpSet")
tables_dir  <- file.path(results_root, "04_tables")

for (d in c(results_root, qc_dir, venn_dir, rrho_dir, upset_dir, tables_dir)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

padj_cut <- 0.05
lfc_cut  <- 0.5

# Dataset definitions. Positive log2FC means IR relative to control.
dataset_config <- tribble(
  ~key,              ~label,              ~filename,                               ~symbol_col, ~contrast,
  "bulk_iN",         "Bulk iN",           "iN_IR_vs_CTL_ALL.csv",                 "gene_name", "IR vs CTL",
  "sc_pseudobulk",   "sc pseudobulk",     "J080sc_pseudobulk_degs.csv",           "symbol",    "IR vs control",
  "sc_neuron",       "sc neuron",         "J080sc_neuroncluster_degs.csv",        "symbol",    "IR vs control",
  "sc_intermediate", "sc intermediate",   "J080sc_intermediatecluster_degs.csv",  "symbol",    "IR vs control",
  "sc_fibroblast",   "sc fibroblast",     "J080sc_fibroblastcluster_degs.csv",    "symbol",    "IR vs control"
)

anchor_key <- "bulk_iN"
comparator_keys <- dataset_config$key[dataset_config$key != anchor_key]

# Stop immediately if a required input file is missing.
expected_files <- file.path(input_dir, dataset_config$filename)
missing_files <- expected_files[!file.exists(expected_files)]

if (length(missing_files) > 0) {
  stop(
    "Missing input file(s):\n",
    paste(missing_files, collapse = "\n"),
    "\n\nCopy the required DEG CSV files into: ", input_dir
  )
}

# ==============================================================================
# 1. Plot saving helpers
# ==============================================================================

save_gg_dual <- function(p, plot_root, filename_base,
                         width = 7, height = 6, dpi = 300) {
  png_dir <- file.path(plot_root, "PNG")
  svg_dir <- file.path(plot_root, "SVG")
  dir.create(png_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(svg_dir, recursive = TRUE, showWarnings = FALSE)

  ggsave(
    filename = file.path(png_dir, paste0(filename_base, ".png")),
    plot = p,
    width = width,
    height = height,
    dpi = dpi
  )

  svglite::svglite(
    file = file.path(svg_dir, paste0(filename_base, ".svg")),
    width = width,
    height = height
  )
  print(p)
  dev.off()
}

# For RRHO2 / UpSetR functions that draw directly to the active device.
save_draw_dual <- function(draw_fun, plot_root, filename_base,
                           width = 7, height = 6, dpi = 300) {
  png_dir <- file.path(plot_root, "PNG")
  svg_dir <- file.path(plot_root, "SVG")
  dir.create(png_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(svg_dir, recursive = TRUE, showWarnings = FALSE)

  png(
    filename = file.path(png_dir, paste0(filename_base, ".png")),
    width = width,
    height = height,
    units = "in",
    res = dpi
  )
  draw_fun()
  dev.off()

  svglite::svglite(
    file = file.path(svg_dir, paste0(filename_base, ".svg")),
    width = width,
    height = height
  )
  draw_fun()
  dev.off()
}

# ==============================================================================
# 2. DEG-table standardization
# ==============================================================================

standardize_deg <- function(path, dataset_key, symbol_col,
                            padj_cut = 0.05, lfc_cut = 0.5) {

  raw <- readr::read_csv(path, show_col_types = FALSE)

  required_cols <- c(symbol_col, "log2FoldChange", "padj")
  missing_cols <- setdiff(required_cols, colnames(raw))
  if (length(missing_cols) > 0) {
    stop(
      "Dataset ", dataset_key, " is missing required column(s): ",
      paste(missing_cols, collapse = ", ")
    )
  }

  raw2 <- raw %>%
    mutate(
      source_row = row_number(),
      symbol = trimws(as.character(.data[[symbol_col]])),
      symbol = na_if(symbol, ""),
      abs_lfc_for_sort = abs(log2FoldChange),
      padj_missing_for_sort = is.na(padj)
    ) %>%
    filter(!is.na(symbol))

  # Record duplicate-symbol rows before collapsing.
  duplicate_report <- raw2 %>%
    add_count(symbol, name = "n_rows_for_symbol") %>%
    filter(n_rows_for_symbol > 1) %>%
    arrange(symbol, padj_missing_for_sort, padj, desc(abs_lfc_for_sort), source_row) %>%
    mutate(dataset = dataset_key, .before = 1)

  # RRHO and set comparisons require one row per gene symbol.
  # Deterministic duplicate rule:
  #   1) prefer a row with non-missing padj
  #   2) then the smallest padj
  #   3) then the largest absolute log2FC
  #   4) then the earliest source row
  collapsed <- raw2 %>%
    arrange(symbol, padj_missing_for_sort, padj, desc(abs_lfc_for_sort), source_row) %>%
    group_by(symbol) %>%
    slice(1) %>%
    ungroup() %>%
    mutate(
      sig_class = case_when(
        !is.na(padj) & padj < padj_cut & !is.na(log2FoldChange) & log2FoldChange >  lfc_cut ~ "UP",
        !is.na(padj) & padj < padj_cut & !is.na(log2FoldChange) & log2FoldChange < -lfc_cut ~ "DOWN",
        TRUE ~ "NS"
      )
    ) %>%
    select(
      symbol,
      any_of(c("gene_id", "ensembl")),
      any_of(c("baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj")),
      sig_class,
      source_row
    )

  qc <- tibble(
    dataset = dataset_key,
    input_file = basename(path),
    raw_rows = nrow(raw),
    rows_with_nonblank_symbol = nrow(raw2),
    unique_symbols_after_collapse = nrow(collapsed),
    duplicate_symbol_rows = nrow(duplicate_report),
    symbols_with_missing_padj = sum(is.na(collapsed$padj)),
    significant_UP = sum(collapsed$sig_class == "UP"),
    significant_DOWN = sum(collapsed$sig_class == "DOWN")
  )

  list(
    data = collapsed,
    duplicates = duplicate_report,
    qc = qc
  )
}

# Read all datasets.
deg_list <- list()
qc_list <- list()
duplicate_list <- list()

for (i in seq_len(nrow(dataset_config))) {
  cfg <- dataset_config[i, ]

  obj <- standardize_deg(
    path = file.path(input_dir, cfg$filename),
    dataset_key = cfg$key,
    symbol_col = cfg$symbol_col,
    padj_cut = padj_cut,
    lfc_cut = lfc_cut
  )

  deg_list[[cfg$key]] <- obj$data
  qc_list[[cfg$key]] <- obj$qc

  if (nrow(obj$duplicates) > 0) {
    duplicate_list[[cfg$key]] <- obj$duplicates
  }
}

input_qc <- bind_rows(qc_list) %>%
  left_join(dataset_config %>% select(key, label, contrast), by = c("dataset" = "key")) %>%
  relocate(label, contrast, .after = dataset)

write_csv(input_qc, file.path(qc_dir, "input_QC_summary.csv"))

if (length(duplicate_list) > 0) {
  duplicate_rows_all <- bind_rows(duplicate_list)
  write_csv(
    duplicate_rows_all,
    file.path(qc_dir, "duplicate_symbol_rows_resolved.csv")
  )
} else {
  duplicate_rows_all <- tibble()
}

cat("\n================ INPUT QC ================\n")
print(input_qc)

# ==============================================================================
# 3. Pairwise thresholded DEG Venn diagrams
# ==============================================================================

make_ggvenn2 <- function(A, B,
                         A_name, B_name,
                         fill,
                         title = "") {
  venn_data <- setNames(
    list(unique(A), unique(B)),
    c(A_name, B_name)
  )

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

get_sig_symbols <- function(df, direction = c("UP", "DOWN")) {
  direction <- match.arg(direction)
  df %>%
    filter(sig_class == direction) %>%
    pull(symbol) %>%
    unique()
}

pairwise_summary_list <- list()
pairwise_overlap_gene_list <- list()

bulk_df <- deg_list[[anchor_key]]
bulk_label <- dataset_config$label[dataset_config$key == anchor_key]

for (comp_key in comparator_keys) {

  comp_df <- deg_list[[comp_key]]
  comp_label <- dataset_config$label[dataset_config$key == comp_key]

  for (direction in c("UP", "DOWN")) {

    bulk_symbols <- get_sig_symbols(bulk_df, direction)
    comp_symbols <- get_sig_symbols(comp_df, direction)

    overlap_symbols <- intersect(bulk_symbols, comp_symbols)
    union_symbols <- union(bulk_symbols, comp_symbols)
    bulk_only_symbols <- setdiff(bulk_symbols, comp_symbols)
    comp_only_symbols <- setdiff(comp_symbols, bulk_symbols)

    out_dir <- file.path(venn_dir, comp_key, direction)
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

    write_csv(tibble(symbol = bulk_symbols),
              file.path(out_dir, paste0("Bulk_iN_", direction, "_symbols.csv")))
    write_csv(tibble(symbol = comp_symbols),
              file.path(out_dir, paste0(comp_key, "_", direction, "_symbols.csv")))
    write_csv(tibble(symbol = overlap_symbols),
              file.path(out_dir, paste0("INTERSECTION_Bulk_iN_x_", comp_key, "_", direction, ".csv")))
    write_csv(tibble(symbol = bulk_only_symbols),
              file.path(out_dir, paste0("Bulk_iN_only_", direction, ".csv")))
    write_csv(tibble(symbol = comp_only_symbols),
              file.path(out_dir, paste0(comp_key, "_only_", direction, ".csv")))
    write_csv(tibble(symbol = union_symbols),
              file.path(out_dir, paste0("UNION_Bulk_iN_plus_", comp_key, "_", direction, ".csv")))

    n_bulk <- length(bulk_symbols)
    n_comp <- length(comp_symbols)
    n_overlap <- length(overlap_symbols)
    n_union <- length(union_symbols)

    pairwise_summary_list[[paste(comp_key, direction, sep = "_")]] <- tibble(
      comparison_key = comp_key,
      comparison_label = comp_label,
      direction = direction,
      n_bulk = n_bulk,
      n_comparator = n_comp,
      n_overlap = n_overlap,
      n_union = n_union,
      pct_bulk_shared = ifelse(n_bulk > 0, 100 * n_overlap / n_bulk, NA_real_),
      pct_comparator_shared = ifelse(n_comp > 0, 100 * n_overlap / n_comp, NA_real_),
      jaccard = ifelse(n_union > 0, n_overlap / n_union, NA_real_)
    )

    # Gene-level detail for the overlap.
    if (length(overlap_symbols) > 0) {
      overlap_detail <- inner_join(
        bulk_df %>%
          filter(symbol %in% overlap_symbols) %>%
          select(symbol,
                 bulk_log2FoldChange = log2FoldChange,
                 bulk_pvalue = pvalue,
                 bulk_padj = padj),
        comp_df %>%
          filter(symbol %in% overlap_symbols) %>%
          select(symbol,
                 comparator_log2FoldChange = log2FoldChange,
                 comparator_pvalue = pvalue,
                 comparator_padj = padj),
        by = "symbol"
      ) %>%
        mutate(
          comparison_key = comp_key,
          comparison_label = comp_label,
          direction = direction,
          .before = 1
        )

      pairwise_overlap_gene_list[[paste(comp_key, direction, sep = "_")]] <- overlap_detail
    }

    fill_cols <- if (direction == "UP") {
      c("#b2182b", "#f4a6a6")
    } else {
      c("#08519c", "#bdd7e7")
    }

    p_venn <- make_ggvenn2(
      A = bulk_symbols,
      B = comp_symbols,
      A_name = paste0("Bulk iN ", direction),
      B_name = paste0(comp_label, " ", direction),
      fill = fill_cols,
      title = paste0("Bulk iN vs ", comp_label, " | ", direction, " DEGs")
    )

    save_gg_dual(
      p = p_venn,
      plot_root = out_dir,
      filename_base = paste0("Venn_Bulk_iN_vs_", comp_key, "_", direction),
      width = 6.5,
      height = 5.5,
      dpi = 300
    )
  }
}

pairwise_summary <- bind_rows(pairwise_summary_list)
pairwise_overlap_genes <- if (length(pairwise_overlap_gene_list) > 0) {
  bind_rows(pairwise_overlap_gene_list)
} else {
  tibble()
}

write_csv(pairwise_summary, file.path(tables_dir, "pairwise_thresholded_DEG_summary.csv"))
if (nrow(pairwise_overlap_genes) > 0) {
  write_csv(pairwise_overlap_genes, file.path(tables_dir, "pairwise_thresholded_overlap_genes.csv"))
}

cat("\n================ PAIRWISE THRESHOLDED DEG SUMMARY ================\n")
print(pairwise_summary)

# ==============================================================================
# 4. Combined UP / DOWN UpSet plots
# ==============================================================================

make_set_list <- function(direction = c("UP", "DOWN")) {
  direction <- match.arg(direction)
  out <- lapply(deg_list[dataset_config$key], get_sig_symbols, direction = direction)
  names(out) <- dataset_config$key
  out
}

make_membership_table <- function(set_list, suffix) {
  all_symbols <- sort(unique(unlist(set_list, use.names = FALSE)))
  out <- tibble(symbol = all_symbols)

  for (nm in names(set_list)) {
    out[[paste0(nm, "_", suffix)]] <- out$symbol %in% set_list[[nm]]
  }

  out
}

up_sets <- make_set_list("UP")
down_sets <- make_set_list("DOWN")

up_membership <- make_membership_table(up_sets, "UP")
down_membership <- make_membership_table(down_sets, "DOWN")

deg_membership <- full_join(up_membership, down_membership, by = "symbol") %>%
  mutate(across(-symbol, ~ replace_na(.x, FALSE)))

write_csv(deg_membership, file.path(tables_dir, "DEG_membership_for_UpSet.csv"))

# Use short display names only for plotting.
display_names <- c(
  bulk_iN = "Bulk iN",
  sc_pseudobulk = "sc pseudobulk",
  sc_neuron = "sc neuron",
  sc_intermediate = "sc intermediate",
  sc_fibroblast = "sc fibroblast"
)

save_upset <- function(set_list, direction, color, filename_base) {
  
  display_list <- setNames(
    set_list,
    unname(display_names[names(set_list)])
  )
  
  upset_df <- UpSetR::fromList(display_list)
  ordered_sets <- unname(display_names[dataset_config$key])
  
  draw_fun <- function() {
    
    p <- UpSetR::upset(
      upset_df,
      sets = rev(ordered_sets),
      keep.order = TRUE,
      nsets = length(ordered_sets),
      nintersects = 60,
      order.by = c("freq", "degree"),
      decreasing = c(TRUE, FALSE),
      main.bar.color = color,
      sets.bar.color = color,
      matrix.color = "black",
      shade.color = "grey90",
      shade.alpha = 0.5,
      point.size = 2.8,
      line.size = 1,
      mainbar.y.label = "Intersection size",
      sets.x.label = paste0(direction, " significant DEGs"),
      text.scale = c(1.4, 1.3, 1.2, 1.2, 1.2, 1.1)
    )
    
    print(p)
  }
  
  save_draw_dual(
    draw_fun = draw_fun,
    plot_root = upset_dir,
    filename_base = filename_base,
    width = 11,
    height = 7,
    dpi = 300
  )
}

save_upset(
  set_list = up_sets,
  direction = "UP",
  color = "#b2182b",
  filename_base = "UpSet_all_datasets_UP"
)

save_upset(
  set_list = down_sets,
  direction = "DOWN",
  color = "#08519c",
  filename_base = "UpSet_all_datasets_DOWN"
)

# ==============================================================================
# 5. RRHO2: pairwise comparisons against updated bulk iN
# ==============================================================================

format_pair_for_rrho <- function(df1, df2) {

  # Exclude missing padj and missing LFC from RRHO only.
  d1 <- df1 %>%
    filter(!is.na(padj), !is.na(log2FoldChange), is.finite(padj), is.finite(log2FoldChange))

  d2 <- df2 %>%
    filter(!is.na(padj), !is.na(log2FoldChange), is.finite(padj), is.finite(log2FoldChange))

  common_symbols <- intersect(d1$symbol, d2$symbol)
  common_symbols <- sort(unique(common_symbols))

  d1 <- d1 %>% filter(symbol %in% common_symbols)
  d2 <- d2 %>% filter(symbol %in% common_symbols)

  make_rank <- function(df) {
    df %>%
      mutate(
        padj_for_rank = ifelse(padj == 0, 1e-305, padj),
        weight = log2FoldChange * -log10(padj_for_rank)
      ) %>%
      filter(is.finite(weight)) %>%
      arrange(desc(weight), symbol) %>%
      select(gene_symbol = symbol, weight)
  }

  r1 <- make_rank(d1)
  r2 <- make_rank(d2)

  # After finite-weight filtering, enforce exactly the same genes in both ranks.
  final_common <- intersect(r1$gene_symbol, r2$gene_symbol)
  r1 <- r1 %>% filter(gene_symbol %in% final_common) %>% arrange(desc(weight), gene_symbol)
  r2 <- r2 %>% filter(gene_symbol %in% final_common) %>% arrange(desc(weight), gene_symbol)

  list(
    rank1 = r1,
    rank2 = r2,
    common_symbols = final_common
  )
}

extract_rrho_overlap <- function(rrho_obj, quadrant = c("uu", "dd")) {
  
  quadrant <- match.arg(quadrant)
  
  obj_name <- paste0("genelist_", quadrant)
  overlap_name <- paste0("gene_list_overlap_", quadrant)
  
  quadrant_obj <- rrho_obj[[obj_name]]
  
  if (is.null(quadrant_obj)) {
    return(character(0))
  }
  
  if (!overlap_name %in% names(quadrant_obj)) {
    return(character(0))
  }
  
  vals <- quadrant_obj[[overlap_name]]
  vals <- as.character(vals)
  
  unique(vals[!is.na(vals) & vals != ""])
}

rrhos <- list()
rrho_summary_list <- list()
rrho_overlap_long_list <- list()

for (comp_key in comparator_keys) {

  comp_df <- deg_list[[comp_key]]
  comp_label <- dataset_config$label[dataset_config$key == comp_key]

  cat("\nRRHO comparison: Bulk iN vs ", comp_label, "\n", sep = "")

  rrho_input <- format_pair_for_rrho(bulk_df, comp_df)
  
  # RRHO2 expects ordinary base data.frames rather than tibbles.
  bulk_rank <- as.data.frame(rrho_input$rank1, stringsAsFactors = FALSE)
  comp_rank <- as.data.frame(rrho_input$rank2, stringsAsFactors = FALSE)
  
  n_common <- length(rrho_input$common_symbols)
  
  # Sanity checks before RRHO2.
  stopifnot(
    anyDuplicated(bulk_rank$gene_symbol) == 0,
    anyDuplicated(comp_rank$gene_symbol) == 0,
    setequal(bulk_rank$gene_symbol, comp_rank$gene_symbol),
    nrow(bulk_rank) == nrow(comp_rank)
  )

  if (n_common < 100) {
    warning("Skipping RRHO for ", comp_key, ": fewer than 100 common rankable symbols.")
    next
  }

  frac_zero_bulk <- mean(bulk_rank$weight == 0)
  frac_zero_comp <- mean(comp_rank$weight == 0)

  if (frac_zero_bulk > 0.95 || frac_zero_comp > 0.95) {
    warning("Skipping RRHO for ", comp_key, ": >95% zero weights in one ranked list.")
    next
  }

  comp_rrho_dir <- file.path(rrho_dir, comp_key)
  dir.create(comp_rrho_dir, recursive = TRUE, showWarnings = FALSE)

  # Export exact rank inputs used.
  write_csv(bulk_rank, file.path(comp_rrho_dir, "RRHO_input_Bulk_iN.csv"))
  write_csv(comp_rank, file.path(comp_rrho_dir, paste0("RRHO_input_", comp_key, ".csv")))

  rrho_obj <- RRHO2_initialize(
    bulk_rank,
    comp_rank,
    labels = c("Bulk iN", comp_label),
    log10.ind = TRUE
  )

  rrhos[[comp_key]] <- rrho_obj

  save_draw_dual(
    draw_fun = function() RRHO2_heatmap(rrho_obj),
    plot_root = comp_rrho_dir,
    filename_base = paste0("RRHO2_Bulk_iN_vs_", comp_key),
    width = 7,
    height = 6,
    dpi = 300
  )

  save_draw_dual(
    draw_fun = function() RRHO2_vennDiagram(rrho_obj, type = "uu"),
    plot_root = comp_rrho_dir,
    filename_base = paste0("RRHO2_uu_Bulk_iN_vs_", comp_key),
    width = 7,
    height = 6,
    dpi = 300
  )

  save_draw_dual(
    draw_fun = function() RRHO2_vennDiagram(rrho_obj, type = "dd"),
    plot_root = comp_rrho_dir,
    filename_base = paste0("RRHO2_dd_Bulk_iN_vs_", comp_key),
    width = 7,
    height = 6,
    dpi = 300
  )

  uu_symbols <- extract_rrho_overlap(rrho_obj, "uu")
  dd_symbols <- extract_rrho_overlap(rrho_obj, "dd")

  write_csv(
    tibble(symbol = uu_symbols),
    file.path(comp_rrho_dir, "RRHO_uu_overlap_symbols.csv")
  )
  write_csv(
    tibble(symbol = dd_symbols),
    file.path(comp_rrho_dir, "RRHO_dd_overlap_symbols.csv")
  )

  rrho_summary_list[[comp_key]] <- tibble(
    comparison_key = comp_key,
    comparison_label = comp_label,
    n_common_rankable_symbols = n_common,
    bulk_fraction_zero_weight = frac_zero_bulk,
    comparator_fraction_zero_weight = frac_zero_comp,
    RRHO_uu_overlap_n = length(uu_symbols),
    RRHO_dd_overlap_n = length(dd_symbols)
  )

  if (length(uu_symbols) > 0) {
    rrho_overlap_long_list[[paste0(comp_key, "_uu")]] <- tibble(
      comparison_key = comp_key,
      comparison_label = comp_label,
      quadrant = "uu",
      symbol = uu_symbols
    )
  }

  if (length(dd_symbols) > 0) {
    rrho_overlap_long_list[[paste0(comp_key, "_dd")]] <- tibble(
      comparison_key = comp_key,
      comparison_label = comp_label,
      quadrant = "dd",
      symbol = dd_symbols
    )
  }
}

rrho_summary <- bind_rows(rrho_summary_list)
rrho_overlap_genes <- if (length(rrho_overlap_long_list) > 0) {
  bind_rows(rrho_overlap_long_list)
} else {
  tibble()
}

saveRDS(rrhos, file.path(rrho_dir, "RRHO_objects.rds"))
write_csv(rrho_summary, file.path(tables_dir, "RRHO_summary.csv"))
if (nrow(rrho_overlap_genes) > 0) {
  write_csv(rrho_overlap_genes, file.path(tables_dir, "RRHO_overlap_genes.csv"))
}

cat("\n================ RRHO SUMMARY ================\n")
print(rrho_summary)

# ==============================================================================
# 6. Master gene-level table
# ==============================================================================

make_master_piece <- function(df, key) {
  x <- df %>%
    select(
      symbol,
      any_of(c("gene_id", "ensembl", "baseMean", "log2FoldChange",
               "lfcSE", "stat", "pvalue", "padj", "sig_class"))
    )

  names_to_rename <- setdiff(colnames(x), "symbol")
  x <- x %>%
    rename_with(
      .fn = ~ paste0(key, "_", .x),
      .cols = all_of(names_to_rename)
    )

  x
}

master_gene_table <- NULL
for (key in dataset_config$key) {
  piece <- make_master_piece(deg_list[[key]], key)

  if (is.null(master_gene_table)) {
    master_gene_table <- piece
  } else {
    master_gene_table <- full_join(master_gene_table, piece, by = "symbol")
  }
}

master_gene_table <- master_gene_table %>% arrange(symbol)

bulk_deg_comparison <- master_gene_table %>%
  filter(bulk_iN_sig_class %in% c("UP", "DOWN")) %>%
  arrange(factor(bulk_iN_sig_class, levels = c("UP", "DOWN")), bulk_iN_padj)

write_csv(master_gene_table, file.path(tables_dir, "Master_gene_table.csv"))
write_csv(bulk_deg_comparison, file.path(tables_dir, "Bulk_iN_DEGs_across_all_comparisons.csv"))

# ==============================================================================
# 7. Excel workbook for supplement / gene lookup
# ==============================================================================

readme_tbl <- tibble(
  item = c(
    "Purpose",
    "Anchor dataset",
    "Comparator 1",
    "Comparator 2",
    "Comparator 3",
    "Comparator 4",
    "UP DEG definition",
    "DOWN DEG definition",
    "RRHO ranking",
    "RRHO missing padj handling",
    "Duplicate symbol handling",
    "Workbook note"
  ),
  value = c(
    "Revision 01 comparison of the updated bulk iN IR-vs-CTL signature with existing J080 scRNA-derived signatures",
    "bulk_iN: updated bulk iN IR vs CTL",
    "sc_pseudobulk: J080 scRNA pseudobulk IR vs control",
    "sc_neuron: J080 scRNA neuron cluster IR vs control",
    "sc_intermediate: J080 scRNA intermediate cluster IR vs control",
    "sc_fibroblast: J080 scRNA fibroblast cluster IR vs control",
    paste0("padj < ", padj_cut, " and log2FoldChange > ", lfc_cut),
    paste0("padj < ", padj_cut, " and log2FoldChange < -", lfc_cut),
    "log2FoldChange * -log10(padj), matching the existing RRHO framework",
    "Genes with missing padj are excluded from RRHO only",
    "One row per HGNC symbol. Prefer non-missing padj, then smallest padj, then largest absolute log2FC, then earliest source row",
    "Master_gene_table contains one row per symbol and all available statistics from the five analyzed datasets"
  )
)

wb <- createWorkbook()

add_table_sheet <- function(wb, sheet_name, df, freeze = TRUE) {
  addWorksheet(wb, sheet_name)

  if (nrow(df) == 0) {
    writeData(wb, sheet = sheet_name, x = "No rows")
    return(invisible(NULL))
  }

  writeDataTable(
    wb,
    sheet = sheet_name,
    x = df,
    tableStyle = "TableStyleMedium2",
    withFilter = TRUE
  )

  if (freeze) {
    freezePane(wb, sheet = sheet_name, firstActiveRow = 2)
  }

  setColWidths(
    wb,
    sheet = sheet_name,
    cols = seq_len(ncol(df)),
    widths = "auto"
  )
}

add_table_sheet(wb, "README", readme_tbl, freeze = FALSE)
add_table_sheet(wb, "Input_QC", input_qc)
add_table_sheet(wb, "Pairwise_summary", pairwise_summary)
add_table_sheet(wb, "Pairwise_overlap_genes", pairwise_overlap_genes)
add_table_sheet(wb, "DEG_membership", deg_membership)
add_table_sheet(wb, "RRHO_summary", rrho_summary)
add_table_sheet(wb, "RRHO_overlap_genes", rrho_overlap_genes)
add_table_sheet(wb, "Bulk_DEGs_comparison", bulk_deg_comparison)
add_table_sheet(wb, "Master_gene_table", master_gene_table)

xlsx_path <- file.path(
  tables_dir,
  "Revision_01_bulk_scRNA_gene_comparisons.xlsx"
)

saveWorkbook(wb, xlsx_path, overwrite = TRUE)

# ==============================================================================
# 8. Save parameters and session info
# ==============================================================================

parameters_tbl <- tibble(
  parameter = c("padj_cut", "lfc_cut", "RRHO_score", "symbol_level"),
  value = c(
    as.character(padj_cut),
    as.character(lfc_cut),
    "log2FoldChange * -log10(padj)",
    "TRUE"
  )
)

write_csv(parameters_tbl, file.path(qc_dir, "analysis_parameters.csv"))
capture.output(sessionInfo(), file = file.path(qc_dir, "sessionInfo.txt"))

cat("\n============================================================\n")
cat("Revision 01 analysis completed.\n")
cat("Results root:\n", normalizePath(results_root), "\n", sep = "")
cat("Excel workbook:\n", normalizePath(xlsx_path), "\n", sep = "")
cat("============================================================\n")

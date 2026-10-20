# ==============================================================================
# Revision 03: Apoptosis / programmed-cell-death GSEA in bulk iNs
#
# Input:
#   input/DEG_tables/iN_IR_vs_CTL_ALL.csv
#
# Biological question:
#   Does the IR-induced bulk iN transcriptional response show coordinated
#   enrichment or depletion of prespecified apoptosis / programmed-cell-death
#   pathways?
#
# Analysis conventions:
#   - Uses the COMPLETE bulk iN IR-vs-CTL DEG table, not only significant DEGs.
#   - Ranks genes by the DESeq2 Wald statistic ("stat"), matching the GSEA
#     ranking convention used in the Jena revision analysis.
#   - Runs fgseaMultilevel across complete MSigDB collections:
#       Hallmark
#       GO Biological Process
#       Reactome
#   - Extracts a small, prespecified apoptosis/programmed-cell-death panel
#     AFTER collection-wide GSEA, so each pathway retains the FDR calculated
#     within its full MSigDB collection.
#
# Wheel plot encoding:
#   - Bar length = |NES|
#   - + / minus symbol = enrichment direction
#   - Fill = -log10(FDR)
#
# Direction:
#   Positive NES = enrichment toward IR
#   Negative NES = enrichment toward CTL
#
# IMPORTANT INTERPRETATION NOTE:
#   This analysis tests coordinated transcriptional enrichment/depletion of
#   apoptosis-related gene sets. It does not by itself prove functional
#   apoptosis resistance.
#
# IMPORTANT:
#   Open the J_series_revisions R Project before running this script.
#   The script assumes getwd() is the project root.
# ==============================================================================

options(stringsAsFactors = FALSE)
set.seed(42)

# ==============================================================================
# 0. Required packages
# ==============================================================================

required_packages <- c(
  "fgsea",
  "msigdbr",
  "dplyr",
  "readr",
  "tibble",
  "ggplot2",
  "stringr",
  "svglite"
)

missing_packages <- required_packages[
  !vapply(
    required_packages,
    requireNamespace,
    quietly = TRUE,
    FUN.VALUE = logical(1)
  )
]

if (length(missing_packages) > 0) {
  stop(
    "Install these packages before continuing: ",
    paste(missing_packages, collapse = ", ")
  )
}

suppressPackageStartupMessages({
  library(fgsea)
  library(msigdbr)
  library(dplyr)
  library(readr)
  library(tibble)
  library(ggplot2)
  library(stringr)
  library(svglite)
})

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

results_root <- file.path(
  project_root,
  "results",
  "Revision_03_apoptosis_GSEA"
)

# Start each run clean.
if (dir.exists(results_root)) {
  unlink(
    results_root,
    recursive = TRUE,
    force = TRUE
  )
}

qc_dir <- file.path(
  results_root,
  "00_QC"
)

geneset_dir <- file.path(
  results_root,
  "01_gene_sets"
)

rank_dir <- file.path(
  results_root,
  "02_ranked_list"
)

gsea_dir <- file.path(
  results_root,
  "03_GSEA_tables"
)

wheel_dir <- file.path(
  results_root,
  "04_wheel_plot"
)

wheel_png_dir <- file.path(
  wheel_dir,
  "PNG"
)

wheel_svg_dir <- file.path(
  wheel_dir,
  "SVG"
)

for (d in c(
  results_root,
  qc_dir,
  geneset_dir,
  rank_dir,
  gsea_dir,
  wheel_dir,
  wheel_png_dir,
  wheel_svg_dir
)) {
  dir.create(
    d,
    recursive = TRUE,
    showWarnings = FALSE
  )
}

if (!file.exists(bulk_file)) {
  stop(
    "Bulk DEG file not found:\n",
    bulk_file
  )
}

# ==============================================================================
# 2. Load bulk iN IR-vs-CTL results and create signed Wald-like ranking
# ==============================================================================

bulk_raw <- readr::read_csv(
  bulk_file,
  show_col_types = FALSE
)

required_bulk_columns <- c(
  "gene_name",
  "log2FoldChange",
  "pvalue"
)

missing_bulk_columns <- setdiff(
  required_bulk_columns,
  colnames(bulk_raw)
)

if (length(missing_bulk_columns) > 0) {
  stop(
    "The bulk DEG table is missing required column(s): ",
    paste(
      missing_bulk_columns,
      collapse = ", "
    ),
    "\n\nExpected gene_name, log2FoldChange, and pvalue."
  )
}

# ------------------------------------------------------------------
# Ranking statistic
#
# The exported bulk table does not contain the original DESeq2
# Wald-statistic column. Because the DESeq2 p-value is a two-sided
# Wald-test p-value, reconstruct the magnitude of the corresponding
# normal Z statistic from pvalue and restore its sign using log2FC:
#
#   signed_Z = sign(log2FC) * qnorm(pvalue / 2, lower.tail = TRUE)
#
# Written equivalently below using lower.tail = FALSE.
#
# This preserves direction and gene-level statistical strength and is
# much closer to the original Wald-stat ranking than log2FC alone.
# ------------------------------------------------------------------

bulk_rank_df <- bulk_raw %>%
  dplyr::transmute(
    source_row = dplyr::row_number(),
    
    gene_symbol = trimws(
      as.character(gene_name)
    ),
    
    log2FoldChange = suppressWarnings(
      as.numeric(log2FoldChange)
    ),
    
    pvalue = suppressWarnings(
      as.numeric(pvalue)
    )
  ) %>%
  dplyr::filter(
    !is.na(gene_symbol),
    gene_symbol != "",
    is.finite(log2FoldChange),
    !is.na(pvalue),
    pvalue >= 0,
    pvalue <= 1
  ) %>%
  dplyr::mutate(
    
    # Avoid Inf when DESeq2 exports an extremely small p-value as zero.
    pvalue_for_rank = pmax(
      pvalue,
      .Machine$double.xmin
    ),
    
    rank_stat = dplyr::case_when(
      log2FoldChange > 0 ~
        stats::qnorm(
          pvalue_for_rank / 2,
          lower.tail = FALSE
        ),
      
      log2FoldChange < 0 ~
        -stats::qnorm(
          pvalue_for_rank / 2,
          lower.tail = FALSE
        ),
      
      TRUE ~ 0
    )
  ) %>%
  dplyr::filter(
    is.finite(rank_stat)
  ) %>%
  dplyr::group_by(
    gene_symbol
  ) %>%
  
  # If duplicated symbols occur, retain the row with the strongest
  # absolute signed ranking statistic.
  dplyr::slice_max(
    order_by = abs(rank_stat),
    n = 1,
    with_ties = FALSE
  ) %>%
  
  dplyr::ungroup() %>%
  
  dplyr::arrange(
    dplyr::desc(rank_stat),
    gene_symbol
  )

bulk_ranks <- bulk_rank_df$rank_stat
names(bulk_ranks) <- bulk_rank_df$gene_symbol

bulk_ranks <- sort(
  bulk_ranks,
  decreasing = TRUE
)

stopifnot(
  is.numeric(bulk_ranks),
  !is.null(names(bulk_ranks)),
  length(bulk_ranks) > 1000,
  all(is.finite(bulk_ranks)),
  anyDuplicated(names(bulk_ranks)) == 0
)

readr::write_csv(
  bulk_rank_df %>%
    dplyr::select(
      gene_symbol,
      log2FoldChange,
      pvalue,
      rank_stat
    ),
  file.path(
    rank_dir,
    "bulk_iN_IR_vs_CTL_ranked_genes_signed_WaldZ.csv"
  )
)

rank_qc <- tibble::tibble(
  metric = c(
    "Input rows",
    "Rows with rankable gene symbol / log2FC / pvalue",
    "Unique ranked gene symbols",
    "Maximum signed Z",
    "Minimum signed Z",
    "Positive ranking statistics",
    "Negative ranking statistics",
    "Zero ranking statistics"
  ),
  
  value = c(
    nrow(bulk_raw),
    
    sum(
      !is.na(bulk_raw$gene_name) &
        trimws(
          as.character(bulk_raw$gene_name)
        ) != "" &
        is.finite(
          suppressWarnings(
            as.numeric(
              bulk_raw$log2FoldChange
            )
          )
        ) &
        !is.na(
          suppressWarnings(
            as.numeric(
              bulk_raw$pvalue
            )
          )
        )
    ),
    
    length(bulk_ranks),
    
    max(
      bulk_ranks
    ),
    
    min(
      bulk_ranks
    ),
    
    sum(
      bulk_ranks > 0
    ),
    
    sum(
      bulk_ranks < 0
    ),
    
    sum(
      bulk_ranks == 0
    )
  )
)

readr::write_csv(
  rank_qc,
  file.path(
    qc_dir,
    "ranked_list_QC.csv"
  )
)

cat(
  "\n================ RANKED-LIST QC ================\n"
)

cat(
  "Ranking method: signed Z reconstructed from DESeq2 p-value + log2FC direction\n"
)

print(
  rank_qc,
  n = Inf
)

# ==============================================================================
# 3. Retrieve the same MSigDB collections used in the Jena GSEA workflow
# ==============================================================================

get_msigdb_collection <- function(
  collection,
  subcollection = NULL
) {

  args <- list(
    db_species = "HS",
    species = "Homo sapiens",
    collection = collection
  )

  if (!is.null(subcollection)) {
    args$subcollection <- subcollection
  }

  tbl <- do.call(
    msigdbr::msigdbr,
    args
  )

  stopifnot(
    "gs_name" %in% colnames(tbl),
    "gene_symbol" %in% colnames(tbl)
  )

  tbl %>%
    dplyr::select(
      gs_name,
      gene_symbol,
      dplyr::everything()
    ) %>%
    dplyr::filter(
      !is.na(gs_name),
      gs_name != "",
      !is.na(gene_symbol),
      gene_symbol != ""
    ) %>%
    dplyr::distinct(
      gs_name,
      gene_symbol,
      .keep_all = TRUE
    )
}

hallmark_tbl <- get_msigdb_collection(
  collection = "H"
)

gobp_tbl <- get_msigdb_collection(
  collection = "C5",
  subcollection = "GO:BP"
)

reactome_tbl <- get_msigdb_collection(
  collection = "C2",
  subcollection = "CP:REACTOME"
)

hallmark_sets <- split(
  hallmark_tbl$gene_symbol,
  hallmark_tbl$gs_name
)

gobp_sets <- split(
  gobp_tbl$gene_symbol,
  gobp_tbl$gs_name
)

reactome_sets <- split(
  reactome_tbl$gene_symbol,
  reactome_tbl$gs_name
)

hallmark_sets <- lapply(
  hallmark_sets,
  unique
)

gobp_sets <- lapply(
  gobp_sets,
  unique
)

reactome_sets <- lapply(
  reactome_sets,
  unique
)

readr::write_csv(
  hallmark_tbl,
  file.path(
    geneset_dir,
    "MSigDB_Hallmark.csv"
  )
)

readr::write_csv(
  gobp_tbl,
  file.path(
    geneset_dir,
    "MSigDB_GO_BP.csv"
  )
)

readr::write_csv(
  reactome_tbl,
  file.path(
    geneset_dir,
    "MSigDB_Reactome.csv"
  )
)

saveRDS(
  hallmark_sets,
  file.path(
    geneset_dir,
    "MSigDB_Hallmark_sets.rds"
  )
)

saveRDS(
  gobp_sets,
  file.path(
    geneset_dir,
    "MSigDB_GO_BP_sets.rds"
  )
)

saveRDS(
  reactome_sets,
  file.path(
    geneset_dir,
    "MSigDB_Reactome_sets.rds"
  )
)

cat(
  "\n================ MSIGDB GENE-SET COUNTS ================\n"
)

cat(
  "Hallmark:",
  length(hallmark_sets),
  "\n"
)

cat(
  "GO:BP:",
  length(gobp_sets),
  "\n"
)

cat(
  "Reactome:",
  length(reactome_sets),
  "\n"
)

# ==============================================================================
# 4. Prespecified apoptosis / programmed-cell-death pathway panel
# ==============================================================================

# IMPORTANT:
# This biological panel was defined before inspecting enrichment results.
# One overly broad GO term (>500 ranked genes) was excluded using the
# prespecified GSEA gene-set size criterion, not based on NES or FDR.
# Do not add/remove pathways based on significance after running the analysis.

apoptosis_panel <- tibble::tribble(
  ~collection, ~pathway, ~pathway_label, ~pathway_order,
  
  "Hallmark",
  "HALLMARK_APOPTOSIS",
  "Hallmark apoptosis",
  1,
  
  "Reactome",
  "REACTOME_APOPTOSIS",
  "Apoptosis",
  2,
  
  "Reactome",
  "REACTOME_INTRINSIC_PATHWAY_FOR_APOPTOSIS",
  "Intrinsic apoptosis",
  3,
  
  "Reactome",
  "REACTOME_CASPASE_ACTIVATION_VIA_EXTRINSIC_APOPTOTIC_SIGNALLING_PATHWAY",
  "Extrinsic apoptosis",
  4,
  
  "GO_BP",
  "GOBP_POSITIVE_REGULATION_OF_APOPTOTIC_SIGNALING_PATHWAY",
  "Positive regulation of apoptosis",
  5,
  
  "GO_BP",
  "GOBP_NEGATIVE_REGULATION_OF_APOPTOTIC_SIGNALING_PATHWAY",
  "Negative regulation of apoptosis",
  6,
  
  "Reactome",
  "REACTOME_PROGRAMMED_CELL_DEATH",
  "Programmed cell death",
  7
)

available_pathways <- tibble::tibble(
  collection = c(
    rep(
      "Hallmark",
      length(hallmark_sets)
    ),
    rep(
      "GO_BP",
      length(gobp_sets)
    ),
    rep(
      "Reactome",
      length(reactome_sets)
    )
  ),
  pathway = c(
    names(hallmark_sets),
    names(gobp_sets),
    names(reactome_sets)
  )
)

panel_check <- apoptosis_panel %>%
  dplyr::left_join(
    available_pathways %>%
      dplyr::mutate(
        found = TRUE
      ),
    by = c(
      "collection",
      "pathway"
    )
  ) %>%
  dplyr::mutate(
    found = dplyr::coalesce(
      found,
      FALSE
    )
  )

readr::write_csv(
  panel_check,
  file.path(
    qc_dir,
    "prespecified_apoptosis_pathway_coverage.csv"
  )
)

if (any(!panel_check$found)) {

  missing_pathways <- panel_check %>%
    dplyr::filter(
      !found
    ) %>%
    dplyr::pull(
      pathway
    )

  cat(
    "\nThe following prespecified pathway names were not found:\n"
  )

  print(
    missing_pathways
  )

  cat(
    "\nAvailable apoptosis/programmed-cell-death candidates in this ",
    "MSigDB version:\n"
  )

  print(
    available_pathways %>%
      dplyr::filter(
        grepl(
          "APOPT|PROGRAMMED_CELL_DEATH",
          pathway,
          ignore.case = TRUE
        )
      ) %>%
      dplyr::arrange(
        collection,
        pathway
      ),
    n = Inf
  )

  stop(
    "One or more prespecified pathway names were not found. ",
    "Use the printed candidates to update only the exact pathway identifier(s), ",
    "without changing the biological pathway panel."
  )
}

cat(
  "\n================ PRESPECIFIED APOPTOSIS PANEL ================\n"
)

print(
  panel_check,
  n = Inf
)

# ==============================================================================
# 5. Run collection-wide preranked GSEA
# ==============================================================================

gsea_collections <- list(
  Hallmark = hallmark_sets,
  GO_BP = gobp_sets,
  Reactome = reactome_sets
)

gsea_results_list <- list()
gsea_summary_list <- list()

analysis_number <- 0L

for (collection_name in names(gsea_collections)) {

  analysis_number <- analysis_number + 1L

  cat(
    "\nRunning bulk iN IR vs CTL GSEA | ",
    collection_name,
    "\n",
    sep = ""
  )

  set.seed(
    20260925L + analysis_number
  )

  fgsea_result <- fgsea::fgseaMultilevel(
    pathways = gsea_collections[[collection_name]],
    stats = bulk_ranks,
    minSize = 15,
    maxSize = 500,
    eps = 0,
    scoreType = "std",
    nproc = 1
  )

  fgsea_result <- as.data.frame(
    fgsea_result
  ) %>%
    tibble::as_tibble() %>%
    dplyr::mutate(
      collection = collection_name,
      enrichment_direction = dplyr::case_when(
        NES > 0 ~ "IR enriched",
        NES < 0 ~ "CTL enriched",
        TRUE ~ "Neutral"
      )
    ) %>%
    dplyr::arrange(
      padj,
      pval
    )

  gsea_results_list[[collection_name]] <- fgsea_result

  collection_dir <- file.path(
    gsea_dir,
    collection_name
  )

  dir.create(
    collection_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )

  fgsea_csv <- fgsea_result %>%
    dplyr::mutate(
      leadingEdge = vapply(
        leadingEdge,
        function(x) {
          paste(
            x,
            collapse = ";"
          )
        },
        character(1)
      )
    )

  readr::write_csv(
    fgsea_csv,
    file.path(
      collection_dir,
      paste0(
        "GSEA_bulk_iN_IR_vs_CTL_",
        collection_name,
        "_all.csv"
      )
    )
  )

  significant_result <- fgsea_csv %>%
    dplyr::filter(
      !is.na(padj),
      padj < 0.05
    )

  readr::write_csv(
    significant_result,
    file.path(
      collection_dir,
      paste0(
        "GSEA_bulk_iN_IR_vs_CTL_",
        collection_name,
        "_FDR05.csv"
      )
    )
  )

  gsea_summary_list[[collection_name]] <- tibble::tibble(
    collection = collection_name,
    tested_pathways = nrow(fgsea_result),
    significant_FDR05 = nrow(
      significant_result
    ),
    IR_enriched_FDR05 = sum(
      significant_result$NES > 0,
      na.rm = TRUE
    ),
    CTL_enriched_FDR05 = sum(
      significant_result$NES < 0,
      na.rm = TRUE
    )
  )
}

gsea_all_results <- dplyr::bind_rows(
  gsea_results_list
)

gsea_run_summary <- dplyr::bind_rows(
  gsea_summary_list
)

saveRDS(
  gsea_results_list,
  file.path(
    gsea_dir,
    "GSEA_bulk_iN_IR_vs_CTL_all_collections.rds"
  )
)

readr::write_csv(
  gsea_run_summary,
  file.path(
    gsea_dir,
    "GSEA_run_summary.csv"
  )
)

cat(
  "\n================ GSEA RUN SUMMARY ================\n"
)

print(
  gsea_run_summary,
  n = Inf
)

# ==============================================================================
# 6. Extract the prespecified apoptosis panel
# ==============================================================================

apoptosis_results <- gsea_all_results %>%
  dplyr::inner_join(
    apoptosis_panel,
    by = c(
      "collection",
      "pathway"
    )
  ) %>%
  dplyr::mutate(
    abs_NES = abs(NES),

    direction_symbol = dplyr::if_else(
      NES >= 0,
      "+",
      "\u2212"
    ),

    enrichment_direction = dplyr::if_else(
      NES >= 0,
      "IR enriched",
      "CTL enriched"
    ),

    minus_log10_FDR = -log10(
      pmax(
        padj,
        .Machine$double.xmin
      )
    )
  ) %>%
  dplyr::arrange(
    pathway_order
  )

if (nrow(apoptosis_results) != nrow(apoptosis_panel)) {
  stop(
    "Not all prespecified apoptosis pathways were recovered from GSEA results."
  )
}

apoptosis_results_csv <- apoptosis_results %>%
  dplyr::mutate(
    leadingEdge = vapply(
      leadingEdge,
      function(x) {
        paste(
          x,
          collapse = ";"
        )
      },
      character(1)
    )
  )

readr::write_csv(
  apoptosis_results_csv,
  file.path(
    gsea_dir,
    "GSEA_prespecified_apoptosis_panel.csv"
  )
)

cat(
  "\n================ PRESPECIFIED APOPTOSIS GSEA RESULTS ================\n"
)

print(
  apoptosis_results %>%
    dplyr::select(
      collection,
      pathway,
      NES,
      pval,
      padj,
      enrichment_direction,
      size
    ),
  n = Inf,
  width = Inf
)

# ==============================================================================
# 7. Jena-style apoptosis wheel plot
# ==============================================================================

wheel_data <- apoptosis_results %>%
  dplyr::mutate(
    pathway_label_wrapped = stringr::str_wrap(
      pathway_label,
      width = 16
    ),

    pathway_label_wrapped = factor(
      pathway_label_wrapped,
      levels = stringr::str_wrap(
        apoptosis_panel$pathway_label,
        width = 16
      )
    )
  ) %>%
  dplyr::arrange(
    pathway_order
  )

readr::write_csv(
  apoptosis_results_csv,
  file.path(
    wheel_dir,
    "GSEA_apoptosis_wheel_plot_data.csv"
  )
)

wheel_y_max <- ceiling(
  max(
    wheel_data$abs_NES,
    na.rm = TRUE
  ) + 1.25
)

wheel_fill_max <- max(
  wheel_data$minus_log10_FDR,
  na.rm = TRUE
)

# For eight pathways, use the same proportional rotation convention as the
# Jena wheel (-pi / number_of_pathways).
wheel_start <- -pi / nrow(
  apoptosis_panel
)

wheel_plot <- ggplot2::ggplot(
  wheel_data,
  ggplot2::aes(
    x = pathway_label_wrapped,
    y = abs_NES,
    fill = minus_log10_FDR
  )
) +
  ggplot2::geom_col(
    width = 0.82,
    color = "grey25",
    linewidth = 0.4
  ) +
  ggplot2::geom_text(
    ggplot2::aes(
      y = abs_NES + 0.18,
      label = direction_symbol
    ),
    size = 8,
    fontface = "bold"
  ) +
  ggplot2::coord_polar(
    start = wheel_start,
    clip = "off"
  ) +
  ggplot2::scale_y_continuous(
    limits = c(
      0,
      wheel_y_max
    ),
    breaks = seq(
      0,
      wheel_y_max,
      by = 1
    ),
    expand = c(
      0,
      0
    )
  ) +
  ggplot2::scale_fill_viridis_c(
    option = "C",
    limits = c(
      0,
      wheel_fill_max
    ),
    name = expression(
      -log[10]("FDR")
    ),
    guide = ggplot2::guide_colorbar(
      direction = "horizontal",
      title.position = "top",
      title.hjust = 0.5,
      barwidth = grid::unit(
        6.5,
        "cm"
      ),
      barheight = grid::unit(
        0.55,
        "cm"
      )
    )
  ) +
  ggplot2::labs(
    title = "Bulk iN IR vs CTL: apoptosis / programmed cell death",
    subtitle = paste0(
      "Bar length = |NES|; +/\u2212 indicates enrichment direction",
      "\n+ = IR enriched; \u2212 = CTL enriched; color indicates \u2212log10(FDR)"
    ),
    x = NULL,
    y = NULL
  ) +
  ggplot2::theme_minimal(
    base_size = 18
  ) +
  ggplot2::theme(
    plot.title = ggplot2::element_text(
      face = "bold",
      size = 24,
      hjust = 0.5,
      margin = ggplot2::margin(
        b = 8
      )
    ),

    plot.subtitle = ggplot2::element_text(
      size = 15,
      hjust = 0.5,
      lineheight = 1.08,
      margin = ggplot2::margin(
        b = 18
      )
    ),

    axis.text.x = ggplot2::element_text(
      size = 16,
      face = "bold",
      lineheight = 0.82
    ),

    axis.text.y = ggplot2::element_blank(),
    axis.ticks.y = ggplot2::element_blank(),

    panel.grid.major.x = ggplot2::element_blank(),
    panel.grid.major.y = ggplot2::element_blank(),
    panel.grid.minor = ggplot2::element_blank(),

    legend.position = "bottom",
    legend.direction = "horizontal",

    legend.title = ggplot2::element_text(
      face = "bold",
      size = 17
    ),

    legend.text = ggplot2::element_text(
      size = 15
    ),

    legend.margin = ggplot2::margin(
      t = 14
    ),

    plot.margin = ggplot2::margin(
      40,
      85,
      40,
      85
    )
  )

print(
  wheel_plot
)

ggplot2::ggsave(
  filename = file.path(
    wheel_png_dir,
    "GSEA_wheel_bulk_iN_IR_vs_CTL_apoptosis.png"
  ),
  plot = wheel_plot,
  width = 11,
  height = 11.5,
  dpi = 300,
  bg = "white"
)

svglite::svglite(
  file = file.path(
    wheel_svg_dir,
    "GSEA_wheel_bulk_iN_IR_vs_CTL_apoptosis.svg"
  ),
  width = 11,
  height = 11.5,
  bg = "white"
)

print(
  wheel_plot
)

grDevices::dev.off()

# ==============================================================================
# 8. Save analysis parameters and session information
# ==============================================================================

parameters_tbl <- tibble::tibble(
  parameter = c(
    "Input contrast",
    "Gene-level ranking statistic",
    "Duplicate-symbol rule",
    "GSEA algorithm",
    "GSEA minSize",
    "GSEA maxSize",
    "GSEA eps",
    "Collections",
    "Pathway panel",
    "FDR interpretation",
    "Positive NES",
    "Negative NES"
  ),
  value = c(
    "Bulk iN IR vs CTL",
    "Signed Z reconstructed from DESeq2 two-sided p-value, with sign from log2FoldChange",
    "Keep row with strongest absolute signed Z per gene symbol",
    "fgseaMultilevel",
    "15",
    "500",
    "0",
    "Hallmark; GO Biological Process; Reactome",
    paste(
      apoptosis_panel$pathway,
      collapse = "; "
    ),
    "MSigDB collection-specific Benjamini-Hochberg-adjusted fgsea p-value",
    "Enriched toward IR",
    "Enriched toward CTL"
  )
)

readr::write_csv(
  parameters_tbl,
  file.path(
    qc_dir,
    "analysis_parameters.csv"
  )
)

capture.output(
  sessionInfo(),
  file = file.path(
    qc_dir,
    "sessionInfo.txt"
  )
)

cat(
  "\n============================================================\n"
)

cat(
  "Revision 03 apoptosis GSEA completed.\n"
)

cat(
  "Results root:\n",
  normalizePath(results_root),
  "\n",
  sep = ""
)

cat(
  "Selected-pathway table:\n",
  normalizePath(
    file.path(
      gsea_dir,
      "GSEA_prespecified_apoptosis_panel.csv"
    )
  ),
  "\n",
  sep = ""
)

cat(
  "Wheel PNG:\n",
  normalizePath(
    file.path(
      wheel_png_dir,
      "GSEA_wheel_bulk_iN_IR_vs_CTL_apoptosis.png"
    )
  ),
  "\n",
  sep = ""
)

cat(
  "============================================================\n"
)

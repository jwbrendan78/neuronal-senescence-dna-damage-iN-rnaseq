# This script compares all the DEG files in the ./deg folder. RUN OTHER SCRIPTS IN THE ./SCRIPTS
# AS IT RELIES ON THEIR OUTPUT. 
# ============================================================
# RRHO2 + GO BP bubble plots (TOP 10 terms) with dual PNG+SVG
# Output root:
#   C:/Users/jwbre/Documents/Campisi/J_series_exps_all fastqs/results/RRHOs
# Creates:
#   <root>/PNG and <root>/SVG for RRHO plots
#   <root>/dotplots_GO_BP_only_overlap_top500/PNG and /SVG for GO plots
# Uses svglite for SVG output.
# ============================================================

suppressPackageStartupMessages({
  library(RRHO2)
  library(AnnotationDbi)
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(dplyr)
  library(tidyverse)
  library(ggplot2)
  library(stringr)
  library(readr)
  library(svglite)
})

base_dir <- "C:/Users/jwbre/Documents/Campisi/J_series_exps_all fastqs/"

# ============================================================
# Output helpers: <plot_root>/PNG and <plot_root>/SVG
# ============================================================

mk_plot_dirs <- function(plot_root) {
  png_dir <- file.path(plot_root, "PNG")
  svg_dir <- file.path(plot_root, "SVG")
  dir.create(png_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(svg_dir, recursive = TRUE, showWarnings = FALSE)
  list(root = plot_root, png = png_dir, svg = svg_dir)
}

# ggplot -> PNG + SVG (svglite)
save_ggplot_dual <- function(p, plot_root, filename_base,
                             width = 10, height = 6, dpi = 300, ...) {
  dirs <- mk_plot_dirs(plot_root)
  
  ggplot2::ggsave(
    filename = file.path(dirs$png, paste0(filename_base, ".png")),
    plot = p, width = width, height = height, dpi = dpi, ...
  )
  
  ggplot2::ggsave(
    filename = file.path(dirs$svg, paste0(filename_base, ".svg")),
    plot = p, width = width, height = height,
    device = svglite::svglite, ...
  )
  
  invisible(dirs)
}

# base graphics -> PNG + SVG (svglite)
save_base_plot_dual <- function(plot_fun, plot_root, filename_base,
                                width_in = 7, height_in = 6, res = 300) {
  dirs <- mk_plot_dirs(plot_root)
  
  png(
    filename = file.path(dirs$png, paste0(filename_base, ".png")),
    width = width_in, height = height_in, units = "in", res = res
  )
  plot_fun()
  dev.off()
  
  svglite::svglite(
    file.path(dirs$svg, paste0(filename_base, ".svg")),
    width = width_in, height = height_in
  )
  plot_fun()
  dev.off()
  
  invisible(dirs)
}

# ============================================================
# Functions
# ============================================================

safe_mapIds <- function(keys, column, keytype, multiVals = "first") {
  keys <- unique(keys)
  keys <- keys[!is.na(keys) & keys != ""]
  if (length(keys) == 0) return(setNames(character(0), character(0)))
  
  valid <- keys(org.Hs.eg.db, keytype = keytype)
  keys2 <- intersect(keys, valid)
  
  if (length(keys2) == 0) {
    out <- rep(NA_character_, length(keys))
    names(out) <- keys
    return(out)
  }
  
  mapped <- mapIds(
    org.Hs.eg.db,
    keys = keys2,
    column = column,
    keytype = keytype,
    multiVals = multiVals
  )
  
  out <- rep(NA_character_, length(keys))
  names(out) <- keys
  out[names(mapped)] <- unname(mapped)
  out
}

formatForRRHO <- function(degs, use_p = FALSE) {
  degs <- as.data.frame(degs)
  
  # Robust Ensembl column
  if (!"ensembl" %in% colnames(degs)) {
    if ("gene" %in% colnames(degs)) {
      degs$ensembl <- degs$gene
    } else {
      degs$ensembl <- NA
    }
  }
  
  # Strip Ensembl version suffix if present
  degs$ensembl <- sub("\\..*$", "", degs$ensembl)
  
  # Robust symbol column
  if (!"symbol" %in% colnames(degs)) {
    if ("gene_symbol" %in% colnames(degs)) {
      degs$symbol <- degs$gene_symbol
    } else {
      degs$symbol <- NA
    }
  }
  
  # Fill missing symbols from ENSEMBL
  miss_sym <- is.na(degs$symbol) & !is.na(degs$ensembl) & grepl("^ENSG", degs$ensembl)
  if (any(miss_sym)) {
    m <- safe_mapIds(degs$ensembl[miss_sym], column = "SYMBOL", keytype = "ENSEMBL")
    degs$symbol[miss_sym] <- unname(m[degs$ensembl[miss_sym]])
  }
  
  # Match key: Ensembl if available else Symbol
  degs$match_id <- ifelse(!is.na(degs$ensembl) & degs$ensembl != "", degs$ensembl, degs$symbol)
  
  # Require stats
  degs <- degs[!is.na(degs$match_id) &
                 !is.na(degs$log2FoldChange) &
                 !is.na(degs$padj), ]
  
  # Avoid -Inf from padj=0
  degs$padj <- ifelse(degs$padj == 0, 1e-300, degs$padj)
  
  # RRHO gene labels
  degs$gene_symbol <- paste0(degs$match_id, "_", ifelse(is.na(degs$symbol), "NA", degs$symbol))
  
  weight <- degs$log2FoldChange
  if (use_p) weight <- sign(degs$log2FoldChange) * -log10(degs$padj)
  
  out <- data.frame(gene_symbol = degs$gene_symbol, weight = weight, stringsAsFactors = FALSE)
  out <- out[order(out$weight, decreasing = TRUE), ]
  out
}

# GO plotting helpers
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
                          showCategory = 10, wrap_width = 40) {
  df <- as.data.frame(enrich_obj)
  if (nrow(df) == 0) return(NULL)
  
  # top terms by p.adjust
  df <- df[order(df$p.adjust), ]
  df <- head(df, showCategory)
  
  # reorder by Count for aesthetics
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

# RRHO overlap parsing helpers
extract_ensembl <- function(x) {
  x <- as.character(x)
  x <- x[!is.na(x) & x != ""]
  x <- ifelse(grepl("_", x), sub("_.*$", "", x), x)
  x <- x[grepl("^ENSG", x)]
  unique(x)
}

standardize_deg <- function(df) {
  df <- as.data.frame(df)
  if (!"ensembl" %in% colnames(df) && "gene" %in% colnames(df)) df$ensembl <- df$gene
  if ("ensembl" %in% colnames(df)) df$ensembl <- sub("\\..*$", "", df$ensembl)
  df
}

topN_by_score_ensembl <- function(ensg_ids, deg_df, N = 500) {
  p_col <- if ("pvalue" %in% colnames(deg_df)) "pvalue" else if ("padj" %in% colnames(deg_df)) "padj" else NA
  if (is.na(p_col)) stop("DEG table missing pvalue/padj column")
  if (!"ensembl" %in% colnames(deg_df)) stop("DEG table missing ensembl column after standardize_deg()")
  
  sub_df <- deg_df %>%
    filter(ensembl %in% ensg_ids) %>%
    filter(!is.na(log2FoldChange), !is.na(.data[[p_col]]))
  
  if (nrow(sub_df) == 0) return(character(0))
  
  pvals <- ifelse(sub_df[[p_col]] == 0, 1e-300, sub_df[[p_col]])
  sub_df$score <- sign(sub_df$log2FoldChange) * -log10(pvals)
  
  sub_df <- sub_df %>% arrange(desc(abs(score)))
  head(unique(sub_df$ensembl), N)
}

infer_deg_keys <- function(rrho_name, keys) {
  keys <- keys[order(nchar(keys), decreasing = TRUE)]
  present <- keys[sapply(keys, function(k) grepl(paste0("(^|_)", k, "(_|$)"), rrho_name))]
  present <- unique(present)
  if (length(present) < 2) return(NULL)
  present[1:2]
}

# ============================================================
# Paths
# ============================================================

deg_folder <- "C:/Users/jwbre/Documents/Campisi/J_series_exps_all fastqs/results/DEG_lists"
dir.create(deg_folder, recursive = TRUE, showWarnings = FALSE)

figs_folder <- "C:/Users/jwbre/Documents/Campisi/J_series_exps_all fastqs/results/RRHOs"
dir.create(figs_folder, recursive = TRUE, showWarnings = FALSE)

# GO output folder under RRHOs (will create PNG/SVG subfolders automatically)
dotplot_folder <- file.path(figs_folder, "dotplots_GO_BP_only_overlap_top500")
dir.create(dotplot_folder, recursive = TRUE, showWarnings = FALSE)

# ============================================================
# RRHO comparisons
# ============================================================

rrhos <- list()
go_df <- data.frame(matrix(nrow = 0, ncol = 5))

deg_files <- list.files(path = deg_folder, pattern = "_degs\\.csv$", full.names = FALSE)
rmver <- nchar("_degs.csv")

if (length(deg_files) < 2) stop("Need at least 2 *_degs.csv files in: ", deg_folder)

paired_files <- t(combn(deg_files, 2))

for (i in 1:nrow(paired_files)) {
  name1 <- substring(paired_files[i, 1], 1, nchar(paired_files[i, 1]) - rmver)
  name2 <- substring(paired_files[i, 2], 1, nchar(paired_files[i, 2]) - rmver)
  
  deg1 <- read.csv(file.path(deg_folder, paired_files[i, 1]), stringsAsFactors = FALSE)
  deg2 <- read.csv(file.path(deg_folder, paired_files[i, 2]), stringsAsFactors = FALSE)
  
  message("comparing: ", name1, " and ", name2)
  
  deg1_rank <- formatForRRHO(deg1, use_p = TRUE)
  deg2_rank <- formatForRRHO(deg2, use_p = TRUE)
  
  # RRHO2 needs identical gene IDs in identical order
  deg1_rank$id <- sub("_.*$", "", deg1_rank$gene_symbol)
  deg2_rank$id <- sub("_.*$", "", deg2_rank$gene_symbol)
  
  deg1_rank <- deg1_rank[!duplicated(deg1_rank$id), ]
  deg2_rank <- deg2_rank[!duplicated(deg2_rank$id), ]
  
  common <- intersect(deg1_rank$id, deg2_rank$id)
  deg1_rank <- deg1_rank[deg1_rank$id %in% common, ]
  deg2_rank <- deg2_rank[deg2_rank$id %in% common, ]
  
  ord <- sort(common)
  deg1_rank <- deg1_rank[match(ord, deg1_rank$id), ]
  deg2_rank <- deg2_rank[match(ord, deg2_rank$id), ]
  
  deg1_rank$gene_symbol <- deg1_rank$id
  deg2_rank$gene_symbol <- deg2_rank$id
  
  deg1_rank <- deg1_rank[, c("gene_symbol", "weight")]
  deg2_rank <- deg2_rank[, c("gene_symbol", "weight")]
  
  stopifnot(identical(deg1_rank$gene_symbol, deg2_rank$gene_symbol))
  
  # Skip if >95% weights are 0
  if ((sum(deg2_rank$weight == 0) / length(deg2_rank$weight)) > 0.95 ||
      (sum(deg1_rank$weight == 0) / length(deg1_rank$weight)) > 0.95) {
    message("Skipping ", name1, " vs ", name2, " (one set has >95% weight==0)")
    next
  }
  
  set_name <- paste0(name1, "_", name2)
  
  RRHO_obj <- RRHO2_initialize(deg1_rank, deg2_rank, labels = c(name1, name2), log10.ind = TRUE)
  rrhos[[set_name]] <- RRHO_obj
  
  # Save RRHO heatmap + venns as PNG+SVG
  save_base_plot_dual(
    plot_fun = function() RRHO2_heatmap(RRHO_obj),
    plot_root = figs_folder,
    filename_base = paste0("RRHO2_", set_name),
    width_in = 7, height_in = 6, res = 300
  )
  
  save_base_plot_dual(
    plot_fun = function() RRHO2_vennDiagram(RRHO_obj, type = "dd"),
    plot_root = figs_folder,
    filename_base = paste0("dd_", set_name),
    width_in = 7, height_in = 6, res = 300
  )
  
  save_base_plot_dual(
    plot_fun = function() RRHO2_vennDiagram(RRHO_obj, type = "uu"),
    plot_root = figs_folder,
    filename_base = paste0("uu_", set_name),
    width_in = 7, height_in = 6, res = 300
  )
}

# Save objects
save(rrhos, go_df, file = file.path(figs_folder, "RRHOComparisons.RData"))

# ============================================================
# GO BP bubble plots on overlap genes (TOP 10 terms), PNG+SVG
# ============================================================

deg_files_full <- list.files(deg_folder, pattern = "^.*_degs\\.csv$", full.names = TRUE)

deg_tables <- setNames(
  lapply(deg_files_full, function(f) read.csv(f, stringsAsFactors = FALSE)),
  sub("_degs\\.csv$", "", basename(deg_files_full))
)
deg_tables <- lapply(deg_tables, standardize_deg)

deg_keys <- names(deg_tables)

for (rrho_name in names(rrhos)) {
  
  rrho_obj <- rrhos[[rrho_name]]
  if (is.null(rrho_obj)) next
  
  kk <- infer_deg_keys(rrho_name, deg_keys)
  if (is.null(kk)) {
    message("Skipping ", rrho_name, " (could not infer 2 DEG tables)")
    next
  }
  
  key1 <- kk[1]; key2 <- kk[2]
  deg1 <- deg_tables[[key1]]
  deg2 <- deg_tables[[key2]]
  # (deg2 currently unused in scoring; kept for symmetry/future)
  
  overlaps_raw <- list(
    ud = rrho_obj$genelist_ud$gene_list_overlap_ud,
    du = rrho_obj$genelist_du$gene_list_overlap_du,
    uu = rrho_obj$genelist_uu$gene_list_overlap_uu,
    dd = rrho_obj$genelist_dd$gene_list_overlap_dd
  )
  
  for (quad in names(overlaps_raw)) {
    
    ensg <- extract_ensembl(overlaps_raw[[quad]])
    message(rrho_name, " | quadrant=", quad, " | n_ENSG=", length(ensg))
    
    if (length(ensg) < 10) next
    
    # subset to top500 overlap genes if needed (using DEG1 scoring)
    ensg_use <- if (length(ensg) > 500) topN_by_score_ensembl(ensg, deg1, N = 500) else ensg
    if (length(ensg_use) < 10) next
    
    # ENSEMBL -> ENTREZ
    entrez_ids <- mapIds(
      org.Hs.eg.db,
      keys = ensg_use,
      column = "ENTREZID",
      keytype = "ENSEMBL",
      multiVals = "first"
    )
    entrez_ids <- unique(na.omit(as.character(entrez_ids)))
    if (length(entrez_ids) < 10) next
    
    ego <- enrichGO(
      gene          = entrez_ids,
      OrgDb         = org.Hs.eg.db,
      keyType       = "ENTREZID",
      ont           = "BP",
      pAdjustMethod = "BH",
      readable      = TRUE
    )
    
    if (nrow(as.data.frame(ego)) == 0) next
    
    out_prefix <- paste0(rrho_name, "_", quad)
    
    # Quadrant -> palette direction
    # DD, DU use DOWN palette; UU, UD use UP palette
    direction <- if (toupper(quad) %in% c("DD", "DU")) "DOWN" else "UP"
    
    p_go <- bubble_enrich(
      ego,
      title = paste0(
        "GO BP | ", toupper(quad), " | ", rrho_name,
        " (top ", min(500, length(ensg_use)), " overlap genes; top 10 terms)"
      ),
      direction = direction,
      showCategory = 10
    )
    
    if (!is.null(p_go)) {
      n_terms <- min(10, nrow(as.data.frame(ego)))
      plot_h  <- 0.35 * n_terms + 2
      
      save_ggplot_dual(
        p = p_go,
        plot_root = dotplot_folder,
        filename_base = paste0(out_prefix, "_GO_BP_bubble"),
        width = 10,
        height = plot_h,
        dpi = 300
      )
    }
  }
}

message("Done. Outputs written under:\n", figs_folder)




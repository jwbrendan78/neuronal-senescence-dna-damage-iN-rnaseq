# 1. Read in Synapse. 
# 2. BRAAKSC 6 vs 1
# 3. CERADSC 1 vs 4
# 4. COGDX SCORE 4+5 vs 1 & 6 vs 1 
# 5. DCFDX_LV SCORE 4+5 vs 1 & 6 vs 1

library(scCustomize)
library(dplyr)
library(tidyverse)
library(tximport)
library(pheatmap)
library(AnnotationDbi)
library(org.Hs.eg.db)
library(tibble)
library(EnhancedVolcano)

## base folders ----------------------------------------------------------------
base_dir <- "C:/Users/jwbre/Documents/Campisi/J_series_exps_all fastqs/"


# input files. 
dir_path <- "C:/Users/jwbre/Documents/Campisi/J_series_exps_all fastqs/datasets/ROSMAP/"
metadata_file <- file.path(dir_path, "ROSMAP_clinical.xlsx")


# folders to output results to 
deg_folder <- "C:/Users/jwbre/Documents/Campisi/J_series_exps_all fastqs/results/DEG_lists"
ifelse(!dir.exists(deg_folder), dir.create(deg_folder), FALSE)

## 1. Read in Synapse RDS. -----------------------------------------------------
synapse_rds_files <- list.files(path=dir_path)


# --- PSEUDOCODE: load ROSMAP clinical metadata ---
# - Read ROSMAP_clinical.xlsx
# - Coerce braaksc, ceradsc, cogdx, dcfdx_lv to numeric (expect some NAs)
# -------------------------------------------------

# metadata <- readxl::read_excel(metadata_file)
# metadata <- transform(metadata, braaksc = as.numeric(braaksc), 
#                       ceradsc = as.numeric(ceradsc),
#                       cogdx = as.numeric(cogdx),
#                       dcfdx_lv = as.numeric(dcfdx_lv))

#Streaming pseudo-bulk + save + merge (Seurat-based, memory-safe)
# library(Seurat)


# --- PSEUDOCODE: build ROSMAP excitatory neuron pseudobulk (one-time) ---
# 1) Find all excitatory neuron Seurat RDS files in dir_path
# 2) For each file:
#    - read Seurat object
#    - keep only RNA counts layer (DietSeurat) to reduce memory
#    - AggregateExpression by projid to create donor-level pseudobulk
#    - RenameCells using file id to prevent collisions
#    - save per-file pseudobulk object to disk
# 3) Load all per-file pseudobulk objects and merge into synapse_data
# 4) Save merged pseudobulk Seurat object to disk
# 5) Extract aggregated counts layer (counts.Aggregate) + metadata and save
#    DESeq2-ready snapshot: ROSMAP_excitatory_pseudobulk_counts_meta.rds
# ----------------------------------------------------------------------


# synapse_rds_files <- list.files(dir_path, pattern="\\.rds$", full.names = TRUE)
# 
# pb_files <- c()
# 
# for (f in synapse_rds_files) {
#   message("Reading: ", basename(f))
#   obj <- readRDS(f)
#   
#   DefaultAssay(obj) <- "RNA"
#   
#   # Keep only RNA counts layer (Seurat v5-safe)
#   obj <- DietSeurat(
#     object = obj,
#     assays = "RNA",
#     layers = "counts",
#     dimreducs = NULL,
#     graphs = NULL,
#     misc = FALSE
#   )
#   gc()
#   
#   # Pseudobulk at projid level (no layer= passed)
#   pb <- AggregateExpression(
#     obj,
#     group.by = "projid",
#     assays = "RNA",
#     return.seurat = TRUE
#   )
#   
#   pb <- RenameCells(pb, add.cell.id = tools::file_path_sans_ext(basename(f)))
#   
#   out_f <- file.path(dir_path, paste0(basename(f), "_pseudobulk_projid.rds"))
#   saveRDS(pb, out_f)
#   pb_files <- c(pb_files, out_f)
#   
#   rm(obj, pb)
#   gc()
# }
# 
# 
# pb_list <- lapply(pb_files, readRDS)
# 
# synapse_data <- pb_list[[1]]
# if (length(pb_list) > 1) {
#   for (i in 2:length(pb_list)) {
#     synapse_data <- merge(synapse_data, pb_list[[i]])
#   }
# }
# 
# 
# saveRDS(
#   synapse_data,
#   file.path(dir_path, "ROSMAP_excitatory_pseudobulk_projid_merged.rds")
# )
# 
# pb_counts <- synapse_data@assays$RNA$counts
# pb_meta   <- synapse_data@meta.data
# 
# saveRDS(
#   list(counts = pb_counts, meta = pb_meta),
#   file.path(dir_path, "ROSMAP_excitatory_pseudobulk_counts_meta.rds")
# )
# 
# pb_counts <- GetAssayData(synapse_data, assay = "RNA", layer = "counts.Aggregate")
# saveRDS(
#   list(counts = pb_counts, meta = synapse_data@meta.data),
#   file.path(dir_path, "ROSMAP_excitatory_pseudobulk_counts_meta.rds")
# )

#read in files made above
pb <- readRDS(file.path(dir_path, "ROSMAP_excitatory_pseudobulk_counts_meta.rds"))
counts <- pb$counts
# meta <- pb$meta

# ---- Build meta that matches counts columns 1:1 ----
meta <- data.frame(sample_id = colnames(counts), stringsAsFactors = FALSE)
rownames(meta) <- meta$sample_id

# Extract projid (the g###### at the end of your sample_id)
meta$projid <- sub(".*_(g[0-9]+)$", "\\1", meta$sample_id)

# ---- Load and clean ROSMAP clinical metadata ----
metadata <- readxl::read_excel(metadata_file)

metadata <- transform(
  metadata,
  braaksc  = as.numeric(braaksc),
  ceradsc  = as.numeric(ceradsc),
  cogdx    = as.numeric(cogdx),
  dcfdx_lv = as.numeric(dcfdx_lv)
)

# Ensure clinical metadata uses same projid format ("g######")
metadata$projid_g <- paste0("g", metadata$projid)

# ---- Join clinical covariates onto meta ----
meta <- meta %>%
  left_join(
    metadata[, c("projid_g", "braaksc", "ceradsc", "cogdx", "dcfdx_lv")],
    by = c("projid" = "projid_g")
  )

# dplyr join returns tibble; restore rownames and enforce alignment
meta <- as.data.frame(meta)
rownames(meta) <- meta$sample_id
meta <- meta[colnames(counts), , drop = FALSE]

# ---- Sanity checks ----
stopifnot(nrow(meta) == ncol(counts))
stopifnot(all(rownames(meta) == colnames(counts)))


#left off here
  #what can i psuedocode out from above?



# IMPORTANT: you do NOT need to AggregateExpression again here,
# because you've already aggregated to projid in each file.
# If you aggregate again, you'll just keep the same level (or potentially sum duplicates if projid repeats across sets).

library(DESeq2)


synapse_degs <- list()

# table of occurrences of each of the groups.
table(meta$braaksc)
table(meta$ceradsc)
table(meta$cogdx)
table(meta$dcfdx_lv)

## 2. BRAAKSC 6 vs 1 -----------------------------------------------------------
idx <- which(meta$braaksc %in% c(1, 6))
meta$braaksc <- factor(meta$braaksc)

dds <- DESeqDataSetFromMatrix(
  countData = counts[, idx],
  colData   = meta[idx, , drop = FALSE],
  design    = ~ braaksc
)
dds <- DESeq(dds)
res <- results(dds, contrast = c("braaksc", "6", "1"))
res <- as.data.frame(na.omit(res))

res$ensembl <- mapIds(
  org.Hs.eg.db,
  keys = rownames(res),
  column = "ENSEMBL",
  keytype = "SYMBOL",
  multiVals = "first"
)
res$symbol <- rownames(res)

synapse_degs[["braaksc_6vs1"]] <- res

write.csv(
  res,
  file.path(deg_folder, "synapse_braaksc_6vs1_degs.csv"),
  row.names = FALSE
)

## 3. CERADSC 1 vs 4 -----------------------------------------------------------
idx <- which(meta$ceradsc %in% c(4, 1))
meta$ceradsc <- factor(meta$ceradsc)

dds <- DESeqDataSetFromMatrix(
  countData = counts[, idx],
  colData   = meta[idx, ],
  design    = ~ ceradsc
)
dds <- DESeq(dds)
res <- results(dds, contrast = c("ceradsc", "1", "4"))
res <- as.data.frame(na.omit(res))

res$ensembl <- mapIds(
  org.Hs.eg.db,
  keys = rownames(res),
  column = "ENSEMBL",
  keytype = "SYMBOL",
  multiVals = "first"
)
res$symbol <- rownames(res)

synapse_degs[["ceradsc_1vs4"]] <- res

write.csv(
  res,
  file.path(deg_folder, "synapse_ceradsc_1vs4_degs.csv"),
  row.names = FALSE
)

## 4. COGDX SCORE 4+5 vs 1 & 6 vs 1 --------------------------------------------
meta$cogdxAD <- NA_character_
meta$cogdxAD[meta$cogdx %in% c(4, 5)] <- "45"
meta$cogdxAD[meta$cogdx %in% c(1)]    <- "1"
meta$cogdxAD[meta$cogdx %in% c(6)]    <- "6"

idx <- which(meta$cogdxAD %in% c("1", "45", "6"))
meta$cogdxAD <- factor(meta$cogdxAD)

dds <- DESeqDataSetFromMatrix(
  countData = counts[, idx],
  colData   = meta[idx, ],
  design    = ~ cogdxAD
)
dds <- DESeq(dds)

res <- results(dds, contrast = c("cogdxAD", "45", "1"))
res <- as.data.frame(na.omit(res))
res$ensembl <- mapIds(org.Hs.eg.db, keys=rownames(res), column="ENSEMBL", keytype="SYMBOL", multiVals="first")
res$symbol <- rownames(res)
synapse_degs[["cogdx_45vs1"]] <- res
write.csv(res, file.path(deg_folder, "synapse_cogdx_45vs1_degs.csv"), row.names = FALSE)

res <- results(dds, contrast = c("cogdxAD", "6", "1"))
res <- as.data.frame(na.omit(res))
res$ensembl <- mapIds(org.Hs.eg.db, keys=rownames(res), column="ENSEMBL", keytype="SYMBOL", multiVals="first")
res$symbol <- rownames(res)
synapse_degs[["cogdx_6vs1"]] <- res
write.csv(res, file.path(deg_folder, "synapse_cogdx_6vs1_degs.csv"), row.names = FALSE)

## 5. DCFDX_LV SCORE 4+5 vs 1 & 6 vs 1 -----------------------------------------
meta$dcfdxAD <- NA_character_
meta$dcfdxAD[meta$dcfdx_lv %in% c(4, 5)] <- "45"
meta$dcfdxAD[meta$dcfdx_lv %in% c(1)]    <- "1"
meta$dcfdxAD[meta$dcfdx_lv %in% c(6)]    <- "6"

idx <- which(meta$dcfdxAD %in% c("1", "45", "6"))
meta$dcfdxAD <- factor(meta$dcfdxAD)

dds <- DESeqDataSetFromMatrix(
  countData = counts[, idx],
  colData   = meta[idx, ],
  design    = ~ dcfdxAD
)
dds <- DESeq(dds)

res <- results(dds, contrast = c("dcfdxAD", "45", "1"))
res <- as.data.frame(na.omit(res))
res$ensembl <- mapIds(org.Hs.eg.db, keys=rownames(res), column="ENSEMBL", keytype="SYMBOL", multiVals="first")
res$symbol <- rownames(res)
synapse_degs[["dcfdx_45vs1"]] <- res
write.csv(res, file.path(deg_folder, "synapse_dcfdx_45vs1_degs.csv"), row.names = FALSE)

res <- results(dds, contrast = c("dcfdxAD", "6", "1"))
res <- as.data.frame(na.omit(res))
res$ensembl <- mapIds(org.Hs.eg.db, keys=rownames(res), column="ENSEMBL", keytype="SYMBOL", multiVals="first")
res$symbol <- rownames(res)
synapse_degs[["dcfdx_6vs1"]] <- res
write.csv(res, file.path(deg_folder, "synapse_dcfdx_6vs1_degs.csv"), row.names = FALSE)


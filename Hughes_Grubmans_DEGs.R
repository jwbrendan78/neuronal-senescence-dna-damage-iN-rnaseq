#DEGs for grubman 2019 paper
#A single-cell atlas of entorhinal cortex from individuals with Alzheimer's disease reveals cell-type-specific gene expression regulation

library(dplyr)
library(Seurat)
library(DESeq2)

base_dir <- "C:/Users/jwbre/Documents/Campisi/J_series_exps_all fastqs/"
grubman_input <- file.path(base_dir, "datasets", "grubman 2019")

# read in files. 
library(data.table)

dt <- fread(file.path(grubman_input, "GSE138852_counts.csv.gz"))
dt_cov <- fread(file.path(grubman_input, "GSE138852_covariates.csv.gz"))


# folders to output results to 
deg_folder <- "C:/Users/jwbre/Documents/Campisi/J_series_exps_all fastqs/results/DEG_lists"
ifelse(!dir.exists(deg_folder), dir.create(deg_folder), FALSE)

# convert first row to column, add extra column.
  #Fix the covariates table header + set rownames to cell IDs
colnames(dt_cov) <- unlist(dt_cov[1,])
colnames(dt_cov)[1] <- "cellsample"
dt_cov <- as.data.frame(dt_cov, row.names = dt_cov$cellsample)
dt_cov <- dt_cov[-c(1), ]

#Create a donor ID field from the cell sample ID
cid <- substring(dt_cov$cellsample, 18, 24)
dt_cov$donor <- cid

# convert cols and rownames
rws <- unlist(dt[,1], use.names = FALSE)

# remove first row and first column
dt <- dt[,-c(1)]
dt <- as.data.frame(dt, row.names = rws)

#Create a Seurat object with metadata
grubmans <- CreateSeuratObject(counts = dt, project = "grubmans", 
                               meta.data=dt_cov)

# aggregate cells. 
  #Aggregate single-cell counts into pseudo-bulk samples
aggregated_grubmans <- AggregateExpression(grubmans, group.by=c("donor", "oupSample.batchCond", "oupSample.cellType"), 
                                           return.seurat = TRUE, assays="RNA")
# run deseq
#Subset to a cell type (neurons)
idx <- which(aggregated_grubmans$oupSample.cellType %in% "neuron")
Subject <-as.factor(aggregated_grubmans$donor[idx])

#Build a DESeq2 design for AD vs ct
Treat <- factor(aggregated_grubmans$oupSample.batchCond[idx], levels=c("ct", "AD"))
design <- model.matrix(~Treat)

grubmans_deseq<-DESeqDataSetFromMatrix(countData = as.matrix(aggregated_grubmans@assays$RNA$counts[,idx]),
                                              colData=aggregated_grubmans@meta.data[idx,],
                                              design=design)
grubmans_deseq<-DESeq(grubmans_deseq, betaPrior=FALSE)

#lfc shrink
library(apeglm)
# check coefficient names (do this once to confirm)
resultsNames(grubmans_deseq)

# get unshrunken results (still useful to keep)
res <- results(grubmans_deseq, name = "TreatAD")

# shrink LFCs (apeglm)
res_shrunk <- lfcShrink(grubmans_deseq, coef = "TreatAD", res = res, type = "apeglm")

# convert to data.frame if you want
res_shrunk_df <- as.data.frame(res_shrunk)


# add ensembl id.
library(AnnotationDbi)
library(org.Hs.eg.db)

res_shrunk_df$ensembl <- mapIds(
  org.Hs.eg.db,
  keys = rownames(res_shrunk_df),
  column = "ENSEMBL",
  keytype = "SYMBOL",
  multiVals = "first"
)

res_shrunk_df <- na.omit(res_shrunk_df)
res_shrunk_df$symbol <- rownames(res_shrunk_df)

write.csv(
  res_shrunk_df,
  file.path(deg_folder, "grubman_2019_degs.csv"),
  row.names = FALSE
)

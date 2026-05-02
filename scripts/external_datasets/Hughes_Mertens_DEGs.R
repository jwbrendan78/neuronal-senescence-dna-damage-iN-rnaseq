# Mertens 2021 DEG analysis
  #only iN counts data
library(DESeq2)
library(AnnotationDbi)
library("org.Hs.eg.db")
library(dplyr)
library(RRHO2)
library(tidyverse)
library(tximport)
library(stringr)
library(kableExtra)
library(EnhancedVolcano)

## base folders ----------------------------------------------------------------
base_dir <- "C:/Users/jwbre/Documents/Campisi/J_series_exps_all fastqs/"

# folders containing the input. 
ref_input <- "C:/Users/jwbre/Documents/Campisi/J_series_exps_all fastqs/datasets/mertens 2021/pubmed33910058"

# folders to output results to 
deg_folder <- "C:/Users/jwbre/Documents/Campisi/J_series_exps_all fastqs/results/DEG_lists"
ifelse(!dir.exists(deg_folder), dir.create(deg_folder), FALSE)

## J080 bulkrna seq ------------------------------------------------------------
# read in and process files

## Bulkseq from paper pubmed33910058 -------------------------------------------
# read in metadata for the samples. 
ref_annotation <- read.csv(paste0(ref_input, "/metadata.tsv"), sep="\t")
# sample ids
filenames <- c("ERR5769843", "ERR5769847", "ERR5769850", "ERR5769852", 
           "ERR5769854", "ERR5769856", "ERR5769869", "ERR5769874", "ERR5769878", 
           "ERR5769887", "ERR5769894", "ERR5769897", "ERR5769909", "ERR5769913", 
           "ERR5769918", "ERR5769920", "ERR5769927", "ERR5769929", "ERR5769932", 
           "ERR5769935", "ERR5769955")
ref_annotation <- ref_annotation %>% dplyr::filter((Comment.ENA_RUN. %in% filenames))
# read in counts file for above samples
ref_data<-read.table(file.path(ref_input, "all.txt"), sep="\t",header=TRUE)
rownames(ref_data)<-ref_data$Geneid
# clean up column names
colns <- c()
for (n in colnames(ref_data)) {
  ns <- unlist(strsplit(n, "[.]"))
  ns <- ns[nzchar(ns)][1]
  colns <-append(colns, ns) 
}
colnames(ref_data) <- colns
# keep only the counts columns
ref_data<-ref_data[,colnames(ref_data) %in% ref_annotation$Comment.ENA_RUN.]
# reorder rows so that they match the columns in ref_data. 
ref_annotation <- ref_annotation %>% slice(match(colnames(ref_data), Comment.ENA_RUN.))
  
# prep for and run deseq
Treat <- factor(ref_annotation$Characteristics.disease., levels=c("normal", "Alzheimer's disease"))
design <- model.matrix(~Treat)
ref_deseq<-DESeqDataSetFromMatrix(countData = as.matrix(ref_data),
                                   colData=ref_annotation,
                                   design=design)


library(apeglm)
library(AnnotationDbi)
library(org.Hs.eg.db)

# run DESeq2
ref_dds <- DESeq(ref_deseq, betaPrior = FALSE)

# confirm coefficient name (do once)
resultsNames(ref_dds)

# get unshrunken results
res <- results(ref_dds, name = "TreatAlzheimer.s.disease")

# shrink LFCs (apeglm)
res_shrunk <- lfcShrink(ref_dds, coef = "TreatAlzheimer.s.disease", res = res, type = "apeglm")

# convert to data.frame for annotation/export
ref_df <- as.data.frame(res_shrunk)

# add gene symbol (ENSEMBL -> SYMBOL)
ref_df$symbol <- mapIds(
  org.Hs.eg.db,
  keys = rownames(ref_df),
  column = "SYMBOL",
  keytype = "ENSEMBL",
  multiVals = "first"
)

# keep ensembl as a column
ref_df$ensembl <- rownames(ref_df)

# (optional) drop rows with NA pvalue/padj; mapping NAs are common so don’t necessarily drop those
ref_df <- ref_df[!is.na(ref_df$pvalue), ]

# save to file
write.csv(
  ref_df,
  file.path(deg_folder, "Mertens_2021_degs.csv"),
  row.names = FALSE
)

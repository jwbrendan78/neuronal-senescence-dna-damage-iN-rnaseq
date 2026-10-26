### library imports ------------------------------------------------------------
imports <- function() {
  pckges <-c("Seurat", "SeuratData", "DoubletFinder", "ggplot2",  "dplyr", "monocle3",
             "gridExtra", "tidyr", "tibble", "SeuratWrappers", "gageData", "gage", 
             "AUCell", "geneSynonym", "AnnotationDbi", "org.Hs.eg.db", "DESeq2")
  lapply(pckges, require, character.only = TRUE)
}
imports()

### functions ------------------------------------------------------------------
transformScRNA <- function(s_obj, num_dims=30, min_nFeature_RNA=250, 
                           max_percent_mt=5, num_var_feats=2000, verbosity=FALSE, max_nFeature_RNA=NULL){
  # Summary:
  # Perform the qc, normalization, and scaling steps that make the gene expression
  # levels comparable between cells, removes cells if their rna is made up
  # of a % mitochondrial derived (cells under stress), if they have very few
  # features (not sequenced deep enough for reliable characterization).
  
  s_obj <- s_obj %>%
    PercentageFeatureSet(pattern="^MT-", col.name="percent.mt")
  if (!is.null(max_nFeature_RNA)) {
    s_obj <- subset(s_obj, subset=nFeature_RNA>min_nFeature_RNA & percent.mt<max_percent_mt & nFeature_RNA<max_nFeature_RNA)
  } else {
    s_obj <- subset(s_obj, subset=nFeature_RNA>min_nFeature_RNA & percent.mt<max_percent_mt)
  }
  s_obj <- s_obj %>%
    NormalizeData %>%
    FindVariableFeatures(nfeatures=num_var_feats) %>%
    ScaleData %>%
    RunPCA(verbose=verbosity) %>%
    RunUMAP(dims=1:num_dims, verbose=verbosity) %>%
    FindNeighbors(dims=1:num_dims, verbose=verbosity) %>%
    FindClusters(verbose=verbosity)
}

identifyDoublets<-function(qc_obj, doubFormRate=0.075){
  # Summary:
  # identify cell doublets with doubletFinder
  # source: https://github.com/chris-mcginnis-ucsf/DoubletFinder
  
  print("performing doublet detection...")
  sweep.res.list_sample <- paramSweep(qc_obj, PCs = 1:50)
  sweep.stats_sample <- summarizeSweep(sweep.res.list_sample, GT = FALSE)
  bcmvn_sample <- find.pK(sweep.stats_sample)
  pK<-as.numeric(as.character(bcmvn_sample$pK))[bcmvn_sample$BCmetric==max(bcmvn_sample$BCmetric)]
  annotations <- qc_obj@meta.data$seurat_clusters
  homotypic.prop <- modelHomotypic(annotations)  
  nExp_poi <- round(doubFormRate*nrow(qc_obj@meta.data))  
  nExp_poi.adj <- round(nExp_poi*(1-homotypic.prop))
  
  qc_obj <- doubletFinder(qc_obj, PCs = 1:50, pN = 0.25, pK = pK, 
                          nExp = nExp_poi, reuse.pANN = FALSE)
  re.pAnn<-names(qc_obj@meta.data)[(length(qc_obj@meta.data)-1)]
  qc_obj <- doubletFinder(qc_obj, PCs = 1:50, pN = 0.25, pK = pK, 
                          nExp = nExp_poi.adj, reuse.pANN = re.pAnn, sct = T)
}

filterDoublet<-function(s_obj, qc_obj) {
  # Summary:
  # remove the cells which have been determined to be doublets 
  # based on the column created by doubletFinder in the metadata 
  # called 'DF.classifications_0.25_0.3_274'
  
  sample.meta.data<-qc_obj@meta.data
  singlet<-row.names(sample.meta.data)[sample.meta.data[length(sample.meta.data)]=="Singlet"]
  column_indices <- which(colnames(s_obj) %in% singlet)
  s_obj<-s_obj[,column_indices]
  return(s_obj)
}

performIntegration<-function(snrna_exps, save_plot=FALSE){
  # Summary: Integrate multiple Seurat objects into one
  
  # select the variable features that will be used for 'FindIntegrationAnchors'
  features <- SelectIntegrationFeatures(object.list = snrna_exps, 
                                        nfeatures = 3000)
  # run PCA: Returns Seurat object with the PCA calculation stored in the reductions slot
  # run on only the selected features
  snrna_exps <- lapply(X = snrna_exps, FUN = RunPCA, 
                       features = features)
  # find the anchors that will be used to integrate the data
  anchors <- FindIntegrationAnchors(object.list = snrna_exps, 
                                    normalization.method = "LogNormalize", #SCT
                                    anchor.features = features, 
                                    reduction = "rpca")
  # integrate data
  integrated_exp <- IntegrateData(anchorset = anchors, normalization.method = "LogNormalize")
  integrated_exp <- ScaleData(integrated_exp)
  # Dimensionality reduction
  integrated_exp <- RunPCA(integrated_exp, npcs = 20, verbose = FALSE)
  ElbowPlot(integrated_exp, ndims = 20)
  integrated_exp <- RunUMAP(integrated_exp, reduction = "pca", dims = 1:20)
  # Cluster the cells
  integrated_exp <- FindNeighbors(integrated_exp, dims = 1:20)
  integrated_exp <- FindClusters(integrated_exp, resolution = 0.3)
  DimPlot(integrated_exp, reduction = "umap", split.by = "orig.ident", 
          label =T, ncol=4)
  
  if (save_plot) {
    ggsave("clusters.pdf",width=14,height=8)
  }
  return(integrated_exp)
}

getEarliestPrincipalNode <- function(cds, cell_ids){
  # modified from: https://cole-trapnell-lab.github.io/monocle3/docs/trajectories/
  closest_vertex <-
    cds@principal_graph_aux[["UMAP"]]$pr_graph_cell_proj_closest_vertex
  closest_vertex <- as.matrix(closest_vertex[colnames(cds), ])
  root_pr_nodes <-
    igraph::V(principal_graph(cds)[["UMAP"]])$name[as.numeric(names
      # get the most frequent closest vertex
      (which.max(table(closest_vertex[cell_ids,]))))]
  root_pr_nodes
}

### Instantiate variables ------------------------------------------------------
# folders to output results to 
deg_folder <- "./degs/"
ifelse(!dir.exists(deg_folder), dir.create(deg_folder), FALSE)
figs_folder <- "./figures/sc/"
ifelse(!dir.exists(figs_folder), dir.create(figs_folder), FALSE)

# path to cellranger output
base_dir <- "./01.RawData/SI_TS_A1/A27-CTRL-BC001/outs/per_sample_outs/"
counts_dir <- "/count/sample_filtered_feature_bc_matrix"
samples <- c("A27_CTRL", "A27_IR", "A48_CTRL", "A48_IR")

experiment_params <- data.frame(
  file_paths = c("A27_CTRL", "A27_IR", "A48_CTRL", "A48_IR"),
  donor = c("A27", "A27", "A48", "A48"),
  treatment = c("control", "ir", "control", "ir"))

### Read in datasets -----------------------------------------------------------
exps <- list()
qcs <- list()
for(name in experiment_params$file_paths){
  exps[[name]] <- Read10X(data.dir=paste0(base_dir, name, counts_dir),gene.column = 1)
  qcs[[name]] <- CreateSeuratObject(exps[[name]], 
                                    project=name, 
                                    min.cells=3, 
                                    min.features=250)
}
# figures of percent mt, num features and feature rna. 
qc_df <- data.frame("orig.ident" = c(), "nFeature_RNA" = c(), "nCount_RNA" = c(), "percent.mt" = c())
for (qc in qcs) {
  qc[["percent.mt"]] <- PercentageFeatureSet(qc, pattern = "^MT[-\\.]")
  qc_df <- rbind(qc_df, qc@meta.data[, c("orig.ident", "nFeature_RNA", "nCount_RNA", "percent.mt")])
}
# create the violin plots. 
vln <- ggplot(qc_df, aes(x= orig.ident, y = nFeature_RNA)) + geom_violin()
ggsave(paste0(figs_folder, "J080_nFeature_RNA.pdf"), plot=vln, device = "pdf", height = 6, width = 5, units = "in")
vln <- ggplot(qc_df, aes(x= orig.ident, y = nCount_RNA)) + geom_violin()
ggsave(paste0(figs_folder, "J080_nCount_RNA.pdf"), plot=vln, device = "pdf", height = 6, width = 5, units = "in")
vln <- ggplot(qc_df, aes(x= orig.ident, y = percent.mt)) + geom_violin()
ggsave(paste0(figs_folder, "J080_percent.mt.pdf"), plot=vln, device = "pdf", height = 6, width = 5, units = "in")


### Select features, perform normalization and scaling, and remove doublets ----
qcs<-lapply(qcs, transformScRNA) 
# Doublet QC and Remove doublets
qcs <- lapply(qcs, identifyDoublets)
# remove the doublets from the expression matrices in exps
exps <- mapply(filterDoublet, exps, qcs)
# create the Seurat objects
for (name in names(exps)) {
  exps[[name]] <- CreateSeuratObject(exps[[name]], project=name, 
                                     min.cells=3, 
                                     min.features=250)
}
# feature selection, normalization, scaling
exps<-lapply(exps, transformScRNA)

### Perform integration --------------------------------------------------------
integrated_exp <- performIntegration(exps)

# figure of integrated exps. 
pdf(paste0(figs_folder, "integrated_samples.pdf"))
UMAPPlot(integrated_exp, group.by="orig.ident")
dev.off()

### Add metadata ---------------------------------------------------------------
integrated_exp$donor <- left_join(integrated_exp@meta.data, 
                                  experiment_params[,c('file_paths', 'donor')], by = c("orig.ident" = "file_paths"))
integrated_exp$treatment <- left_join(integrated_exp@meta.data, 
                                      experiment_params[,c('file_paths', 'treatment')], by = c("orig.ident" = "file_paths"))

# remove layers to the integrated exp. 
integrated_exp[["RNA"]] <- JoinLayers(integrated_exp[["RNA"]])

### Reference Single Cell Dataset ----------------------------------------------
ref_cellranger_dir <- "./pubmed36459967/cellrangerOutput/"
counts_dir <- "/outs/filtered_feature_bc_matrix"
experiment_params <- read.csv("pubmed36459967/metadata.csv")

ref_exps <- list()
for(name in experiment_params$file_paths){
  ref_exps[[name]] <- Read10X(data.dir=paste0(ref_cellranger_dir, name, counts_dir), gene.column = 1)
  ref_exps[[name]] <- CreateSeuratObject(ref_exps[[name]], 
                                         project=name)
  # append the filepath to the cell name so that is matches with monocle3. 
  ref_exps[[name]] <- RenameCells(ref_exps[[name]], new.names=paste0(colnames(ref_exps[[name]]), '_', name))
}

# create figures of number of features per sample, number of rna counts per sample, and % mitochondria 
qc_df <- data.frame("orig.ident" = c(), "nFeature_RNA" = c(), "nCount_RNA" = c(), "percent.mt" = c())
for (ref_exp in ref_exps) {
  ref_exp[["percent.mt"]] <- PercentageFeatureSet(ref_exp, pattern = "^MT[-\\.]")
  qc_df <- rbind(qc_df, ref_exp@meta.data[, c("orig.ident", "nFeature_RNA", "nCount_RNA", "percent.mt")])
}
# create the violin plots. 
vln <- ggplot(qc_df, aes(x= orig.ident, y = nFeature_RNA)) + geom_violin() +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))
ggsave(paste0(figs_folder, "ref_nFeature_RNA.pdf"), plot=vln, device = "pdf", height = 6, width = 5, units = "in")
vln <- ggplot(qc_df, aes(x= orig.ident, y = nCount_RNA)) + geom_violin()+
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))
ggsave(paste0(figs_folder, "ref_nCount_RNA.pdf"), plot=vln, device = "pdf", height = 6, width = 5, units = "in")
vln <- ggplot(qc_df, aes(x= orig.ident, y = percent.mt)) + geom_violin()+
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))
ggsave(paste0(figs_folder, "ref_percent.mt.pdf"), plot=vln, device = "pdf", height = 6, width = 5, units = "in")
# scaling and normalization. 
ref_exps<-lapply(ref_exps, transformScRNA,  min_nFeature_RNA=300, 
                 max_percent_mt=50, num_var_feats=3000, num_dims=15, max_nFeature_RNA=10000) 
# integration 
integrated_ref <- performIntegration(ref_exps)
# add metadata
integrated_ref$donor <- left_join(integrated_ref@meta.data, 
                                  experiment_params[,c('file_paths', 'donor')], by = c("orig.ident" = "file_paths"))
integrated_ref$treatment <- left_join(integrated_ref@meta.data, 
                                      experiment_params[,c('file_paths', 'treatment')], by = c("orig.ident" = "file_paths"))
pdf(paste0(figs_folder, "ref_seurat_clusters_persamples.pdf"))
UMAPPlot(integrated_ref, group.by="orig.ident", split.by="treatment")
dev.off()
integrated_ref[["RNA"]] <- JoinLayers(integrated_ref[["RNA"]])

# read in through Monocle3. 
set.seed(20)
ref_exps <- list()
for(name in experiment_params$file_paths){
  ref_exps[[name]] <- load_cellranger_data(pipestance_path=paste0(ref_cellranger_dir, name))
}
ref_cds <- combine_cds(ref_exps)
ref_cds <- preprocess_cds(ref_cds, num_dim = 100)
ref_cds <- reduce_dimension(ref_cds, reduction_method = "UMAP")
ref_cds <- cluster_cells(ref_cds, resolution=1e-5)
pdf(paste0(figs_folder, "ref_monocle3_clusters.pdf"))
plot_cells(ref_cds)
dev.off()

## 3. Transfer Annotation. -----------------------------------------------------
#  a bigger k will result in lower resolution and vice versa. Default is 20.
ref_cds <- cluster_cells(ref_cds, resolution=1e-5, k=16)
pdf(paste0(figs_folder,"ref_updated_monocle_clusters_ref.pdf"))
plot_cells(ref_cds, label_cell_groups = TRUE, group_label_size=6)
dev.off()

# annotation gotten from manual interpretation of the cluster figure above.
cluster_annotations = list(
  "neuron" = c(2, 5),
  "intermediate" = c(1, 3, 4),
  "fibroblast" = c(6, 7, 8, 9)
)
# add the cell annotation as a column to the metadata. 
cell_annotation <- rep("N/A", dim(ref_cds)[2])
for (annotation in names(cluster_annotations)) {
  idx <- which(clusters(ref_cds) %in% cluster_annotations[[annotation]])
  cell_annotation[idx] <- annotation
}
colData(ref_cds)$cell_annotation <- cell_annotation
colData(ref_cds)$rowname <- rownames(colData(ref_cds))
# add cell annotation to the Seurat object. 
integrated_ref$rowname <- rownames(integrated_ref@meta.data)
integrated_ref$order <- 1:dim(integrated_ref@meta.data)[1]
integrated_df <- left_join(integrated_ref@meta.data, 
                           as.data.frame(colData(ref_cds)[c("cell_annotation", "rowname")]), by="rowname")
integrated_df <- integrated_df %>% arrange(order)
integrated_ref$cell_annotation <- integrated_df$cell_annotation
# check that it makes sense. 
UMAPPlot(integrated_ref, group.by="cell_annotation")

DefaultAssay(integrated_exp) <- "integrated"
DefaultAssay(integrated_ref) <- "integrated"

# integrate/merge the J080 object and the ref object. 
integrated.anchors <- FindTransferAnchors(reference = integrated_ref, query = integrated_exp, dims = 1:10,
                                          reference.reduction = "pca")
predictions <- TransferData(anchorset = integrated.anchors, refdata = integrated_ref$cell_annotation, dims = 1:10)
integrated_exp <- AddMetaData(integrated_exp, metadata = predictions)

UMAPPlot(integrated_exp, group.by="predicted.id")

## call cells by their majority cluster. 
# recluster. 
integrated_exp <- FindNeighbors(integrated_exp, dims=1:20)
integrated_exp <- FindClusters(integrated_exp, resolution=0.05)
UMAPPlot(integrated_exp, group.by="seurat_clusters")

# what is the majority of each cluster
predicted_celltype <- rep(NULL, dim(integrated_exp@meta.data)[1])
for (cluster_num in unique(integrated_exp$seurat_clusters)) {
  idx <- which(integrated_exp$seurat_clusters == cluster_num)
  tbl <- table(integrated_exp$predicted.id[idx])
  celltype <- rownames(sort(tbl, decreasing=TRUE))[1]
  print(tbl)
  predicted_celltype[idx] <- rep(celltype, length(idx))
}
integrated_exp$predicted_celltype <- predicted_celltype

pdf(paste0(figs_folder,"J080_predicted_celltype.pdf"))
UMAPPlot(integrated_exp, group.by="predicted_celltype")
dev.off()

### Differential expression: pseudobulk and cluster specific -------------------
# aggregate by cluster. 
DefaultAssay(integrated_exp) <- "RNA"
aggregated_clusters <- AggregateExpression(integrated_exp, group.by=c("donor", "treatment"), 
                                           return.seurat = TRUE, assays="RNA")
# prep for and run deseq for pseudobulk
Subject <-as.factor(aggregated_clusters$donor)
Treat <- factor(aggregated_clusters$treatment, levels=c("control", "ir"))
design <- model.matrix(~Subject+Treat)

j080_pseudobulk_deseq<-DESeqDataSetFromMatrix(countData = as.matrix(aggregated_clusters@assays$RNA$counts),
                                              colData=aggregated_clusters@meta.data,
                                              design=design)
j080_pseudobulk_deseq<-DESeq(j080_pseudobulk_deseq, betaPrior=FALSE)
j080_pseudobulk_deseq<-data.frame(na.omit(results(j080_pseudobulk_deseq, name = "Treatir")))
j080_pseudobulk_deseq$ensembl <- rownames(j080_pseudobulk_deseq)
# add the gene id
j080_pseudobulk_deseq$symbol <- mapIds(org.Hs.eg.db, keys=rownames(j080_pseudobulk_deseq), 
                      column="SYMBOL",  keytype="ENSEMBL", multiVals="first")
# remove na's and change rownames to ensembl
j080_pseudobulk_deseq <- na.omit(j080_pseudobulk_deseq)
# volcano plot. 
pdf(paste0(figs_folder, "volcano_J080_pseudobulk.pdf"), width=10, height=10)
vp<-EnhancedVolcano(j080_pseudobulk_deseq, lab = j080_pseudobulk_deseq$symbol, 
                    pCutoff = .05, FCcutoff = 0.5,
                    x = 'log2FoldChange', 
                    y = 'padj',
)
vp
dev.off()
# save to file
write.csv(j080_pseudobulk_deseq, paste0(deg_folder, "J080sc_pseudobulk_degs.csv"))

# prep for and run deseq per cluster. 
aggregated_clusters <- AggregateExpression(integrated_exp, group.by=c("donor", "treatment", "predicted_celltype"), 
                                           return.seurat = TRUE, assays="RNA")
aggregated_clusters$celltype_treatment <- paste0(aggregated_clusters$predicted_celltype, "_", aggregated_clusters$treatment)
# isolate the samples
idx <- which(aggregated_clusters$celltype_treatment %in% c("neuron_control", "neuron_ir"))
Subject <-as.factor(aggregated_clusters$donor[idx])
Treat <- factor(aggregated_clusters$celltype_treatment[idx], levels=c("neuron_control", "neuron_ir"))
design <- model.matrix(~Subject+Treat)
j080_cluster_deseq<-DESeqDataSetFromMatrix(countData = as.matrix(aggregated_clusters@assays$RNA$counts[,idx]),
                                           colData=aggregated_clusters@meta.data[idx,],
                                           design=design)
j080_cluster_deseq<-DESeq(j080_cluster_deseq, betaPrior=FALSE)
# run contrasts and save to file
j080_neuron_deseq<-as.data.frame(na.omit(results(j080_cluster_deseq, name="Treatneuron_ir")))
j080_neuron_deseq$ensembl <- rownames(j080_neuron_deseq)
# add the gene id
j080_neuron_deseq$symbol <- mapIds(org.Hs.eg.db, keys=rownames(j080_neuron_deseq), 
                                       column="SYMBOL",  keytype="ENSEMBL", multiVals="first")
# remove na's
j080_neuron_deseq <- na.omit(j080_neuron_deseq)
# volcano plot. 
pdf(paste0(figs_folder, "volcano_J080_neuron.pdf"), width=10, height=10)
vp<-EnhancedVolcano(j080_neuron_deseq, lab = j080_neuron_deseq$symbol, 
                    pCutoff = .05, FCcutoff = 0.5,
                    x = 'log2FoldChange', 
                    y = 'padj',
)
vp
dev.off()
write.csv(j080_neuron_deseq, paste0(deg_folder, "J080sc_neuroncluster_degs.csv"))


idx <- which(aggregated_clusters$celltype_treatment %in% c("intermediate_control", "intermediate_ir"))
Subject <-as.factor(aggregated_clusters$donor[idx])
Treat <- factor(aggregated_clusters$celltype_treatment[idx], levels=c("intermediate_control", "intermediate_ir"))
design <- model.matrix(~Subject+Treat)
j080_cluster_deseq<-DESeqDataSetFromMatrix(countData = as.matrix(aggregated_clusters@assays$RNA$counts[,idx]),
                                           colData=aggregated_clusters@meta.data[idx,],
                                           design=design)
j080_cluster_deseq<-DESeq(j080_cluster_deseq, betaPrior=FALSE)

j080_intermediate_deseq<-as.data.frame(na.omit(results(j080_cluster_deseq,name="Treatintermediate_ir")))
j080_intermediate_deseq$ensembl <- rownames(j080_intermediate_deseq)
# add the gene id
j080_intermediate_deseq$symbol <- mapIds(org.Hs.eg.db, keys=rownames(j080_intermediate_deseq), 
                                   column="SYMBOL",  keytype="ENSEMBL", multiVals="first")
# remove na's
j080_intermediate_deseq <- na.omit(j080_intermediate_deseq)
# volcano plot. 
pdf(paste0(figs_folder, "volcano_J080_intermediate.pdf"), width=10, height=10)
vp<-EnhancedVolcano(j080_intermediate_deseq, lab = j080_intermediate_deseq$symbol, 
                    pCutoff = .05, FCcutoff = 0.5,
                    x = 'log2FoldChange', 
                    y = 'padj',
)
vp
dev.off()
write.csv(j080_intermediate_deseq, paste0(deg_folder, "J080sc_intermediatecluster_degs.csv"))

#fibroblast
idx <- which(aggregated_clusters$celltype_treatment %in% c("fibroblast_control", "fibroblast_ir"))
Subject <-as.factor(aggregated_clusters$donor[idx])
Treat <- factor(aggregated_clusters$celltype_treatment[idx], levels=c("fibroblast_control", "fibroblast_ir"))
design <- model.matrix(~Subject+Treat)
j080_cluster_deseq<-DESeqDataSetFromMatrix(countData = as.matrix(aggregated_clusters@assays$RNA$counts[,idx]),
                                           colData=aggregated_clusters@meta.data[idx,],
                                           design=design)
j080_cluster_deseq<-DESeq(j080_cluster_deseq, betaPrior=FALSE)
j080_fibroblast_deseq<-as.data.frame(na.omit(results(j080_cluster_deseq, name="Treatfibroblast_ir")))
j080_fibroblast_deseq$ensembl <- rownames(j080_fibroblast_deseq)

# add the gene id
j080_fibroblast_deseq$symbol <- mapIds(org.Hs.eg.db, keys=rownames(j080_fibroblast_deseq), 
                                         column="SYMBOL",  keytype="ENSEMBL", multiVals="first")
# remove na's
j080_fibroblast_deseq <- na.omit(j080_fibroblast_deseq)
# volcano plot. 
pdf(paste0(figs_folder, "volcano_fibroblast_intermediate.pdf"), width=10, height=10)
vp<-EnhancedVolcano(j080_fibroblast_deseq, lab = j080_fibroblast_deseq$symbol, 
                    pCutoff = .05, FCcutoff = 0.5,
                    x = 'log2FoldChange', 
                    y = 'padj',
)
vp
dev.off()
write.csv(j080_fibroblast_deseq, paste0(deg_folder, "J080sc_fibroblastcluster_degs.csv"))
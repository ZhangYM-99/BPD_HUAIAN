# Analysis: 03_single_cell
# Purpose: build huaian validation
# Status: retained. See docs/WORKFLOW.md before running.
# Execute from the repository root; data paths are documented in config/path_layout.json.

suppressPackageStartupMessages({

    library(Seurat)
    library(scDblFinder)
    library(SingleCellExperiment)
    library(ggplot2)
    library(patchwork)

})

set.seed(20261011)
root <- "data/server/BPD_HUAIAN/huaian"
out <- "data/server/BPD/reannotation_20261011/huaian_validation"
dir.create(out, recursive=TRUE, showWarnings=FALSE)

read_one <- function(group) {

    m <- Read10X(file.path(root, group))
    o <- CreateSeuratObject(m, project=paste0("Huaian_",group), min.cells=3, min.features=200)
    o <- RenameCells(o, add.cell.id=group)
    o$sample <- group
   o$group <- group
   o$dataset <- "Huaian"
    o[["percent.mt"]] <- PercentageFeatureSet(o, pattern="^mt-")
    o

}

objs <- lapply(c("Normoxia","Hyperoxia"),read_one)
 names(objs) <- c("Normoxia","Hyperoxia")
qc_before <- do.call(rbind,lapply(names(objs),function(nm){

    o<-objs[[nm]]
  data.frame(sample=nm,stage="before",cells=ncol(o),median_features=median(o$nFeature_RNA),median_counts=median(o$nCount_RNA),median_mt=median(o$percent.mt))

}))

for (nm in names(objs)) {

    o <- objs[[nm]]
    max_feat <- min(8000,as.numeric(quantile(o$nFeature_RNA,0.995)))
    max_count <- as.numeric(quantile(o$nCount_RNA,0.995))
    o <- subset(o, subset=nFeature_RNA>=300 & nFeature_RNA<=max_feat & nCount_RNA<=max_count & percent.mt<=20)
    sce <- as.SingleCellExperiment(o)
    sce <- scDblFinder(sce, samples=rep(nm,ncol(sce)), verbose=FALSE)
    o$scDblFinder.class <- colData(sce)$scDblFinder.class
    o$scDblFinder.score <- colData(sce)$scDblFinder.score
    o <- subset(o, subset=scDblFinder.class=="singlet")
    objs[[nm]] <- o

}
qc_after <- do.call(rbind,lapply(names(objs),function(nm){

    o<-objs[[nm]]
  data.frame(sample=nm,stage="after_qc_doublet",cells=ncol(o),median_features=median(o$nFeature_RNA),median_counts=median(o$nCount_RNA),median_mt=median(o$percent.mt))

}))
qc <- rbind(qc_before,qc_after)
 write.csv(qc,file.path(out,"huaian_qc_summary.csv"),row.names=FALSE)

obj <- merge(objs[[1]],y=objs[[2]],project="Huaian_BPD_validation")
obj <- NormalizeData(obj,verbose=FALSE)
obj <- FindVariableFeatures(obj,nfeatures=3000,verbose=FALSE)
obj <- ScaleData(obj,vars.to.regress="percent.mt",verbose=FALSE)
obj <- RunPCA(obj,npcs=50,verbose=FALSE)
obj <- FindNeighbors(obj,dims=1:30,verbose=FALSE)
obj <- FindClusters(obj,resolution=c(0.4,0.6,0.8),verbose=FALSE)
Idents(obj) <- "RNA_snn_res.0.6"
obj$seurat_clusters <- as.character(Idents(obj))
obj <- RunUMAP(obj,dims=1:30,seed.use=20261011,verbose=FALSE)

write.csv(obj[[]],file.path(out,"huaian_cell_metadata_unannotated.csv"))
write.csv(as.data.frame(table(group=obj$group,cluster=obj$seurat_clusters)),file.path(out,"huaian_cluster_counts.csv"),row.names=FALSE)
saveRDS(obj,file.path(out,"huaian_new_unannotated.rds"),compress=TRUE)

p1 <- VlnPlot(obj,features=c("nFeature_RNA","nCount_RNA","percent.mt"),group.by="group",pt.size=0,ncol=3)
ggsave(file.path(out,"huaian_QC_violin.png"),p1,width=12,height=4,dpi=180)
p2 <- DimPlot(obj,reduction="umap",group.by="seurat_clusters",label=TRUE,repel=TRUE,raster=TRUE)+ggtitle("Huaian clusters")
p3 <- DimPlot(obj,reduction="umap",group.by="group",raster=TRUE)+ggtitle("Huaian group")
ggsave(file.path(out,"huaian_UMAP_clusters_group.png"),p2+p3,width=15,height=6,dpi=180)
writeLines(capture.output(sessionInfo()),file.path(out,"sessionInfo_build.txt"))
message(format(Sys.time())," | HUAIAN_BUILD_COMPLETE cells=",ncol(obj))

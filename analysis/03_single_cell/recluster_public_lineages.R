# Analysis: 03_single_cell
# Purpose: recluster public lineages
# Status: retained. See docs/WORKFLOW.md before running.
# Execute from the repository root; data paths are documented in config/path_layout.json.

suppressPackageStartupMessages({

    library(Seurat)
    library(harmony)
    library(ggplot2)
    library(patchwork)

})

set.seed(20261011)
out <- "data/server/BPD/reannotation_20261011/subclusters"
dir.create(out, recursive=TRUE, showWarnings=FALSE)
obj <- readRDS("data/server/BPD/scBPD.rds")
DefaultAssay(obj) <- "RNA"

recluster_one <- function(x,id,features) {

    message(format(Sys.time())," | recluster ",id," cells=",ncol(x))
    x <- NormalizeData(x,verbose=FALSE)
    x <- FindVariableFeatures(x,nfeatures=3000,verbose=FALSE)
    x <- ScaleData(x,features=VariableFeatures(x),vars.to.regress="percent.mt",verbose=FALSE)
    x <- RunPCA(x,npcs=50,features=VariableFeatures(x),verbose=FALSE)
    x <- RunHarmony(x,group.by.vars="orig.ident",reduction="pca",dims.use=1:40,max.iter.harmony=30,verbose=FALSE)
    x <- FindNeighbors(x,reduction="harmony",dims=1:30,verbose=FALSE)
    x <- FindClusters(x,resolution=c(0.4,0.6,0.8),verbose=FALSE)
    Idents(x) <- "RNA_snn_res.0.6"
    x$lineage_cluster <- as.character(Idents(x))
    x <- RunUMAP(x,reduction="harmony",dims=1:30,seed.use=20261011,verbose=FALSE)
    markers <- FindAllMarkers(x,assay="RNA",only.pos=TRUE,min.pct=0.15,logfc.threshold=0.25,
                              max.cells.per.ident=800,random.seed=20261011,verbose=FALSE)
    fc <- intersect(c("avg_log2FC","avg_logFC"),colnames(markers))[1]
    markers <- markers[order(markers$cluster,markers$p_val_adj,-markers[[fc]]),]
    write.csv(markers,file.path(out,paste0(id,"_all_markers.csv")),row.names=FALSE)
    top <- do.call(rbind,lapply(split(markers,markers$cluster),head,30))
    write.csv(top,file.path(out,paste0(id,"_top30_markers.csv")),row.names=FALSE)
    panel <- intersect(features,rownames(x))
    avg <- AverageExpression(x,features=panel,assays="RNA",slot="data",verbose=FALSE)$RNA
    write.csv(cbind(gene=rownames(avg),as.data.frame(avg)),file.path(out,paste0(id,"_canonical_average.csv")),row.names=FALSE)
    counts <- as.data.frame(table(sample=x$orig.ident,group=x$group,time=x$time,cluster=x$lineage_cluster))
    counts <- counts[counts$Freq>0,]
    write.csv(counts,file.path(out,paste0(id,"_sample_cluster_counts.csv")),row.names=FALSE)
    p1 <- DimPlot(x,reduction="umap",group.by="lineage_cluster",label=TRUE,repel=TRUE,raster=TRUE)+ggtitle(paste(id,"clusters"))
    p2 <- DimPlot(x,reduction="umap",group.by="group",raster=TRUE)+ggtitle(paste(id,"group"))
    p3 <- DimPlot(x,reduction="umap",group.by="time",raster=TRUE)+ggtitle(paste(id,"time"))
    ggsave(file.path(out,paste0(id,"_UMAP_review.png")),p1+p2+p3,width=20,height=6,dpi=180)
    saveRDS(x,file.path(out,paste0(id,"_reclustered.rds")),compress=TRUE)
    x

}

fib_features <- c("Pdgfra","Col1a1","Col1a2","Dcn","Lum","Col13a1","Col14a1","Pi16","Dpt","C7","Wif1","Tcf21","Axin2","Lgr5","Lgr6","Ecm1","Cxcl12","Inmt","Gpx3","Pdgfrb","Rgs5","Cspg4","Acta2","Tagln","Myh11","Postn","Cthrc1","Timp1","Spp1","Mki67")
my_features <- c("Lyz2","Csf1r","Adgre1","C1qa","C1qb","C1qc","Marco","Pparg","Siglecf","Car4","Itgax","Fabp4","Ear1","Chil3","Folr2","Lyve1","Mrc1","Ccr2","Ly6c2","S100a8","S100a9","Lcn2","Plac8","Spp1","Gpnmb","Trem2","Lpl","Fabp5","Il1b","Tnf","Cxcl2","Ccl2","Arg1","Retnla","Ifit1","Isg15","Irf7","H2-Ab1","Cd74","Mki67","Top2a")

fib <- subset(obj,subset=celltype %in% c("Fibroblast","Myofibroblast"))
fib <- recluster_one(fib,"fibroblast",fib_features)
rm(fib)
gc()
my <- subset(obj,subset=celltype %in% c("Mono/Macro","Alveolar Macrophages"))
my <- recluster_one(my,"monocyte_macrophage",my_features)
rm(my,obj)
gc()
message(format(Sys.time())," | LINEAGE_RECLUSTER_COMPLETE")

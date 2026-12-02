# Analysis: 03_single_cell
# Purpose: annotate huaian validation
# Status: retained. See docs/WORKFLOW.md before running.
# Execute from the repository root; data paths are documented in config/path_layout.json.

suppressPackageStartupMessages({
  library(Seurat)
   library(ggplot2)
   library(patchwork)
   library(scales)
})
set.seed(20261011)
root <- "data/server/BPD/reannotation_20261011"
refdir <- file.path(root,"review_v1")
out <- file.path(root,"huaian_validation_review_v1")
dir.create(out,recursive=TRUE,showWarnings=FALSE)

save_plot <- function(p,name,w=10,h=7) {

    ggsave(file.path(out,paste0(name,".png")),p,width=w,height=h,dpi=220,bg="white")
    ggsave(file.path(out,paste0(name,".pdf")),p,width=w,height=h,bg="white")

}
downsample_labels <- function(x,label_col,n=1500) {

    lab <- as.character(x[[label_col]][,1])
   names(lab) <- colnames(x)
    keep <- unlist(lapply(split(names(lab),lab),function(z) sample(z,min(length(z),n))),use.names=FALSE)
    subset(x,cells=keep)

}
transfer_by_group <- function(ref,query,label_col,n=800,dims=1:30) {

    ref <- downsample_labels(ref,label_col,n)
    ans <- list()
    for (g in unique(as.character(query$group))) {

        message(format(Sys.time())," | transfer ",label_col," group=",g)
        q <- subset(query,cells=colnames(query)[query$group==g])
        anchors <- FindTransferAnchors(reference=ref,query=q,normalization.method="LogNormalize",
          reduction="cca",dims=dims,k.anchor=5,k.filter=NA,verbose=FALSE)
        pr <- TransferData(anchorset=anchors,refdata=ref[[label_col]][,1],dims=dims,
          weight.reduction=q[["pca"]],verbose=FALSE)
        pr$cell <- rownames(pr)
     pr$group <- g
        ans[[g]] <- pr
        rm(q,anchors,pr)
     gc()

  }
    do.call(rbind,ans)

}
assign_predictions <- function(obj,pred,prefix) {

    id <- setNames(rep(NA_character_,ncol(obj)),colnames(obj))
   score <- setNames(rep(NA_real_,ncol(obj)),colnames(obj))
    id[pred$cell] <- as.character(pred$predicted.id)
   score[pred$cell] <- pred$prediction.score.max
    obj[[paste0(prefix,"_predicted")]] <- unname(id[colnames(obj)])
    obj[[paste0(prefix,"_score")]] <- unname(score[colnames(obj)])
    obj

}
composition_plot <- function(meta,label_col,prefix) {

    d <- as.data.frame(table(group=meta$group,label=meta[[label_col]]))
   d <- d[d$Freq>0,]
    d$proportion <- ave(d$Freq,d$group,FUN=function(z) z/sum(z))
    write.csv(d,file.path(out,paste0(prefix,"_composition.csv")),row.names=FALSE)
    p <- ggplot(d,aes(group,proportion,fill=label))+geom_col(width=.7)+scale_y_continuous(labels=percent_format())+
      labs(x=NULL,y="Cell proportion",fill=NULL,title="Descriptive only: one sample per condition")+theme_bw(base_size=10)
    save_plot(p,paste0(prefix,"_composition"),10,7)

}

obj <- readRDS(file.path(root,"huaian_validation","huaian_new_unannotated.rds"))
 DefaultAssay(obj) <- "RNA"
ref <- readRDS(file.path(refdir,"scBPD_reviewed_v1.rds"))
 DefaultAssay(ref) <- "RNA"
pred <- transfer_by_group(ref,obj,"celltype_reviewed",n=700)
write.csv(pred,file.path(out,"broad_transfer_predictions.csv"),row.names=FALSE)
obj <- assign_predictions(obj,pred,"broad")
rm(ref,pred)
 gc()

# Epithelial subtype transfer, restricted to cells predicted as alveolar epithelium.
epi_cells <- colnames(obj)[obj$broad_predicted %in% c("AT1","AT2","Transitional AT2")]
if (length(epi_cells)>50) {

    eref <- readRDS(file.path(refdir,"BPD_EPI_reviewed_v1.rds"))
   DefaultAssay(eref) <- "RNA"
    eref <- subset(eref,subset=annotation_status=="retain")
    pr <- transfer_by_group(eref,subset(obj,cells=epi_cells),"epithelial_subtype_reviewed",n=900)
    write.csv(pr,file.path(out,"epithelial_transfer_predictions.csv"),row.names=FALSE)
    obj <- assign_predictions(obj,pr,"epithelial_subtype")
    rm(eref,pr)
   gc()

}

# Fibroblast subtype transfer.
fib_cells <- colnames(obj)[obj$broad_predicted %in% c("Fibroblast","Myofibroblast")]
if (length(fib_cells)>50) {

    fref <- readRDS(file.path(refdir,"fibroblast_reviewed_v1.rds"))
   DefaultAssay(fref) <- "RNA"
    fref <- subset(fref,subset=annotation_status=="retain")
    pr <- transfer_by_group(fref,subset(obj,cells=fib_cells),"fibroblast_subtype_reviewed",n=900)
    write.csv(pr,file.path(out,"fibroblast_transfer_predictions.csv"),row.names=FALSE)
    obj <- assign_predictions(obj,pr,"fibroblast_subtype")
    rm(fref,pr)
   gc()

}

# Monocyte/macrophage subtype transfer.
my_cells <- colnames(obj)[obj$broad_predicted %in% c("Monocyte/Macrophage","Alveolar macrophage")]
if (length(my_cells)>50) {

    mref <- readRDS(file.path(refdir,"monocyte_macrophage_reviewed_v1.rds"))
   DefaultAssay(mref) <- "RNA"
    mref <- subset(mref,subset=annotation_status=="retain")
    pr <- transfer_by_group(mref,subset(obj,cells=my_cells),"myeloid_subtype_reviewed",n=900)
    write.csv(pr,file.path(out,"myeloid_transfer_predictions.csv"),row.names=FALSE)
    obj <- assign_predictions(obj,pr,"myeloid_subtype")
    rm(mref,pr)
   gc()

}

# Cluster-level consensus tables retain cell-level scores for audit.
md <- obj[[]]
summarize_label <- function(label,score,prefix) {

    d <- as.data.frame(table(group=md$group,cluster=md$seurat_clusters,label=md[[label]]))
   d <- d[d$Freq>0,]
    totals <- aggregate(Freq~group+cluster,d,sum)
   names(totals)[3] <- "cluster_total"
    d <- merge(d,totals,by=c("group","cluster"))
   d$fraction <- d$Freq/d$cluster_total
    sc <- aggregate(md[[score]],list(group=md$group,cluster=md$seurat_clusters,label=md[[label]]),median,na.rm=TRUE)
   names(sc)[4] <- "median_score"
    d <- merge(d,sc,by=c("group","cluster","label"),all.x=TRUE)
    write.csv(d,file.path(out,paste0(prefix,"_cluster_label_distribution.csv")),row.names=FALSE)

}
summarize_label("broad_predicted","broad_score","broad")
if ("epithelial_subtype_predicted" %in% colnames(md)) summarize_label("epithelial_subtype_predicted","epithelial_subtype_score","epithelial")
if ("fibroblast_subtype_predicted" %in% colnames(md)) summarize_label("fibroblast_subtype_predicted","fibroblast_subtype_score","fibroblast")
if ("myeloid_subtype_predicted" %in% colnames(md)) summarize_label("myeloid_subtype_predicted","myeloid_subtype_score","myeloid")

write.csv(md,file.path(out,"huaian_cell_metadata_reviewed_v1.csv"))
write.csv(as.data.frame(table(group=md$group,broad=md$broad_predicted,confidence=cut(md$broad_score,c(-Inf,.5,.7,Inf),labels=c("low_<0.5","moderate_0.5-0.7","high_>=0.7")))),file.path(out,"broad_confidence_counts.csv"),row.names=FALSE)

p1 <- DimPlot(obj,reduction="umap",group.by="broad_predicted",label=TRUE,repel=TRUE,raster=TRUE)+NoLegend()+ggtitle("Huaian: reference-transferred broad cell types")
p2 <- FeaturePlot(obj,features="broad_score",reduction="umap",raster=TRUE)+scale_color_viridis_c(limits=c(0,1))+ggtitle("Broad-label confidence")
p3 <- DimPlot(obj,reduction="umap",group.by="group",raster=TRUE)+ggtitle("Raw query embedding (sample = condition)")
save_plot((p1|p2)/p3,"huaian_broad_umap_reviewed",18,13)

p <- DotPlot(obj,features=intersect(c("Sftpc","Ager","Scgb1a1","Foxj1","Pecam1","Col1a1","Acta2","Rgs5","Ptprc","Cd79a","Cd3d","Nkg7","S100a8","Csf1r","Marco","Flt3"),rownames(obj)),group.by="broad_predicted")+RotatedAxis()+ggtitle("Huaian broad-cell marker check")
save_plot(p,"huaian_broad_marker_dotplot",12,8)
composition_plot(md,"broad_predicted","huaian_broad")

for (nm in c("epithelial_subtype","fibroblast_subtype","myeloid_subtype")) {

    lab <- paste0(nm,"_predicted")
   score <- paste0(nm,"_score")
    if (!lab %in% colnames(obj[[]])) next
    cells <- colnames(obj)[!is.na(obj[[lab]][,1])]
    q <- subset(obj,cells=cells)
    p1 <- DimPlot(q,reduction="umap",group.by=lab,label=TRUE,repel=TRUE,raster=TRUE)+NoLegend()+ggtitle(paste("Huaian",gsub("_"," ",nm)))
    p2 <- FeaturePlot(q,features=score,reduction="umap",raster=TRUE)+scale_color_viridis_c(limits=c(0,1))+ggtitle("Transfer confidence")
    p3 <- DimPlot(q,reduction="umap",group.by="group",raster=TRUE)+ggtitle("Condition")
    save_plot((p1|p2)/p3,paste0("huaian_",nm,"_umap"),18,12)
    composition_plot(q[[]],lab,paste0("huaian_",nm))

}

saveRDS(obj,file.path(out,"huaian_new_reviewed_v1.rds"),compress=FALSE)
writeLines(c(
  "Validation design note:",
  "Normoxia and Hyperoxia each contain one self-generated sample; sample identity is therefore perfectly confounded with condition.",
  "All cell-frequency comparisons are descriptive and no inferential p-values are reported.",
  "Reference transfer was run independently within each condition to avoid forcing the two query samples into a shared batch-corrected embedding.",
  "SPP1+ recruited/interstitial is a transcriptomic state label, not direct spatial proof."
),file.path(out,"VALIDATION_LIMITATIONS.txt"))
writeLines(capture.output(sessionInfo()),file.path(out,"sessionInfo.txt"))
message(format(Sys.time())," | HUAIAN_REVIEW_COMPLETE cells=",ncol(obj))

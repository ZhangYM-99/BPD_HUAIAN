# Analysis: 03_single_cell
# Purpose: finalize reference annotations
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
out <- file.path(root,"review_v1")
dir.create(out,recursive=TRUE,showWarnings=FALSE)

save_plot <- function(p,name,w=10,h=7) {

    ggsave(file.path(out,paste0(name,".png")),p,width=w,height=h,dpi=220,bg="white")
    ggsave(file.path(out,paste0(name,".pdf")),p,width=w,height=h,bg="white")

}
make_roe <- function(meta,label_col,group_col,prefix) {

    keep <- !is.na(meta[[label_col]]) & !is.na(meta[[group_col]])
    tab <- table(meta[[label_col]][keep],meta[[group_col]][keep])
    exp <- outer(rowSums(tab),colSums(tab))/sum(tab)
    roe <- tab/exp
    df <- as.data.frame(as.table(roe))
   names(df) <- c("celltype","group","ROE")
    df$log2ROE <- pmax(-2,pmin(2,log2(df$ROE)))
    write.csv(df,file.path(out,paste0(prefix,"_roe.csv")),row.names=FALSE)
    p <- ggplot(df,aes(group,celltype,fill=log2ROE))+geom_tile(color="white",linewidth=.25)+
      scale_fill_gradient2(low="#2166AC",mid="white",high="#B2182B",limits=c(-2,2),oob=squish)+
      labs(x=NULL,y=NULL,fill="log2 ROE",title=paste("ROE:",group_col))+theme_minimal(base_size=10)+
      theme(panel.grid=element_blank(),axis.text.y=element_text(size=8))
    save_plot(p,paste0(prefix,"_roe_heatmap"),max(7,.8*ncol(tab)+4),max(6,.27*nrow(tab)+3))

}
composition_plot <- function(meta,label_col,prefix) {

    d <- as.data.frame(table(sample=meta$orig.ident,group=meta$group,time=meta$time,label=meta[[label_col]]))
    d <- d[d$Freq>0,]
    d <- merge(d,aggregate(Freq~sample,d,sum),by="sample",suffixes=c("","_total"))
    d$proportion <- d$Freq/d$Freq_total
    write.csv(d,file.path(out,paste0(prefix,"_sample_composition.csv")),row.names=FALSE)
    p <- ggplot(d,aes(sample,proportion,fill=label))+geom_col(width=.88)+facet_grid(group~time,scales="free_x",space="free_x")+
      scale_y_continuous(labels=percent_format())+labs(x=NULL,y="Cell proportion",fill=NULL)+theme_bw(base_size=9)+
      theme(axis.text.x=element_text(angle=70,hjust=1),legend.position="right")
    save_plot(p,paste0(prefix,"_sample_composition"),14,8)

}
marker_heatmap <- function(x,features,label_col,prefix) {

    features <- intersect(features,rownames(x))
   Idents(x) <- label_col
    av <- AverageExpression(x,features=features,group.by=label_col,assays="RNA",slot="data",verbose=FALSE)$RNA
    z <- t(scale(t(as.matrix(av))))
   z[is.na(z)] <- 0
   z[z>2.5] <- 2.5
   z[z< -2.5] <- -2.5
    d <- as.data.frame(as.table(z))
   names(d) <- c("gene","celltype","z")
    write.csv(cbind(gene=rownames(av),as.data.frame(av)),file.path(out,paste0(prefix,"_marker_average.csv")),row.names=FALSE)
    p <- ggplot(d,aes(celltype,gene,fill=z))+geom_tile(color="grey92",linewidth=.15)+
      scale_fill_gradient2(low="#2166AC",mid="white",high="#B2182B",limits=c(-2.5,2.5),oob=squish)+
      labs(x=NULL,y=NULL,fill="scaled\naverage",title=paste(prefix,"canonical marker heatmap"))+theme_minimal(base_size=9)+
      theme(panel.grid=element_blank(),axis.text.x=element_text(angle=55,hjust=1))
    save_plot(p,paste0(prefix,"_marker_heatmap"),max(10,.45*ncol(av)+5),max(7,.22*nrow(av)+3))

}

# Overall public mouse reference: retain well-supported broad labels and standardize names.
obj <- readRDS("data/server/BPD/scBPD.rds")
 DefaultAssay(obj) <- "RNA"
overall_map <- c(
  "AT1"="AT1","AT2"="AT2","TransitionalAT2"="Transitional AT2","Club"="Club","Ciliated"="Ciliated",
  "Fibroblast"="Fibroblast","Myofibroblast"="Myofibroblast","SMC"="Smooth muscle","Pericyte"="Pericyte",
  "Vascular Endothelial"="Vascular endothelial","Lymphatic Endothelial"="Lymphatic endothelial","Mesothelial"="Mesothelial",
  "B"="B cell","T"="T cell","NK"="NK cell","Neutrophil"="Neutrophil","Mono/Macro"="Monocyte/Macrophage",
  "Alveolar Macrophages"="Alveolar macrophage","DC"="Dendritic cell","Mast/Basophils"="Mast/Basophil")
obj$celltype_reviewed <- unname(overall_map[as.character(obj$celltype)])
write.csv(data.frame(old_label=names(overall_map),reviewed_label=unname(overall_map)),file.path(out,"overall_annotation_map.csv"),row.names=FALSE)
write.csv(as.data.frame(table(celltype=obj$celltype_reviewed)),file.path(out,"overall_cell_counts.csv"),row.names=FALSE)
p <- DimPlot(obj,reduction="umap",group.by="celltype_reviewed",label=TRUE,repel=TRUE,raster=TRUE)+NoLegend()+ggtitle("Public mouse lung: reviewed broad cell types")
save_plot(p,"overall_umap_reviewed",12,9)
p <- DotPlot(obj,features=intersect(c("Sftpc","Ager","Krt8","Scgb1a1","Foxj1","Pecam1","Prox1","Col1a1","Acta2","Rgs5","Msln","Ptprc","Cd79a","Cd3d","Nkg7","S100a8","Csf1r","Marco","Flt3","Kit"),rownames(obj)),group.by="celltype_reviewed")+RotatedAxis()+ggtitle("Broad-cell canonical markers")
save_plot(p,"overall_marker_dotplot",12,8)
composition_plot(obj[[]],"celltype_reviewed","overall")
make_roe(obj[[]],"celltype_reviewed","group","overall_group")
make_roe(obj[[]],"celltype_reviewed","time","overall_time")
saveRDS(obj,file.path(out,"scBPD_reviewed_v1.rds"),compress=FALSE)
rm(obj)
 gc()

# Epithelial reference.
epi <- readRDS("data/server/BPD/BPD_EPI.rds")
 DefaultAssay(epi) <- "RNA"
epi_map <- c("0"="Lipogenic AT2","1"="Mature AT2","2"="Mito-stressed AT2","3"="MHCII+ primed AT2",
 "4"="Homeostatic AT2","5"="AT1","6"="AT1","7"="Cdkn1a+ stress-primed AT2","8"="Lcn2+ inflammatory primed AT2",
 "9"="Cycling AT2 (G2/M)","10"="Retnla+ injury-primed AT2","11"="MHCII+ Krt8+ DATP","12"="Cycling AT2 (S)",
 "13"="Krt8+ DATP","14"="Hemoglobin-high contaminant")
epi_status <- ifelse(names(epi_map)=="14","exclude","retain")
epi$epithelial_subtype_reviewed <- unname(epi_map[as.character(epi$seurat_clusters)])
epi$annotation_status <- unname(setNames(epi_status,names(epi_map))[as.character(epi$seurat_clusters)])
write.csv(data.frame(cluster=names(epi_map),reviewed_label=unname(epi_map),status=epi_status),file.path(out,"epithelial_annotation_map.csv"),row.names=FALSE)
write.csv(as.data.frame(table(cluster=epi$seurat_clusters,subtype=epi$epithelial_subtype_reviewed,status=epi$annotation_status)),file.path(out,"epithelial_cell_counts.csv"),row.names=FALSE)
p1 <- DimPlot(epi,reduction="umap",group.by="epithelial_subtype_reviewed",label=TRUE,repel=TRUE,raster=TRUE)+NoLegend()+ggtitle("Alveolar epithelial subtypes")
p2 <- DimPlot(epi,reduction="umap",group.by="group",raster=TRUE)+ggtitle("Condition")
save_plot(p1+p2,"epithelial_umap_reviewed",17,7)
marker_heatmap(epi,c("Sftpc","Sftpa1","Sftpd","Abca3","Napsa","Lpcat1","Ager","Hopx","Rtkn2","Cd74","H2-Ab1","Lcn2","Ly6i","Retnla","Cdkn1a","Nupr1","Krt8","Krt19","Cldn4","Lgals3","Mki67","Top2a"),"epithelial_subtype_reviewed","epithelial")
composition_plot(epi[[]],"epithelial_subtype_reviewed","epithelial")
make_roe(epi[[]],"epithelial_subtype_reviewed","group","epithelial_group")
saveRDS(epi,file.path(out,"BPD_EPI_reviewed_v1.rds"),compress=FALSE)
rm(epi)
 gc()

# Fibroblast lineage.
fib <- readRDS(file.path(root,"subclusters","fibroblast_reclustered.rds"))
 DefaultAssay(fib) <- "RNA"
fib_map <- c("0"="Col13a1+ alveolar fibroblast","1"="Vcam1+ activated alveolar fibroblast","2"="Contractile myofibroblast",
 "3"="Epithelial-contaminated fibroblast","4"="Mito-high epithelial-contaminated fibroblast","5"="P2ry14+ myofibroblast",
 "6"="Cthrc1+ matrix/adventitial fibroblast","7"="Inmt+ alveolar fibroblast","8"="Tnc+ activated myofibroblast",
 "9"="Col14a1+ matrix fibroblast","10"="Cycling fibroblast (S)","11"="Tgfbi+ myofibroblast",
 "12"="Cycling myofibroblast (S)","13"="Cycling myofibroblast (G2/M)","14"="Wif1+ chondrogenic fibroblast","15"="Schwann-like contaminant")
fib_exclude <- c("3","4","15")
fib$fibroblast_subtype_reviewed <- unname(fib_map[fib$lineage_cluster])
fib$annotation_status <- ifelse(fib$lineage_cluster %in% fib_exclude,"exclude","retain")
write.csv(data.frame(cluster=names(fib_map),reviewed_label=unname(fib_map),status=ifelse(names(fib_map)%in%fib_exclude,"exclude","retain")),file.path(out,"fibroblast_annotation_map.csv"),row.names=FALSE)
write.csv(as.data.frame(table(cluster=fib$lineage_cluster,subtype=fib$fibroblast_subtype_reviewed,status=fib$annotation_status)),file.path(out,"fibroblast_cell_counts.csv"),row.names=FALSE)
p1 <- DimPlot(fib,reduction="umap",group.by="fibroblast_subtype_reviewed",label=TRUE,repel=TRUE,raster=TRUE)+NoLegend()+ggtitle("Fibroblast/myofibroblast subtypes")
p2 <- DimPlot(fib,reduction="umap",group.by="group",raster=TRUE)+ggtitle("Condition")
save_plot(p1+p2,"fibroblast_umap_reviewed",18,7)
marker_heatmap(fib,c("Pdgfra","Col13a1","Col14a1","Pi16","Dpt","Tcf21","Inmt","Cxcl12","Vcam1","Fn1","Acta2","Tagln","Myh11","Tnc","Tgfbi","Postn","Cthrc1","Wif1","Cytl1","Mki67","Top2a","Sftpc","Plp1","Mbp"),"fibroblast_subtype_reviewed","fibroblast")
p <- FeaturePlot(fib,features=intersect(c("Col13a1","Col14a1","Inmt","Acta2","Postn","Cthrc1","Wif1","Mki67"),rownames(fib)),reduction="umap",ncol=4,raster=TRUE,order=TRUE)
save_plot(p,"fibroblast_key_featureplots",14,7)
composition_plot(fib[[]],"fibroblast_subtype_reviewed","fibroblast")
make_roe(fib[[]],"fibroblast_subtype_reviewed","group","fibroblast_group")
make_roe(fib[[]],"fibroblast_subtype_reviewed","time","fibroblast_time")
saveRDS(fib,file.path(out,"fibroblast_reviewed_v1.rds"),compress=FALSE)
rm(fib)
 gc()

# Monocyte/macrophage lineage. SPP1 state is transcriptomic and interpreted as recruited/interstitial-like.
my <- readRDS(file.path(root,"subclusters","monocyte_macrophage_reclustered.rds"))
 DefaultAssay(my) <- "RNA"
my_map <- c("0"="Ccr2+ classical monocyte","1"="Nr4a1+ non-classical monocyte","2"="Homeostatic alveolar macrophage",
 "3"="Cd9+ lipid/activated alveolar macrophage","4"="MHCII+ interstitial macrophage","5"="Folr2+ resident interstitial macrophage",
 "6"="Chil3+ alveolar macrophage","7"="Cycling mono/macrophage (G2/M)","8"="Spp1+ recruited/interstitial macrophage",
 "9"="Axl+ transitional/recruited macrophage","10"="Cycling alveolar macrophage (S)","11"="cDC2 contaminant",
 "12"="Cycling MHCII+ interstitial macrophage","13"="Mito-high Ccr2+ monocyte","14"="IFN-stimulated mono/macrophage")
my_comp <- c("0"="Monocyte","1"="Monocyte","2"="Alveolar macrophage","3"="Alveolar macrophage","4"="Interstitial macrophage",
 "5"="Interstitial macrophage","6"="Alveolar macrophage","7"="Cycling mono/macrophage","8"="Recruited/interstitial macrophage",
 "9"="Recruited/interstitial macrophage","10"="Alveolar macrophage","11"="Dendritic contaminant","12"="Interstitial macrophage",
 "13"="Monocyte","14"="Monocyte/macrophage")
my_exclude <- c("11","13")
my$myeloid_subtype_reviewed <- unname(my_map[my$lineage_cluster])
my$macrophage_compartment <- unname(my_comp[my$lineage_cluster])
my$annotation_status <- ifelse(my$lineage_cluster %in% my_exclude,"exclude","retain")
write.csv(data.frame(cluster=names(my_map),reviewed_label=unname(my_map),compartment=unname(my_comp),status=ifelse(names(my_map)%in%my_exclude,"exclude","retain")),file.path(out,"myeloid_annotation_map.csv"),row.names=FALSE)
write.csv(as.data.frame(table(cluster=my$lineage_cluster,subtype=my$myeloid_subtype_reviewed,compartment=my$macrophage_compartment,status=my$annotation_status)),file.path(out,"myeloid_cell_counts.csv"),row.names=FALSE)
p1 <- DimPlot(my,reduction="umap",group.by="myeloid_subtype_reviewed",label=TRUE,repel=TRUE,raster=TRUE)+NoLegend()+ggtitle("Monocyte/macrophage subtypes")
p2 <- DimPlot(my,reduction="umap",group.by="macrophage_compartment",label=TRUE,repel=TRUE,raster=TRUE)+NoLegend()+ggtitle("Alveolar vs interstitial/recruited compartments")
p3 <- DimPlot(my,reduction="umap",group.by="group",raster=TRUE)+ggtitle("Condition")
save_plot((p1|p2)/p3,"myeloid_umap_reviewed",18,13)
marker_heatmap(my,c("Ccr2","Ly6c2","Nr4a1","Marco","Pparg","Siglecf","Car4","Fabp4","Ear1","Chil3","Folr2","Lyve1","Mrc1","C1qa","Pf4","H2-Ab1","Cd74","Spp1","Gpnmb","Trem2","Axl","Fabp5","Il1b","Tnf","Cxcl2","Ccl2","Ifit1","Isg15","Irf7","Mki67","Top2a","Flt3","Clec10a"),"myeloid_subtype_reviewed","myeloid")
p <- FeaturePlot(my,features=intersect(c("Marco","Pparg","Ccr2","Ly6c2","Folr2","Lyve1","Spp1","Gpnmb","Cd74","Isg15"),rownames(my)),reduction="umap",ncol=5,raster=TRUE,order=TRUE)
save_plot(p,"myeloid_key_featureplots",16,8)
composition_plot(my[[]],"myeloid_subtype_reviewed","myeloid")
make_roe(my[[]],"myeloid_subtype_reviewed","group","myeloid_group")
make_roe(my[[]],"myeloid_subtype_reviewed","time","myeloid_time")
saveRDS(my,file.path(out,"monocyte_macrophage_reviewed_v1.rds"),compress=FALSE)
rm(my)
 gc()

writeLines(capture.output(sessionInfo()),file.path(out,"sessionInfo.txt"))
message(format(Sys.time())," | REFERENCE_REVIEW_COMPLETE")

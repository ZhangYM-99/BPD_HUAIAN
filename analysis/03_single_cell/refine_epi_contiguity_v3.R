# Analysis: 03_single_cell
# Purpose: refine epi contiguity v3
# Status: retained. See docs/WORKFLOW.md before running.
# Execute from the repository root; data paths are documented in config/path_layout.json.

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(scales)
})
out <- "data/server/BPD/reannotation_20261011/review_v3_refined"
src <- "data/server/BPD/reannotation_20261011/review_v2_collapsed"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
theme_large <- theme_bw(base_size=14)+theme(plot.title=element_text(size=18,face="bold"),axis.title=element_text(size=15),axis.text=element_text(size=12),legend.title=element_text(size=13),legend.text=element_text(size=12))
epi.cols <- c("AT1"="#4b6aa8","Homeostatic/mature AT2"="#64a776","Primed/stressed AT2"="#de8b36","Inflammatory/injury AT2"="#b85292","DATP"="#61bada")
fib.cols <- c("Activated alveolar fibroblast"="#4b6aa8","Alveolar fibroblast"="#64a776","Cycling fibroblast/myofibroblast"="#df5734","Matrix/adventitial fibroblast"="#de8b36","Myofibroblast"="#9a70a8")
my.cols <- c("Activated alveolar macrophage"="#4b6aa8","Classical monocyte"="#3ca0cf","Cycling monocyte/macrophage"="#df5734","Homeostatic alveolar macrophage"="#64a776","Inflammatory/MHCII monocyte-macrophage"="#b85292","Non-classical monocyte"="#de8b36","Resident interstitial macrophage"="#53738c","SPP1+ recruited/interstitial macrophage"="#6c408e")
savep <- function(p,n,w=13,h=8){
  ggsave(file.path(out,paste0(n,".png")),p,width=w,height=h,dpi=300,bg="white")
  ggsave(file.path(out,paste0(n,".pdf")),p,width=w,height=h,bg="white")
}
um <- function(x,col,cols,title,name){
  p=DimPlot(x,reduction="umap",group.by=col,label=TRUE,label.size=4.5,repel=TRUE,raster=TRUE,cols=cols)+ggtitle(title)+theme_large
  savep(p,name)
}
comp <- function(x,col,cols,title,name){
  d=as.data.frame(table(sample=x$orig.ident,group=x$group,label=x[[col]][,1]))
  d=d[d$Freq>0,]
  d$prop=ave(d$Freq,d$sample,FUN=function(z)z/sum(z))
  write.csv(d,file.path(out,paste0(name,".csv")),row.names=FALSE)
  p=ggplot(d,aes(sample,prop,fill=label))+geom_col()+facet_grid(.~group,scales="free_x",space="free_x")+scale_fill_manual(values=cols)+scale_y_continuous(labels=percent)+labs(x=NULL,y="Cell proportion",fill=NULL,title=title)+theme_large+theme(axis.text.x=element_text(angle=60,hjust=1))
  savep(p,name,14,8)
}

epi <- readRDS(file.path(src,"BPD_EPI_5class_v2.rds"))
epi$epithelial_subtype_v3 <- as.character(epi$epithelial_subtype_5class)
# Cluster 2 is a Sftpb/Abca3/Lpcat1-positive, mitochondrial-high AT2 block spatially
# contiguous with mature AT2; assigning it to primed AT2 split primed AT2 into two islands.
epi$epithelial_subtype_v3[as.character(epi$seurat_clusters)=="2"] <- "Homeostatic/mature AT2"
lev <- names(epi.cols)
epi$epithelial_subtype_v3=factor(epi$epithelial_subtype_v3,levels=c(lev,"Hemoglobin-high contaminant"))
keep=rownames(epi[[]])[epi$annotation_status_v2=="retain"]
 er=subset(epi,cells=keep)
um(er,"epithelial_subtype_v3",epi.cols,"Alveolar epithelial classes (refined 5)","epithelial_5class_refined_umap")
comp(er,"epithelial_subtype_v3",epi.cols,"Alveolar epithelial composition (refined 5)","epithelial_5class_refined_sample_composition")
emap=data.frame(cluster=as.character(0:14),collapsed_label=c("Homeostatic/mature AT2","Homeostatic/mature AT2","Homeostatic/mature AT2","Primed/stressed AT2","Homeostatic/mature AT2","AT1","AT1","Primed/stressed AT2","Inflammatory/injury AT2","Primed/stressed AT2","Inflammatory/injury AT2","DATP","Primed/stressed AT2","DATP","Hemoglobin-high contaminant"),status=c(rep("retain",14),"exclude"))
write.csv(emap,file.path(out,"epithelial_5class_refined_map.csv"),row.names=FALSE)
write.csv(as.data.frame(table(cluster=epi$seurat_clusters,label=epi$epithelial_subtype_v3,status=epi$annotation_status_v2)),file.path(out,"epithelial_5class_refined_counts.csv"),row.names=FALSE)
saveRDS(epi,file.path(out,"BPD_EPI_refined_v3.rds"),compress=FALSE)
rm(epi,er)
gc()

fib=readRDS(file.path(src,"fibroblast_collapsed_v2.rds"))
keep=rownames(fib[[]])[fib$annotation_status_v2=="retain"]
fr=subset(fib,cells=keep)
um(fr,"fibroblast_subtype_v2",fib.cols,"Fibroblast classes (5)","fibroblast_5class_vibrant_umap")
comp(fr,"fibroblast_subtype_v2",fib.cols,"Fibroblast composition (5)","fibroblast_5class_vibrant_sample_composition")
rm(fib,fr)
gc()
my=readRDS(file.path(src,"monocyte_macrophage_collapsed_v2.rds"))
keep=rownames(my[[]])[my$annotation_status_v2=="retain"]
mr=subset(my,cells=keep)
um(mr,"myeloid_subtype_v2",my.cols,"Monocyte/macrophage classes (8)","myeloid_8class_vibrant_umap")
comp(mr,"myeloid_subtype_v2",my.cols,"Monocyte/macrophage composition (8)","myeloid_8class_vibrant_sample_composition")
rm(my,mr)
gc()

q=readRDS(file.path(src,"huaian_new_5class_v2.rds"))
q$epithelial_subtype_v3=as.character(q$epithelial_subtype_5class)
q$epithelial_subtype_v3[q$epithelial_subtype_predicted=="Mito-stressed AT2"]="Homeostatic/mature AT2"
q$epithelial_subtype_v3=factor(q$epithelial_subtype_v3,levels=lev)
cells=colnames(q)[!is.na(q$epithelial_subtype_v3)]
um(subset(q,cells=cells),"epithelial_subtype_v3",epi.cols,"Huaian epithelial classes (refined 5)","huaian_epithelial_5class_refined_umap")
saveRDS(q,file.path(out,"huaian_new_refined_v3.rds"),compress=FALSE)
writeLines(c("Refinement: epithelial cluster 2 changed from Primed/stressed AT2 to Homeostatic/mature AT2.","Reason: cluster 2 is spatially contiguous with mature AT2 and expresses Sftpb, Abca3, Lpcat1 and Slc34a2; the former assignment split primed AT2 into disconnected islands.","Cycling clusters 9 and 12 remain within Primed/stressed AT2 as a state, maintaining a total of five epithelial classes."),file.path(out,"REFINEMENT_SCOPE.txt"))
writeLines(capture.output(sessionInfo()),file.path(out,"sessionInfo.txt"))
cat(format(Sys.time())," | REFINED_V3_COMPLETE\n")

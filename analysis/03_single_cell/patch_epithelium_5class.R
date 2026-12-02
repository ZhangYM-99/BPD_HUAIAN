# Analysis: 03_single_cell
# Purpose: patch epithelium 5class
# Status: retained. See docs/WORKFLOW.md before running.
# Execute from the repository root; data paths are documented in config/path_layout.json.

suppressPackageStartupMessages({
  library(Seurat)
   library(ggplot2)
   library(scales)
})

out <- "data/server/BPD/reannotation_20261011/review_v2_collapsed"
color.lib <- c('#4b6aa8','#3ca0cf','#c376a7','#ad98c3','#cea5c7',
               '#53738c','#a5a9b0','#a78982','#696a6c','#92699e',
               '#d69971','#df5734','#6c408e','#ac6894','#d4c2db',
               '#537eb7','#83ab8e','#ece399','#405993','#cc7f73',
               '#b95055','#d5bb72','#bc9a7f','#e0cfda','#d8a0c0',
               '#e6b884','#b05545','#d69a55','#64a776','#cbdaa9',
               '#efd2c9','#da6f6d','#ebb1a4','#a44e89','#a9c2cb',
               '#b85292','#6d6fa0','#8d689d','#c8c7e1','#d25774',
               '#c49abc','#927c9a','#3674a2','#9f8d89','#72567a',
               '#63a3b8','#c4daec','#61bada','#b7deea','#e29eaf',
               '#4490c4','#e6e2a3','#de8b36','#c4612f','#9a70a8',
               '#76a2be','#408444','#c6adb0','#9d3b62','#2d3462')
theme_large <- theme_bw(base_size=14) + theme(
  plot.title=element_text(size=18,face="bold"), axis.title=element_text(size=15),
  axis.text=element_text(size=12), legend.title=element_text(size=13),
  legend.text=element_text(size=12), strip.text=element_text(size=13,face="bold"))
save_plot <- function(p,name,w=13,h=8){

    ggsave(file.path(out,paste0(name,".png")),p,width=w,height=h,dpi=300,bg="white")
    ggsave(file.path(out,paste0(name,".pdf")),p,width=w,height=h,bg="white")

}
plot_umap <- function(x,col,title,name){

    lev <- sort(unique(na.omit(as.character(x[[col]][,1]))))
    pal <- setNames(color.lib[seq_along(lev)],lev)
    p <- DimPlot(x,reduction="umap",group.by=col,label=TRUE,label.size=5,repel=TRUE,
                 raster=TRUE,cols=pal) + ggtitle(title) + theme_large
    save_plot(p,name)

}
plot_comp <- function(x,col,name){

    d <- as.data.frame(table(sample=x$orig.ident,group=x$group,label=x[[col]][,1]))
    d <- d[d$Freq>0,]
    d$prop <- ave(d$Freq,d$sample,FUN=function(z) z/sum(z))
    write.csv(d,file.path(out,paste0(name,"_sample_composition.csv")),row.names=FALSE)
    lev <- sort(unique(d$label))
    p <- ggplot(d,aes(sample,prop,fill=label)) + geom_col() +
      facet_grid(.~group,scales="free_x",space="free_x") +
      scale_fill_manual(values=setNames(color.lib[seq_along(lev)],lev)) +
      scale_y_continuous(labels=percent) + labs(x=NULL,y="Cell proportion",fill=NULL,title=name) +
      theme_large + theme(axis.text.x=element_text(angle=60,hjust=1))
    save_plot(p,paste0(name,"_sample_composition"),14,8)

}

# Strict five-class epithelial scheme: cycling AT2 is retained as a state within
# primed/stressed AT2 rather than being promoted to a sixth cell type.
epi <- readRDS(file.path(out,"BPD_EPI_collapsed_v2.rds"))
epi$epithelial_subtype_5class <- as.character(epi$epithelial_subtype_v2)
epi$epithelial_subtype_5class[epi$epithelial_subtype_5class=="Cycling AT2"] <- "Primed/stressed AT2"
lev5 <- c("AT1","Homeostatic/mature AT2","Primed/stressed AT2","Inflammatory/injury AT2","DATP","Hemoglobin-high contaminant")
epi$epithelial_subtype_5class <- factor(epi$epithelial_subtype_5class,levels=lev5)
emap <- data.frame(cluster=as.character(0:14),collapsed_label=c(
  "Homeostatic/mature AT2","Homeostatic/mature AT2","Primed/stressed AT2","Primed/stressed AT2",
  "Homeostatic/mature AT2","AT1","AT1","Primed/stressed AT2","Inflammatory/injury AT2",
  "Primed/stressed AT2","Inflammatory/injury AT2","DATP","Primed/stressed AT2","DATP",
  "Hemoglobin-high contaminant"),stringsAsFactors=FALSE)
emap$status <- ifelse(emap$cluster=="14","exclude","retain")
write.csv(emap,file.path(out,"epithelial_5class_map.csv"),row.names=FALSE)
write.csv(as.data.frame(table(cluster=epi$seurat_clusters,label=epi$epithelial_subtype_5class,
                              status=epi$annotation_status_v2)),
          file.path(out,"epithelial_5class_counts.csv"),row.names=FALSE)
plot_umap(epi,"epithelial_subtype_5class","Alveolar epithelial classes (5)","epithelial_5class_umap")
plot_comp(epi,"epithelial_subtype_5class","epithelial_5class")
saveRDS(epi,file.path(out,"BPD_EPI_5class_v2.rds"),compress=FALSE)
rm(epi)
 gc()

q <- readRDS(file.path(out,"huaian_new_collapsed_v2.rds"))
q$epithelial_subtype_5class <- as.character(q$epithelial_subtype_v2)
q$epithelial_subtype_5class[q$epithelial_subtype_5class=="Cycling AT2"] <- "Primed/stressed AT2"
q$epithelial_subtype_5class <- factor(q$epithelial_subtype_5class,levels=lev5[1:5])
cells <- colnames(q)[!is.na(q$epithelial_subtype_5class)]
if(length(cells)>0) plot_umap(subset(q,cells=cells),"epithelial_subtype_5class",
                             "Huaian alveolar epithelial classes (5)","huaian_epithelial_5class_umap")
write.csv(q[[]],file.path(out,"huaian_metadata_5class_v2.csv"))
saveRDS(q,file.path(out,"huaian_new_5class_v2.rds"),compress=FALSE)

writeLines(c(
  "EPITHELIAL_5CLASS_COMPLETE",
  "Retained biological cell types: AT1; Homeostatic/mature AT2; Primed/stressed AT2; Inflammatory/injury AT2; DATP.",
  "Cycling AT2 was merged into Primed/stressed AT2 to keep the requested maximum of five classes.",
  "Hemoglobin-high contaminant remains explicitly flagged for exclusion and is not counted among the five retained types."
), file.path(out,"epithelial_5class_scope.txt"))
cat(format(Sys.time())," | EPITHELIAL_5CLASS_COMPLETE\n")

# Analysis: 03_single_cell
# Purpose: refine fibroblast fine visuals
# Status: retained. See docs/WORKFLOW.md before running.
# Execute from the repository root; data paths are documented in config/path_layout.json.

suppressPackageStartupMessages({

    library(Seurat)
   library(Matrix)
   library(ggplot2)
   library(dplyr)
   library(tidyr)
   library(patchwork)

})
set.seed(20261011)
root <- "data/server/BPD/reannotation_20261011"
out <- file.path(root,"advanced_analysis_finefib_validation")
od <- file.path(out,"objects")
 td <- file.path(out,"tables")
 pd <- file.path(out,"plots")
dir.create(od,recursive=TRUE,showWarnings=FALSE)
 dir.create(td,recursive=TRUE,showWarnings=FALSE)
 dir.create(pd,recursive=TRUE,showWarnings=FALSE)

lev <- c("Alveolar fibroblast","Activated alveolar fibroblast","Matrix/adventitial fibroblast",
         "Contractile/homeostatic myofibroblast","Tnc+ activated myofibroblast",
         "Cycling fibroblast/myofibroblast")
pal <- c("#4b6aa8","#df5734","#64a776","#a44e89","#de8b36","#61bada")
names(pal) <- lev
fine_map <- c(
  "Col13a1+ alveolar fibroblast"="Alveolar fibroblast",
  "Inmt+ alveolar fibroblast"="Alveolar fibroblast",
  "Vcam1+ activated alveolar fibroblast"="Activated alveolar fibroblast",
  "Cthrc1+ matrix/adventitial fibroblast"="Matrix/adventitial fibroblast",
  "Col14a1+ matrix fibroblast"="Matrix/adventitial fibroblast",
  "Wif1+ chondrogenic fibroblast"="Matrix/adventitial fibroblast",
  "Contractile myofibroblast"="Contractile/homeostatic myofibroblast",
  "P2ry14+ myofibroblast"="Contractile/homeostatic myofibroblast",
  "Tnc+ activated myofibroblast"="Tnc+ activated myofibroblast",
  "Tgfbi+ myofibroblast"="Contractile/homeostatic myofibroblast",
  "Cycling fibroblast (S)"="Cycling fibroblast/myofibroblast",
  "Cycling myofibroblast (S)"="Cycling fibroblast/myofibroblast",
  "Cycling myofibroblast (G2/M)"="Cycling fibroblast/myofibroblast"
)
theme_pub <- theme_bw(base_size=14)+theme(plot.title=element_text(size=18,face="bold"),axis.title=element_text(size=15),axis.text=element_text(size=11),legend.title=element_text(size=13),legend.text=element_text(size=11),strip.text=element_text(size=13,face="bold"))
savep <- function(p,n,w=12,h=8){
  ggsave(file.path(pd,paste0(n,".png")),p,width=w,height=h,dpi=300,bg="white",limitsize=FALSE)
  ggsave(file.path(pd,paste0(n,".pdf")),p,width=w,height=h,bg="white",limitsize=FALSE)
}
get_data <- function(x) {
  DefaultAssay(x)<-"RNA"
   tryCatch(GetAssayData(x,assay="RNA",layer="data"),error=function(e)GetAssayData(x,assay="RNA",slot="data"))
}

pub <- readRDS(file.path(root,"advanced_analysis_p14/objects/fibroblast_P14_only_v2.rds"))
pm <- pub[[]]
keep <- !is.na(pm$fibroblast_subtype_reviewed) & pm$fibroblast_subtype_reviewed %in% names(fine_map)
if("annotation_status_v2" %in% colnames(pm)) keep <- keep & pm$annotation_status_v2=="retain"
pub <- subset(pub,cells=rownames(pm)[keep])
pub$fibroblast_subtype_fine <- factor(unname(fine_map[as.character(pub$fibroblast_subtype_reviewed)]),levels=lev)
pub$dataset_display <- "Public P14"
pub$sample_display <- as.character(pub$orig.ident)
saveRDS(pub,file.path(od,"public_P14_fibroblast_fine.rds"),compress=TRUE)

val_all <- readRDS(file.path(root,"review_v3_refined/huaian_new_refined_v3.rds"))
vm <- val_all[[]]
 vcells <- rownames(vm)[!is.na(vm$fibroblast_subtype_predicted) & vm$fibroblast_subtype_predicted %in% names(fine_map)]
val <- subset(val_all,cells=vcells)
val$fibroblast_subtype_fine <- factor(unname(fine_map[as.character(val$fibroblast_subtype_predicted)]),levels=lev)
val$dataset_display <- "Validation dataset"
val$sample_display <- ifelse(as.character(val$group)=="Hyperoxia","Validation_Hyperoxia","Validation_Normoxia")
val$orig.ident <- val$sample_display
val_all$fibroblast_subtype_fine <- NA_character_
val_all$fibroblast_subtype_fine[match(colnames(val),colnames(val_all))] <- as.character(val$fibroblast_subtype_fine)
val_all$dataset_display <- "Validation dataset"
val_all$sample_display <- ifelse(as.character(val_all$group)=="Hyperoxia","Validation_Hyperoxia","Validation_Normoxia")
val_all$orig.ident <- val_all$sample_display
saveRDS(val,file.path(od,"validation_fibroblast_fine.rds"),compress=TRUE)
saveRDS(val_all,file.path(od,"validation_overall_with_fine_fibroblast.rds"),compress=TRUE)

write.csv(data.frame(source=names(fine_map),fine_subtype=unname(fine_map)),file.path(td,"fibroblast_annotation_crosswalk.csv"),row.names=FALSE)

markers <- c("Pdgfra","Col13a1","Inmt","Vcam1","Cxcl12","Col14a1","Dpt","Cthrc1",
             "Acta2","Tagln","Myh11","Aspn","P2ry14","Tnc","Htra1","Tgfbi","Postn","Fn1",
             "Mki67","Top2a","Birc5","Cenpf")
markers <- intersect(markers,rownames(pub))
feature_genes <- intersect(c("Col13a1","Vcam1","Col14a1","Cthrc1","Acta2","P2ry14","Tnc","Tgfbi","Postn","Mki67"),rownames(pub))

roe_one <- function(x,prefix,display){

    m <- x[[]]
   tab <- table(group=factor(m$group,levels=c("Normoxia","Hyperoxia")),subtype=factor(m$fibroblast_subtype_fine,levels=lev))
    exp <- outer(rowSums(tab),colSums(tab))/sum(tab)
   roe <- tab/exp
   res <- (tab-exp)/sqrt(exp)
    write.csv(cbind(group=rownames(tab),as.data.frame.matrix(tab)),file.path(td,paste0(prefix,"_observed.csv")),row.names=FALSE)
    write.csv(cbind(group=rownames(tab),as.data.frame.matrix(exp)),file.path(td,paste0(prefix,"_expected.csv")),row.names=FALSE)
    write.csv(cbind(group=rownames(tab),as.data.frame.matrix(roe)),file.path(td,paste0(prefix,"_roe.csv")),row.names=FALSE)
    write.csv(cbind(group=rownames(tab),as.data.frame.matrix(res)),file.path(td,paste0(prefix,"_pearson_residual.csv")),row.names=FALSE)
    z <- as.data.frame(as.table(roe))
   colnames(z)<-c("group","subtype","roe")
    p <- ggplot(z,aes(subtype,group,fill=log2(roe)))+geom_tile(color="white",linewidth=.8)+geom_text(aes(label=sprintf("%.2f",roe)),size=4.2)+scale_fill_gradient2(low="#3ca0cf",mid="white",high="#df5734",midpoint=0)+labs(x=NULL,y=NULL,fill="log2(Ro/e)",title=paste(display,"fibroblast Ro/e"))+theme_pub+theme(axis.text.x=element_text(angle=35,hjust=1),panel.grid=element_blank())
    savep(p,paste0(prefix,"_roe_heatmap"),15,6)

}
roe_one(pub,"public_P14_fine","Public P14")
 roe_one(val,"validation_fine","Validation dataset")

sample_prop <- function(x,prefix,infer=TRUE){

    m <- x[[]]
   smp <- if(prefix=="validation") m$sample_display else m$sample_display
    z <- as.data.frame(table(sample=smp,group=m$group,subtype=m$fibroblast_subtype_fine))
   z <- z[z$Freq>0,]
    z <- z %>% group_by(sample) %>% mutate(proportion=Freq/sum(Freq)) %>% ungroup()
    write.csv(z,file.path(td,paste0(prefix,"_sample_subtype_proportions.csv")),row.names=FALSE)
    if(infer){

        p <- ggplot(z,aes(group,proportion,fill=group))+geom_boxplot(width=.62,outlier.shape=NA,alpha=.7)+geom_point(position=position_jitter(width=.12),size=2.4,alpha=.85)+facet_wrap(~subtype,scales="free_y",ncol=4)+scale_fill_manual(values=c(Normoxia="#4b6aa8",Hyperoxia="#df5734"))+labs(x=NULL,y="Fraction within fibroblasts",title="Public P14 sample-level fibroblast proportions")+theme_pub+theme(legend.position="none",axis.text.x=element_text(angle=25,hjust=1))
        savep(p,"public_P14_fine_sample_proportion_boxplots",16,10)
        tests <- z %>% group_by(subtype) %>% summarise(n_norm=sum(group=="Normoxia"),n_hyp=sum(group=="Hyperoxia"),median_norm=median(proportion[group=="Normoxia"]),median_hyp=median(proportion[group=="Hyperoxia"]),p_value=tryCatch(wilcox.test(proportion~group,exact=FALSE)$p.value,error=function(e)NA_real_),.groups="drop") %>% mutate(FDR=p.adjust(p_value,"BH"),delta=median_hyp-median_norm)
        write.csv(tests,file.path(td,"public_P14_fine_sample_proportion_tests.csv"),row.names=FALSE)
        pe <- ggplot(tests,aes(reorder(subtype,delta),delta,fill=delta>0))+geom_col(width=.72)+geom_hline(yintercept=0,color="grey30")+geom_text(aes(label=ifelse(FDR<.05,"*","")),size=6,vjust=ifelse(tests$delta>0,-.2,1.2))+coord_flip()+scale_fill_manual(values=c("TRUE"="#df5734","FALSE"="#4b6aa8"),guide="none")+labs(x=NULL,y="Median fraction difference (Hyperoxia - Normoxia)",title="Public P14 fibroblast abundance effect sizes")+theme_pub
        savep(pe,"public_P14_fine_sample_proportion_effects",11,8)
        wide <- xtabs(proportion~sample+subtype,data=z)
        cm <- cor(as.matrix(wide),method="spearman")
        write.csv(cm,file.path(td,"public_P14_fine_subtype_proportion_correlations.csv"))
        cz <- as.data.frame(as.table(cm))
     colnames(cz)<-c("subtype1","subtype2","rho")
        pc <- ggplot(cz,aes(subtype1,subtype2,fill=rho))+geom_tile(color="white")+geom_text(aes(label=sprintf("%.2f",rho)),size=3.2)+scale_fill_gradient2(low="#3ca0cf",mid="white",high="#df5734",limits=c(-1,1))+coord_equal()+labs(x=NULL,y=NULL,fill="Spearman ρ",title="Correlation of fibroblast subtype proportions across samples")+theme_pub+theme(axis.text.x=element_text(angle=45,hjust=1),panel.grid=element_blank())
        savep(pc,"public_P14_fine_subtype_proportion_correlation",12,10)

  } else {

        p <- ggplot(z,aes(sample,proportion,fill=subtype))+geom_col(width=.75)+scale_fill_manual(values=pal,drop=FALSE)+labs(x=NULL,y="Fraction within fibroblasts",fill=NULL,title="Validation dataset fibroblast composition")+theme_pub+theme(axis.text.x=element_text(angle=15,hjust=1))
        savep(p,"validation_fine_sample_composition",11,8)

  }

}
sample_prop(pub,"public",TRUE)
 sample_prop(val,"validation",FALSE)

umap_set <- function(x,prefix,title){

    p1 <- DimPlot(x,reduction="umap",group.by="fibroblast_subtype_fine",cols=pal,label=TRUE,repel=TRUE,raster=TRUE,label.size=4)+labs(title=paste(title,"fine fibroblast subtypes"))+theme_pub+theme(legend.position="right")
    p2 <- DimPlot(x,reduction="umap",group.by="group",cols=c(Normoxia="#4b6aa8",Hyperoxia="#df5734"),raster=TRUE)+labs(title=paste(title,"condition"))+theme_pub
    p3 <- DimPlot(x,reduction="umap",group.by="fibroblast_subtype_fine",split.by="group",cols=pal,raster=TRUE,ncol=2)+labs(title=paste(title,"subtypes by condition"))+theme_pub
    savep(p1,paste0(prefix,"_umap_fine_subtypes"),15,10)
  savep(p2,paste0(prefix,"_umap_group"),10,8)
  savep(p3,paste0(prefix,"_umap_subtypes_split_group"),18,9)

}
umap_set(pub,"public_P14_fine","Public P14")
 umap_set(val,"validation_fine","Validation dataset")

dot_set <- function(x,prefix,title){

    g <- intersect(markers,rownames(x))

    p <- DotPlot(x,features=g,group.by="fibroblast_subtype_fine",cols=c("#d7eef7","#b05545"))+RotatedAxis()+labs(x=NULL,y=NULL,title=paste(title,"fibroblast marker DotPlot"))+theme_pub+theme(axis.text.x=element_text(angle=45,hjust=1))
    savep(p,paste0(prefix,"_marker_dotplot"),17,8)
    p2 <- DotPlot(x,features=g,group.by="fibroblast_subtype_fine",split.by="group",cols=c("#4b6aa8","#df5734"))+RotatedAxis()+labs(x=NULL,y=NULL,title=paste(title,"markers split by condition"))+theme_pub+theme(axis.text.x=element_text(angle=45,hjust=1))
    savep(p2,paste0(prefix,"_marker_dotplot_split_group"),20,10)

}
dot_set(pub,"public_P14_fine","Public P14")
 dot_set(val,"validation_fine","Validation dataset")

feature_set <- function(x,prefix,title){

    g <- intersect(feature_genes,rownames(x))

    p <- FeaturePlot(x,features=g,reduction="umap",order=TRUE,ncol=4,raster=TRUE,cols=c("#e9eef3","#df5734"),max.cutoff="q98") & theme_pub
    p <- p + plot_annotation(title=paste(title,"key fibroblast genes"),theme=theme(plot.title=element_text(size=20,face="bold")))
    savep(p,paste0(prefix,"_key_gene_featureplots"),17,13)
    vg <- intersect(c("Acta2","P2ry14","Tnc","Tgfbi","Postn","Mki67"),rownames(x))
    v <- VlnPlot(x,features=vg,group.by="fibroblast_subtype_fine",split.by="group",cols=c("#4b6aa8","#df5734"),pt.size=0,ncol=2,combine=TRUE) & theme_pub & theme(axis.text.x=element_text(angle=40,hjust=1),legend.position="top")
    v <- v + plot_annotation(title=paste(title,"myofibroblast-state expression"),theme=theme(plot.title=element_text(size=20,face="bold")))
    savep(v,paste0(prefix,"_myofibroblast_marker_violins"),18,16)

}
feature_set(pub,"public_P14_fine","Public P14")
 feature_set(val,"validation_fine","Validation dataset")

avg_heat <- function(x,prefix,title){

    g <- intersect(markers,rownames(x))
   mat <- get_data(x)[g,,drop=FALSE]
   key <- interaction(x$group,x$fibroblast_subtype_fine,drop=TRUE,sep=" | ")
    av <- sapply(levels(key),function(k)Matrix::rowMeans(mat[,key==k,drop=FALSE]))
   zs <- t(scale(t(av)))
   zs[!is.finite(zs)]<-0
    write.csv(av,file.path(td,paste0(prefix,"_group_subtype_average_expression.csv")))
    z <- as.data.frame(as.table(zs))
   colnames(z)<-c("gene","group_subtype","z")
    p <- ggplot(z,aes(group_subtype,gene,fill=z))+geom_tile(color="white",linewidth=.2)+scale_fill_gradient2(low="#3ca0cf",mid="white",high="#df5734",limits=c(-2.5,2.5),oob=scales::squish)+labs(x=NULL,y=NULL,fill="Row Z-score",title=paste(title,"average-expression heatmap"))+theme_pub+theme(axis.text.x=element_text(angle=45,hjust=1),panel.grid=element_blank())
    savep(p,paste0(prefix,"_marker_average_expression_heatmap"),18,10)

}
avg_heat(pub,"public_P14_fine","Public P14")
avg_heat(val,"validation_fine","Validation dataset")

writeLines(c(
  "Fine fibroblast labels retain two principal myofibroblast states: contractile/homeostatic (contractile, P2ry14+, and Tgfbi+ clusters) and Tnc+ activated.",
  "Labels are defined from pre-existing fibroblast-specific clusters and marker programs, not from condition identity.",
  "Public abundance boxplots use sample-level proportions. Validation data contain one sample per condition and are descriptive only.",
  "All user-facing labels use 'Validation dataset'; original source object identifiers are retained internally only for provenance."
),file.path(out,"METHOD_NOTES.txt"))
writeLines(capture.output(sessionInfo()),file.path(out,"sessionInfo.txt"))
cat(format(Sys.time())," | FINE_FIBRO_VISUALS_COMPLETE\n")

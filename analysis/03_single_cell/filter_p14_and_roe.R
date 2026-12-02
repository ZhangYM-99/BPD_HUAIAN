# Analysis: 03_single_cell
# Purpose: filter p14 and roe
# Status: retained. See docs/WORKFLOW.md before running.
# Execute from the repository root; data paths are documented in config/path_layout.json.

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(scales)
})
root="data/server/BPD/reannotation_20261011"
out=file.path(root,"advanced_analysis_p14")
od=file.path(out,"objects")
td=file.path(out,"roe","tables")
pd=file.path(out,"roe","plots")
dir.create(od,recursive=TRUE,showWarnings=FALSE)
dir.create(td,recursive=TRUE,showWarnings=FALSE)
dir.create(pd,recursive=TRUE,showWarnings=FALSE)
theme_large=theme_bw(base_size=14)+theme(plot.title=element_text(size=18,face="bold"),axis.title=element_text(size=15),axis.text=element_text(size=12),legend.title=element_text(size=13),legend.text=element_text(size=11),strip.text=element_text(size=14,face="bold"))
savep=function(p,n,w=12,h=8){
  ggsave(file.path(pd,paste0(n,".png")),p,width=w,height=h,dpi=300,bg="white")
  ggsave(file.path(pd,paste0(n,".pdf")),p,width=w,height=h,bg="white")
}
roe=function(meta,group,label,prefix,title,sample_col="orig.ident"){

   d=data.frame(group=as.character(meta[[group]]),label=as.character(meta[[label]]),sample=as.character(meta[[sample_col]]))
  d=d[complete.cases(d),]
   tab=table(d$group,d$label)
  chi=suppressWarnings(chisq.test(tab))
  exp=chi$expected
  rr=tab/exp
  res=(tab-exp)/sqrt(exp)
   wr=function(x,suf){
    z=as.data.frame.matrix(x)
    z=cbind(group=rownames(z),z)
    write.csv(z,file.path(td,paste0(prefix,"_",suf,".csv")),row.names=FALSE)
  }
  wr(tab,"observed")
  wr(exp,"expected")
  wr(rr,"roe")
  wr(res,"pearson_residual")
   write.csv(data.frame(statistic=unname(chi$statistic),df=unname(chi$parameter),p_value=chi$p.value),file.path(td,paste0(prefix,"_chisq.csv")),row.names=FALSE)
   z=as.data.frame(as.table(rr))
  names(z)=c("group","cell_type","roe")
  z$residual=as.vector(res)
  z$label=sprintf("%.2f",z$roe)
   p=ggplot(z,aes(cell_type,group,fill=log2(roe)))+geom_tile(color="white",linewidth=.7)+geom_text(aes(label=label),size=4)+scale_fill_gradient2(low="#3ca0cf",mid="white",high="#df5734",midpoint=0)+labs(x=NULL,y=NULL,fill="log2(Ro/e)",title=title)+theme_large+theme(axis.text.x=element_text(angle=45,hjust=1),panel.grid=element_blank())
  savep(p,paste0(prefix,"_roe_heatmap"),max(11,.55*ncol(tab)+4),5.5)
   sm=as.data.frame(table(sample=d$sample,group=d$group,cell_type=d$label))
  sm=sm[sm$Freq>0,]
  sm$proportion=ave(sm$Freq,sm$sample,FUN=function(x)x/sum(x))
  write.csv(sm,file.path(td,paste0(prefix,"_sample_composition.csv")),row.names=FALSE)
   p=ggplot(sm,aes(cell_type,proportion,fill=group))+geom_boxplot(position=position_dodge(.75),outlier.shape=NA,width=.65)+geom_point(aes(color=group),position=position_jitterdodge(jitter.width=.12,dodge.width=.75),size=1.8,alpha=.8)+scale_fill_manual(values=c(Normoxia="#4b6aa8",Hyperoxia="#df5734"))+scale_color_manual(values=c(Normoxia="#4b6aa8",Hyperoxia="#df5734"))+scale_y_continuous(labels=percent)+labs(x=NULL,y="Sample cell proportion",fill=NULL,color=NULL,title=paste(title,"sample composition"))+theme_large+theme(axis.text.x=element_text(angle=45,hjust=1))
  savep(p,paste0(prefix,"_sample_composition"),max(12,.55*ncol(tab)+4),7)

}

spec=list(
 overall=list(file=file.path(root,"review_v1","scBPD_reviewed_v1.rds"),label="celltype_reviewed",status=NULL,out="scBPD_P14_only.rds"),
 epithelial=list(file=file.path(root,"review_v3_refined","BPD_EPI_refined_v3.rds"),label="epithelial_subtype_v3",status="annotation_status_v2",out="BPD_EPI_P14_only_refined_v3.rds"),
 fibroblast=list(file=file.path(root,"review_v2_collapsed","fibroblast_collapsed_v2.rds"),label="fibroblast_subtype_v2",status="annotation_status_v2",out="fibroblast_P14_only_v2.rds"),
 myeloid=list(file=file.path(root,"review_v2_collapsed","monocyte_macrophage_collapsed_v2.rds"),label="myeloid_subtype_v2",status="annotation_status_v2",out="myeloid_P14_only_v2.rds")
)
manifest=list()
for(n in names(spec)){
  s=spec[[n]]
  x=readRDS(s$file)
  before=ncol(x)
  keep=rownames(x[[]])[as.character(x$time)=="P14"]
  if(!is.null(s$status))keep=intersect(keep,rownames(x[[]])[as.character(x[[s$status]][,1])=="retain"])
  x=subset(x,cells=keep)
  x$analysis_age="P14"
  saveRDS(x,file.path(od,s$out),compress=FALSE)
  manifest[[n]]=data.frame(dataset="public",object=n,before=before,after=ncol(x),removed=before-ncol(x),filter="time == P14; retained annotations")
  roe(x[[]],"group",s$label,paste0("public_",n),paste("Public P14",n,"Ro/e"))
  rm(x)
  gc()
}

q=readRDS(file.path(root,"review_v3_refined","huaian_new_refined_v3.rds"))
manifest[["huaian_overall"]]=data.frame(dataset="huaian",object="overall",before=ncol(q),after=ncol(q),removed=0,filter="No P3/P7 cells present")
roe(q[[]],"group","broad_predicted","huaian_overall","Huaian overall Ro/e")
qspec=c(epithelial="epithelial_subtype_v3",fibroblast="fibroblast_subtype_v2",myeloid="myeloid_subtype_v2")
for(n in names(qspec)){
  lab=qspec[[n]]
  cells=colnames(q)[!is.na(q[[lab]][,1])]
  qq=subset(q,cells=cells)
  manifest[[paste0("huaian_",n)]]=data.frame(dataset="huaian",object=n,before=ncol(q),after=ncol(qq),removed=ncol(q)-ncol(qq),filter=paste("non-missing",lab))
  roe(qq[[]],"group",lab,paste0("huaian_",n),paste("Huaian",n,"Ro/e"))
  rm(qq)
  gc()
}
write.csv(do.call(rbind,manifest),file.path(out,"filter_manifest.csv"),row.names=FALSE)
writeLines(capture.output(sessionInfo()),file.path(out,"sessionInfo.txt"))
cat(format(Sys.time())," | FILTER_ROE_COMPLETE\n")

# Analysis: 04_trajectory_regulation
# Purpose: trajectory slingshot p14 huaian
# Status: retained. See docs/WORKFLOW.md before running.
# Execute from the repository root; data paths are documented in config/path_layout.json.

suppressPackageStartupMessages({
  library(Seurat)
  library(SingleCellExperiment)
  library(slingshot)
  library(ggplot2)
  library(Matrix)
})
set.seed(20261011)
root="data/server/BPD/reannotation_20261011"
base=file.path(root,"advanced_analysis_p14")
out=file.path(base,"trajectory")
td=file.path(out,"tables")
pd=file.path(out,"plots")
rd=file.path(out,"objects")
dir.create(td,recursive=TRUE,showWarnings=FALSE)
dir.create(pd,recursive=TRUE,showWarnings=FALSE)
dir.create(rd,recursive=TRUE,showWarnings=FALSE)
theme_large=theme_bw(base_size=14)+theme(plot.title=element_text(size=18,face="bold"),axis.title=element_text(size=15),axis.text=element_text(size=12),legend.title=element_text(size=13),legend.text=element_text(size=11),strip.text=element_text(size=14,face="bold"))
color.lib=c('#4b6aa8','#64a776','#de8b36','#b85292','#61bada','#6c408e','#df5734','#53738c','#d69971','#3674a2')
down=function(meta,label,maxn=1200){
  idx=unlist(lapply(split(seq_len(nrow(meta)),interaction(meta$group,meta[[label]],drop=TRUE)),function(i)sample(i,min(length(i),maxn))))
  sort(unique(idx))
}
curve_df=function(sce){
  cv=slingCurves(sce)
  do.call(rbind,lapply(seq_along(cv),function(i){
    z=cv[[i]]
    o=z$ord
    if(is.null(o))o=order(z$lambda)
    data.frame(lineage=rep(paste0("L",i),length(o)),x=z$s[o,1],y=z$s[o,2],weight=z$w[o])
  }))
}
one=function(x,label,start,prefix,title,sample_col="orig.ident"){

   m=x[[]]
  ok=!is.na(m[[label]])&!is.na(m$group)
  x=subset(x,cells=rownames(m)[ok])
  m=x[[]]
  ii=down(m,label)
  x=subset(x,cells=colnames(x)[ii])
  m=x[[]]
   emb=Embeddings(x,"umap")[,1:2,drop=FALSE]
  cl=factor(as.character(m[[label]]))
  sce=SingleCellExperiment(assays=list(logcounts=matrix(0,nrow=1,ncol=ncol(x),dimnames=list("dummy",colnames(x)))))
  reducedDims(sce)$UMAP=emb
  colData(sce)$cluster=cl
   sce=slingshot(sce,clusterLabels="cluster",reducedDim="UMAP",start.clus=start,shrink=TRUE,reweight=TRUE)
  pt=slingPseudotime(sce)
  ww=slingCurveWeights(sce)
  cur=curve_df(sce)
   cell=data.frame(cell=colnames(x),dataset=prefix,sample=as.character(m[[sample_col]]),group=as.character(m$group),subtype=as.character(m[[label]]),emb)
  for(i in seq_len(ncol(pt))){
    cell[[paste0("pseudotime_L",i)]]=pt[,i]
    cell[[paste0("weight_L",i)]]=ww[,i]
  }
  write.csv(cell,file.path(td,paste0(prefix,"_cell_pseudotime.csv")),row.names=FALSE)
  write.csv(cur,file.path(td,paste0(prefix,"_curve_coordinates.csv")),row.names=FALSE)
   lin=slingLineages(sce)
  write.csv(do.call(rbind,lapply(seq_along(lin),function(i)data.frame(lineage=paste0("L",i),order=seq_along(lin[[i]]),cluster=lin[[i]]))),file.path(td,paste0(prefix,"_lineage_topology.csv")),row.names=FALSE)
   lev=sort(unique(cell$subtype))
  pal=setNames(color.lib[seq_along(lev)],lev)
  p=ggplot(cell,aes(UMAP_1,UMAP_2,color=subtype))+geom_point(size=.35,alpha=.65)+geom_path(data=cur[cur$weight>.2,],aes(x=x,y=y,group=lineage),inherit.aes=FALSE,color="black",linewidth=1.4)+scale_color_manual(values=pal)+labs(color=NULL,title=title)+theme_large
  ggsave(file.path(pd,paste0(prefix,"_shared_trajectory.png")),p,width=13,height=8,dpi=300,bg="white")
  ggsave(file.path(pd,paste0(prefix,"_shared_trajectory.pdf")),p,width=13,height=8,bg="white")
   # Group-specific topology and curves on the same embedding.
 gcur=list()
  gtop=list()
  for(g in sort(unique(cell$group))){
    ix=which(cell$group==g)
    cg=droplevels(factor(cell$subtype[ix]))
    if(!start%in%levels(cg))next
    sg=SingleCellExperiment(assays=list(logcounts=matrix(0,nrow=1,ncol=length(ix),dimnames=list("dummy",cell$cell[ix]))))
    reducedDims(sg)$UMAP=as.matrix(cell[ix,c("UMAP_1","UMAP_2")])
    colData(sg)$cluster=cg
    sg=tryCatch(slingshot(sg,clusterLabels="cluster",reducedDim="UMAP",start.clus=start,shrink=TRUE,reweight=TRUE),error=function(e)NULL)
    if(is.null(sg))next
    cc=curve_df(sg)
    cc$group=g
    gcur[[g]]=cc
    ll=slingLineages(sg)
    gtop[[g]]=do.call(rbind,lapply(seq_along(ll),function(i)data.frame(group=g,lineage=paste0("L",i),order=seq_along(ll[[i]]),cluster=ll[[i]])))
  }
   if(length(gcur)){
    gc=do.call(rbind,gcur)
    write.csv(gc,file.path(td,paste0(prefix,"_group_specific_curves.csv")),row.names=FALSE)
    write.csv(do.call(rbind,gtop),file.path(td,paste0(prefix,"_group_specific_topology.csv")),row.names=FALSE)
    p=ggplot(cell,aes(UMAP_1,UMAP_2,color=subtype))+geom_point(size=.25,alpha=.45)+geom_path(data=gc[gc$weight>.2,],aes(x=x,y=y,group=interaction(group,lineage)),inherit.aes=FALSE,color="black",linewidth=1.2)+facet_wrap(~group)+scale_color_manual(values=pal)+labs(color=NULL,title=paste(title,"group-specific routes"))+theme_large
    ggsave(file.path(pd,paste0(prefix,"_group_specific_trajectory.png")),p,width=15,height=7,dpi=300,bg="white")
    ggsave(file.path(pd,paste0(prefix,"_group_specific_trajectory.pdf")),p,width=15,height=7,bg="white")
  }
   # Compare sample-level median pseudotime and lineage usage.
 sm=list()
  tests=list()
  for(i in seq_len(ncol(pt))){
    v=cell[[paste0("pseudotime_L",i)]]
    w=cell[[paste0("weight_L",i)]]
    dd=cell[is.finite(v)&w>.2,c("sample","group","subtype")]
    dd$value=v[is.finite(v)&w>.2]
    a=aggregate(value~sample+group+subtype,dd,median)
    a$lineage=paste0("L",i)
    sm[[i]]=a
    for(st in unique(a$subtype)){
      aa=a[a$subtype==st,]
      if(length(unique(aa$group))==2&&all(table(aa$group)>=2)){
        tt=wilcox.test(value~group,aa,exact=FALSE)
        tests[[paste(i,st)]]=data.frame(lineage=paste0("L",i),subtype=st,n_normoxia=sum(aa$group=="Normoxia"),n_hyperoxia=sum(aa$group=="Hyperoxia"),median_normoxia=median(aa$value[aa$group=="Normoxia"]),median_hyperoxia=median(aa$value[aa$group=="Hyperoxia"]),delta=median(aa$value[aa$group=="Hyperoxia"])-median(aa$value[aa$group=="Normoxia"]),p_value=tt$p.value)
      }
    }
  }
  sm=do.call(rbind,sm)
  write.csv(sm,file.path(td,paste0(prefix,"_sample_median_pseudotime.csv")),row.names=FALSE)
  if(length(tests)){
    te=do.call(rbind,tests)
    te$FDR=p.adjust(te$p_value,"BH")
    write.csv(te,file.path(td,paste0(prefix,"_pseudotime_group_tests.csv")),row.names=FALSE)
  }
   saveRDS(list(slingshot=SlingshotDataSet(sce),cells=cell),file.path(rd,paste0(prefix,"_slingshot.rds")),compress=TRUE)
  rm(sce,x)
  gc()

}

pub=list(epithelial=list(file=file.path(base,"objects","BPD_EPI_P14_only_refined_v3.rds"),label="epithelial_subtype_v3",start="Homeostatic/mature AT2"),fibroblast=list(file=file.path(base,"objects","fibroblast_P14_only_v2.rds"),label="fibroblast_subtype_v2",start="Alveolar fibroblast"),myeloid=list(file=file.path(base,"objects","myeloid_P14_only_v2.rds"),label="myeloid_subtype_v2",start="Classical monocyte"))
for(n in names(pub)){
  s=pub[[n]]
  x=readRDS(s$file)
  one(x,s$label,s$start,paste0("public_",n),paste("Public P14",n))
  rm(x)
  gc()
}
q=readRDS(file.path(root,"review_v3_refined","huaian_new_refined_v3.rds"))
qs=c(epithelial="epithelial_subtype_v3",fibroblast="fibroblast_subtype_v2",myeloid="myeloid_subtype_v2")
starts=c(epithelial="Homeostatic/mature AT2",fibroblast="Alveolar fibroblast",myeloid="Classical monocyte")
for(n in names(qs)){
  cells=colnames(q)[!is.na(q[[qs[n]]][,1])]
  one(subset(q,cells=cells),qs[n],starts[n],paste0("huaian_",n),paste("Huaian",n))
  gc()
}
writeLines(c("Slingshot used the existing UMAP and curated subtype labels.","Public objects were restricted to P14 and retained annotations.","Cells were balanced to at most 1200 per group-subtype for topology stability and tractability.","Huaian group comparisons are descriptive because there is one sample per condition.","Myeloid trajectories use Classical monocyte as the root; alveolar macrophage ontogeny is biologically distinct, so AM branches are interpreted as transcriptional-state paths rather than proven lineage conversion."),file.path(out,"METHOD_NOTES.txt"))
writeLines(capture.output(sessionInfo()),file.path(out,"sessionInfo.txt"))
cat(format(Sys.time())," | TRAJECTORY_COMPLETE\n")

# Analysis: 05_communication
# Purpose: cellchat single spec
# Status: retained. See docs/WORKFLOW.md before running.
# Execute from the repository root; data paths are documented in config/path_layout.json.

suppressPackageStartupMessages({
  library(Seurat)
  library(CellChat)
  library(future)
  library(ggplot2)
  library(patchwork)
})
set.seed(20261011)
options(future.globals.maxSize=30*1024^3)
plan(multicore,workers=2)
args=commandArgs(trailingOnly=TRUE)
dataset=if(length(args))args[1] else "public"
only=if(length(args)>=2)args[2] else NA_character_
root="data/server/BPD/reannotation_20261011"
base=file.path(root,"advanced_analysis_p14")
out=file.path(base,"cellchat",dataset)
td=file.path(out,"tables")
pd=file.path(out,"plots")
rd=file.path(out,"objects")
dir.create(td,recursive=TRUE,showWarnings=FALSE)
dir.create(pd,recursive=TRUE,showWarnings=FALSE)
dir.create(rd,recursive=TRUE,showWarnings=FALSE)
theme_set(theme_bw(base_size=14)+theme(plot.title=element_text(size=17,face="bold"),axis.text=element_text(size=11),legend.text=element_text(size=10)))
get_data=function(x){
  DefaultAssay(x)="RNA"
  GetAssayData(x,assay="RNA",slot="data")
}
downsample_obj=function(x,label,maxn){
  m=x[[]]
  idx=unlist(lapply(split(seq_len(nrow(m)),interaction(m$group,m[[label]],drop=TRUE)),function(i)sample(i,min(length(i),maxn))))
  subset(x,cells=rownames(m)[sort(unique(idx))])
}
save_plot=function(expr,name,w=12,h=8){
  png(file.path(pd,paste0(name,".png")),width=w,height=h,units="in",res=300,bg="white")
  try(expr,silent=TRUE)
  dev.off()
  pdf(file.path(pd,paste0(name,".pdf")),width=w,height=h)
  try(expr,silent=TRUE)
  dev.off()
}
run_group=function(x,label,g,prefix){
  cells=rownames(x[[]])[as.character(x$group)==g&!is.na(x[[label]][,1])]
  z=subset(x,cells=cells)
  labs=as.character(z[[label]][,1])
  keep=!grepl("unknown|contaminant",labs,ignore.case=TRUE)
  z=subset(z,cells=colnames(z)[keep])
  labs=as.character(z[[label]][,1])
  meta=data.frame(labels=labs,samples=rep(g,ncol(z)),row.names=colnames(z))
  cc=createCellChat(object=get_data(z),meta=meta,group.by="labels")
  cc@DB=CellChatDB.mouse
  cc=subsetData(cc)
  cc=identifyOverExpressedGenes(cc,thresh.pc=.05,thresh.fc=.05,thresh.p=.05)
  cc=identifyOverExpressedInteractions(cc)
  cc=computeCommunProb(cc,type="truncatedMean",trim=.1,raw.use=TRUE,population.size=FALSE,distance.use=FALSE,nboot=5)
  cc=filterCommunication(cc,min.cells=15)
  cc=computeCommunProbPathway(cc)
  cc=aggregateNet(cc)
  net=subsetCommunication(cc)
  net$condition=g
  write.csv(net,file.path(td,paste0(prefix,"_",g,"_interactions.csv")),row.names=FALSE)
  if(nrow(net)){
    ag=aggregate(prob~pathway_name+condition,net,sum)
    write.csv(ag,file.path(td,paste0(prefix,"_",g,"_pathway_strength.csv")),row.names=FALSE)
  }
  saveRDS(cc,file.path(rd,paste0(prefix,"_",g,"_cellchat.rds")),compress=TRUE)
  rm(z)
  gc()
  cc
}
run_spec=function(x,label,prefix,title,maxn){
  x=downsample_obj(x,label,maxn)
  groups=c("Normoxia","Hyperoxia")
  groups=groups[groups%in%unique(as.character(x$group))]
  objs=list()
  for(g in groups){
    cat(prefix,g,"\n")
    objs[[g]]=run_group(x,label,g,prefix)
  }
  if(length(objs)!=2)return(NULL)
  merged=mergeCellChat(objs,add.names=names(objs),cell.prefix=TRUE)
  saveRDS(merged,file.path(rd,paste0(prefix,"_merged_cellchat.rds")),compress=TRUE)
   tabs=lapply(groups,function(g)read.csv(file.path(td,paste0(prefix,"_",g,"_interactions.csv")),check.names=FALSE))
  key=c("source","target","ligand","receptor","interaction_name","pathway_name")
  a=merge(tabs[[1]][,c(key,"prob","pval")],tabs[[2]][,c(key,"prob","pval")],by=key,all=TRUE,suffixes=c("_Normoxia","_Hyperoxia"))
  for(v in c("prob_Normoxia","prob_Hyperoxia"))a[[v]][is.na(a[[v]])]=0
  a$delta_prob=a$prob_Hyperoxia-a$prob_Normoxia
  write.csv(a,file.path(td,paste0(prefix,"_differential_interactions.csv")),row.names=FALSE)
   p=tryCatch(compareInteractions(merged,show.legend=FALSE,group=c(1,2))+ggtitle(paste(title,"interaction counts")),error=function(e)NULL)
  if(!is.null(p)){
    ggsave(file.path(pd,paste0(prefix,"_interaction_counts.png")),p,width=8,height=6,dpi=300,bg="white")
    ggsave(file.path(pd,paste0(prefix,"_interaction_counts.pdf")),p,width=8,height=6)
  }
   save_plot(netVisual_diffInteraction(merged,weight.scale=TRUE,measure="count",title.name=paste(title,"differential interaction number")),paste0(prefix,"_difference_circle_count"),12,10)
   save_plot(netVisual_diffInteraction(merged,weight.scale=TRUE,measure="weight",title.name=paste(title,"differential interaction strength")),paste0(prefix,"_difference_circle_weight"),12,10)
   p=tryCatch(rankNet(merged,mode="comparison",stacked=TRUE,do.stat=TRUE)+ggtitle(paste(title,"pathway comparison")),error=function(e)NULL)
  if(!is.null(p)){
    ggsave(file.path(pd,paste0(prefix,"_pathway_rank.png")),p,width=13,height=9,dpi=300,bg="white")
    ggsave(file.path(pd,paste0(prefix,"_pathway_rank.pdf")),p,width=13,height=9)
  }
   p=tryCatch(netVisual_bubble(merged,comparison=c(1,2),angle.x=45,remove.isolate=TRUE)+ggtitle(paste(title,"ligand-receptor comparison")),error=function(e)NULL)
  if(!is.null(p)){
    ggsave(file.path(pd,paste0(prefix,"_lr_bubble.png")),p,width=18,height=11,dpi=300,limitsize=FALSE,bg="white")
    ggsave(file.path(pd,paste0(prefix,"_lr_bubble.pdf")),p,width=18,height=11,limitsize=FALSE)
  }
   rm(merged,objs,x)
  gc()

}

if(dataset=="public"){

   specs=list(overall=list(file=file.path(base,"objects","scBPD_P14_only.rds"),label="celltype_reviewed",maxn=100),epithelial=list(file=file.path(base,"objects","BPD_EPI_P14_only_refined_v3.rds"),label="epithelial_subtype_v3",maxn=300),fibroblast=list(file=file.path(base,"objects","fibroblast_P14_only_v2.rds"),label="fibroblast_subtype_v2",maxn=300),myeloid=list(file=file.path(base,"objects","myeloid_P14_only_v2.rds"),label="myeloid_subtype_v2",maxn=300))
  if(!is.na(only))specs=specs[only]
  for(n in names(specs)){
    s=specs[[n]]
    x=readRDS(s$file)
    run_spec(x,s$label,paste0("public_",n),paste("Public P14",n),s$maxn)
    rm(x)
    gc()
  }

}else{

   q=readRDS(file.path(root,"review_v3_refined","huaian_new_refined_v3.rds"))
  specs=list(overall=list(label="broad_predicted",maxn=100),epithelial=list(label="epithelial_subtype_v3",maxn=300),fibroblast=list(label="fibroblast_subtype_v2",maxn=300),myeloid=list(label="myeloid_subtype_v2",maxn=300))
  if(!is.na(only))specs=specs[only]
  for(n in names(specs)){
    s=specs[[n]]
    cells=colnames(q)[!is.na(q[[s$label]][,1])]
    run_spec(subset(q,cells=cells),s$label,paste0("huaian_",n),paste("Huaian",n),s$maxn)
    gc()
  }

}
plan(sequential)
writeLines(c("CellChat v2 mouse database; all signaling categories retained.","Public data were restricted to P14; Huaian used all cells.","For tractability, cells were balanced within condition and cell type (max 100 for overall, 300 for lineage subtypes).","Five CellChat bootstrap permutations were used for each condition; inference is exploratory and emphasizes interaction strength and pathway ranking rather than permutation P values.","Positive differential edges indicate stronger Hyperoxia communication than Normoxia.","Huaian comparisons are descriptive because each condition contains one sample."),file.path(out,"METHOD_NOTES.txt"))
writeLines(capture.output(sessionInfo()),file.path(out,"sessionInfo.txt"))
cat(format(Sys.time())," | CELLCHAT_COMPLETE ",dataset," ",only,"\n")

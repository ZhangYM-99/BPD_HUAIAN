# Analysis: 04_trajectory_regulation
# Purpose: tf activity enrichment p14 huaian
# Status: retained. See docs/WORKFLOW.md before running.
# Execute from the repository root; data paths are documented in config/path_layout.json.

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(decoupleR)
  library(dorothea)
  library(limma)
  library(ggplot2)
  library(clusterProfiler)
  library(org.Mm.eg.db)
  library(msigdbr)
})
set.seed(20261011)
root="data/server/BPD/reannotation_20261011"
base=file.path(root,"advanced_analysis_p14")
out=file.path(base,"tf_activity")
td=file.path(out,"tables")
pd=file.path(out,"plots")
rd=file.path(out,"objects")
dir.create(td,recursive=TRUE,showWarnings=FALSE)
dir.create(pd,recursive=TRUE,showWarnings=FALSE)
dir.create(rd,recursive=TRUE,showWarnings=FALSE)
theme_large=theme_bw(base_size=14)+theme(plot.title=element_text(size=18,face="bold"),axis.title=element_text(size=15),axis.text=element_text(size=11),legend.title=element_text(size=13),legend.text=element_text(size=11),strip.text=element_text(size=13,face="bold"))
data(dorothea_mm,package="dorothea")
reg=dorothea_mm[dorothea_mm$confidence%in%c("A","B","C"),c("tf","target","mor","confidence")]
reg=unique(reg)
hall=msigdbr(species="Mus musculus",category="H")[,c("gs_name","gene_symbol")]
colnames(hall)=c("term","gene")
get_data=function(x){
  DefaultAssay(x)="RNA"
  tryCatch(GetAssayData(x,assay="RNA",layer="data"),error=function(e)GetAssayData(x,assay="RNA",slot="data"))
}
avg_by=function(mat,key){
  lev=unique(key)
  z=sapply(lev,function(k)Matrix::rowMeans(mat[,key==k,drop=FALSE]))
  if(is.null(dim(z)))z=matrix(z,ncol=1)
  rownames(z)=rownames(mat)
  colnames(z)=lev
  z
}
enrich_targets=function(cmp,prefix){
  ansH=list()
  ansG=list()
  for(st in unique(cmp$subtype)){
    z=cmp[cmp$subtype==st&is.finite(cmp$delta),]
    for(di in c("up","down")){
      zz=if(di=="up")z[z$delta>0,]else z[z$delta<0,]
      zz=zz[order(zz$FDR,-abs(zz$t)),]
      if(!any(zz$FDR<.1))zz=zz[order(-abs(zz$t)),]
      tfs=head(zz$tf,5)
      genes=unique(reg$target[reg$tf%in%tfs])
      if(length(genes)<10)next
      eh=tryCatch(enricher(genes,TERM2GENE=hall,pAdjustMethod="BH",minGSSize=5,maxGSSize=500),error=function(e)NULL)
      if(!is.null(eh)&&nrow(as.data.frame(eh))){
        d=as.data.frame(eh)
        d$subtype=st
        d$direction=di
        d$top_tfs=paste(tfs,collapse=";")
        ansH[[paste(st,di)]]=d
      }
      eg=tryCatch(enrichGO(gene=genes,OrgDb=org.Mm.eg.db,keyType="SYMBOL",ont="BP",pAdjustMethod="BH",readable=TRUE,minGSSize=5,maxGSSize=500),error=function(e)NULL)
      if(!is.null(eg)&&nrow(as.data.frame(eg))){
        d=as.data.frame(eg)
        d$subtype=st
        d$direction=di
        d$top_tfs=paste(tfs,collapse=";")
        ansG[[paste(st,di)]]=d
      }
    }
  }
  if(length(ansH))write.csv(do.call(rbind,ansH),file.path(td,paste0(prefix,"_tf_target_hallmark_enrichment.csv")),row.names=FALSE)
  if(length(ansG))write.csv(do.call(rbind,ansG),file.path(td,paste0(prefix,"_tf_target_go_bp_enrichment.csv")),row.names=FALSE)
}
one=function(x,label,prefix,title,sample_col="orig.ident",inferential=TRUE){
  m=x[[]]
  ok=!is.na(m[[label]])&!is.na(m$group)
  x=subset(x,cells=rownames(m)[ok])
  m=x[[]]
  mat=get_data(x)
  genes=intersect(rownames(mat),unique(reg$target))
  mat=mat[genes,,drop=FALSE]
  key=paste(as.character(m[[sample_col]]),as.character(m[[label]]),sep="|||TF|||")
  avg=avg_by(mat,key)
  meta=do.call(rbind,strsplit(colnames(avg),"\\|\\|\\|TF\\|\\|\\|"))
  am=data.frame(condition=colnames(avg),sample=meta[,1],subtype=meta[,2],stringsAsFactors=FALSE)
  sg=unique(data.frame(sample=as.character(m[[sample_col]]),group=as.character(m$group)))
  am$group=sg$group[match(am$sample,sg$sample)]
   act=run_ulm(mat=avg,network=reg,.source="tf",.target="target",.mor="mor",minsize=5)
  write.csv(act,file.path(td,paste0(prefix,"_tf_activity_long.csv")),row.names=FALSE)
  saveRDS(list(activity=act,sample_meta=am,regulon=reg),file.path(rd,paste0(prefix,"_tf_activity.rds")),compress=TRUE)
   names(act)[names(act)=="source"]="tf"
  names(act)[names(act)=="condition"]="condition"
  act$sample=am$sample[match(act$condition,am$condition)]
  act$subtype=am$subtype[match(act$condition,am$condition)]
  act$group=am$group[match(act$condition,am$condition)]
   cmp=list()
  for(st in unique(act$subtype)){
    aa=act[act$subtype==st,]
    for(tf in unique(aa$tf)){
      z=aa[aa$tf==tf,]
      n1=sum(z$group=="Normoxia")
      n2=sum(z$group=="Hyperoxia")
      d=mean(z$score[z$group=="Hyperoxia"])-mean(z$score[z$group=="Normoxia"])
      if(inferential&&n1>=2&&n2>=2){
        fit=lm(score~relevel(factor(group),ref="Normoxia"),z)
        co=summary(fit)$coefficients
        cmp[[paste(st,tf)]]=data.frame(subtype=st,tf=tf,n_normoxia=n1,n_hyperoxia=n2,mean_normoxia=mean(z$score[z$group=="Normoxia"]),mean_hyperoxia=mean(z$score[z$group=="Hyperoxia"]),delta=d,t=co[2,"t value"],p_value=co[2,"Pr(>|t|)"])
      }else cmp[[paste(st,tf)]]=data.frame(subtype=st,tf=tf,n_normoxia=n1,n_hyperoxia=n2,mean_normoxia=mean(z$score[z$group=="Normoxia"]),mean_hyperoxia=mean(z$score[z$group=="Hyperoxia"]),delta=d,t=NA_real_,p_value=NA_real_)
    }
  }
   cmp=do.call(rbind,cmp)
  cmp$FDR=ave(cmp$p_value,cmp$subtype,FUN=function(z)p.adjust(z,"BH"))
  write.csv(cmp,file.path(td,paste0(prefix,"_tf_group_comparison.csv")),row.names=FALSE)
   score=if(inferential)abs(cmp$t)else abs(cmp$delta)
  tops=names(sort(tapply(score,cmp$tf,max,na.rm=TRUE),decreasing=TRUE))[1:min(30,length(unique(cmp$tf)))]
  z=cmp[cmp$tf%in%tops,]
  z$star=ifelse(is.finite(z$FDR)&z$FDR<.05,"*","")
  p=ggplot(z,aes(subtype,tf,fill=delta))+geom_tile(color="white",linewidth=.25)+geom_text(aes(label=star),size=4)+scale_fill_gradient2(low="#3ca0cf",mid="white",high="#df5734",midpoint=0)+labs(x=NULL,y=NULL,fill="Hyperoxia - Normoxia",title=paste(title,"differential TF activity"))+theme_large+theme(axis.text.x=element_text(angle=45,hjust=1),panel.grid=element_blank())
  ggsave(file.path(pd,paste0(prefix,"_tf_activity_heatmap.png")),p,width=max(11,.65*length(unique(z$subtype))+5),height=11,dpi=300,bg="white")
  ggsave(file.path(pd,paste0(prefix,"_tf_activity_heatmap.pdf")),p,width=max(11,.65*length(unique(z$subtype))+5),height=11,bg="white")
   if(inferential)enrich_targets(cmp,prefix)
  rm(x,mat,avg)
  gc()

}

pub=list(epithelial=list(file=file.path(base,"objects","BPD_EPI_P14_only_refined_v3.rds"),label="epithelial_subtype_v3"),fibroblast=list(file=file.path(base,"objects","fibroblast_P14_only_v2.rds"),label="fibroblast_subtype_v2"),myeloid=list(file=file.path(base,"objects","myeloid_P14_only_v2.rds"),label="myeloid_subtype_v2"))
for(n in names(pub)){
  s=pub[[n]]
  x=readRDS(s$file)
  one(x,s$label,paste0("public_",n),paste("Public P14",n),inferential=TRUE)
  rm(x)
  gc()
}
q=readRDS(file.path(root,"review_v3_refined","huaian_new_refined_v3.rds"))
qs=c(epithelial="epithelial_subtype_v3",fibroblast="fibroblast_subtype_v2",myeloid="myeloid_subtype_v2")
for(n in names(qs)){
  cells=colnames(q)[!is.na(q[[qs[n]]][,1])]
  one(subset(q,cells=cells),qs[n],paste0("huaian_",n),paste("Huaian",n),inferential=FALSE)
  gc()
}
writeLines(c("TF activity inferred with decoupleR ULM and mouse DoRothEA A/B/C regulons on sample-by-subtype average expression.","Public P14 comparisons use sample-level TF activities; FDR is adjusted within subtype.","Functional interpretation uses targets of the top differential TFs for Hallmark and GO Biological Process enrichment.","Huaian has one sample per condition, so only descriptive activity differences are reported without P values."),file.path(out,"METHOD_NOTES.txt"))
writeLines(capture.output(sessionInfo()),file.path(out,"sessionInfo.txt"))
cat(format(Sys.time())," | TF_ACTIVITY_COMPLETE\n")

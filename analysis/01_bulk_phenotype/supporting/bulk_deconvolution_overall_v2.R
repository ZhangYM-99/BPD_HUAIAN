# Analysis: 01_bulk_phenotype/supporting
# Purpose: bulk deconvolution overall v2
# Status: retained. See docs/WORKFLOW.md before running.
# Execute from the repository root; data paths are documented in config/path_layout.json.

suppressPackageStartupMessages({
  library(limma)
  library(nnls)
  library(openxlsx)
  library(ggplot2)
  library(scales)
})
set.seed(20261011)
root <- "/home/bioinformation/BPD/analysis_bulk"
proc <- file.path(root,"processed_cohorts")
 out <- file.path(root,"deconvolution_overall_v2")
td <- file.path(out,"tables")
pd <- file.path(out,"plots")
dir.create(td,recursive=TRUE,showWarnings=FALSE)
dir.create(pd,recursive=TRUE,showWarnings=FALSE)
color.lib <- c('#4b6aa8','#3ca0cf','#c376a7','#ad98c3','#cea5c7','#53738c','#a5a9b0','#a78982','#696a6c','#92699e','#d69971','#df5734','#6c408e','#ac6894','#d4c2db','#537eb7','#83ab8e','#ece399','#405993','#cc7f73','#b95055','#d5bb72','#bc9a7f','#e0cfda','#d8a0c0','#e6b884','#b05545','#d69a55','#64a776','#cbdaa9','#efd2c9','#da6f6d','#ebb1a4','#a44e89','#a9c2cb','#b85292','#6d6fa0','#8d689d','#c8c7e1','#d25774','#c49abc','#927c9a','#3674a2','#9f8d89','#72567a','#63a3b8','#c4daec','#61bada','#b7deea','#e29eaf','#4490c4','#e6e2a3','#de8b36','#c4612f','#9a70a8','#76a2be','#408444','#c6adb0','#9d3b62','#2d3462')
theme_large <- theme_bw(base_size=14)+theme(plot.title=element_text(size=18,face="bold"),axis.title=element_text(size=15),axis.text=element_text(size=12),legend.title=element_text(size=13),legend.text=element_text(size=12),strip.text=element_text(size=13,face="bold"))
sigobj <- readRDS(file.path(root,"sc_signatures","mouse_whole_lung_broad_signature_v2.rds"))

deconv <- function(obj,markers_per_type=80){

   sig=sigobj$signature
  mk=sigobj$markers
  ml=split(mk,mk$cell_type)
  genes=unique(unlist(lapply(ml,function(d)head(d$gene[order(d$marker_score,decreasing=TRUE)],markers_per_type))))
  genes=intersect(genes,intersect(rownames(sig),rownames(obj$norm)))
  if(length(genes)<100)stop("Too few genes: ",length(genes))
  S=sig[genes,,drop=FALSE]/log(2)
  B=obj$norm[genes,,drop=FALSE]
  both=normalizeQuantiles(cbind(S,B))
  both=both-min(both,na.rm=TRUE)+1e-4
  Sq=both[,seq_len(ncol(S)),drop=FALSE]
  Bq=both[,ncol(S)+seq_len(ncol(B)),drop=FALSE]
  colnames(Sq)=colnames(S)
  colnames(Bq)=colnames(B)
  P=sapply(seq_len(ncol(Bq)),function(j){
    z=coef(nnls(Sq,Bq[,j]))
    if(sum(z)<=0)z[]=1
    z/sum(z)
  })
  rownames(P)=colnames(Sq)
  colnames(P)=colnames(Bq)
  fit=vapply(seq_len(ncol(Bq)),function(j)cor(Bq[,j],as.numeric(Sq%*%P[,j]),method="spearman"),numeric(1))
  names(fit)=colnames(Bq)
  list(P=P,genes=genes,fit=fit)

}
test_one <- function(P,meta,id){

   group=factor(meta$group,levels=c("Control","Case"))
  design=model.matrix(~group)
  y=asin(sqrt(pmin(pmax(P,0),1)))
  fit=eBayes(lmFit(y,design))
  tt=topTable(fit,coef="groupCase",number=Inf,sort.by="none")
  tt$cell_type=rownames(tt)
  tt$mean_case=rowMeans(P[,group=="Case",drop=FALSE])
  tt$mean_control=rowMeans(P[,group=="Control",drop=FALSE])
  tt$delta_proportion=tt$mean_case-tt$mean_control
  tt$cohort=id
  tt[,c("cohort","cell_type","mean_case","mean_control","delta_proportion","logFC","t","P.Value","adj.P.Val")]

}
files=list.files(proc,pattern="\\.rds$",full.names=TRUE)
rr=list()
pp=list()
ff=list()
included=list()

for(f in files){
  x=readRDS(f)
  if(x$species!="mouse"||!isTRUE(x$deconv))next
  id=x$id
  ans=tryCatch(deconv(x),error=function(e)e)
  if(inherits(ans,"error")){
    included[[id]]=data.frame(cohort=id,status="failed",reason=conditionMessage(ans))
    next
  }
  tt=test_one(ans$P,x$meta,id)
  rr[[id]]=tt
  write.csv(tt,file.path(td,paste0(id,"_overall_celltype_difference.csv")),row.names=FALSE)
  d=as.data.frame(as.table(ans$P))
  names(d)=c("cell_type","sample","proportion")
  d$group=x$meta$group[match(d$sample,rownames(x$meta))]
  d$cohort=id
  pp[[id]]=d
  ff[[id]]=data.frame(cohort=id,sample=names(ans$fit),group=x$meta$group[match(names(ans$fit),rownames(x$meta))],spearman_fit=ans$fit,markers_used=length(ans$genes))
  included[[id]]=data.frame(cohort=id,status="included",reason="mouse whole-lung cohort; overall scBPD reference")
}
res=do.call(rbind,rr)
prop=do.call(rbind,pp)
fits=do.call(rbind,ff)
inc=do.call(rbind,included)
rownames(res)=rownames(prop)=rownames(fits)=NULL
write.csv(res,file.path(td,"overall_celltype_differences_all_cohorts.csv"),row.names=FALSE)
write.csv(prop,file.path(td,"overall_deconvolution_proportions_all_samples.csv"),row.names=FALSE)
write.csv(fits,file.path(td,"overall_deconvolution_fit_metrics.csv"),row.names=FALSE)
write.csv(inc,file.path(td,"cohort_inclusion.csv"),row.names=FALSE)
meta=do.call(rbind,lapply(split(res,res$cell_type),function(d){
  ok=is.finite(d$t)&is.finite(d$P.Value)&d$P.Value>0
  z=sign(d$delta_proportion[ok])*qnorm(pmax(d$P.Value[ok],1e-300)/2,lower.tail=FALSE)
  data.frame(cell_type=d$cell_type[1],n_cohorts=sum(ok),n_increased=sum(d$delta_proportion[ok]>0),n_decreased=sum(d$delta_proportion[ok]<0),direction_consistency=max(sum(d$delta_proportion[ok]>0),sum(d$delta_proportion[ok]<0))/sum(ok),mean_delta=mean(d$delta_proportion[ok]),median_delta=median(d$delta_proportion[ok]),meta_z=sum(z)/sqrt(length(z)),meta_p=2*pnorm(-abs(sum(z)/sqrt(length(z)))))
}))
meta$meta_FDR=p.adjust(meta$meta_p,"BH")
meta=meta[order(meta$meta_FDR,-abs(meta$mean_delta)),]
write.csv(meta,file.path(td,"overall_cross_cohort_meta_analysis.csv"),row.names=FALSE)

# Large, figure-ready visualizations.
res$label=ifelse(res$adj.P.Val<0.05,sprintf("%.3f*",res$delta_proportion),sprintf("%.3f",res$delta_proportion))
p=ggplot(res,aes(cohort,cell_type,fill=delta_proportion))+geom_tile(color="white",linewidth=.4)+geom_text(aes(label=label),size=3.4)+scale_fill_gradient2(low="#4b6aa8",mid="white",high="#df5734",midpoint=0)+labs(x=NULL,y=NULL,fill="Case-Control",title="Whole-lung scRNA deconvolution across mouse BPD cohorts")+theme_large+theme(axis.text.x=element_text(angle=55,hjust=1),panel.grid=element_blank())
ggsave(file.path(pd,"overall_celltype_difference_heatmap.png"),p,width=19,height=12,dpi=300,bg="white")
ggsave(file.path(pd,"overall_celltype_difference_heatmap.pdf"),p,width=19,height=12,bg="white")
meta$significance=ifelse(meta$meta_FDR<0.05,"FDR < 0.05","FDR >= 0.05")
p=ggplot(meta,aes(mean_delta,reorder(cell_type,mean_delta),size=n_cohorts,color=significance))+geom_vline(xintercept=0,lty=2,color="grey55")+geom_point(alpha=.9)+scale_color_manual(values=c("FDR < 0.05"="#df5734","FDR >= 0.05"="#4b6aa8"))+labs(x="Mean case-control proportion difference",y=NULL,size="Cohorts",color=NULL,title="Cross-cohort consistency of whole-lung cell-type changes")+theme_large
ggsave(file.path(pd,"overall_celltype_meta_dotplot.png"),p,width=11,height=9,dpi=300,bg="white")
ggsave(file.path(pd,"overall_celltype_meta_dotplot.pdf"),p,width=11,height=9,bg="white")
p=ggplot(fits,aes(reorder(cohort,spearman_fit,median),spearman_fit,fill=cohort))+geom_boxplot(outlier.shape=NA,show.legend=FALSE)+geom_jitter(width=.18,size=2,alpha=.75)+scale_fill_manual(values=rep(color.lib,length.out=length(unique(fits$cohort))))+coord_flip()+labs(x=NULL,y="Spearman correlation: observed vs fitted",title="Deconvolution fit by cohort")+theme_large
ggsave(file.path(pd,"overall_deconvolution_fit.png"),p,width=11,height=9,dpi=300,bg="white")
ggsave(file.path(pd,"overall_deconvolution_fit.pdf"),p,width=11,height=9,bg="white")

wb=createWorkbook()
for(nm in c("Meta-analysis","Cohort differences","Sample proportions","Fit metrics","Cohort inclusion","Reference markers","Reference counts"))addWorksheet(wb,nm)
writeData(wb,"Meta-analysis",meta)
writeData(wb,"Cohort differences",res)
writeData(wb,"Sample proportions",prop)
writeData(wb,"Fit metrics",fits)
writeData(wb,"Cohort inclusion",inc)
writeData(wb,"Reference markers",sigobj$markers)
writeData(wb,"Reference counts",read.csv(file.path(root,"sc_signatures","mouse_whole_lung_broad_signature_counts.csv")))
saveWorkbook(wb,file.path(out,"BPD_bulk_overall_scRNA_deconvolution_v2.xlsx"),overwrite=TRUE)
writeLines(c("Only the public whole-lung scBPD broad annotation was used.","Epithelial, fibroblast, and monocyte/macrophage subset references were not used for bulk deconvolution.","Only mouse whole-lung cohorts were included; sorted human AEC and non-lung/blood cohorts were excluded."),file.path(out,"METHOD_SCOPE.txt"))
writeLines(capture.output(sessionInfo()),file.path(out,"sessionInfo.txt"))
message(format(Sys.time())," | OVERALL_DECONVOLUTION_V2_COMPLETE cohorts=",length(rr))

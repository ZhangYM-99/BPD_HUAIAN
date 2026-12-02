# Analysis: 08_virtual_perturbation
# Purpose: 03 virtual knockout scTenifold
# Status: retained. See docs/WORKFLOW.md before running.
# Execute from the repository root; data paths are documented in config/path_layout.json.

#!/usr/bin/env Rscript

options(stringsAsFactors = FALSE)
.libPaths(c("data/server/Rlibs_4.3", .libPaths()))
suppressPackageStartupMessages({

    library(scTenifoldKnk)
    library(Matrix)
    library(ggplot2)
    library(pheatmap)

})
set.seed(20261019)

root <- "data/server/BPD_HUAIAN/candidate_spatial_perturbation_20261019"
indir <- file.path(root, "virtual_knockout_inputs")
figdir <- file.path(root, "Figure4_virtual_perturbation")
tabdir <- file.path(root, "tables")
objdir <- file.path(root, "virtual_knockout_objects")
dir.create(figdir, recursive = TRUE, showWarnings = FALSE)
dir.create(objdir, recursive = TRUE, showWarnings = FALSE)

save_plot <- function(p, stem, w, h, dpi=320) {

    ggsave(file.path(figdir,paste0(stem,".pdf")),p,width=w,height=h,device=cairo_pdf,bg="white")
    ggsave(file.path(figdir,paste0(stem,".png")),p,width=w,height=h,dpi=dpi,bg="white")

}
theme_pub <- theme_bw(base_size=9) + theme(panel.grid=element_blank(), axis.text=element_text(color="black"),
  plot.title=element_text(face="bold",size=11), strip.background=element_rect(fill="#F2F4F7"),
  strip.text=element_text(face="bold"))

files <- list.files(indir, pattern="\\.rds$", full.names=TRUE)
if (!length(files)) stop("No virtual-knockout inputs found")

all_res <- list()
 status <- list()
 z <- 1
for (f in files) {

    x <- readRDS(f)
    target <- x$target
   cty <- x$celltype
   mat <- x$counts
    message("Running scTenifoldKnk: ", target, " in ", cty, " (",nrow(mat)," genes, ",ncol(mat)," cells)")
    obj_path <- file.path(objdir,paste0(target,"__",gsub("[^A-Za-z0-9]+","_",cty),"_scTenifoldKnk.rds"))
    ans <- if (file.exists(obj_path)) readRDS(obj_path) else tryCatch({

        scTenifoldKnk(
          countMatrix=mat, gKO=target, transcriptomeWide=FALSE,
          qc=TRUE, qc_minLibSize=50, qc_removeOutlierCells=TRUE, qc_minPCT=0.005, qc_maxMTratio=1,
          nc_nNet=5, nc_nCells=min(500,ncol(mat)), nc_nComp=3, nc_scaleScores=TRUE,
          nc_symmetric=FALSE, nc_q=0.9, td_K=3, td_maxIter=500,
          ma_method="heat", ma_heatT=10, dr_empiricalNull=FALSE, dr_direction=TRUE,
          dr_directionT=5, nCores=4, seed=20261019
        )

  }, error=function(e)e)
    if (inherits(ans,"error")) {

        status[[z]] <- data.frame(target=target,celltype=cty,status="failed",message=conditionMessage(ans))
     z<-z+1
        next

  }
    if (!file.exists(obj_path)) saveRDS(ans,obj_path,compress=TRUE)
    d <- ans$diffRegulation
    if (!"gene" %in% names(d)) d$gene <- rownames(d)
    if (!"direction" %in% names(d)) d$direction <- NA_character_
    if (!"directionScore" %in% names(d)) d$directionScore <- NA_real_
    d$predicted_KO_delta <- ifelse(d$direction=="up",abs(d$directionScore),
                                   ifelse(d$direction=="down",-abs(d$directionScore),d$directionScore))
    d$predicted_OE_delta_linearized <- -d$predicted_KO_delta
    d$target <- target
   d$celltype <- cty
    all_res[[length(all_res)+1]] <- d
    status[[z]] <- data.frame(target=target,celltype=cty,status="success",message="")
   z<-z+1

}

status <- do.call(rbind,status)
write.csv(status,file.path(tabdir,"scTenifoldKnk_run_status.csv"),row.names=FALSE)
if (!length(all_res)) stop("All virtual knockout runs failed")
dr <- do.call(rbind,all_res)
write.csv(dr,file.path(tabdir,"scTenifoldKnk_all_differential_regulation.csv"),row.names=FALSE)

programs <- list(
  Iron_uptake_storage=c("Trf","Tfrc","Steap3","Slc11a2","Fth1","Ftl1","Ncoa4","Slc40a1"),
  Ferroptosis_pressure=c("Hmox1","Acsl4","Alox15","Ptgs2","Ncoa4","Tfrc","Sat1"),
  GSH_GPX4_defense=c("Slc7a11","Gpx4","Gclc","Gclm","Gsr","Srxn1","Prdx6","Aifm2"),
  Inflammation_NFkB=c("Nfkb1","Rela","Il1b","Tnf","Ccl2","Cxcl2","Icam1","Spp1"),
  Alveolar_identity=c("Sftpc","Sftpb","Abca3","Lamp3","Etv5","Ager","Pdpn","Cav1"),
  Vascular_integrity=c("Flt1","Kdr","Nrp1","Nrp2","Emcn","Pecam1","Klf2","Eng"),
  ECM_fibrosis=c("Col1a1","Col3a1","Fn1","Sparc","Thbs1","Tgfb1","Postn")
)

shift_rows <- list()
 k <- 1
for (tg in unique(dr$target)) {

    d <- dr[dr$target==tg & is.finite(dr$predicted_KO_delta),]
    for (pn in names(programs)) {

        q <- d[d$gene %in% programs[[pn]],]
        # Significance weighting reduces the impact of unstable, weakly perturbed genes.
    w <- 1 + pmin(-log10(pmax(q$p.adj,1e-12)),10)
        ko <- if(nrow(q) && sum(w)>0) weighted.mean(q$predicted_KO_delta,w) else NA_real_
        shift_rows[[k]] <- data.frame(target=tg,celltype=unique(d$celltype)[1],program=pn,
          n_genes=nrow(q),KO_shift=ko,linearized_OE_shift=-ko)
     k<-k+1

  }

}
shift <- do.call(rbind,shift_rows)
write.csv(shift,file.path(tabdir,"virtual_perturbation_program_shifts.csv"),row.names=FALSE)

de <- read.csv(file.path(tabdir,"scRNA_candidate_pseudobulk_DE_by_celltype.csv"))
align_rows <- list()
 j <- 1
for (tg in unique(dr$target)) {

    d <- dr[dr$target==tg,c("gene","celltype","predicted_KO_delta","p.adj")]
    cty <- unique(d$celltype)[1]
    m <- merge(d,de[de$celltype==cty,c("gene","logFC","adj.P.Val")],by="gene")
    ok <- is.finite(m$predicted_KO_delta)&is.finite(m$logFC)
    rho <- if(sum(ok)>=20) suppressWarnings(cor(m$predicted_KO_delta[ok],m$logFC[ok],method="spearman")) else NA_real_
    p <- if(sum(ok)>=20) suppressWarnings(cor.test(m$predicted_KO_delta[ok],m$logFC[ok],method="spearman",exact=FALSE)$p.value) else NA_real_
    align_rows[[j]] <- data.frame(target=tg,celltype=cty,n_genes=sum(ok),KO_vs_hyperoxia_spearman=rho,
      p_value=p,linearized_OE_rescue_score=rho)
   j<-j+1

}
alignment <- do.call(rbind,align_rows)
alignment$FDR <- p.adjust(alignment$p_value,"BH")
write.csv(alignment,file.path(tabdir,"virtual_perturbation_disease_alignment.csv"),row.names=FALSE)

# Heat maps of program response
for (mode in c("KO_shift","linearized_OE_shift")) {

    m <- xtabs(reformulate(c("target","program"),response=mode),shift)
    cap <- quantile(abs(m),.95,na.rm=TRUE)
   if(!is.finite(cap)||cap==0)cap<-1
    ttl <- if(mode=="KO_shift") "A  scTenifoldKnk virtual knockout: predicted program shifts" else
      "B  Linearized virtual overexpression: sign-inverted first-order response"
    pdf(file.path(figdir,paste0(mode,"_program_heatmap.pdf")),width=9.0,height=6.2,useDingbats=FALSE)
    pheatmap(m,color=colorRampPalette(c("#2166AC","white","#B2182B"))(101),breaks=seq(-cap,cap,length.out=102),
      border_color=NA,cluster_rows=TRUE,cluster_cols=FALSE,fontsize=8,main=ttl)
    dev.off()
    png(file.path(figdir,paste0(mode,"_program_heatmap.png")),width=2700,height=1850,res=300)
    pheatmap(m,color=colorRampPalette(c("#2166AC","white","#B2182B"))(101),breaks=seq(-cap,cap,length.out=102),
      border_color=NA,cluster_rows=TRUE,cluster_cols=FALSE,fontsize=8,main=ttl)
    dev.off()

}

# Most perturbed genes per target
top <- do.call(rbind,lapply(split(dr,dr$target),function(d){

    d <- d[order(d$p.adj,-abs(d$predicted_KO_delta)),]
    d <- d[d$gene!=unique(d$target),]
    head(d,15)

}))
top$minuslogFDR <- pmin(-log10(pmax(top$p.adj,1e-12)),12)
top$gene <- factor(top$gene,levels=rev(unique(top$gene[order(top$target,top$p.adj)])))
p_top <- ggplot(top,aes(predicted_KO_delta,gene,color=predicted_KO_delta,size=minuslogFDR))+
  geom_point(alpha=.85)+facet_wrap(~target,scales="free_y",ncol=4)+
  scale_color_gradient2(low="#2166AC",mid="white",high="#B2182B",midpoint=0)+
  scale_size_continuous(range=c(1.5,5.5))+
  labs(title="C  Top predicted responses to candidate-gene knockout",x="Predicted signed response",y=NULL,
       color="Direction",size="−log10 FDR")+theme_pub+
  theme(axis.text.y=element_text(size=6.3,face="italic"),strip.text=element_text(size=8))
save_plot(p_top,"C_top_perturbed_genes_by_target",13.5,10.2)

# Alignment of knockout effects with observed hyperoxia effects
p_align <- ggplot(alignment,aes(reorder(target,KO_vs_hyperoxia_spearman),KO_vs_hyperoxia_spearman,color=celltype))+
  geom_hline(yintercept=0,color="#999999",linewidth=.45)+geom_segment(aes(xend=target,y=0,yend=KO_vs_hyperoxia_spearman),linewidth=.75)+
  geom_point(size=3.2)+coord_flip()+
  labs(title="D  Does knockout reproduce the hyperoxia expression shift?",subtitle="Positive values imply that linearized overexpression may oppose the disease direction",
       x=NULL,y="Spearman correlation: KO response vs hyperoxia logFC",color="Cell type")+theme_pub
save_plot(p_align,"D_virtual_KO_disease_alignment",8.7,5.8)

# Trf-specific disease alignment scatter if available
if("Trf" %in% dr$target){

    d <- dr[dr$target=="Trf",c("gene","celltype","predicted_KO_delta","p.adj")]
    cty <- unique(d$celltype)[1]
    m <- merge(d,de[de$celltype==cty,c("gene","logFC","adj.P.Val")],by="gene")
    m$highlight <- m$gene %in% unique(unlist(programs)) | m$p.adj<0.05
    labs <- head(m[order(m$p.adj),],14)
    p_trf <- ggplot(m,aes(logFC,predicted_KO_delta))+
      geom_hline(yintercept=0,color="#AAAAAA")+geom_vline(xintercept=0,color="#AAAAAA")+
      geom_point(aes(color=highlight),alpha=.6,size=1.1)+
      geom_text(data=labs,aes(label=gene),size=2.4,check_overlap=TRUE,vjust=-.5)+
      scale_color_manual(values=c(`FALSE`="#AAB2BD",`TRUE`="#B2182B"),guide="none")+
      labs(title=paste0("E  Trf virtual knockout in ",cty),subtitle="Observed hyperoxia response versus predicted knockout response",
           x="Hyperoxia vs normoxia log2 fold change",y="Predicted Trf-KO signed response")+theme_pub
    save_plot(p_trf,"E_Trf_KO_vs_hyperoxia_scatter",6.5,5.6)
    write.csv(m,file.path(tabdir,"Trf_virtual_KO_vs_hyperoxia_gene_alignment.csv"),row.names=FALSE)

}

writeLines(capture.output(sessionInfo()),file.path(root,"sessionInfo_scTenifoldKnk.txt"))
message("Virtual perturbation analysis complete")

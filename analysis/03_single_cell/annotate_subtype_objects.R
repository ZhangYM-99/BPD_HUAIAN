# Analysis: 03_single_cell
# Purpose: annotate subtype objects
# Status: retained. See docs/WORKFLOW.md before running.
# Execute from the repository root; data paths are documented in config/path_layout.json.

suppressPackageStartupMessages({

    library(Seurat)
    library(ggplot2)

})

root <- "/home/bioinformation/BPD/new_reference_rds"
out <- file.path(root, "reannotated")
dir.create(out, recursive = TRUE, showWarnings = FALSE)

maps <- list(
  scRNA_EPI = data.frame(
    cluster = as.character(0:14),
    broad = c("Fibroblast","Ductal/ADM","Endothelial","Macrophage","Fibroblast","Ductal/ADM","Mesothelial","Mesothelial","Ductal/ADM","Acinar","Acinar","Mixed/doublet","Neutrophil","Acinar","Ciliated epithelial"),
    subtype = c("Dpt+Col14a1 fibroblast","Spp1+ ductal/ADM","Ptgis+ endothelial","Ccl8+ macrophage","C3+ inflammatory fibroblast","Ccnd1+ ductal/ADM","Msln+Upk3b+ mesothelial","Wt1+ mesothelial","Pkhd1+ ductal/ADM","Digestive-enzyme acinar","High-enzyme acinar","Stromal-ductal mixed","S100a8+ neutrophil","Rbpjl+ acinar","Foxj1+ ciliated epithelial"),
    eligible = c(FALSE,TRUE,FALSE,FALSE,FALSE,TRUE,FALSE,FALSE,TRUE,TRUE,TRUE,FALSE,FALSE,TRUE,TRUE),
    confidence = c("high","high","high","high","high","high","high","high","high","high","high","low","high","high","high")
  ),
  scRNA_fib = data.frame(
    cluster = as.character(0:10),
    broad = c("Mesothelial-like stromal","Fibroblast","Fibroblast","Fibroblast","Mesothelial-like stromal","Acinar contamination","Fibroblast","Myofibroblast","Myeloid contamination","Neutrophil contamination","Fibroblast"),
    subtype = c("Clu+Wt1+ mesothelial-like CAF","C3+C4b+ inflammatory CAF","Lama2+Col15a1+ matrix CAF","Clec3b+ quiescent fibroblast","Upk3b+ mesothelial-like CAF","Digestive-enzyme acinar contamination","Pi16+Col14a1+ adventitial fibroblast","Ncam1+Col1a1+ myofibroblast","Ptprc+Lyz2+ myeloid contamination","S100a8+ neutrophil contamination","IFN-responsive fibroblast"),
    eligible = c(TRUE,TRUE,TRUE,TRUE,TRUE,FALSE,TRUE,TRUE,FALSE,FALSE,TRUE),
    confidence = c("high","high","high","high","high","high","high","high","high","high","high")
  ),
  scRNA_macro = data.frame(
    cluster = as.character(0:16),
    broad = c("Macrophage","Macrophage","Macrophage","Macrophage","Monocyte","Macrophage","Macrophage","Macrophage","Monocyte","Macrophage","Macrophage","Macrophage","Monocyte","Monocyte","Macrophage","Macrophage","Macrophage/DC-like"),
    subtype = c("Arg1+ macrophage","Arg1+ macrophage, exocrine ambient","Arg1+ inflammatory macrophage","Folr2+ resident macrophage","Ccr2+ monocyte","Arg1+ stress-response macrophage","Folr2+ resident macrophage","Spp1+Gpnmb+ macrophage","Monocyte, exocrine ambient","MHCII+ antigen-presenting macrophage","Folr2+Lyve1+ resident macrophage","Spp1+Trem2+ macrophage","Inflammatory monocyte","Ccr2+Ly6c2+ monocyte","IFN-responsive macrophage","Prg4+Gata6+ macrophage","MHCII+ macrophage/DC-like"),
    eligible = c(TRUE,FALSE,TRUE,TRUE,TRUE,TRUE,TRUE,TRUE,FALSE,TRUE,TRUE,TRUE,TRUE,TRUE,TRUE,TRUE,TRUE),
    confidence = c("high","low","high","high","high","high","high","high","low","high","high","high","medium","high","high","high","medium")
  )
)

for (id in names(maps)) {

    message(format(Sys.time()), " | annotating ", id)
    obj <- readRDS(file.path(root, paste0(id, ".rds")))
    mp <- maps[[id]]
    idx <- match(as.character(obj$seurat_clusters), mp$cluster)
    if (anyNA(idx)) stop("Unmapped clusters in ", id)
    obj$celltype_reannotated <- mp$broad[idx]
    obj$subtype_reannotated <- mp$subtype[idx]
    obj$annotation_confidence <- mp$confidence[idx]
    obj$reference_eligible_within_source <- mp$eligible[idx]
    obj$reference_tissue <- "mouse pancreas/tumor microenvironment; not BPD lung"
    write.csv(mp, file.path(out, paste0(id, "_cluster_annotation_map.csv")), row.names = FALSE)
    counts <- as.data.frame(table(
      object=rep(id, ncol(obj)), group=as.character(obj$group), cluster=as.character(obj$seurat_clusters),
      broad=obj$celltype_reannotated, subtype=obj$subtype_reannotated
    ))
    counts <- counts[counts$Freq > 0, ]
    write.csv(counts, file.path(out, paste0(id, "_annotation_counts.csv")), row.names = FALSE)
    if ("umap" %in% Reductions(obj)) {

        p <- DimPlot(obj, reduction="umap", group.by="subtype_reannotated", label=TRUE, repel=TRUE, raster=TRUE) + NoLegend() + ggtitle(paste(id, "reannotated"))
        ggsave(file.path(out, paste0(id, "_reannotated_umap.png")), p, width=11, height=8, dpi=180)

  }
    saveRDS(obj, file.path(out, paste0(id, "_reannotated.rds")), compress = TRUE)
    rm(obj)
   gc()

}
message(format(Sys.time()), " | SUBTYPE_ANNOTATION_COMPLETE")

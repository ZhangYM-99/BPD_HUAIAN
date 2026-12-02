# Analysis: 08_virtual_perturbation
# Purpose: 01 scrna candidate atlas
# Status: retained. See docs/WORKFLOW.md before running.
# Execute from the repository root; data paths are documented in config/path_layout.json.

#!/usr/bin/env Rscript

options(stringsAsFactors = FALSE)
.libPaths(c("data/server/Rlibs_4.3", .libPaths()))
suppressPackageStartupMessages({

    library(Seurat)
    library(Matrix)
    library(ggplot2)
    library(patchwork)
    library(pheatmap)
    library(limma)

})

set.seed(20261019)
root <- "data/server/BPD_HUAIAN/candidate_spatial_perturbation_20261019"
figdir <- file.path(root, "Figure1_scRNA_candidate_atlas")
tabdir <- file.path(root, "tables")
inpdir <- file.path(root, "inputs")
knkdir <- file.path(root, "virtual_knockout_inputs")
dir.create(figdir, recursive = TRUE, showWarnings = FALSE)
dir.create(tabdir, recursive = TRUE, showWarnings = FALSE)
dir.create(knkdir, recursive = TRUE, showWarnings = FALSE)

save_plot <- function(p, stem, w, h, dpi = 320) {

    ggsave(file.path(figdir, paste0(stem, ".pdf")), p, width = w, height = h,
           units = "in", device = cairo_pdf, bg = "white")
    ggsave(file.path(figdir, paste0(stem, ".png")), p, width = w, height = h,
           units = "in", dpi = dpi, bg = "white")

}

theme_pub <- theme_bw(base_size = 9, base_family = "sans") +
  theme(panel.grid = element_blank(), axis.text = element_text(color = "black"),
        strip.background = element_rect(fill = "#F2F4F7", color = "#AAB2BD"),
        strip.text = element_text(face = "bold"), plot.title = element_text(face = "bold", size = 11),
        legend.title = element_text(face = "bold"))

message("Loading scBPD.rds")
obj <- readRDS("data/server/BPD/scBPD.rds")
DefaultAssay(obj) <- "RNA"
counts <- GetAssayData(obj, assay = "RNA", slot = "counts")
dat <- GetAssayData(obj, assay = "RNA", slot = "data")
if (nrow(dat) == 0 || ncol(dat) == 0) {

    obj <- NormalizeData(obj, assay = "RNA", normalization.method = "LogNormalize", scale.factor = 10000,
                         verbose = FALSE)
    dat <- GetAssayData(obj, assay = "RNA", slot = "data")

}

meta <- obj@meta.data
meta$cell <- rownames(meta)
meta$celltype <- as.character(meta$celltype)
meta$group <- factor(as.character(meta$group), levels = c("Normoxia", "Hyperoxia"))

cs <- read.csv(file.path(inpdir, "cross_species_same_direction_candidates_updated.csv"), check.names = FALSE)
ct <- read.csv(file.path(inpdir, "cross_tissue_same_direction_candidates.csv"), check.names = FALSE)
priority <- read.csv(file.path(inpdir, "priority_candidates_for_validation.csv"), check.names = FALSE)

human_to_mouse <- function(x) {

    manual <- c(TF="Trf", FTH1="Fth1", IGF2BP1="Igf2bp1", NRP2="Nrp2", ABLIM1="Ablim1",
                LMO7="Lmo7", LGALS3BP="Lgals3bp", PATJ="Patj", BASP1="Basp1", CFH="Cfh",
                INTS9="Ints9", GIPC1="Gipc1", HSPA4L="Hspa4l", SPTAN1="Sptan1", FLT1="Flt1",
                NCALD="Ncald", GIMAP7="Gimap7", WFS1="Wfs1", SUN2="Sun2", ARMC6="Armc6",
                RAPH1="Raph1", STRN3="Strn3", SCCPDH="Sccpdh", APP="App", ICAM1="Icam1",
                SDC4="Sdc4", COL1A1="Col1a1", LAMC2="Lamc2", SPARC="Sparc", PPIA="Ppia")
    out <- ifelse(x %in% names(manual), manual[x], paste0(substr(x, 1, 1), tolower(substr(x, 2, nchar(x)))))
    unname(out)

}

cs$mouse_symbol <- ifelse(is.na(cs$gene_mouse) | cs$gene_mouse == "", human_to_mouse(cs$gene), cs$gene_mouse)
ct$mouse_symbol <- human_to_mouse(ct$gene)

mechanism <- data.frame(
  human = c("TF","TFRC","STEAP3","SLC11A2","FTH1","FTL","NCOA4","SLC40A1","HMOX1","ACSL4",
            "SLC7A11","GPX4","GCLC","GCLM","GSR","SRXN1","PRDX6","FLT1","NRP2","APP",
            "ICAM1","SDC4","COL1A1","SPARC","PPIA"),
  mouse = c("Trf","Tfrc","Steap3","Slc11a2","Fth1","Ftl1","Ncoa4","Slc40a1","Hmox1","Acsl4",
            "Slc7a11","Gpx4","Gclc","Gclm","Gsr","Srxn1","Prdx6","Flt1","Nrp2","App",
            "Icam1","Sdc4","Col1a1","Sparc","Ppia"),
  axis = c(rep("Iron uptake/storage", 8), rep("Lipid peroxidation", 2), rep("Antioxidant defense", 7),
           rep("Vascular integrity", 2), "Amyloid/iron crosstalk", "Adhesion/inflammation",
           "Cell-surface signaling", rep("ECM remodeling", 2), "Stress signaling"),
  stringsAsFactors = FALSE
)

catalog <- unique(rbind(
  data.frame(human = cs$gene, mouse = cs$mouse_symbol, evidence = "Cross-species", direction = cs$direction),
  data.frame(human = ct$gene, mouse = ct$mouse_symbol, evidence = "Cross-tissue", direction = ct$consensus_direction),
  data.frame(human = mechanism$human, mouse = mechanism$mouse, evidence = "Mechanism", direction = NA_character_)
))
catalog$measured_scRNA <- catalog$mouse %in% rownames(obj)
write.csv(catalog, file.path(tabdir, "candidate_gene_catalog_scRNA.csv"), row.names = FALSE)

priority_human <- unique(c(as.character(priority$gene), "TFRC","STEAP3","SLC11A2","FTL","NCOA4",
                           "SLC40A1","HMOX1","ACSL4","SLC7A11","GPX4"))
priority_mouse <- unique(c(human_to_mouse(priority_human), "Trf","Tfrc","Fth1","Ftl1","Gsr","Gclm",
                           "Srxn1","Prdx6","Flt1","Nrp2","App","Icam1","Sdc4","Col1a1","Sparc"))
priority_mouse <- priority_mouse[priority_mouse %in% rownames(obj)]

# UMAP overview
um <- Embeddings(obj, "umap")
umdf <- data.frame(UMAP_1 = um[,1], UMAP_2 = um[,2], celltype = meta$celltype, group = meta$group)
p_umap_cell <- ggplot(umdf, aes(UMAP_1, UMAP_2, color = celltype)) +
  geom_point(size = 0.06, alpha = 0.55, raster = FALSE) +
  scale_color_manual(values = setNames(hcl.colors(length(unique(umdf$celltype)), "Dark 3"), sort(unique(umdf$celltype)))) +
  labs(title = "A  Integrated mouse BPD single-cell atlas", color = "Cell type") +
  guides(color = guide_legend(override.aes = list(size = 2.2, alpha = 1), ncol = 2)) + theme_pub
save_plot(p_umap_cell, "A_scRNA_UMAP_celltypes", 9.2, 6.2)

p_umap_group <- ggplot(umdf, aes(UMAP_1, UMAP_2, color = group)) +
  geom_point(size = 0.08, alpha = 0.55) +
  scale_color_manual(values = c(Normoxia = "#2474B5", Hyperoxia = "#D84A3A"), drop = FALSE) +
  facet_wrap(~group, ncol = 2) + labs(title = "B  Normoxia and hyperoxia cells", color = "Exposure") + theme_pub
save_plot(p_umap_group, "B_scRNA_UMAP_condition", 8.5, 4.2)

# Dot plot of priority same-direction and iron/redox genes
dot_genes <- priority_mouse[seq_len(min(length(priority_mouse), 30))]
Idents(obj) <- factor(meta$celltype, levels = sort(unique(meta$celltype)))
p_dot <- DotPlot(obj, features = dot_genes, assay = "RNA", cols = c("#E8EEF6", "#B2182B"),
                 dot.scale = 5.2) + RotatedAxis() +
  labs(title = "C  Cell-type distribution of cross-cohort candidates", x = NULL, y = NULL,
       color = "Average\nexpression", size = "Detected (%)") + theme_pub +
  theme(axis.text.x = element_text(size = 7, angle = 55, hjust = 1), axis.text.y = element_text(size = 7))
save_plot(p_dot, "C_candidate_dotplot_by_celltype", 13.2, 7.2)

# Feature plots with fixed, publication-friendly palette
feature_genes <- intersect(c("Trf","Tfrc","Fth1","Gsr","Gclm","Srxn1","Prdx6","Flt1","Nrp2","Icam1","Col1a1","Sparc"), rownames(obj))
feature_plots <- lapply(feature_genes, function(g) {

    d <- data.frame(UMAP_1 = um[,1], UMAP_2 = um[,2], value = as.numeric(dat[g,]))
    cap <- unname(quantile(d$value[d$value > 0], 0.98, na.rm = TRUE))
    if (!is.finite(cap) || cap <= 0) cap <- max(d$value, na.rm = TRUE)
    d$value_cap <- pmin(d$value, cap)
    ggplot(d, aes(UMAP_1, UMAP_2, color = value_cap)) + geom_point(size = 0.055, alpha = 0.7) +
      scale_color_gradientn(colors = c("#F1F5F9", "#62A9D1", "#F6C85F", "#B2182B"), na.value = "#F1F5F9") +
      labs(title = g, color = "log-normalized") + theme_void(base_size = 8) +
      theme(plot.title = element_text(face = "italic", hjust = 0.5, size = 9), legend.position = "none")

})
p_features <- wrap_plots(feature_plots, ncol = 4) + plot_annotation(title = "D  Candidate-gene expression across the single-cell atlas",
  theme = theme(plot.title = element_text(face = "bold", size = 12)))
save_plot(p_features, "D_candidate_featureplots", 11.5, 8.2)

# Module scores
modules <- list(
  Iron_uptake_storage = c("Trf","Tfrc","Steap3","Slc11a2","Fth1","Ftl1","Ncoa4","Slc40a1"),
  Ferroptosis_pressure = c("Hmox1","Acsl4","Alox15","Ptgs2","Ncoa4","Tfrc"),
  GSH_GPX4_defense = c("Slc7a11","Gpx4","Gclc","Gclm","Gsr","Srxn1","Prdx6"),
  Vascular_integrity = c("Flt1","Kdr","Nrp1","Nrp2","Emcn","Pecam1","Klf2"),
  ECM_remodeling = c("Col1a1","Col3a1","Fn1","Sparc","Thbs1","Tgfb1")
)
module_coverage <- data.frame(module = names(modules),
  n_requested = lengths(modules), n_measured = sapply(modules, function(x) sum(x %in% rownames(obj))),
  genes_measured = sapply(modules, function(x) paste(intersect(x, rownames(obj)), collapse = ";")))
write.csv(module_coverage, file.path(tabdir, "scRNA_module_gene_coverage.csv"), row.names = FALSE)
for (nm in names(modules)) {

    gs <- intersect(modules[[nm]], rownames(obj))
    meta[[nm]] <- if (length(gs)) Matrix::colMeans(dat[gs,,drop=FALSE]) else NA_real_

}

keep_ct <- c("AT1","AT2","TransitionalAT2","Vascular Endothelial","Fibroblast","Myofibroblast",
             "Alveolar Macrophages","Mono/Macro")
mod_long <- do.call(rbind, lapply(names(modules), function(nm) {

    data.frame(cell = meta$cell, celltype = meta$celltype, group = meta$group,
               module = gsub("_", " ", nm), score = meta[[nm]])

}))
mod_long <- mod_long[mod_long$celltype %in% keep_ct,]
# deterministic downsampling for display only
mod_long$key <- interaction(mod_long$celltype, mod_long$group, mod_long$module, drop = TRUE)
mod_plot <- do.call(rbind, lapply(split(mod_long, mod_long$key), function(d) d[sample.int(nrow(d), min(450, nrow(d))),]))
p_mod <- ggplot(mod_plot, aes(group, score, fill = group)) +
  geom_violin(scale = "width", trim = TRUE, color = "white", linewidth = 0.15) +
  geom_boxplot(width = 0.12, outlier.shape = NA, fill = "white", linewidth = 0.25) +
  facet_grid(module ~ celltype, scales = "free_y") +
  scale_fill_manual(values = c(Normoxia="#2474B5", Hyperoxia="#D84A3A"), drop = FALSE) +
  labs(title = "E  Iron/redox and tissue-remodeling programs", x = NULL, y = "Mean log-normalized expression") +
  theme_pub + theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 6), axis.text.y = element_text(size = 6),
                    strip.text.x = element_text(size = 6.5), strip.text.y = element_text(size = 7), legend.position = "none")
save_plot(p_mod, "E_candidate_module_violins", 15.8, 9.0)

# Candidate-gene single-cell summary by cell type and condition
summary_genes <- unique(intersect(c(cs$mouse_symbol, ct$mouse_symbol, mechanism$mouse), rownames(obj)))
summ_rows <- list()
 ix <- 1
for (cty in sort(unique(meta$celltype))) for (grp in levels(meta$group)) {

    cells <- which(meta$celltype == cty & meta$group == grp)
    if (!length(cells)) next
    x <- counts[summary_genes, cells, drop = FALSE]
    summ_rows[[ix]] <- data.frame(celltype = cty, group = grp, gene = summary_genes,
      mean_log_expression = Matrix::rowMeans(dat[summary_genes, cells, drop = FALSE]),
      detection_fraction = Matrix::rowMeans(x > 0), n_cells = length(cells))
    ix <- ix + 1

}
summ <- do.call(rbind, summ_rows)
write.csv(summ, file.path(tabdir, "scRNA_candidate_expression_by_celltype_condition.csv"), row.names = FALSE)

# Pseudobulk differential expression, sample as experimental unit, adjusted for developmental time
pb_id <- paste(meta$orig.ident, meta$group, meta$time, meta$celltype, sep = "::")
pb_levels <- unique(pb_id)
membership <- Matrix::sparseMatrix(i = seq_along(pb_id), j = match(pb_id, pb_levels), x = 1,
                                   dims = c(length(pb_id), length(pb_levels)))
pb <- counts[summary_genes,,drop=FALSE] %*% membership
colnames(pb) <- pb_levels
pb_meta <- do.call(rbind, strsplit(pb_levels, "::", fixed = TRUE))
pb_meta <- data.frame(sample = pb_meta[,1], group = pb_meta[,2], time = pb_meta[,3], celltype = pb_meta[,4], stringsAsFactors = FALSE)
rownames(pb_meta) <- colnames(pb)
de_rows <- list()
 k <- 1
for (cty in sort(unique(pb_meta$celltype))) {

    cols <- rownames(pb_meta)[pb_meta$celltype == cty]
    mm <- pb_meta[cols,,drop=FALSE]
    if (length(unique(mm$group)) < 2 || min(table(mm$group)) < 2) next
    y <- pb[,cols,drop=FALSE]
    lib <- Matrix::colSums(y)
    logcpm <- log2(t(t(as.matrix(y) + 0.5) / (lib + 1)) * 1e6)
    mm$group <- factor(mm$group, levels = c("Normoxia","Hyperoxia"))
    mm$time <- factor(mm$time)
    design <- model.matrix(~ time + group, data = mm)
    if (!"groupHyperoxia" %in% colnames(design)) next
    fit <- eBayes(lmFit(logcpm, design))
    tt <- topTable(fit, coef = "groupHyperoxia", number = Inf, sort.by = "none")
    tt$gene <- rownames(tt)
   tt$celltype <- cty
    de_rows[[k]] <- tt[,c("gene","celltype","logFC","AveExpr","t","P.Value","adj.P.Val")]
    k <- k + 1

}
de <- do.call(rbind, de_rows)
de$direction <- ifelse(de$logFC > 0, "Higher in hyperoxia", "Lower in hyperoxia")
write.csv(de, file.path(tabdir, "scRNA_candidate_pseudobulk_DE_by_celltype.csv"), row.names = FALSE)

hm_genes <- intersect(priority_mouse, unique(de$gene))
hm_ct <- intersect(keep_ct, unique(de$celltype))
hm <- xtabs(logFC ~ gene + celltype, de[de$gene %in% hm_genes & de$celltype %in% hm_ct,])
hm <- hm[hm_genes[hm_genes %in% rownames(hm)], hm_ct[hm_ct %in% colnames(hm)], drop = FALSE]
pdf(file.path(figdir, "F_candidate_disease_effect_heatmap.pdf"), width = 8.4, height = 10.2, useDingbats = FALSE)
pheatmap(hm, color = colorRampPalette(c("#2166AC","white","#B2182B"))(101), breaks = seq(-2,2,length.out=102),
         cluster_rows = TRUE, cluster_cols = FALSE, border_color = NA, fontsize = 7,
         main = "F  Hyperoxia vs normoxia candidate-gene effects\n(sample-level pseudobulk; adjusted for developmental time)")
dev.off()
png(file.path(figdir, "F_candidate_disease_effect_heatmap.png"), width = 2500, height = 3100, res = 300)
pheatmap(hm, color = colorRampPalette(c("#2166AC","white","#B2182B"))(101), breaks = seq(-2,2,length.out=102),
         cluster_rows = TRUE, cluster_cols = FALSE, border_color = NA, fontsize = 7,
         main = "F  Hyperoxia vs normoxia candidate-gene effects\n(sample-level pseudobulk; adjusted for developmental time)")
dev.off()

# Trf source/TFRC recipient table
trf_axis <- intersect(c("Trf","Tfrc","Steap3","Slc11a2","Fth1","Ftl1","Slc40a1","Hmox1","Acsl4","Gpx4"), rownames(obj))
axis_tab <- summ[summ$gene %in% trf_axis,]
write.csv(axis_tab, file.path(tabdir, "Trf_Tfrc_axis_celltype_sources.csv"), row.names = FALSE)

# Prepare cell-type-specific normoxia matrices for scTenifoldKnk
targets <- c("Trf","Fth1","Gsr","Gclm","Srxn1","Prdx6","Flt1","Nrp2","Icam1","Sdc4","App")
norm_cells <- which(meta$group == "Normoxia")
rank_rows <- list()
 r <- 1
for (g in intersect(targets, rownames(obj))) {

    for (cty in sort(unique(meta$celltype))) {

        cc <- which(meta$group == "Normoxia" & meta$celltype == cty)
        if (!length(cc)) next
        gx <- counts[g,cc]
        rank_rows[[r]] <- data.frame(target=g, celltype=cty, n_cells=length(cc),
          detection_fraction=sum(gx>0)/length(cc), mean_counts=mean(gx))
     r <- r + 1

  }

}
ranktab <- do.call(rbind, rank_rows)
write.csv(ranktab, file.path(tabdir, "virtual_KO_target_celltype_expression_ranking.csv"), row.names = FALSE)
selected_rows <- list()
 s <- 1
for (g in unique(ranktab$target)) {

    d <- ranktab[ranktab$target == g & ranktab$n_cells >= 500,]
    d <- d[order(-d$detection_fraction, -d$mean_counts),]
    if (!nrow(d) || d$detection_fraction[1] < 0.005) next
    cty <- d$celltype[1]
    cc <- which(meta$group == "Normoxia" & meta$celltype == cty)
    if (length(cc) > 2500) cc <- sample(cc, 2500)
    x <- counts[,cc,drop=FALSE]
    det <- Matrix::rowMeans(x > 0)
    mu <- Matrix::rowMeans(x)
    mu2 <- Matrix::rowMeans(x^2)
    vv <- pmax(mu2 - mu^2, 0)
    eligible <- which(det >= 0.01 & mu > 0)
    top <- rownames(x)[head(eligible[order(vv[eligible], decreasing = TRUE)], 1100)]
    force <- intersect(unique(c(targets, unlist(modules), summary_genes)), rownames(x))
    genes <- unique(c(g, force, top))
    genes <- genes[seq_len(min(length(genes), 1400))]
    xm <- x[genes,,drop=FALSE]
    stem <- paste0(g, "__", gsub("[^A-Za-z0-9]+", "_", cty))
    saveRDS(list(counts=xm, target=g, celltype=cty, n_cells=ncol(xm), genes=rownames(xm)),
            file.path(knkdir, paste0(stem, ".rds")), compress = TRUE)
    selected_rows[[s]] <- data.frame(target=g, celltype=cty, detection_fraction=d$detection_fraction[1],
      mean_counts=d$mean_counts[1], n_cells=ncol(xm), n_genes=nrow(xm), file=paste0(stem,".rds"))
   s <- s + 1

}
selected <- do.call(rbind, selected_rows)
write.csv(selected, file.path(tabdir, "virtual_KO_selected_target_celltypes.csv"), row.names = FALSE)

writeLines(capture.output(sessionInfo()), file.path(root, "sessionInfo_scRNA.txt"))
saveRDS(list(catalog=catalog, modules=modules, de=de, selected=selected), file.path(root, "scRNA_candidate_analysis_summary.rds"))
message("scRNA candidate atlas complete")

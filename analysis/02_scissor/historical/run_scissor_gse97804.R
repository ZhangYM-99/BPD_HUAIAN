# Analysis: 02_scissor/historical
# Purpose: Original single-cohort and Huaian workflow, retained for provenance.
# Status: historical; do not replace the current P14 multicohort model. See docs/WORKFLOW.md before running.
# Execute from the repository root; data paths are documented in config/path_layout.json.

options(stringsAsFactors = FALSE, width = 180)
set.seed(20261021)
Sys.setenv(
  OMP_NUM_THREADS = "8",
  OPENBLAS_NUM_THREADS = "8",
  MKL_NUM_THREADS = "8",
  VECLIB_MAXIMUM_THREADS = "8"
)

suppressPackageStartupMessages({

    library(Seurat)
    library(Scissor)
    library(Matrix)
    library(data.table)
    library(ggplot2)
    library(patchwork)

})

root <- "data/server/BPD_HUAIAN/Scissor_BPD_20261021"
data_dir <- file.path(root, "data")
result_dir <- file.path(root, "results")
figure_dir <- file.path(root, "figures")
dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

message("[1/9] Reading and validating GSE97804 bulk RNA-seq")
bulk_file <- file.path(data_dir, "GSE97804_expression.txt.gz")
meta_file <- file.path(data_dir, "GSE97804_series_matrix.txt.gz")
stopifnot(file.exists(bulk_file), file.exists(meta_file))

bulk_dt <- fread(bulk_file, showProgress = FALSE)
stopifnot(all(c("GeneId", "GeneSymbol") %in% colnames(bulk_dt)))
sample_cols <- setdiff(colnames(bulk_dt), c("GeneId", "GeneSymbol"))

meta_lines <- readLines(gzfile(meta_file), warn = FALSE)
parse_geo_values <- function(pattern) {

    hit <- grep(pattern, meta_lines, value = TRUE)
    if (!length(hit)) stop("Missing GEO metadata line: ", pattern)
    vals <- strsplit(hit[1], "\t", fixed = TRUE)[[1]][-1]
    gsub('^"|"$', "", vals)

}
sample_title <- parse_geo_values("^!Sample_title")
char_lines <- grep("^!Sample_characteristics_ch1", meta_lines, value = TRUE)
char_values <- lapply(char_lines, function(z) {

    vals <- strsplit(z, "\t", fixed = TRUE)[[1]][-1]
    gsub('^"|"$', "", vals)

})
names(char_values) <- vapply(char_values, function(x) sub(":.*$", "", x[1]), character(1))

bulk_meta <- data.frame(
  sample = sample_title,
  tissue = sub("^[^:]+:\\s*", "", char_values[["tissue"]]),
  sex = sub("^[^:]+:\\s*", "", char_values[["Sex"]]),
  oxygen = sub("^[^:]+:\\s*", "", char_values[["oxygen status"]]),
  day = sub("^[^:]+:\\s*", "", char_values[["day"]]),
  stringsAsFactors = FALSE
)
stopifnot(setequal(sample_cols, bulk_meta$sample))
bulk_meta <- bulk_meta[match(sample_cols, bulk_meta$sample), ]

# The PND7 cohort is balanced for phenotype (5 room-air, 5 hyperoxia) and is
# time-matched to the P7 single-cell subset. PND21 is retained only as future
# temporal sensitivity analysis because the current single-cell object has no P21 cells.
bulk_meta$phenotype <- ifelse(bulk_meta$oxygen == "Hyperoxia", 1L, 0L)
bulk_meta$role <- ifelse(bulk_meta$day == "PND7", "Primary_time_matched", "Held_out_temporal_sensitivity")
write.csv(bulk_meta, file.path(result_dir, "GSE97804_sample_metadata.csv"), row.names = FALSE)

bulk_dt <- bulk_dt[!is.na(GeneSymbol) & GeneSymbol != ""]
bulk_raw <- as.matrix(bulk_dt[, ..sample_cols])
storage.mode(bulk_raw) <- "double"
gene_symbols <- bulk_dt$GeneSymbol

# Average duplicate symbols after the GEO-provided quantile normalization.
gene_n <- as.numeric(table(gene_symbols)[unique(gene_symbols)])
names(gene_n) <- unique(gene_symbols)
bulk_sum <- rowsum(bulk_raw, group = gene_symbols, reorder = FALSE)
bulk_expr <- bulk_sum / gene_n[rownames(bulk_sum)]
bulk_expr <- bulk_expr[, bulk_meta$sample, drop = FALSE]
bulk_meta_p7 <- bulk_meta[bulk_meta$day == "PND7", , drop = FALSE]
bulk_p7 <- bulk_expr[, bulk_meta_p7$sample, drop = FALSE]
stopifnot(ncol(bulk_p7) == 10L, all(table(bulk_meta_p7$phenotype) == 5L))

message("[2/9] Loading scBPD and selecting the time-matched P7 cells")
sc <- readRDS("data/server/BPD/scBPD.rds")
DefaultAssay(sc) <- "RNA"
sc <- subset(sc, subset = time == "P7")
stopifnot(ncol(sc) == 17209L)

message("[3/9] Recomputing a P7-specific neighborhood graph and embedding")
sc@graphs <- list()
sc <- FindVariableFeatures(sc, assay = "RNA", selection.method = "vst", nfeatures = 2500, verbose = FALSE)
sc <- ScaleData(sc, assay = "RNA", features = VariableFeatures(sc), verbose = FALSE)
sc <- RunPCA(sc, assay = "RNA", features = VariableFeatures(sc), npcs = 40, verbose = FALSE)
sc <- FindNeighbors(sc, reduction = "pca", dims = 1:30, k.param = 20, graph.name = c("RNA_nn", "RNA_snn"), verbose = FALSE)
sc <- RunUMAP(sc, reduction = "pca", dims = 1:30, reduction.name = "umap_scissor", reduction.key = "SCUMAP_", verbose = FALSE)
stopifnot("RNA_snn" %in% names(sc@graphs), nrow(sc@graphs$RNA_snn) == ncol(sc))

common_genes <- intersect(rownames(bulk_p7), rownames(sc))
qc <- data.frame(
  metric = c("bulk_samples", "room_air_samples", "hyperoxia_samples", "single_cells", "single_cell_genes", "common_genes", "cell_types"),
  value = c(ncol(bulk_p7), sum(bulk_meta_p7$phenotype == 0), sum(bulk_meta_p7$phenotype == 1), ncol(sc), nrow(sc), length(common_genes), length(unique(sc$celltype)))
)
write.csv(qc, file.path(result_dir, "input_qc_summary.csv"), row.names = FALSE)
if (length(common_genes) < 5000L) stop("Too few common genes for Scissor: ", length(common_genes))

message("[4/9] Running phenotype-guided Scissor model")
phenotype <- setNames(bulk_meta_p7$phenotype, bulk_meta_p7$sample)
scissor_input_file <- file.path(result_dir, "Scissor_GSE97804_PND7_inputs.RData")
scissor_args <- list(
  bulk_dataset = bulk_p7,
  sc_dataset = sc,
  phenotype = phenotype,
  tag = c("RoomAir", "Hyperoxia"),
  alpha = c(0.05, 0.10, 0.20, 0.30, 0.50, 0.70),
  cutoff = 0.20,
  family = "binomial"
)
if (file.exists(scissor_input_file)) {

    scissor_args$Load_file <- scissor_input_file

} else {

    scissor_args$Save_file <- scissor_input_file

}
fit <- do.call(Scissor, scissor_args)

sc$scissor_class <- "Neutral"
sc$scissor_class[colnames(sc) %in% fit$Scissor_pos] <- "Scissor+"
sc$scissor_class[colnames(sc) %in% fit$Scissor_neg] <- "Scissor-"
sc$scissor_class <- factor(sc$scissor_class, levels = c("Scissor-", "Neutral", "Scissor+"))

cell_results <- data.frame(
  cell_id = colnames(sc),
  scissor_coefficient = fit$Coefs,
  scissor_class = as.character(sc$scissor_class),
  celltype = sc$celltype,
  group = sc$group,
  time = sc$time,
  orig_ident = sc$orig.ident,
  UMAP_1 = Embeddings(sc, "umap_scissor")[, 1],
  UMAP_2 = Embeddings(sc, "umap_scissor")[, 2],
  stringsAsFactors = FALSE
)
write.csv(cell_results, file.path(result_dir, "Scissor_GSE97804_PND7_cell_assignments.csv.gz"), row.names = FALSE)

message("[5/9] Summarizing cell-type enrichment")
all_types <- sort(unique(as.character(sc$celltype)))
calc_enrichment <- function(target_class) {

    out <- lapply(all_types, function(ct) {

        in_type <- sc$celltype == ct
        is_target <- sc$scissor_class == target_class
        a <- sum(in_type & is_target)
        b <- sum(in_type & !is_target)
        c <- sum(!in_type & is_target)
        d <- sum(!in_type & !is_target)
        ft <- fisher.test(matrix(c(a, b, c, d), nrow = 2, byrow = TRUE))
        data.frame(
          celltype = ct,
          target = target_class,
          n_celltype = sum(in_type),
          n_selected = a,
          fraction_selected = a / sum(in_type),
          odds_ratio = unname(ft$estimate),
          p_value = ft$p.value,
          stringsAsFactors = FALSE
        )

  })
    out <- rbindlist(out)
    out$fdr <- p.adjust(out$p_value, method = "BH")
    out$log2_odds_ratio <- log2(out$odds_ratio)
    as.data.frame(out)

}
enrichment <- rbind(calc_enrichment("Scissor+"), calc_enrichment("Scissor-"))
write.csv(enrichment, file.path(result_dir, "Scissor_celltype_enrichment.csv"), row.names = FALSE)

class_by_type <- as.data.frame(table(celltype = sc$celltype, scissor_class = sc$scissor_class))
class_by_type <- class_by_type[class_by_type$Freq > 0, ]
class_by_type <- merge(
  class_by_type,
  aggregate(Freq ~ celltype, class_by_type, sum, na.rm = TRUE),
  by = "celltype",
  suffixes = c("", "_celltype_total")
)
class_by_type$fraction_within_celltype <- class_by_type$Freq / class_by_type$Freq_celltype_total
write.csv(class_by_type, file.path(result_dir, "Scissor_class_by_celltype.csv"), row.names = FALSE)

message("[6/9] Scoring mechanistic programs")
gene_sets <- list(
  Oxidative_NRF2 = c("Nfe2l2", "Nqo1", "Hmox1", "Gclm", "Gclc", "Gsr", "Prdx1", "Prdx6", "Srxn1", "Sod2", "Cat"),
  Ferroptosis_iron = c("Hmox1", "Fth1", "Ftl1", "Slc7a11", "Gpx4", "Alox15", "Tfrc", "Acsl4", "Ncoa4", "Sat1"),
  TNF_NFkB = c("Nfkbia", "Tnfaip3", "Rel", "Rela", "Ccl2", "Cxcl1", "Icam1", "Tnf", "Il1b"),
  Senescence_SASP = c("Cdkn1a", "Cdkn2a", "Il6", "Ccl2", "Cxcl2", "Mmp3", "Serpine1", "Gdf15", "Igfbp7"),
  Epithelial_injury = c("Krt8", "Krt18", "Krt19", "Clu", "Lgals3", "Sfn", "Cldn4", "Cdkn1a"),
  ECM_remodelling = c("Col1a1", "Col1a2", "Col3a1", "Tnc", "Fn1", "Thbs1", "Postn", "Ctgf"),
  Vascular_integrity = c("Kdr", "Flt1", "Pecam1", "Emcn", "Eng", "Klf2", "Klf4", "Cdh5")
)
gene_sets <- lapply(gene_sets, intersect, y = rownames(sc))
gene_sets <- gene_sets[lengths(gene_sets) >= 3]
for (nm in names(gene_sets)) {

    sc <- AddModuleScore(sc, features = list(gene_sets[[nm]]), name = paste0(nm, "_"), assay = "RNA", seed = 20261021, search = FALSE)
    generated <- grep(paste0("^", nm, "_[0-9]+$"), colnames(sc[[]]), value = TRUE)
    sc[[paste0(nm, "_score")]] <- sc[[generated[1], drop = TRUE]]

}
score_cols <- paste0(names(gene_sets), "_score")
score_summary <- rbindlist(lapply(score_cols, function(nm) {

    x <- data.table(scissor_class = as.character(sc$scissor_class), score = sc[[nm, drop = TRUE]])
    x <- x[, .(mean = mean(score), median = median(score), sd = sd(score), n = .N), by = scissor_class]
    x[, program := sub("_score$", "", nm)]
    x[, .(program, scissor_class, mean, median, sd, n)]

}))
write.csv(score_summary, file.path(result_dir, "Scissor_program_score_summary.csv"), row.names = FALSE)

message("[7/9] Generating article-ready panels")
theme_pub <- theme_classic(base_size = 8) +
  theme(plot.title = element_text(size = 9, face = "bold"), axis.title = element_text(size = 8), axis.text = element_text(size = 7), legend.title = element_text(size = 7), legend.text = element_text(size = 6))
class_cols <- c("Scissor-" = "#2C7BB6", "Neutral" = "#D9D9D9", "Scissor+" = "#D7191C")

# A: study-design schematic
pA <- ggplot() +
  annotate("rect", xmin = 0.0, xmax = 2.4, ymin = 0.2, ymax = 1.2, fill = "#DCEAF7", colour = "#4C78A8") +
  annotate("rect", xmin = 3.2, xmax = 5.6, ymin = 0.2, ymax = 1.2, fill = "#E7F2E4", colour = "#59A14F") +
  annotate("rect", xmin = 6.4, xmax = 8.8, ymin = 0.2, ymax = 1.2, fill = "#FBE3E1", colour = "#E15759") +
  annotate("segment", x = 2.45, xend = 3.1, y = 0.7, yend = 0.7, arrow = arrow(length = grid::unit(0.12, "in")), colour = "#666666") +
  annotate("segment", x = 5.65, xend = 6.3, y = 0.7, yend = 0.7, arrow = arrow(length = grid::unit(0.12, "in")), colour = "#666666") +
  annotate("text", x = 1.2, y = 0.82, label = "GSE97804 bulk lung RNA-seq", size = 3.0, fontface = "bold") +
  annotate("text", x = 1.2, y = 0.51, label = "PND7: 5 room air + 5 hyperoxia", size = 2.6) +
  annotate("text", x = 4.4, y = 0.82, label = "P7 mouse lung scRNA-seq", size = 3.0, fontface = "bold") +
  annotate("text", x = 4.4, y = 0.51, label = "17,209 cells; 20 cell types", size = 2.6) +
  annotate("text", x = 7.6, y = 0.82, label = "Scissor phenotype linkage", size = 3.0, fontface = "bold") +
  annotate("text", x = 7.6, y = 0.51, label = "Hyperoxia-associated cells = Scissor+", size = 2.6) +
  coord_cartesian(xlim = c(-0.1, 8.9), ylim = c(0, 1.4), clip = "off") +
  labs(title = "A  Time- and tissue-matched analysis design") + theme_void(base_size = 8) + theme(plot.title = element_text(size = 9, face = "bold"))

# B: bulk PCA
bulk_log <- log2(bulk_p7 + 1)
vars <- apply(bulk_log, 1, var)
top_var <- names(sort(vars, decreasing = TRUE))[seq_len(min(3000, length(vars)))]
pc <- prcomp(t(bulk_log[top_var, , drop = FALSE]), center = TRUE, scale. = TRUE)
pc_df <- data.frame(sample = rownames(pc$x), PC1 = pc$x[, 1], PC2 = pc$x[, 2])
pc_df <- merge(pc_df, bulk_meta_p7, by = "sample", sort = FALSE)
ve <- round(100 * summary(pc)$importance[2, 1:2], 1)
pB <- ggplot(pc_df, aes(PC1, PC2, colour = oxygen, shape = sex, label = sample)) +
  geom_hline(yintercept = 0, colour = "#EEEEEE") + geom_vline(xintercept = 0, colour = "#EEEEEE") +
  geom_point(size = 3) + ggrepel::geom_text_repel(size = 2.2, max.overlaps = Inf) +
  scale_colour_manual(values = c("Room Air" = "#2C7BB6", "Hyperoxia" = "#D7191C")) +
  labs(title = "B  Bulk RNA-seq PCA", x = paste0("PC1 (", ve[1], "%)"), y = paste0("PC2 (", ve[2], "%)"), colour = "Oxygen", shape = "Sex") + theme_pub

# C: Scissor UMAP
umap_df <- cell_results[order(factor(cell_results$scissor_class, levels = c("Neutral", "Scissor-", "Scissor+"))), ]
pC <- ggplot(umap_df, aes(UMAP_1, UMAP_2, colour = scissor_class)) +
  geom_point(size = 0.16, alpha = 0.8) +
  scale_colour_manual(values = class_cols, breaks = c("Scissor-", "Neutral", "Scissor+")) +
  guides(colour = guide_legend(override.aes = list(size = 2.5, alpha = 1))) +
  labs(title = "C  Phenotype-associated single cells", colour = NULL) + theme_void(base_size = 8) + theme(plot.title = element_text(size = 9, face = "bold"), legend.text = element_text(size = 7))

# D: cell-type enrichment
enr_plot <- enrichment[is.finite(enrichment$log2_odds_ratio), ]
keep_types <- unique(enr_plot$celltype[order(-abs(enr_plot$log2_odds_ratio))][seq_len(min(16, length(unique(enr_plot$celltype))))])
enr_plot <- enr_plot[enr_plot$celltype %in% keep_types, ]
enr_plot$celltype <- factor(enr_plot$celltype, levels = rev(keep_types))
pD <- ggplot(enr_plot, aes(log2_odds_ratio, celltype, colour = target, size = -log10(pmax(fdr, 1e-300)))) +
  geom_vline(xintercept = 0, linetype = 2, colour = "#999999") +
  geom_point(alpha = 0.9) +
  scale_colour_manual(values = c("Scissor+" = "#D7191C", "Scissor-" = "#2C7BB6")) +
  scale_size_continuous(range = c(1.5, 5)) +
  labs(title = "D  Cell-type enrichment", x = "log2 odds ratio", y = NULL, colour = NULL, size = "-log10 FDR") + theme_pub

# E: selected fraction within each cell type
major_types <- names(sort(table(sc$celltype), decreasing = TRUE))[1:15]
frac_plot <- class_by_type[class_by_type$celltype %in% major_types, ]
frac_plot$celltype <- factor(frac_plot$celltype, levels = rev(major_types))
pE <- ggplot(frac_plot, aes(fraction_within_celltype, celltype, fill = scissor_class)) +
  geom_col(width = 0.78) +
  scale_fill_manual(values = class_cols) +
  scale_x_continuous(labels = scales::percent_format(accuracy = 1)) +
  labs(title = "E  Scissor class within major cell types", x = "Fraction of cells", y = NULL, fill = NULL) + theme_pub

# F: program score distributions (display a fixed, reproducible stratified sample)
score_df <- sc[[]][, c("scissor_class", score_cols), drop = FALSE]
score_df$cell_id <- rownames(score_df)
score_long <- melt(as.data.table(score_df), id.vars = c("cell_id", "scissor_class"), variable.name = "program", value.name = "score")
score_long$program <- sub("_score$", "", score_long$program)
set.seed(20261021)
score_long <- score_long[, .SD[sample(.N, min(.N, 2500))], by = .(program, scissor_class)]
pF <- ggplot(score_long, aes(scissor_class, score, fill = scissor_class)) +
  geom_violin(scale = "width", trim = TRUE, linewidth = 0.2) +
  stat_summary(fun = median, geom = "point", size = 0.55, colour = "black") +
  facet_wrap(~program, scales = "free_y", ncol = 3) +
  scale_fill_manual(values = class_cols) +
  labs(title = "F  Mechanistic programs", x = NULL, y = "Module score") +
  theme_pub + theme(legend.position = "none", axis.text.x = element_text(angle = 35, hjust = 1, size = 5.5), strip.text = element_text(size = 6.2))

# G: candidate-gene expression across Scissor classes
candidate_genes <- unique(c("Hmox1", "Fth1", "Tfrc", "Gpx4", "Slc7a11", "Srxn1", "Icam1", "Cdkn1a", "Gdf15", "Krt8", "Tnc", "Flt1"))
candidate_genes <- intersect(candidate_genes, rownames(sc))
pG <- DotPlot(sc, features = candidate_genes, group.by = "scissor_class", assay = "RNA", dot.scale = 5) +
  scale_colour_gradient2(low = "#2C7BB6", mid = "#F7F7F7", high = "#D7191C", midpoint = 0) +
  labs(title = "G  Candidate-gene expression", x = NULL, y = NULL, colour = "Scaled mean", size = "% detected") +
  theme_pub + theme(axis.text.x = element_text(angle = 45, hjust = 1))

# H: cell-type composition within each Scissor class
comp <- as.data.frame(table(scissor_class = sc$scissor_class, celltype = sc$celltype))
comp <- comp[comp$Freq > 0, ]
comp <- merge(comp, aggregate(Freq ~ scissor_class, comp, sum), by = "scissor_class", suffixes = c("", "_class_total"))
comp$fraction <- comp$Freq / comp$Freq_class_total
comp <- comp[comp$celltype %in% major_types, ]
comp$celltype <- factor(comp$celltype, levels = major_types)
pH <- ggplot(comp, aes(scissor_class, celltype, fill = fraction)) +
  geom_tile(colour = "white", linewidth = 0.25) +
  scale_fill_gradient(low = "#F7FBFF", high = "#08519C", labels = scales::percent_format(accuracy = 1)) +
  labs(title = "H  Cell-type composition of Scissor classes", x = NULL, y = NULL, fill = "Within-class\nfraction") + theme_pub

panel_list <- list(A = pA, B = pB, C = pC, D = pD, E = pE, F = pF, G = pG, H = pH)
for (nm in names(panel_list)) {

    ggsave(file.path(figure_dir, paste0("Panel_", nm, ".png")), panel_list[[nm]], width = ifelse(nm == "A", 8, 5.6), height = ifelse(nm == "A", 2.2, 4.3), dpi = 600, bg = "white")
    ggsave(file.path(figure_dir, paste0("Panel_", nm, ".pdf")), panel_list[[nm]], width = ifelse(nm == "A", 8, 5.6), height = ifelse(nm == "A", 2.2, 4.3), device = cairo_pdf, bg = "white")

}

combined <- pA / ((pB | pC) / (pD | pE) / (pF | pG) / pH) +
  plot_layout(heights = c(0.16, 1)) +
  plot_annotation(
    title = "Bulk phenotype-guided identification of hyperoxia-associated cells in neonatal mouse lung",
    subtitle = "GSE97804 PND7 bulk RNA-seq integrated with the time-matched P7 scBPD single-cell atlas",
    theme = theme(plot.title = element_text(size = 15, face = "bold"), plot.subtitle = element_text(size = 10))
  )
ggsave(file.path(figure_dir, "Figure_Scissor_GSE97804_PND7.png"), combined, width = 14, height = 18, dpi = 300, bg = "white")
ggsave(file.path(figure_dir, "Figure_Scissor_GSE97804_PND7.pdf"), combined, width = 14, height = 18, device = cairo_pdf, bg = "white")

message("[8/9] Saving portable result object and textual summary")
portable <- list(
  fit = fit,
  cells = cell_results,
  celltype_enrichment = enrichment,
  program_score_summary = score_summary,
  bulk_metadata = bulk_meta,
  input_qc = qc,
  parameters = list(
    bulk_dataset = "GSE97804",
    bulk_timepoint = "PND7",
    single_cell_object = "data/server/BPD/scBPD.rds",
    single_cell_timepoint = "P7",
    family = "binomial",
    phenotype_coding = c(RoomAir = 0, Hyperoxia = 1),
    alpha = fit$para$alpha,
    cutoff = 0.20,
    graph = "RNA_snn; k=20; PCA dims 1:30",
    seed = 20261021
  )
)
saveRDS(portable, file.path(result_dir, "Scissor_GSE97804_PND7_portable_results.rds"), compress = "xz")

class_counts <- sort(table(sc$scissor_class))
top_pos <- enrichment[enrichment$target == "Scissor+", ][order(-enrichment[enrichment$target == "Scissor+", "log2_odds_ratio"]), ]
top_neg <- enrichment[enrichment$target == "Scissor-", ][order(-enrichment[enrichment$target == "Scissor-", "log2_odds_ratio"]), ]
report <- c(
  "# Scissor integration report: GSE97804 PND7 bulk RNA-seq × P7 scBPD",
  "",
  "## Design",
  "",
  "- Primary bulk cohort: GSE97804 whole-lung RNA-seq at PND7.",
  "- Phenotype: room air (0, n=5) versus hyperoxia (1, n=5).",
  "- Single-cell reference: `data/server/BPD/scBPD.rds`, restricted to P7.",
  paste0("- Single cells: ", format(ncol(sc), big.mark = ","), "; shared genes: ", format(length(common_genes), big.mark = ","), "."),
  paste0("- Scissor: binomial family, alpha=", fit$para$alpha, ", RNA SNN graph rebuilt within P7 cells; the first model below the 20% selection cutoff was retained."),
  "",
  "## Cell selection",
  "",
  paste0("- Scissor+ (hyperoxia-associated): ", class_counts[["Scissor+"]], " cells."),
  paste0("- Scissor− (room-air-associated): ", class_counts[["Scissor-"]], " cells."),
  paste0("- Neutral: ", class_counts[["Neutral"]], " cells."),
  "",
  "## Strongest cell-type enrichments",
  "",
  "### Scissor+",
  paste0("- ", head(top_pos$celltype, 8), ": log2 OR=", sprintf("%.2f", head(top_pos$log2_odds_ratio, 8)), ", FDR=", format(head(top_pos$fdr, 8), digits = 3)),
  "",
  "### Scissor−",
  paste0("- ", head(top_neg$celltype, 8), ": log2 OR=", sprintf("%.2f", head(top_neg$log2_odds_ratio, 8)), ", FDR=", format(head(top_neg$fdr, 8), digits = 3)),
  "",
  "## Interpretation boundary",
  "",
  "Scissor identifies cells whose transcriptional states best track an external bulk phenotype. It does not prove lineage conversion, causality, or independent biological replication at the cell level. Cell-count Fisher tests describe computational enrichment only; the biological replicate is the bulk mouse, not an individual cell. PND21 samples were deliberately held out because the available single-cell atlas has no P21 timepoint.",
  ""
)
writeLines(report, file.path(result_dir, "SCISSOR_GSE97804_PND7_REPORT.md"))

capture.output(sessionInfo(), file = file.path(result_dir, "sessionInfo.txt"))
message("[9/9] Completed successfully")
cat(paste(report, collapse = "\n"), "\n")

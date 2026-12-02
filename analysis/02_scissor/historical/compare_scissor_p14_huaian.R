# Analysis: 02_scissor/historical
# Purpose: Original single-cohort and Huaian workflow, retained for provenance.
# Status: historical; do not replace the current P14 multicohort model. See docs/WORKFLOW.md before running.
# Execute from the repository root; data paths are documented in config/path_layout.json.

options(stringsAsFactors = FALSE, width = 180)
set.seed(20261022)
Sys.setenv(
  OMP_NUM_THREADS = "8",
  OPENBLAS_NUM_THREADS = "8",
  MKL_NUM_THREADS = "8"
)

suppressPackageStartupMessages({

    library(Seurat)
    library(data.table)
    library(ggplot2)
    library(ggrepel)
    library(patchwork)

})

root <- "data/server/BPD_HUAIAN/Scissor_BPD_P14_Huaian_20261021"
data_dir <- "data/server/BPD_HUAIAN/Scissor_BPD_20261021/data"
out_dir <- file.path(root, "comparison")
result_dir <- file.path(out_dir, "results")
figure_dir <- file.path(out_dir, "figures")
dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

public_file <- file.path(root, "public_p14", "results", "Scissor_GSE97804_all22_PublicP14_portable_results.rds")
huaian_file <- file.path(root, "huaian", "results", "Scissor_GSE97804_all22_Huaian_portable_results.rds")
stopifnot(file.exists(public_file), file.exists(huaian_file))

message("[1/7] Reading completed Scissor results")
pub <- readRDS(public_file)
hua <- readRDS(huaian_file)
pub_cells <- as.data.table(pub$cells)
hua_cells <- as.data.table(hua$cells)
pub_cells[, dataset := "Public P14"]
hua_cells[, dataset := "Huaian"]
all_cells <- rbindlist(list(pub_cells, hua_cells), fill = TRUE)

message("[2/7] Comparing broad cell-type enrichment")
pub_enr <- as.data.table(pub$celltype_enrichment)
hua_enr <- as.data.table(hua$celltype_enrichment)
pub_enr[, dataset := "Public P14"]
hua_enr[, dataset := "Huaian"]
all_enr <- rbindlist(list(pub_enr, hua_enr), fill = TRUE)
fwrite(all_enr, file.path(result_dir, "broad_celltype_enrichment_both_datasets.csv"))

concordance_long <- rbindlist(lapply(c("Scissor+", "Scissor-"), function(target_class) {

    x <- merge(
      pub_enr[target == target_class, .(celltype, public_log2_or = log2_odds_ratio_corrected)],
      hua_enr[target == target_class, .(celltype, huaian_log2_or = log2_odds_ratio_corrected)],
      by = "celltype"
    )
    x[, target := target_class]
    x

}))
fwrite(concordance_long, file.path(result_dir, "broad_celltype_log2OR_concordance.csv"))

concordance_summary <- concordance_long[, .(
  n_celltypes = .N,
  spearman_rho = cor(public_log2_or, huaian_log2_or, method = "spearman"),
  direction_concordance = mean(sign(public_log2_or) == sign(huaian_log2_or))
), by = target]
fwrite(concordance_summary, file.path(result_dir, "broad_celltype_concordance_summary.csv"))

message("[3/7] Calculating independent single-cell group validation")
sample_info <- unique(all_cells[, .(dataset, sample, group)])
sample_grid <- sample_info[, .(
  scissor_class = c("Scissor-", "Neutral", "Scissor+")
), by = .(dataset, sample, group)]
sample_counts <- all_cells[, .N, by = .(dataset, sample, group, scissor_class)]
sample_fractions <- merge(
  sample_grid,
  sample_counts,
  by = c("dataset", "sample", "group", "scissor_class"),
  all.x = TRUE
)
sample_fractions[is.na(N), N := 0L]
sample_fractions[, sample_total := sum(N), by = .(dataset, sample, group)]
sample_fractions[, fraction := N / sample_total]
fwrite(sample_fractions, file.path(result_dir, "scissor_class_sample_fractions_both_datasets.csv"))

group_tests <- sample_fractions[dataset == "Public P14", {

    n_norm <- uniqueN(sample[group == "Normoxia"])
    n_hyp <- uniqueN(sample[group == "Hyperoxia"])
    p <- if (n_norm >= 2 && n_hyp >= 2) wilcox.test(fraction ~ group, exact = FALSE)$p.value else NA_real_
    med_norm <- median(fraction[group == "Normoxia"])
    med_hyp <- median(fraction[group == "Hyperoxia"])
    .(
      n_normoxia_samples = n_norm,
      n_hyperoxia_samples = n_hyp,
      median_normoxia = med_norm,
      median_hyperoxia = med_hyp,
      median_difference = med_hyp - med_norm,
      wilcoxon_p = p
    )

}, by = scissor_class]
group_tests[, fdr := p.adjust(wilcoxon_p, "BH")]
fwrite(group_tests, file.path(result_dir, "public_P14_scRNA_group_validation.csv"))

message("[4/7] Mapping fine epithelial, fibroblast and myeloid states")
public_subtype_specs <- list(
  epithelial = list(
    path = "data/server/BPD/reannotation_20261011/advanced_analysis_p14/objects/BPD_EPI_P14_only_refined_v3.rds",
    column = "epithelial_subtype_v3"
  ),
  fibroblast = list(
    path = "data/server/BPD/reannotation_20261011/advanced_analysis_p14/objects/fibroblast_P14_only_v2.rds",
    column = "fibroblast_subtype_v2"
  ),
  myeloid = list(
    path = "data/server/BPD/reannotation_20261011/advanced_analysis_p14/objects/myeloid_P14_only_v2.rds",
    column = "myeloid_subtype_v2"
  )
)

public_fine <- rbindlist(lapply(names(public_subtype_specs), function(compartment) {

    spec <- public_subtype_specs[[compartment]]
    x <- readRDS(spec$path)
    subtype <- as.character(x[[spec$column, drop = TRUE]])
    ans <- data.table(cell_id = colnames(x), subtype = subtype, compartment = compartment)
    rm(x)
    invisible(gc())
    ans[!is.na(subtype) & subtype != ""]

}))
public_fine <- merge(public_fine, pub_cells[, .(cell_id, scissor_class, group, sample)], by = "cell_id")
public_fine[, dataset := "Public P14"]

huaian_fine <- rbindlist(list(
  hua_cells[!is.na(epithelial_subtype_v3), .(cell_id, subtype = epithelial_subtype_v3, scissor_class, group, sample)][, compartment := "epithelial"],
  hua_cells[!is.na(fibroblast_subtype_v2), .(cell_id, subtype = fibroblast_subtype_v2, scissor_class, group, sample)][, compartment := "fibroblast"],
  hua_cells[!is.na(myeloid_subtype_v2), .(cell_id, subtype = myeloid_subtype_v2, scissor_class, group, sample)][, compartment := "myeloid"]
), fill = TRUE)
huaian_fine[, dataset := "Huaian"]
fine_cells <- rbindlist(list(public_fine, huaian_fine), fill = TRUE)
fwrite(fine_cells, file.path(result_dir, "fine_subtype_scissor_cell_assignments.csv.gz"))

calc_fine_enrichment <- function(d, target_class) {

    subtype_levels <- sort(unique(d$subtype))
    rbindlist(lapply(subtype_levels, function(st) {

        in_subtype <- d$subtype == st
        is_target <- d$scissor_class == target_class
        a <- sum(in_subtype & is_target)
        b <- sum(in_subtype & !is_target)
        c <- sum(!in_subtype & is_target)
        dd <- sum(!in_subtype & !is_target)
        estimable <- sum(is_target) > 0L && sum(!is_target) > 0L
        corrected_or <- if (estimable) {

            ((a + 0.5) * (dd + 0.5)) / ((b + 0.5) * (c + 0.5))

    } else {

            NA_real_

    }
        p <- if (estimable) {

            fisher.test(matrix(c(a, b, c, dd), nrow = 2, byrow = TRUE))$p.value

    } else {

            NA_real_

    }
        data.table(
          subtype = st,
          target = target_class,
          n_subtype = sum(in_subtype),
          n_selected = a,
          fraction_selected = a / sum(in_subtype),
          odds_ratio_corrected = corrected_or,
          log2_odds_ratio_corrected = log2(corrected_or),
          p_value = p
        )

  }))

}

fine_enrichment <- fine_cells[, {

    z <- rbindlist(list(
      calc_fine_enrichment(.SD, "Scissor+"),
      calc_fine_enrichment(.SD, "Scissor-")
    ))
    z[, fdr := p.adjust(p_value, "BH")]
    z

}, by = .(dataset, compartment)]
fwrite(fine_enrichment, file.path(result_dir, "fine_subtype_scissor_enrichment.csv"))

message("[5/7] Comparing mechanistic programs")
pub_scores <- as.data.table(pub$program_score_summary)
hua_scores <- as.data.table(hua$program_score_summary)
pub_scores[, dataset := "Public P14"]
hua_scores[, dataset := "Huaian"]
all_scores <- rbindlist(list(pub_scores, hua_scores), fill = TRUE)
fwrite(all_scores, file.path(result_dir, "program_scores_both_datasets.csv"))
program_shift <- dcast(
  all_scores[scissor_class %in% c("Scissor+", "Scissor-")],
  dataset + program ~ scissor_class,
  value.var = "mean"
)
program_shift[, delta_pos_minus_neg := `Scissor+` - `Scissor-`]
fwrite(program_shift, file.path(result_dir, "program_shift_ScissorPos_minus_ScissorNeg.csv"))

message("[6/7] Reconstructing all-bulk PCA")
bulk_dt <- fread(file.path(data_dir, "GSE97804_expression.txt.gz"), showProgress = FALSE)
bulk_meta <- fread(file.path(root, "public_p14", "results", "GSE97804_all22_sample_metadata.csv"))
sample_cols <- bulk_meta$sample
bulk_dt <- bulk_dt[!is.na(GeneSymbol) & GeneSymbol != ""]
bulk_raw <- as.matrix(bulk_dt[, ..sample_cols])
storage.mode(bulk_raw) <- "double"
gene_symbols <- bulk_dt$GeneSymbol
gene_n <- as.numeric(table(gene_symbols)[unique(gene_symbols)])
names(gene_n) <- unique(gene_symbols)
bulk_sum <- rowsum(bulk_raw, group = gene_symbols, reorder = FALSE)
bulk_expr <- bulk_sum / gene_n[rownames(bulk_sum)]
bulk_log <- log2(bulk_expr + 1)
vars <- apply(bulk_log, 1, var)
top_var <- names(sort(vars, decreasing = TRUE))[seq_len(min(3000, length(vars)))]
pc <- prcomp(t(bulk_log[top_var, , drop = FALSE]), center = TRUE, scale. = TRUE)
pc_df <- data.table(sample = rownames(pc$x), PC1 = pc$x[, 1], PC2 = pc$x[, 2])
pc_df <- merge(pc_df, bulk_meta, by = "sample", sort = FALSE)
ve <- round(100 * summary(pc)$importance[2, 1:2], 1)
fwrite(pc_df, file.path(result_dir, "GSE97804_all22_PCA_coordinates.csv"))

message("[7/7] Generating integrated comparison figure")
theme_pub <- theme_classic(base_size = 8) +
  theme(
    plot.title = element_text(size = 9, face = "bold"),
    axis.title = element_text(size = 8),
    axis.text = element_text(size = 7),
    legend.title = element_text(size = 7),
    legend.text = element_text(size = 6),
    strip.text = element_text(size = 7, face = "bold")
  )
class_cols <- c("Scissor-" = "#2C7BB6", "Neutral" = "#D9D9D9", "Scissor+" = "#D7191C")
group_cols <- c("Normoxia" = "#2C7BB6", "Hyperoxia" = "#D7191C")

pA <- ggplot() +
  annotate("rect", xmin = 0, xmax = 2.6, ymin = 0.2, ymax = 1.2, fill = "#DCEAF7", colour = "#4C78A8") +
  annotate("rect", xmin = 3.3, xmax = 5.9, ymin = 0.2, ymax = 1.2, fill = "#E7F2E4", colour = "#59A14F") +
  annotate("rect", xmin = 6.6, xmax = 9.2, ymin = 0.2, ymax = 1.2, fill = "#FBE3E1", colour = "#E15759") +
  annotate("segment", x = 2.65, xend = 3.2, y = 0.7, yend = 0.7, arrow = arrow(length = grid::unit(0.10, "in"))) +
  annotate("segment", x = 5.95, xend = 6.5, y = 0.7, yend = 0.7, arrow = arrow(length = grid::unit(0.10, "in"))) +
  annotate("text", x = 1.3, y = 0.84, label = "GSE97804 bulk phenotype", fontface = "bold", size = 3.0) +
  annotate("text", x = 1.3, y = 0.52, label = "PND7 + PND21; 11 vs 11", size = 2.5) +
  annotate("text", x = 4.6, y = 0.84, label = "Two independent scRNA objects", fontface = "bold", size = 3.0) +
  annotate("text", x = 4.6, y = 0.52, label = "Public P14 + Huaian", size = 2.5) +
  annotate("text", x = 7.9, y = 0.84, label = "Cross-object Scissor replication", fontface = "bold", size = 3.0) +
  annotate("text", x = 7.9, y = 0.52, label = "Broad types + fine states + programs", size = 2.5) +
  coord_cartesian(xlim = c(-0.1, 9.3), ylim = c(0, 1.4), clip = "off") +
  labs(title = "A  Phenotype-guided cross-object design") +
  theme_void(base_size = 8) + theme(plot.title = element_text(size = 9, face = "bold"))

pB <- ggplot(pc_df, aes(PC1, PC2, colour = oxygen, shape = day)) +
  geom_hline(yintercept = 0, colour = "#EEEEEE") + geom_vline(xintercept = 0, colour = "#EEEEEE") +
  geom_point(size = 2.4) +
  scale_colour_manual(values = c("Room Air" = "#2C7BB6", "Hyperoxia" = "#D7191C")) +
  labs(
    title = "B  GSE97804 all-sample PCA",
    x = paste0("PC1 (", ve[1], "%)"), y = paste0("PC2 (", ve[2], "%)"),
    colour = "Oxygen", shape = "Age"
  ) + theme_pub

make_umap <- function(d, title, point_size) {

    z <- copy(d)
    z[, draw_order := factor(scissor_class, levels = c("Neutral", "Scissor-", "Scissor+"))]
    setorder(z, draw_order)
    ggplot(z, aes(UMAP_1, UMAP_2, colour = scissor_class)) +
      geom_point(size = point_size, alpha = 0.78) +
      scale_colour_manual(values = class_cols, breaks = c("Scissor-", "Neutral", "Scissor+")) +
      guides(colour = guide_legend(override.aes = list(size = 2.5, alpha = 1))) +
      labs(title = title, colour = NULL) +
      theme_void(base_size = 8) + theme(plot.title = element_text(size = 9, face = "bold"))

}
pC <- make_umap(pub_cells, "C  Integrated public P14", 0.07)
pD <- make_umap(hua_cells, "D  Huaian validation", 0.16)

concordance_long[, label_flag := abs(public_log2_or) + abs(huaian_log2_or) >= quantile(abs(public_log2_or) + abs(huaian_log2_or), 0.70)]
pE <- ggplot(concordance_long, aes(public_log2_or, huaian_log2_or, colour = target)) +
  geom_hline(yintercept = 0, linetype = 3, colour = "#AAAAAA") +
  geom_vline(xintercept = 0, linetype = 3, colour = "#AAAAAA") +
  geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "#777777") +
  geom_point(size = 2.1) +
  geom_text_repel(data = concordance_long[label_flag == TRUE], aes(label = celltype), size = 2.2, max.overlaps = Inf) +
  facet_wrap(~target, scales = "free") +
  scale_colour_manual(values = c("Scissor+" = "#D7191C", "Scissor-" = "#2C7BB6")) +
  labs(title = "E  Broad cell-type enrichment concordance", x = "Public P14 corrected log2 OR", y = "Huaian corrected log2 OR", colour = NULL) +
  theme_pub + theme(legend.position = "none")

pF <- ggplot(sample_fractions, aes(group, fraction, colour = group)) +
  geom_boxplot(outlier.shape = NA, width = 0.55, alpha = 0.12) +
  geom_point(position = position_jitter(width = 0.08), size = 1.8) +
  facet_grid(dataset ~ scissor_class, scales = "free_y") +
  scale_colour_manual(values = group_cols) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 0.1)) +
  labs(title = "F  Independent scRNA group validation", x = NULL, y = "Within-sample fraction", colour = NULL) +
  theme_pub + theme(axis.text.x = element_text(angle = 30, hjust = 1), legend.position = "none")

pG <- ggplot(program_shift, aes(dataset, program, fill = delta_pos_minus_neg)) +
  geom_tile(colour = "white") +
  geom_text(aes(label = sprintf("%.2f", delta_pos_minus_neg)), size = 2.2) +
  scale_fill_gradient2(low = "#2C7BB6", mid = "white", high = "#D7191C", midpoint = 0) +
  labs(title = "G  Scissor+ minus Scissor- program shift", x = NULL, y = NULL, fill = "Δ mean") + theme_pub

fine_plot <- fine_enrichment[
  target == "Scissor+" & !is.na(log2_odds_ratio_corrected) & !is.na(fdr)
]
fine_plot[, rank_score := abs(log2_odds_ratio_corrected)]
fine_keep <- fine_plot[, head(.SD[order(-rank_score)], 5), by = .(dataset, compartment)]
fine_plot <- unique(fine_keep, by = c("dataset", "compartment", "subtype"))
fine_plot[, subtype := factor(subtype, levels = rev(unique(subtype[order(compartment, log2_odds_ratio_corrected)])))]
pH <- ggplot(fine_plot, aes(log2_odds_ratio_corrected, subtype, colour = dataset, size = -log10(pmax(fdr, 1e-300)))) +
  geom_vline(xintercept = 0, linetype = 2, colour = "#999999") +
  geom_point(alpha = 0.9) +
  facet_wrap(~compartment, scales = "free_y", ncol = 3) +
  scale_colour_manual(values = c("Public P14" = "#7B3294", "Huaian" = "#008837")) +
  scale_size_continuous(range = c(1.2, 4.6)) +
  labs(title = "H  Fine-state enrichment among Scissor+ cells", x = "Corrected log2 odds ratio", y = NULL, colour = NULL, size = "-log10 FDR") + theme_pub

combined <- pA / ((pB | pC | pD) / (pE | pF) / (pG | pH)) +
  plot_layout(heights = c(0.15, 1)) +
  plot_annotation(
    title = "Phenotype-guided Scissor analysis replicated across integrated public P14 and Huaian single-cell lungs",
    subtitle = "External GSE97804 oxygen phenotype mapped independently to two single-cell objects",
    theme = theme(plot.title = element_text(size = 14, face = "bold"), plot.subtitle = element_text(size = 9))
  )

ggsave(file.path(figure_dir, "Figure_Scissor_PublicP14_Huaian_Integrated.png"), combined, width = 17, height = 17, dpi = 300, bg = "white")
ggsave(file.path(figure_dir, "Figure_Scissor_PublicP14_Huaian_Integrated.pdf"), combined, width = 17, height = 17, device = cairo_pdf, bg = "white")

panels <- list(A = pA, B = pB, C = pC, D = pD, E = pE, F = pF, G = pG, H = pH)
for (nm in names(panels)) {

    ggsave(file.path(figure_dir, paste0("Panel_", nm, ".png")), panels[[nm]], width = ifelse(nm == "A", 9, 6.5), height = ifelse(nm == "A", 2.2, 5.0), dpi = 600, bg = "white")
    ggsave(file.path(figure_dir, paste0("Panel_", nm, ".pdf")), panels[[nm]], width = ifelse(nm == "A", 9, 6.5), height = ifelse(nm == "A", 2.2, 5.0), device = cairo_pdf, bg = "white")

}

summary_lines <- c(
  "# Integrated Scissor comparison: public P14 and Huaian",
  "",
  "## Broad cell-type concordance",
  "",
  paste0("- ", concordance_summary$target, ": Spearman rho = ", sprintf("%.3f", concordance_summary$spearman_rho), "; direction concordance = ", sprintf("%.1f%%", 100 * concordance_summary$direction_concordance), "."),
  "",
  "## Public P14 single-cell group validation",
  "",
  paste0("- ", group_tests$scissor_class, ": Hyperoxia minus Normoxia median sample fraction = ", sprintf("%.4f", group_tests$median_difference), "; Wilcoxon P = ", format(group_tests$wilcoxon_p, digits = 3), "; FDR = ", format(group_tests$fdr, digits = 3), "."),
  "",
  "Huaian has one sample per group; its group fractions are descriptive only. Scissor cell-level Fisher tests are computational enrichment and not biological-replicate inference.",
  ""
)
writeLines(summary_lines, file.path(result_dir, "SCISSOR_PUBLIC_P14_HUAIAN_COMPARISON.md"))
capture.output(sessionInfo(), file = file.path(result_dir, "sessionInfo.txt"))
cat(paste(summary_lines, collapse = "\n"), "\n")

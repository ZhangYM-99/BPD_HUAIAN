# Analysis: 02_scissor
# Purpose: P14 full-atlas / epithelial phenotype association and sensitivity.
# Status: retained. See docs/WORKFLOW.md before running.
# Execute from the repository root; data paths are documented in config/path_layout.json.

set.seed(20261023)
Sys.setenv(OMP_NUM_THREADS = "8", OPENBLAS_NUM_THREADS = "8", MKL_NUM_THREADS = "8")

suppressPackageStartupMessages({

    library(Seurat)
    library(Scissor)
    library(Matrix)
    library(data.table)
    library(ggplot2)
    library(patchwork)

})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L || !args[1] %in% c("full", "epithelial")) {

    stop("Usage: Rscript run_multicohort_scissor.R <full|epithelial>")

}
dataset_key <- args[1]

root <- "data/server/BPD_HUAIAN/Scissor_BPD_multicohort_PublicP14_20261023"
bulk_file <- file.path(root, "processed/BPD_multicohort_RNAseq_8contrasts_94samples.rds")
config <- switch(dataset_key,
  full = list(
    object_path = "data/server/BPD/reannotation_20261011/advanced_analysis_p14/objects/scBPD_P14_only.rds",
    label = "Integrated public P14: all lung cells",
    primary_col = "celltype_reviewed",
    fine_col = NA_character_,
    reduction = "harmony",
    umap = "umap"
  ),
  epithelial = list(
    object_path = "data/server/BPD/reannotation_20261011/advanced_analysis_p14/objects/BPD_EPI_P14_only_refined_v3.rds",
    label = "Public P14: refined alveolar epithelial object",
    primary_col = "epithelial_subtype_v3",
    fine_col = "epithelial_subtype_reviewed",
    reduction = "harmony",
    umap = "umap"
  )
)

dataset_dir <- file.path(root, dataset_key)
result_dir <- file.path(dataset_dir, "results")
figure_dir <- file.path(dataset_dir, "figures")
dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

message("[1/7] Loading harmonized multi-cohort bulk phenotype")
b <- readRDS(bulk_file)
bulk_expr <- b$bulk_expr
phenotype <- b$phenotype[colnames(bulk_expr)]
stopifnot(length(phenotype) == 94L, sum(phenotype == 0) == 47L,
          sum(phenotype == 1) == 47L, all(is.finite(bulk_expr)))

message("[2/7] Loading ", config$label)
sc <- readRDS(config$object_path)
DefaultAssay(sc) <- "RNA"
stopifnot(config$primary_col %in% colnames(sc[[]]), config$reduction %in% Reductions(sc),
          config$umap %in% Reductions(sc))
primary_label <- as.character(sc[[config$primary_col, drop = TRUE]])
stopifnot(!anyNA(primary_label))

message("[3/7] Rebuilding object-specific RNA SNN graph")
n_dims <- min(30L, ncol(Embeddings(sc, config$reduction)))
sc <- FindNeighbors(sc, reduction = config$reduction, dims = seq_len(n_dims), k.param = 20,
                    graph.name = c("RNA_nn", "RNA_snn"), verbose = FALSE)
stopifnot("RNA_snn" %in% names(sc@graphs), nrow(sc@graphs$RNA_snn) == ncol(sc))

common_genes <- intersect(rownames(bulk_expr), rownames(sc))
if (length(common_genes) < 8000L) stop("Too few common genes: ", length(common_genes))
qc <- data.frame(
  metric = c("bulk_studies", "bulk_contrasts", "bulk_samples", "bulk_controls", "bulk_cases",
             "bulk_genes", "single_cells", "single_cell_genes", "common_genes", "annotation_types"),
  value = c(6, 8, length(phenotype), sum(phenotype == 0), sum(phenotype == 1), nrow(bulk_expr),
            ncol(sc), nrow(sc), length(common_genes), length(unique(primary_label)))
)
write.csv(qc, file.path(result_dir, "input_qc_summary.csv"), row.names = FALSE)

message("[4/7] Running multi-cohort phenotype-guided Scissor")
input_file <- file.path(result_dir, paste0("Scissor_multicohort_", dataset_key, "_inputs.RData"))
fit <- Scissor(
  bulk_dataset = bulk_expr,
  sc_dataset = sc,
  phenotype = phenotype,
  tag = c("Room air", "Hyperoxia/BPD"),
  alpha = c(0.20, 0.30, 0.50, 0.70, 0.90),
  cutoff = 0.20,
  family = "binomial",
  Save_file = input_file
)

scissor_class <- rep("Neutral", ncol(sc))
 names(scissor_class) <- colnames(sc)
scissor_class[fit$Scissor_pos] <- "Scissor+"
scissor_class[fit$Scissor_neg] <- "Scissor-"
scissor_class <- factor(scissor_class, levels = c("Scissor-", "Neutral", "Scissor+"))

um <- Embeddings(sc, config$umap)
cell_results <- data.frame(
  cell_id = colnames(sc),
  scissor_coefficient = fit$Coefs,
  scissor_class = as.character(scissor_class),
  primary_label = primary_label,
  original_celltype = as.character(sc$celltype),
  group = as.character(sc$group),
  sample = as.character(sc$orig.ident),
  UMAP_1 = um[, 1], UMAP_2 = um[, 2],
  stringsAsFactors = FALSE
)
if (!is.na(config$fine_col)) cell_results$fine_label <- as.character(sc[[config$fine_col, drop = TRUE]])

if (dataset_key == "full") {

    epithelial <- c("AT1", "AT2", "Transitional AT2", "Club", "Ciliated")
    myeloid <- c("Neutrophil", "Monocyte/Macrophage", "Alveolar macrophage", "Dendritic cell", "Mast/Basophil")
    lymphoid <- c("B cell", "T cell", "NK cell")
    endothelial <- c("Vascular endothelial", "Lymphatic endothelial")
    cell_results$compartment <- ifelse(cell_results$primary_label %in% epithelial, "Epithelial",
      ifelse(cell_results$primary_label %in% myeloid, "Myeloid",
        ifelse(cell_results$primary_label %in% lymphoid, "Lymphoid",
          ifelse(cell_results$primary_label %in% endothelial, "Endothelial", "Mesenchymal"))))

} else {

    cell_results$compartment <- "Epithelial"

}

enrichment_table <- function(labels, target_class, label_name) {

    labels <- as.character(labels)
    lev <- sort(unique(labels))
    target <- cell_results$scissor_class == target_class
    out <- lapply(lev, function(z) {

        inside <- labels == z
        a <- sum(inside & target)
     b0 <- sum(inside & !target)
        c0 <- sum(!inside & target)
     d <- sum(!inside & !target)
        ft <- fisher.test(matrix(c(a, b0, c0, d), nrow = 2, byrow = TRUE))
        cor_or <- ((a + 0.5) * (d + 0.5)) / ((b0 + 0.5) * (c0 + 0.5))
        data.frame(label_level = label_name, label = z, target = target_class,
          n_cells = sum(inside), n_selected = a, fraction_selected = a / sum(inside),
          odds_ratio = unname(ft$estimate), odds_ratio_corrected = cor_or,
          log2_odds_ratio_corrected = log2(cor_or), p_value = ft$p.value,
          stringsAsFactors = FALSE)

  })
    x <- rbindlist(out)
   x$fdr <- p.adjust(x$p_value, method = "BH")
   as.data.frame(x)

}

message("[5/7] Computing complete, untruncated annotation statistics")
enrich <- rbind(
  enrichment_table(cell_results$primary_label, "Scissor+", "primary"),
  enrichment_table(cell_results$primary_label, "Scissor-", "primary"),
  enrichment_table(cell_results$compartment, "Scissor+", "compartment"),
  enrichment_table(cell_results$compartment, "Scissor-", "compartment")
)
if ("fine_label" %in% colnames(cell_results)) {

    enrich <- rbind(enrich,
      enrichment_table(cell_results$fine_label, "Scissor+", "fine"),
      enrichment_table(cell_results$fine_label, "Scissor-", "fine"))

}

complete_class_table <- function(labels, label_level) {

    lev <- sort(unique(as.character(labels)))
    z <- expand.grid(label = lev, scissor_class = c("Scissor-", "Neutral", "Scissor+"),
                     stringsAsFactors = FALSE)
    obs <- as.data.frame(table(label = as.character(labels), scissor_class = cell_results$scissor_class),
                         stringsAsFactors = FALSE)
    z <- merge(z, obs, by = c("label", "scissor_class"), all.x = TRUE)
    z$Freq[is.na(z$Freq)] <- 0
    totals <- aggregate(Freq ~ label, z, sum)
    z <- merge(z, totals, by = "label", suffixes = c("", "_total"))
    z$fraction <- z$Freq / z$Freq_total
    z$label_level <- label_level
    z

}
class_table <- rbind(
  complete_class_table(cell_results$primary_label, "primary"),
  complete_class_table(cell_results$compartment, "compartment")
)
if ("fine_label" %in% colnames(cell_results)) {

    class_table <- rbind(class_table, complete_class_table(cell_results$fine_label, "fine"))

}
stopifnot(sum(class_table$Freq[class_table$label_level == "primary"]) == nrow(cell_results))

write.csv(enrich, file.path(result_dir, "Scissor_complete_annotation_enrichment.csv"), row.names = FALSE)
write.csv(class_table, file.path(result_dir, "Scissor_complete_class_by_annotation.csv"), row.names = FALSE)
fwrite(cell_results, file.path(result_dir, paste0("Scissor_multicohort_", dataset_key, "_cell_assignments.csv.gz")))

message("[6/7] Creating consistency-safe figures from the same cell table")
class_cols <- c("Scissor-" = "#2C7BB6", "Neutral" = "#D9D9D9", "Scissor+" = "#D7191C")
plot_df <- cell_results[order(factor(cell_results$scissor_class,
                                    levels = c("Neutral", "Scissor-", "Scissor+"))), ]
cc <- table(cell_results$scissor_class)
pA <- ggplot(plot_df, aes(UMAP_1, UMAP_2, colour = scissor_class)) +
  geom_point(size = if (nrow(plot_df) > 50000) 0.08 else 0.18, alpha = 0.78) +
  scale_colour_manual(values = class_cols, breaks = c("Scissor-", "Neutral", "Scissor+")) +
  guides(colour = guide_legend(override.aes = list(size = 2.4, alpha = 1))) +
  coord_equal() + theme_void(base_size = 10) +
  labs(title = "A  Scissor status on UMAP", colour = NULL,
       subtitle = sprintf("Scissor+ %s | Scissor- %s | Neutral %s",
         format(cc[["Scissor+"]], big.mark = ","), format(cc[["Scissor-"]], big.mark = ","),
         format(cc[["Neutral"]], big.mark = ","))) +
  theme(legend.position = "bottom", plot.title = element_text(face = "bold"))

tab_primary <- class_table[class_table$label_level == "primary" & class_table$scissor_class != "Neutral", ]
ord <- enrich$label[enrich$label_level == "primary" & enrich$target == "Scissor+"][
  order(enrich$log2_odds_ratio_corrected[enrich$label_level == "primary" & enrich$target == "Scissor+"])]
tab_primary$label <- factor(tab_primary$label, levels = unique(ord))
pB <- ggplot(tab_primary, aes(label, 100 * fraction, fill = scissor_class)) +
  geom_col(position = position_dodge(width = 0.78), width = 0.7) + coord_flip() +
  scale_fill_manual(values = class_cols[c("Scissor-", "Scissor+")]) +
  labs(title = sprintf("B  Selected fraction in all %d annotated types", length(unique(primary_label))),
       subtitle = "No top-N filtering; values use the same cell table as panel A",
       x = NULL, y = "Cells selected (%)", fill = NULL) +
  theme_bw(base_size = 9) + theme(panel.grid.minor = element_blank(), legend.position = "top")

er <- enrich[enrich$label_level == "primary", ]
er$label <- factor(er$label, levels = unique(ord))
pC <- ggplot(er, aes(label, log2_odds_ratio_corrected, colour = target, size = -log10(pmax(fdr, 1e-300)))) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey60") + geom_point(alpha = 0.9) +
  coord_flip() + scale_colour_manual(values = class_cols[c("Scissor-", "Scissor+")]) +
  labs(title = "C  Complete cell-type enrichment", x = NULL, y = "log2 corrected odds ratio",
       colour = NULL, size = expression(-log[10](FDR))) +
  theme_bw(base_size = 9) + theme(panel.grid.minor = element_blank(), legend.position = "top")

cent <- aggregate(cbind(UMAP_1, UMAP_2) ~ primary_label, cell_results, median)
palette <- setNames(hcl.colors(length(unique(primary_label)), "Dynamic"), sort(unique(primary_label)))
pD <- ggplot(cell_results, aes(UMAP_1, UMAP_2, colour = primary_label)) +
  geom_point(size = if (nrow(cell_results) > 50000) 0.07 else 0.16, alpha = 0.55) +
  geom_label(data = cent, aes(label = primary_label), size = if (nrow(cent) > 10) 2 else 2.7,
             label.size = 0.12, fill = scales::alpha("white", 0.72), show.legend = FALSE) +
  scale_colour_manual(values = palette) + coord_equal() + theme_void(base_size = 9) +
  labs(title = "D  Annotation map used by panels B-C", colour = NULL) +
  theme(legend.position = if (length(palette) <= 6) "bottom" else "none",
        plot.title = element_text(face = "bold"))

tab_comp <- class_table[class_table$label_level == "compartment" & class_table$scissor_class != "Neutral", ]
pE <- ggplot(tab_comp, aes(label, Freq, fill = scissor_class)) +
  geom_col(position = "dodge") +
  scale_fill_manual(values = class_cols[c("Scissor-", "Scissor+")]) +
  labs(title = "E  Selected counts by lung compartment", x = NULL, y = "Selected cells", fill = NULL) +
  theme_bw(base_size = 9) + theme(axis.text.x = element_text(angle = 25, hjust = 1),
                                  panel.grid.minor = element_blank(), legend.position = "top")

if ("fine_label" %in% colnames(cell_results)) {

    tab_fine <- class_table[class_table$label_level == "fine" & class_table$scissor_class != "Neutral", ]
    ep <- enrich[enrich$label_level == "fine" & enrich$target == "Scissor+", ]
    fine_ord <- ep$label[order(ep$log2_odds_ratio_corrected)]
    tab_fine$label <- factor(tab_fine$label, levels = fine_ord)
    pF <- ggplot(tab_fine, aes(label, 100 * fraction, fill = scissor_class)) +
      geom_col(position = "dodge") + coord_flip() +
      scale_fill_manual(values = class_cols[c("Scissor-", "Scissor+")]) +
      labs(title = "F  All 13 refined epithelial states", x = NULL, y = "Cells selected (%)", fill = NULL) +
      theme_bw(base_size = 9) + theme(panel.grid.minor = element_blank(), legend.position = "top")

} else {

    coef_sum <- aggregate(scissor_coefficient ~ primary_label, cell_results,
      function(z) c(mean = mean(z), nonzero = mean(z != 0)))
    coef_sum <- data.frame(primary_label = coef_sum$primary_label,
                           mean = coef_sum$scissor_coefficient[, "mean"],
                           nonzero = coef_sum$scissor_coefficient[, "nonzero"])
    pF <- ggplot(coef_sum, aes(reorder(primary_label, mean), mean, size = nonzero)) +
      geom_hline(yintercept = 0, linetype = 2, colour = "grey60") + geom_point(colour = "#6A3D9A") +
      coord_flip() + labs(title = "F  Mean Scissor coefficient", x = NULL, y = "Mean coefficient",
                          size = "Non-zero fraction") +
      theme_bw(base_size = 9) + theme(panel.grid.minor = element_blank())

}

fig <- (pA | pB) / (pC | pD) / (pE | pF) +
  plot_annotation(
    title = paste0("Multi-cohort BPD Scissor: ", config$label),
    subtitle = sprintf("6 studies | 8 independent contrasts | 94 bulk samples (47 hyperoxia/BPD, 47 room-air) | alpha %.2f | %s common genes",
      fit$para$alpha, format(length(common_genes), big.mark = ","))
  )
ggsave(file.path(figure_dir, paste0("Figure_Scissor_multicohort_", dataset_key, ".png")),
       fig, width = 16, height = 19, dpi = 300, bg = "white")
ggsave(file.path(figure_dir, paste0("Figure_Scissor_multicohort_", dataset_key, ".pdf")),
       fig, width = 16, height = 19, device = cairo_pdf, bg = "white")

message("[7/7] Saving portable result")
portable <- list(
  dataset_key = dataset_key, dataset_label = config$label,
  method = list(studies = 6L, contrasts = 8L, bulk_samples = 94L, controls = 47L, cases = 47L,
    family = "binomial", alpha = fit$para$alpha, lambda = fit$para$lambda,
    cutoff = 0.20, batch_correction = b$preparation$batch_correction,
    common_genes = length(common_genes)),
  counts = as.list(cc), cell_results = cell_results,
  enrichment = enrich, class_by_annotation = class_table,
  bulk_manifest = b$manifest, bulk_sample_metadata = b$sample_metadata
)
saveRDS(portable, file.path(result_dir, paste0("Scissor_multicohort_", dataset_key, "_portable_results.rds")), compress = "xz")

summary_lines <- c(
  paste0("Dataset: ", config$label),
  "Bulk phenotype: 6 studies, 8 contrasts, 94 samples (47 case, 47 control)",
  paste0("Selected alpha: ", fit$para$alpha),
  paste0("Common genes: ", length(common_genes)),
  paste0("Scissor+: ", cc[["Scissor+"]]),
  paste0("Scissor-: ", cc[["Scissor-"]]),
  paste0("Neutral: ", cc[["Neutral"]]),
  paste0("All primary annotation types shown: ", length(unique(primary_label)))
)
writeLines(summary_lines, file.path(result_dir, "RUN_SUMMARY.txt"))
cat(paste(summary_lines, collapse = "\n"), "\n")

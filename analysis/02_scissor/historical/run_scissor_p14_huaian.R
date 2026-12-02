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

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L || !args[1] %in% c("public_p14", "huaian")) {

    stop("Usage: Rscript run_scissor_p14_huaian.R <public_p14|huaian>")

}
dataset_key <- args[1]

config <- switch(
  dataset_key,
  public_p14 = list(
    object_path = "data/server/BPD/reannotation_20261011/advanced_analysis_p14/objects/scBPD_P14_only.rds",
    dataset_label = "Integrated public P14",
    file_tag = "PublicP14",
    celltype_col = "celltype_reviewed",
    sample_col = "orig.ident",
    group_col = "group",
    neighbor_reduction = "harmony",
    umap_reduction = "umap"
  ),
  huaian = list(
    object_path = "data/server/BPD/reannotation_20261011/review_v3_refined/huaian_new_refined_v3.rds",
    dataset_label = "Huaian validation",
    file_tag = "Huaian",
    celltype_col = "broad_predicted",
    sample_col = "orig.ident",
    group_col = "group",
    neighbor_reduction = "pca",
    umap_reduction = "umap"
  )
)

root <- "data/server/BPD_HUAIAN/Scissor_BPD_P14_Huaian_20261021"
data_dir <- "data/server/BPD_HUAIAN/Scissor_BPD_20261021/data"
dataset_dir <- file.path(root, dataset_key)
result_dir <- file.path(dataset_dir, "results")
figure_dir <- file.path(dataset_dir, "figures")
dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

message("[1/8] Reading all GSE97804 PND7 and PND21 bulk samples")
bulk_file <- file.path(data_dir, "GSE97804_expression.txt.gz")
meta_file <- file.path(data_dir, "GSE97804_series_matrix.txt.gz")
stopifnot(file.exists(bulk_file), file.exists(meta_file), file.exists(config$object_path))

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
bulk_meta$phenotype <- ifelse(bulk_meta$oxygen == "Hyperoxia", 1L, 0L)
bulk_design_table <- table(bulk_meta$day, bulk_meta$phenotype)
stopifnot(
  nrow(bulk_meta) == 22L,
  bulk_design_table["PND7", "0"] == 5L,
  bulk_design_table["PND7", "1"] == 5L,
  bulk_design_table["PND21", "0"] == 6L,
  bulk_design_table["PND21", "1"] == 6L
)
write.csv(bulk_meta, file.path(result_dir, "GSE97804_all22_sample_metadata.csv"), row.names = FALSE)

bulk_dt <- bulk_dt[!is.na(GeneSymbol) & GeneSymbol != ""]
bulk_raw <- as.matrix(bulk_dt[, ..sample_cols])
storage.mode(bulk_raw) <- "double"
gene_symbols <- bulk_dt$GeneSymbol
gene_n <- as.numeric(table(gene_symbols)[unique(gene_symbols)])
names(gene_n) <- unique(gene_symbols)
bulk_sum <- rowsum(bulk_raw, group = gene_symbols, reorder = FALSE)
bulk_expr <- bulk_sum / gene_n[rownames(bulk_sum)]
bulk_expr <- bulk_expr[, bulk_meta$sample, drop = FALSE]

message("[2/8] Loading ", config$dataset_label, " object")
sc <- readRDS(config$object_path)
DefaultAssay(sc) <- "RNA"
stopifnot(
  config$celltype_col %in% colnames(sc[[]]),
  config$sample_col %in% colnames(sc[[]]),
  config$group_col %in% colnames(sc[[]]),
  config$neighbor_reduction %in% Reductions(sc),
  config$umap_reduction %in% Reductions(sc)
)
sc$scissor_celltype <- as.character(sc[[config$celltype_col, drop = TRUE]])
sc$scissor_group <- as.character(sc[[config$group_col, drop = TRUE]])
sc$scissor_sample <- as.character(sc[[config$sample_col, drop = TRUE]])
stopifnot(!anyNA(sc$scissor_celltype), !anyNA(sc$scissor_group), !anyNA(sc$scissor_sample))

message("[3/8] Rebuilding a dataset-specific RNA SNN graph from ", config$neighbor_reduction)
n_dims <- min(30L, ncol(Embeddings(sc, config$neighbor_reduction)))
sc <- FindNeighbors(
  sc,
  reduction = config$neighbor_reduction,
  dims = seq_len(n_dims),
  k.param = 20,
  graph.name = c("RNA_nn", "RNA_snn"),
  verbose = FALSE
)
stopifnot("RNA_snn" %in% names(sc@graphs), nrow(sc@graphs$RNA_snn) == ncol(sc))

common_genes <- intersect(rownames(bulk_expr), rownames(sc))
qc <- data.frame(
  metric = c(
    "bulk_samples", "bulk_PND7", "bulk_PND21", "room_air_samples",
    "hyperoxia_samples", "single_cells", "single_cell_genes", "common_genes",
    "cell_types", "single_cell_samples"
  ),
  value = c(
    ncol(bulk_expr), sum(bulk_meta$day == "PND7"), sum(bulk_meta$day == "PND21"),
    sum(bulk_meta$phenotype == 0), sum(bulk_meta$phenotype == 1), ncol(sc), nrow(sc),
    length(common_genes), length(unique(sc$scissor_celltype)),
    length(unique(paste(sc$scissor_group, sc$scissor_sample, sep = "::")))
  )
)
write.csv(qc, file.path(result_dir, "input_qc_summary.csv"), row.names = FALSE)
if (length(common_genes) < 5000L) stop("Too few common genes for Scissor: ", length(common_genes))

message("[4/8] Running all-age phenotype-guided Scissor model")
phenotype <- setNames(bulk_meta$phenotype, bulk_meta$sample)
scissor_input_file <- file.path(result_dir, paste0("Scissor_GSE97804_all22_", config$file_tag, "_inputs.RData"))
scissor_args <- list(
  bulk_dataset = bulk_expr,
  sc_dataset = sc,
  phenotype = phenotype,
  tag = c("RoomAir", "Hyperoxia"),
  # Use the same conservative starting value in both single-cell datasets.
  # Earlier P7 analyses showed that 0.05 and 0.10 exceeded the 20% selection
  # ceiling; starting at 0.20 avoids repeating overly permissive full-CV fits.
  alpha = c(0.20, 0.30, 0.50, 0.70, 0.90),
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

um <- Embeddings(sc, config$umap_reduction)
cell_results <- data.frame(
  cell_id = colnames(sc),
  scissor_coefficient = fit$Coefs,
  scissor_class = as.character(sc$scissor_class),
  celltype = sc$scissor_celltype,
  group = sc$scissor_group,
  sample = sc$scissor_sample,
  UMAP_1 = um[, 1],
  UMAP_2 = um[, 2],
  stringsAsFactors = FALSE
)
fine_cols <- intersect(
  c("epithelial_subtype_v3", "fibroblast_subtype_v2", "myeloid_subtype_v2"),
  colnames(sc[[]])
)
for (nm in fine_cols) cell_results[[nm]] <- as.character(sc[[nm, drop = TRUE]])

message("[5/8] Summarizing cell-type, group and sample-level validation")
all_types <- sort(unique(sc$scissor_celltype))
calc_enrichment <- function(target_class) {

    out <- lapply(all_types, function(ct) {

        in_type <- sc$scissor_celltype == ct
        is_target <- sc$scissor_class == target_class
        a <- sum(in_type & is_target)
        b <- sum(in_type & !is_target)
        c <- sum(!in_type & is_target)
        d <- sum(!in_type & !is_target)
        ft <- fisher.test(matrix(c(a, b, c, d), nrow = 2, byrow = TRUE))
        corrected_or <- ((a + 0.5) * (d + 0.5)) / ((b + 0.5) * (c + 0.5))
        data.frame(
          celltype = ct,
          target = target_class,
          n_celltype = sum(in_type),
          n_selected = a,
          fraction_selected = a / sum(in_type),
          odds_ratio = unname(ft$estimate),
          odds_ratio_corrected = corrected_or,
          log2_odds_ratio_corrected = log2(corrected_or),
          p_value = ft$p.value,
          stringsAsFactors = FALSE
        )

  })
    out <- rbindlist(out)
    out$fdr <- p.adjust(out$p_value, method = "BH")
    as.data.frame(out)

}
enrichment <- rbind(calc_enrichment("Scissor+"), calc_enrichment("Scissor-"))
write.csv(enrichment, file.path(result_dir, "Scissor_celltype_enrichment.csv"), row.names = FALSE)

class_by_type <- as.data.frame(table(celltype = sc$scissor_celltype, scissor_class = sc$scissor_class))
class_by_type <- class_by_type[class_by_type$Freq > 0, ]
class_by_type <- merge(
  class_by_type,
  aggregate(Freq ~ celltype, class_by_type, sum, na.rm = TRUE),
  by = "celltype",
  suffixes = c("", "_celltype_total")
)
class_by_type$fraction_within_celltype <- class_by_type$Freq / class_by_type$Freq_celltype_total
write.csv(class_by_type, file.path(result_dir, "Scissor_class_by_celltype.csv"), row.names = FALSE)

sample_class <- as.data.frame(table(
  sample = sc$scissor_sample,
  group = sc$scissor_group,
  scissor_class = sc$scissor_class
))
sample_class <- sample_class[sample_class$Freq > 0, ]
sample_totals <- aggregate(Freq ~ sample + group, sample_class, sum)
sample_class <- merge(sample_class, sample_totals, by = c("sample", "group"), suffixes = c("", "_sample_total"))
sample_class$fraction <- sample_class$Freq / sample_class$Freq_sample_total
write.csv(sample_class, file.path(result_dir, "Scissor_class_by_sample.csv"), row.names = FALSE)

group_class <- as.data.frame(table(group = sc$scissor_group, scissor_class = sc$scissor_class))
group_class <- group_class[group_class$Freq > 0, ]
group_class <- merge(group_class, aggregate(Freq ~ group, group_class, sum), by = "group", suffixes = c("", "_group_total"))
group_class$fraction <- group_class$Freq / group_class$Freq_group_total
write.csv(group_class, file.path(result_dir, "Scissor_class_by_scRNA_group.csv"), row.names = FALSE)

message("[6/8] Scoring mechanistic programs")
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

    sc <- AddModuleScore(
      sc,
      features = list(gene_sets[[nm]]),
      name = paste0(nm, "_"),
      assay = "RNA",
      seed = 20261021,
      search = FALSE
    )
    generated <- grep(paste0("^", nm, "_[0-9]+$"), colnames(sc[[]]), value = TRUE)
    sc[[paste0(nm, "_score")]] <- sc[[generated[1], drop = TRUE]]
    cell_results[[paste0(nm, "_score")]] <- sc[[paste0(nm, "_score"), drop = TRUE]]

}
score_cols <- paste0(names(gene_sets), "_score")
score_summary <- rbindlist(lapply(score_cols, function(nm) {

    x <- data.table(scissor_class = as.character(sc$scissor_class), score = sc[[nm, drop = TRUE]])
    x <- x[, .(mean = mean(score), median = median(score), sd = sd(score), n = .N), by = scissor_class]
    x[, program := sub("_score$", "", nm)]
    x[, .(program, scissor_class, mean, median, sd, n)]

}))
write.csv(score_summary, file.path(result_dir, "Scissor_program_score_summary.csv"), row.names = FALSE)
write.csv(cell_results, file.path(result_dir, paste0("Scissor_GSE97804_all22_", config$file_tag, "_cell_assignments.csv.gz")), row.names = FALSE)

message("[7/8] Generating dataset-level figure")
theme_pub <- theme_classic(base_size = 8) +
  theme(
    plot.title = element_text(size = 9, face = "bold"), axis.title = element_text(size = 8),
    axis.text = element_text(size = 7), legend.title = element_text(size = 7),
    legend.text = element_text(size = 6)
  )
class_cols <- c("Scissor-" = "#2C7BB6", "Neutral" = "#D9D9D9", "Scissor+" = "#D7191C")

umap_df <- cell_results[order(factor(cell_results$scissor_class, levels = c("Neutral", "Scissor-", "Scissor+"))), ]
pA <- ggplot(umap_df, aes(UMAP_1, UMAP_2, colour = scissor_class)) +
  geom_point(size = ifelse(nrow(umap_df) > 50000, 0.08, 0.18), alpha = 0.78) +
  scale_colour_manual(values = class_cols, breaks = c("Scissor-", "Neutral", "Scissor+")) +
  guides(colour = guide_legend(override.aes = list(size = 2.5, alpha = 1))) +
  labs(title = paste0("A  ", config$dataset_label, ": phenotype-associated cells"), colour = NULL) +
  theme_void(base_size = 8) + theme(plot.title = element_text(size = 9, face = "bold"))

enr_plot <- enrichment
keep_types <- unique(enr_plot$celltype[order(-abs(enr_plot$log2_odds_ratio_corrected))][seq_len(min(16, length(unique(enr_plot$celltype))))])
enr_plot <- enr_plot[enr_plot$celltype %in% keep_types, ]
enr_plot$celltype <- factor(enr_plot$celltype, levels = rev(keep_types))
pB <- ggplot(enr_plot, aes(log2_odds_ratio_corrected, celltype, colour = target, size = -log10(pmax(fdr, 1e-300)))) +
  geom_vline(xintercept = 0, linetype = 2, colour = "#999999") +
  geom_point(alpha = 0.9) +
  scale_colour_manual(values = c("Scissor+" = "#D7191C", "Scissor-" = "#2C7BB6")) +
  scale_size_continuous(range = c(1.5, 5)) +
  labs(title = "B  Cell-type enrichment", x = "Corrected log2 odds ratio", y = NULL, colour = NULL, size = "-log10 FDR") + theme_pub

pC <- ggplot(sample_class, aes(group, fraction, colour = group)) +
  geom_boxplot(outlier.shape = NA, width = 0.55, alpha = 0.15) +
  geom_point(position = position_jitter(width = 0.08), size = 2) +
  facet_wrap(~scissor_class, nrow = 1) +
  scale_colour_manual(values = c("Normoxia" = "#2C7BB6", "Hyperoxia" = "#D7191C")) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 0.1)) +
  labs(title = "C  Independent scRNA group validation", x = NULL, y = "Within-sample fraction", colour = NULL) +
  theme_pub + theme(axis.text.x = element_text(angle = 30, hjust = 1))

score_plot <- as.data.frame(score_summary)
score_plot$program <- factor(score_plot$program, levels = names(gene_sets))
pD <- ggplot(score_plot, aes(scissor_class, program, fill = mean)) +
  geom_tile(colour = "white") +
  geom_text(aes(label = sprintf("%.2f", mean)), size = 2.2) +
  scale_fill_gradient2(low = "#2C7BB6", mid = "white", high = "#D7191C", midpoint = 0) +
  labs(title = "D  Mechanistic program means", x = NULL, y = NULL, fill = "Mean score") + theme_pub

candidate_genes <- intersect(
  c("Hmox1", "Fth1", "Tfrc", "Gpx4", "Slc7a11", "Srxn1", "Icam1", "Cdkn1a", "Gdf15", "Krt8", "Tnc", "Flt1"),
  rownames(sc)
)
pE <- DotPlot(sc, features = candidate_genes, group.by = "scissor_class", assay = "RNA", dot.scale = 5) +
  scale_colour_gradient2(low = "#2C7BB6", mid = "#F7F7F7", high = "#D7191C", midpoint = 0) +
  labs(title = "E  Candidate-gene expression", x = NULL, y = NULL, colour = "Scaled mean", size = "% detected") +
  theme_pub + theme(axis.text.x = element_text(angle = 45, hjust = 1))

major_types <- names(sort(table(sc$scissor_celltype), decreasing = TRUE))[seq_len(min(15, length(unique(sc$scissor_celltype))))]
comp <- as.data.frame(table(scissor_class = sc$scissor_class, celltype = sc$scissor_celltype))
comp <- comp[comp$Freq > 0, ]
comp <- merge(comp, aggregate(Freq ~ scissor_class, comp, sum), by = "scissor_class", suffixes = c("", "_class_total"))
comp$fraction <- comp$Freq / comp$Freq_class_total
comp <- comp[comp$celltype %in% major_types, ]
comp$celltype <- factor(comp$celltype, levels = major_types)
pF <- ggplot(comp, aes(scissor_class, celltype, fill = fraction)) +
  geom_tile(colour = "white", linewidth = 0.25) +
  scale_fill_gradient(low = "#F7FBFF", high = "#08519C", labels = scales::percent_format(accuracy = 1)) +
  labs(title = "F  Cell-type composition", x = NULL, y = NULL, fill = "Within-class\nfraction") + theme_pub

combined <- (pA | pB) / (pC | pD) / (pE | pF) +
  plot_annotation(
    title = paste0("GSE97804 phenotype-guided Scissor analysis: ", config$dataset_label),
    subtitle = "All 22 PND7/PND21 bulk lung samples; oxygen phenotype balanced within age",
    theme = theme(plot.title = element_text(size = 14, face = "bold"), plot.subtitle = element_text(size = 9))
  )
ggsave(file.path(figure_dir, paste0("Figure_Scissor_GSE97804_all22_", config$file_tag, ".png")), combined, width = 14, height = 15, dpi = 300, bg = "white")
ggsave(file.path(figure_dir, paste0("Figure_Scissor_GSE97804_all22_", config$file_tag, ".pdf")), combined, width = 14, height = 15, device = cairo_pdf, bg = "white")

message("[8/8] Saving portable results and report")
portable <- list(
  fit = fit,
  cells = cell_results,
  celltype_enrichment = enrichment,
  class_by_sample = sample_class,
  class_by_scRNA_group = group_class,
  program_score_summary = score_summary,
  bulk_metadata = bulk_meta,
  input_qc = qc,
  parameters = list(
    bulk_dataset = "GSE97804",
    bulk_samples = "all 22 PND7 + PND21 samples",
    single_cell_dataset = config$dataset_label,
    single_cell_object = config$object_path,
    celltype_field = config$celltype_col,
    family = "binomial",
    phenotype_coding = c(RoomAir = 0, Hyperoxia = 1),
    alpha = fit$para$alpha,
    cutoff = 0.20,
    graph = paste0("RNA_snn rebuilt from ", config$neighbor_reduction, "; k=20; dims 1:", n_dims),
    seed = 20261021
  )
)
saveRDS(portable, file.path(result_dir, paste0("Scissor_GSE97804_all22_", config$file_tag, "_portable_results.rds")), compress = "xz")

class_counts <- table(sc$scissor_class)
top_pos <- enrichment[enrichment$target == "Scissor+", ][order(-enrichment[enrichment$target == "Scissor+", "log2_odds_ratio_corrected"]), ]
top_neg <- enrichment[enrichment$target == "Scissor-", ][order(-enrichment[enrichment$target == "Scissor-", "log2_odds_ratio_corrected"]), ]
report <- c(
  paste0("# Scissor report: GSE97804 all 22 bulk samples × ", config$dataset_label),
  "",
  "## Design",
  "",
  "- External phenotype: GSE97804 whole-lung room air (0) versus hyperoxia (1).",
  "- Bulk samples: PND7, 5 + 5; PND21, 6 + 6; total, 11 + 11.",
  paste0("- Single-cell object: `", config$object_path, "`."),
  paste0("- Single cells: ", format(ncol(sc), big.mark = ","), "; shared genes: ", format(length(common_genes), big.mark = ","), "."),
  paste0("- Scissor binomial model: alpha=", fit$para$alpha, "; first solution below the 20% selection cutoff from the prespecified sequence 0.20, 0.30, 0.50, 0.70, 0.90."),
  "",
  "## Cell selection",
  "",
  paste0("- Scissor+ (hyperoxia-associated): ", class_counts[["Scissor+"]], "."),
  paste0("- Scissor- (room-air-associated): ", class_counts[["Scissor-"]], "."),
  paste0("- Neutral: ", class_counts[["Neutral"]], "."),
  "",
  "## Strongest Scissor+ cell-type enrichments",
  "",
  paste0("- ", head(top_pos$celltype, 8), ": corrected log2 OR=", sprintf("%.2f", head(top_pos$log2_odds_ratio_corrected, 8)), ", FDR=", format(head(top_pos$fdr, 8), digits = 3)),
  "",
  "## Strongest Scissor- cell-type enrichments",
  "",
  paste0("- ", head(top_neg$celltype, 8), ": corrected log2 OR=", sprintf("%.2f", head(top_neg$log2_odds_ratio_corrected, 8)), ", FDR=", format(head(top_neg$fdr, 8), digits = 3)),
  "",
  "## Interpretation boundary",
  "",
  "Scissor selection is based only on the external bulk oxygen phenotype; the single-cell group field is used afterwards for validation. Cellular Fisher tests are descriptive computational enrichment, not biological-replicate inference. Huaian contains one sample per group and therefore provides directional replication only.",
  ""
)
writeLines(report, file.path(result_dir, paste0("SCISSOR_GSE97804_all22_", config$file_tag, "_REPORT.md")))
capture.output(sessionInfo(), file = file.path(result_dir, "sessionInfo.txt"))
cat(paste(report, collapse = "\n"), "\n")

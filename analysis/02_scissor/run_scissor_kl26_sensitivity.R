# Analysis: 02_scissor
# Purpose: P14 full-atlas / epithelial phenotype association and sensitivity.
# Status: retained. See docs/WORKFLOW.md before running.
# Execute from the repository root; data paths are documented in config/path_layout.json.

options(stringsAsFactors = FALSE, width = 180)
set.seed(20261021)
Sys.setenv(OMP_NUM_THREADS = "8", OPENBLAS_NUM_THREADS = "8", MKL_NUM_THREADS = "8")
suppressPackageStartupMessages({

    library(Scissor)
    library(data.table)

})

root <- "data/server/BPD_HUAIAN/Scissor_BPD_20261021"
result_dir <- file.path(root, "results")
primary_input <- file.path(result_dir, "Scissor_GSE97804_PND7_inputs.RData")
sensitivity_input <- file.path(result_dir, "Scissor_GSE97804_PND7_no_KL26_inputs.RData")
primary_portable <- readRDS(file.path(result_dir, "Scissor_GSE97804_PND7_portable_results.rds"))

load(primary_input)
stopifnot("KL_26" %in% rownames(X), length(Y) == nrow(X))
keep <- rownames(X) != "KL_26"
X <- X[keep, , drop = FALSE]
Y <- Y[keep]
Expression_bulk <- Expression_bulk[, keep, drop = FALSE]
save(X, Y, network, Expression_bulk, Expression_cell, file = sensitivity_input)

fit <- Scissor(
  bulk_dataset = matrix(0, 1, 1),
  sc_dataset = matrix(0, 1, 1),
  phenotype = 0,
  alpha = c(0.05, 0.10, 0.20, 0.30, 0.50, 0.70),
  cutoff = 0.20,
  family = "binomial",
  Load_file = sensitivity_input
)

jaccard <- function(a, b) {

    u <- union(a, b)
    if (!length(u)) return(NA_real_)
    length(intersect(a, b)) / length(u)

}
primary_pos <- primary_portable$fit$Scissor_pos
primary_neg <- primary_portable$fit$Scissor_neg
stability <- data.frame(
  comparison = c("Scissor+", "Scissor-"),
  n_primary = c(length(primary_pos), length(primary_neg)),
  n_no_KL26 = c(length(fit$Scissor_pos), length(fit$Scissor_neg)),
  n_intersection = c(length(intersect(primary_pos, fit$Scissor_pos)), length(intersect(primary_neg, fit$Scissor_neg))),
  jaccard = c(jaccard(primary_pos, fit$Scissor_pos), jaccard(primary_neg, fit$Scissor_neg)),
  alpha_primary = primary_portable$fit$para$alpha,
  alpha_no_KL26 = fit$para$alpha
)
write.csv(stability, file.path(result_dir, "Scissor_KL26_sensitivity_stability.csv"), row.names = FALSE)

cells <- primary_portable$cells
sens_class <- setNames(rep("Neutral", nrow(cells)), cells$cell_id)
sens_class[fit$Scissor_pos] <- "Scissor+"
sens_class[fit$Scissor_neg] <- "Scissor-"
cells$scissor_class_no_KL26 <- unname(sens_class[cells$cell_id])
write.csv(cells[, c("cell_id", "celltype", "scissor_class", "scissor_class_no_KL26")], file.path(result_dir, "Scissor_KL26_sensitivity_cell_labels.csv.gz"), row.names = FALSE)

summarise_by_type <- function(label_col) {

    d <- as.data.table(cells)
    d[, .N, by = c("celltype", label_col)][, fraction_within_celltype := N / sum(N), by = celltype]

}
primary_by_type <- summarise_by_type("scissor_class")
setnames(primary_by_type, "scissor_class", "class")
primary_by_type[, analysis := "Primary_all_samples"]
sens_by_type <- summarise_by_type("scissor_class_no_KL26")
setnames(sens_by_type, "scissor_class_no_KL26", "class")
sens_by_type[, analysis := "Sensitivity_no_KL26"]
by_type <- rbind(primary_by_type, sens_by_type, fill = TRUE)
write.csv(by_type, file.path(result_dir, "Scissor_KL26_sensitivity_celltype_fractions.csv"), row.names = FALSE)

primary_direction <- dcast(primary_by_type, celltype ~ class, value.var = "fraction_within_celltype", fill = 0)
sens_direction <- dcast(sens_by_type, celltype ~ class, value.var = "fraction_within_celltype", fill = 0)
direction <- merge(primary_direction, sens_direction, by = "celltype", suffixes = c("_primary", "_no_KL26"))
direction$primary_contrast <- direction$`Scissor+_primary` - direction$`Scissor-_primary`
direction$sensitivity_contrast <- direction$`Scissor+_no_KL26` - direction$`Scissor-_no_KL26`
direction$direction_concordant <- sign(direction$primary_contrast) == sign(direction$sensitivity_contrast)
write.csv(direction, file.path(result_dir, "Scissor_KL26_sensitivity_celltype_direction.csv"), row.names = FALSE)

saveRDS(list(fit = fit, stability = stability, celltype_direction = direction), file.path(result_dir, "Scissor_GSE97804_PND7_no_KL26_sensitivity.rds"), compress = "xz")

lines <- c(
  "# KL_26 exclusion sensitivity analysis",
  "",
  paste0("- Final alpha without KL_26: ", fit$para$alpha),
  paste0("- Scissor+ cells: ", length(fit$Scissor_pos), "; Jaccard with primary = ", sprintf("%.3f", stability$jaccard[stability$comparison == "Scissor+"])),
  paste0("- Scissor- cells: ", length(fit$Scissor_neg), "; Jaccard with primary = ", sprintf("%.3f", stability$jaccard[stability$comparison == "Scissor-"])),
  paste0("- Cell-type direction concordance: ", sum(direction$direction_concordant), "/", nrow(direction), " cell types."),
  "",
  "This is a sensitivity analysis only. The primary model retains every public bulk sample."
)
writeLines(lines, file.path(result_dir, "SCISSOR_KL26_SENSITIVITY.md"))
cat(paste(lines, collapse = "\n"), "\n")

# Analysis: 01_bulk_phenotype
# Purpose: Build and audit the six-study, eight-contrast bulk phenotype.
# Status: retained. See docs/WORKFLOW.md before running.
# Execute from the repository root; data paths are documented in config/path_layout.json.

suppressPackageStartupMessages({

    library(limma)
    library(data.table)
    library(ggplot2)

})
root <- "data/server/BPD_HUAIAN/Scissor_BPD_multicohort_PublicP14_20261023"
x <- readRDS(file.path(root, "processed/BPD_multicohort_RNAseq_8contrasts_94samples.rds"))
mat <- x$bulk_qn_before_combat
md <- x$sample_metadata[colnames(mat), , drop = FALSE]

cohorts <- unique(md$cohort)
deltas <- sapply(cohorts, function(cc) {

    ix <- md$cohort == cc
    rowMeans(mat[, ix & md$phenotype == 1, drop = FALSE]) -
      rowMeans(mat[, ix & md$phenotype == 0, drop = FALSE])

})
colnames(deltas) <- cohorts

auc_rank <- function(y, score) {

    n1 <- sum(y == 1)
   n0 <- sum(y == 0)
    (sum(rank(score, ties.method = "average")[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)

}

loco <- lapply(cohorts, function(test) {

    train <- setdiff(cohorts, test)
    weight <- rowMeans(deltas[, train, drop = FALSE])
    ix <- md$cohort == test
    centered <- sweep(mat[, ix, drop = FALSE], 1, rowMeans(mat[, ix, drop = FALSE]), "-")
    score <- as.numeric(crossprod(weight, centered)) / sum(abs(weight))
    data.frame(cohort = test, n = sum(ix), n_case = sum(md$phenotype[ix] == 1),
               n_control = sum(md$phenotype[ix] == 0), auc = auc_rank(md$phenotype[ix], score),
               mean_score_case = mean(score[md$phenotype[ix] == 1]),
               mean_score_control = mean(score[md$phenotype[ix] == 0]))

})
loco <- rbindlist(loco)

cors <- cor(deltas, method = "spearman")
write.csv(loco, file.path(root, "bulk_qc/tables/leave_one_cohort_out_signature_validation.csv"), row.names = FALSE)
write.csv(cors, file.path(root, "bulk_qc/tables/cohort_logFC_spearman_matrix.csv"))

design <- model.matrix(~ phenotype, data = md)
fit <- eBayes(lmFit(x$bulk_expr, design), trend = TRUE, robust = TRUE)
de <- topTable(fit, coef = 2, number = Inf, sort.by = "P")
summary <- data.frame(
  metric = c("contrasts", "samples", "balanced_cases", "common_genes", "DE_FDR_lt_0.05",
             "LOCO_AUC_mean", "LOCO_AUC_median", "LOCO_AUC_min", "LOCO_AUC_max"),
  value = c(length(cohorts), ncol(mat), sum(md$phenotype == 1), nrow(mat), sum(de$adj.P.Val < 0.05),
            mean(loco$auc), median(loco$auc), min(loco$auc), max(loco$auc))
)
write.csv(summary, file.path(root, "bulk_qc/tables/multicohort_validation_summary.csv"), row.names = FALSE)

p1 <- ggplot(loco, aes(reorder(cohort, auc), auc, fill = auc >= 0.5)) +
  geom_col() + geom_hline(yintercept = 0.5, linetype = 2) + coord_flip() +
  scale_fill_manual(values = c(`TRUE` = "#4C78A8", `FALSE` = "#E45756"), guide = "none") +
  scale_y_continuous(limits = c(0, 1)) +
  labs(title = "Leave-one-cohort-out shared BPD signature", x = NULL, y = "AUROC") +
  theme_bw(base_size = 10) + theme(panel.grid.minor = element_blank())
ggsave(file.path(root, "bulk_qc/figures/Figure_Bulk_LOCO_validation.png"), p1,
       width = 8, height = 5.5, dpi = 300, bg = "white")
ggsave(file.path(root, "bulk_qc/figures/Figure_Bulk_LOCO_validation.pdf"), p1,
       width = 8, height = 5.5, device = cairo_pdf, bg = "white")
print(summary)
print(loco)

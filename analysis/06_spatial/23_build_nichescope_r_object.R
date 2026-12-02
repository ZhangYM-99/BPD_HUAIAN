# Analysis: 06_spatial
# Purpose: 23 build nichescope r object
# Status: retained. See docs/WORKFLOW.md before running.
# Execute from the repository root; data paths are documented in config/path_layout.json.

root <- "data/server/BPD_HUAIAN/ST/ST_analysis/outlier_removed_analysis"
out_dir <- file.path(root, "objects")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

targets <- data.frame(
  target = c("Fibroblast", "AT1", "AT2", "Alveolar Macrophages", "Mono/Macro"),
  safe = c("Fibroblast", "AT1", "AT2", "Alveolar_Macrophages", "Mono_Macro"),
  source = c(rep("nichescope_refit_existing", 3), rep("nichescope_macrophages", 2)),
  stringsAsFactors = FALSE
)

read_target <- function(i) {

    x <- targets[i, ]
    d <- file.path(root, x$source, "tables")
    ans <- list(
      cell_scores = read.csv(file.path(d, paste0(x$safe, "_cell_MCN_scores.csv.gz")), check.names = FALSE),
      sample_burden = read.csv(file.path(d, paste0(x$safe, "_MCN_burden_by_sample.csv")), check.names = FALSE),
      correlations = read.csv(file.path(d, paste0(x$safe, "_MCN_correlations.csv")), check.names = FALSE),
      neighbor_coefficients = read.csv(file.path(d, paste0(x$safe, "_MCN_celltype_coefficients.csv")), check.names = FALSE),
      gene_coefficients = read.csv(file.path(d, paste0(x$safe, "_MCN_gene_coefficients.csv")), check.names = FALSE),
      top_genes = read.csv(file.path(d, paste0(x$safe, "_MCN_top_genes.csv")), check.names = FALSE),
      sample_statistics = read.csv(file.path(d, paste0(x$safe, "_MCN_Hyperoxia_vs_Air.csv")), check.names = FALSE)
    )
    ans

}

results <- setNames(lapply(seq_len(nrow(targets)), read_target), targets$target)
bundle <- list(
  description = "NicheScope MCNs after exclusion of outlier sample gxz12",
  excluded_samples = "gxz12",
  included_samples = c("kxz1", "kxz6", "kxz7", "kcz2", "kcz3", "kcz8", "gxz10", "gxz11", "gcz13", "gcz14", "gcz15"),
  targets = targets,
  nichescope = results,
  cross_target_statistics = read.csv(file.path(root, "tables", "all_MCN_statistics_no_gxz12.csv"), check.names = FALSE),
  interpretation_catalog = read.csv(file.path(root, "tables", "all_MCN_interpretation_catalog_no_gxz12.csv"), check.names = FALSE),
  global_niche_statistics = read.csv(file.path(root, "tables", "niche_statistics_no_gxz12.csv"), check.names = FALSE),
  spatial_program_statistics = read.csv(file.path(root, "tables", "spatial_program_statistics_no_gxz12.csv"), check.names = FALSE),
  statistical_design = list(unit = "biological sample", test = "two-sided exact sex-stratified permutation", permutations = 200L, multiple_testing = "Benjamini-Hochberg")
)

saveRDS(bundle, file.path(out_dir, "NicheScope_5targets_no_gxz12.rds"), compress = "xz")
cat("RDS_DONE", file.info(file.path(out_dir, "NicheScope_5targets_no_gxz12.rds"))$size, "\n")

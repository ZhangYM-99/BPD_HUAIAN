# Analysis: 01_bulk_phenotype
# Purpose: Build and audit the six-study, eight-contrast bulk phenotype.
# Status: retained. See docs/WORKFLOW.md before running.
# Execute from the repository root; data paths are documented in config/path_layout.json.

suppressPackageStartupMessages({

    library(data.table)
    library(openxlsx)

})
root <- "data/server/BPD_HUAIAN/Scissor_BPD_multicohort_PublicP14_20261023"
audit <- file.path(root, "audit")
for (gse in c("GSE97804", "GSE145912", "GSE162853", "GSE206087", "GSE228125", "GSE255744")) {

    cat("\n====", gse, "====\n")
    pd <- read.csv(file.path(audit, paste0(gse, "_1_pheno.csv")), check.names = FALSE)
    cat("n=", nrow(pd), "\n")
    print(pd[, intersect(c("geo_accession_audit", "title", "source_name_ch1", "all_characteristics_audit"), colnames(pd)), drop = FALSE], row.names = FALSE)

}

cat("\n==== MATRIX HEADERS ====\n")
files <- c(
  GSE97804 = file.path(root, "data/GSE97804/GSE97804_KL-Disparity-O2-Feb2017.coding-genes.qn.txt.gz"),
  GSE145912 = file.path(root, "data/GSE145912/GSE145912_Raw.counts.txt.gz"),
  GSE162853 = file.path(root, "data/GSE162853/GSE162853_FCG_RNAseq_combine.featureCounts-genes.txt.gz"),
  GSE206087 = file.path(root, "data/GSE206087/GSE206087_lung_counts.txt.gz")
)
for (nm in names(files)) {

    cat("\n--", nm, "--\n")
    x <- fread(cmd = paste("gzip -cd", shQuote(files[[nm]])), nrows = 3, check.names = FALSE)
    print(colnames(x))
    print(x)

}

cat("\n==== GSE228125 TAR ====\n")
print(utils::untar(file.path(root, "data/GSE228125/GSE228125_RAW.tar"), list = TRUE))

cat("\n==== GSE255744 SHEETS ====\n")
f <- file.path(root, "data/GSE255744/GSE255744_gene_expression.xlsx")
print(getSheetNames(f))
for (s in getSheetNames(f)) {

    cat("\n--", s, "--\n")
    print(read.xlsx(f, sheet = s, rows = 1:8, cols = 1:12))

}

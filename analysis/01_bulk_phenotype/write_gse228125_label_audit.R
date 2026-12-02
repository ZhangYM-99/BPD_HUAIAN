# Analysis: 01_bulk_phenotype
# Purpose: Build and audit the six-study, eight-contrast bulk phenotype.
# Status: retained. See docs/WORKFLOW.md before running.
# Execute from the repository root; data paths are documented in config/path_layout.json.

suppressPackageStartupMessages(library(data.table))
root <- "data/server/BPD_HUAIAN/Scissor_BPD_multicohort_PublicP14_20261023"
d <- file.path(root, "work_extract/GSE228125")
fs <- sort(list.files(d, pattern = "\\.txt\\.gz$", full.names = TRUE))
internal <- vapply(fs, function(f) {

    z <- fread(cmd = paste("gzip -cd", shQuote(f)), nrows = 1, check.names = FALSE)
    colnames(z)[2]

}, character(1))
gsm <- sub("_.*$", "", basename(fs))
pd <- read.csv(file.path(root, "audit/GSE228125_1_pheno.csv"), check.names = FALSE)
pd <- pd[match(gsm, pd$geo_accession_audit), , drop = FALSE]
extract <- function(s, key) {

    pat <- paste0("(?:^|\\| )", key, ": ([^|]+)")
    out <- rep(NA_character_, length(s))
   m <- regexec(pat, s, perl = TRUE, ignore.case = TRUE)
    z <- regmatches(s, m)
   hit <- lengths(z) >= 2
    out[hit] <- trimws(vapply(z[hit], `[`, character(1), 2))
   out

}
audit <- data.frame(
  file = basename(fs), GSM = gsm, GEO_title = pd$title,
  GEO_genotype = extract(pd$all_characteristics_audit, "genotype"),
  GEO_treatment = extract(pd$all_characteristics_audit, "treatment"),
  internal_sample = internal,
  internal_genotype = ifelse(grepl("^WT_", internal), "Wild Type", "PTAFR KO"),
  internal_treatment = ifelse(grepl("_HO_", internal), "Hyperoxia", "Normoxia"),
  stringsAsFactors = FALSE
)
audit$labels_agree <- audit$GEO_genotype == audit$internal_genotype &
  tolower(audit$GEO_treatment) == tolower(audit$internal_treatment)
write.csv(audit, file.path(root, "bulk_qc/tables/GSE228125_GEO_vs_internal_label_audit.csv"), row.names = FALSE)
print(audit)

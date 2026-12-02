# Analysis: 01_bulk_phenotype
# Purpose: Build and audit the six-study, eight-contrast bulk phenotype.
# Status: retained. See docs/WORKFLOW.md before running.
# Execute from the repository root; data paths are documented in config/path_layout.json.

suppressPackageStartupMessages({

    library(GEOquery)
    library(Biobase)

})

root <- "data/server/BPD_HUAIAN/Scissor_BPD_multicohort_PublicP14_20261023"
out_dir <- file.path(root, "audit")
cache_dir <- file.path(out_dir, "geo_cache")
dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)

accessions <- c("GSE97804", "GSE145912", "GSE162853", "GSE206087", "GSE228125", "GSE255744")

collapse_characteristics <- function(pd) {

    cc <- grep("^characteristics", colnames(pd), value = TRUE)
    if (!length(cc)) return(rep("", nrow(pd)))
    apply(pd[, cc, drop = FALSE], 1, function(z) paste(na.omit(z[nzchar(z)]), collapse = " | "))

}

summary_rows <- list()
for (gse in accessions) {

    message(format(Sys.time()), " | ", gse)
    status <- "ok"
   err <- ""
   n_samples <- NA_integer_
   n_features <- NA_integer_
   platforms <- ""
    tryCatch({

        gs <- getGEO(gse, GSEMatrix = TRUE, getGPL = FALSE, destdir = cache_dir)
        if (!is.list(gs)) gs <- list(gs)
        platforms <- paste(names(gs), collapse = ";")
        n_samples <- sum(vapply(gs, ncol, integer(1)))
        n_features <- max(vapply(gs, nrow, integer(1)))
        for (i in seq_along(gs)) {

            es <- gs[[i]]
            pd <- pData(es)
            pd$geo_accession_audit <- rownames(pd)
            pd$all_characteristics_audit <- collapse_characteristics(pd)
            write.csv(pd, file.path(out_dir, paste0(gse, "_", i, "_pheno.csv")), row.names = FALSE)
            saveRDS(es, file.path(out_dir, paste0(gse, "_", i, "_eset.rds")), compress = FALSE)

    }

  }, error = function(e) {
     status <<- "error"
     err <<- conditionMessage(e)
  })
    summary_rows[[gse]] <- data.frame(accession = gse, status = status, platforms = platforms,
      n_samples = n_samples, n_features = n_features, error = err, stringsAsFactors = FALSE)
    write.csv(do.call(rbind, summary_rows), file.path(out_dir, "audit_summary.csv"), row.names = FALSE)

}
message("AUDIT_COMPLETE")

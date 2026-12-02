# Analysis: 01_bulk_phenotype/supporting
# Purpose: build sc signatures
# Status: retained. See docs/WORKFLOW.md before running.
# Execute from the repository root; data paths are documented in config/path_layout.json.

suppressPackageStartupMessages({

    library(Seurat)
    library(Matrix)

})

base <- "/home/bioinformation/BPD/analysis_scRNA"
out <- "/home/bioinformation/BPD/analysis_bulk/sc_signatures"
dir.create(out, recursive = TRUE, showWarnings = FALSE)

make_signature <- function(path, species) {

    message(format(Sys.time()), " | loading ", species)
    obj <- readRDS(path)
    DefaultAssay(obj) <- "RNA"
    x <- GetAssayData(obj, assay = "RNA", slot = "data")
    ct <- droplevels(factor(obj$cell_type_broad))
    mm <- sparse.model.matrix(~ 0 + ct)
    colnames(mm) <- levels(ct)
    avg <- as.matrix(x %*% mm)
    avg <- sweep(avg, 2, as.numeric(table(ct)), "/")
    rownames(avg) <- rownames(x)
    specificity <- avg - apply(avg, 1, function(z) {

        if (length(z) == 1) return(0)
        sort(z, decreasing = TRUE)[2]

  })
    markers <- do.call(rbind, lapply(seq_len(ncol(avg)), function(j) {

        other_max <- apply(avg[, -j, drop = FALSE], 1, max)
        score <- avg[, j] - other_max
        keep <- avg[, j] >= 0.20 & score > 0
        ord <- order(score[keep], decreasing = TRUE)
        genes <- rownames(avg)[keep][head(ord, 120)]
        data.frame(species = species, cell_type = colnames(avg)[j], gene = genes,
                   marker_score = score[genes], mean_expression = avg[genes, j],
                   stringsAsFactors = FALSE)

  }))
    saveRDS(list(signature = avg, markers = markers),
            file.path(out, paste0(species, "_lung_sc_signature.rds")), compress = FALSE)
    write.csv(markers, file.path(out, paste0(species, "_lung_sc_markers.csv")), row.names = FALSE)
    cat(species, nrow(avg), ncol(avg), nrow(markers), "\n",
        file = file.path(out, "signature_summary.txt"), append = TRUE)
    rm(obj, x, mm, avg, specificity, markers)
    invisible(gc())

}

make_signature(file.path(base, "human/human_whole_lung_integrated_seurat.rds"), "human")
make_signature(file.path(base, "mouse/mouse_whole_lung_integrated_seurat.rds"), "mouse")
message("SIGNATURES_COMPLETE")

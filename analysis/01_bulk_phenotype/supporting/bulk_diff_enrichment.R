# Analysis: 01_bulk_phenotype/supporting
# Purpose: bulk diff enrichment
# Status: retained. See docs/WORKFLOW.md before running.
# Execute from the repository root; data paths are documented in config/path_layout.json.

suppressPackageStartupMessages({

    library(Biobase)
    library(limma)
    library(edgeR)
    library(data.table)
    library(AnnotationDbi)
    library(org.Hs.eg.db)
    library(org.Mm.eg.db)
    library(fgsea)
    library(openxlsx)
    library(ggplot2)

})

options(stringsAsFactors = FALSE, timeout = 600)
root <- "/home/bioinformation/BPD"
analysis_dir <- file.path(root, "analysis_bulk")
audit_dir <- file.path(analysis_dir, "audit")
out_dir <- file.path(analysis_dir, "results")
table_dir <- file.path(out_dir, "tables")
plot_dir <- file.path(out_dir, "plots")
proc_dir <- file.path(analysis_dir, "processed_cohorts")
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(proc_dir, recursive = TRUE, showWarnings = FALSE)
log_file <- file.path(analysis_dir, "logs", "bulk_diff_enrichment.log")
log_msg <- function(...) {

    z <- paste0(format(Sys.time()), " | ", paste0(..., collapse = ""))
    cat(z, "\n")
   cat(z, "\n", file = log_file, append = TRUE)

}

clean_symbol <- function(x) {

    x <- trimws(as.character(x))
    x <- sub("///.*$", "", x)
    x <- sub("//.*$", "", x)
    x <- sub(";.*$", "", x)
    x <- sub("\\|.*$", "", x)
    x[x %in% c("", "---", "NA", "na")] <- NA_character_
    x

}

ensembl_to_symbol <- function(ids, species) {

    ids0 <- sub("\\..*$", "", ids)
    db <- if (species == "human") org.Hs.eg.db else org.Mm.eg.db
    keytype <- if (species == "human") "ENSEMBL" else "ENSEMBL"
    suppressMessages(unname(mapIds(db, keys = unique(ids0), column = "SYMBOL",
                                   keytype = keytype, multiVals = "first")[ids0]))

}

accession_to_symbol <- function(ids, species) {

    db <- if (species == "human") org.Hs.eg.db else org.Mm.eg.db
    ids0 <- sub("\\..*$", "", ids)
    suppressMessages(unname(mapIds(db, keys = unique(ids0), column = "SYMBOL",
                                   keytype = "ACCNUM", multiVals = "first")[ids0]))

}

collapse_matrix <- function(mat, symbols) {

    symbols <- clean_symbol(symbols)
    keep <- !is.na(symbols) & nzchar(symbols) & rowSums(is.finite(mat)) > 0
    mat <- mat[keep, , drop = FALSE]
    symbols <- symbols[keep]
    mat <- avereps(mat, ID = symbols)
    mat[!is.finite(mat)] <- 0
    mat

}

read_pheno <- function(gse) {

    f <- file.path(audit_dir, paste0(gse, "_1_pheno.csv"))
    pd <- read.csv(f, check.names = FALSE)
    rownames(pd) <- pd$geo_accession_audit
    pd

}

char_value <- function(pd, key) {

    s <- pd$all_characteristics_audit
    pat <- paste0("(?:^|\\| )", gsub("([.()])", "\\\\\\1", key), ": ([^|]+)")
    out <- rep(NA_character_, length(s))
    m <- regexec(pat, s, perl = TRUE, ignore.case = TRUE)
    z <- regmatches(s, m)
    hit <- lengths(z) >= 2
    out[hit] <- trimws(vapply(z[hit], `[`, character(1), 2))
    out

}

array_probe_symbols <- function(gpl, ids, species) {

    f <- file.path(analysis_dir, "gpl", paste0(gpl, "_table.rds"))
    if (!file.exists(f)) stop("Missing GPL map: ", gpl)
    tab <- readRDS(f)
    id_col <- grep("^ID$", colnames(tab), ignore.case = TRUE, value = TRUE)[1]
    sym_col <- grep("gene.?symbol|^symbol$", colnames(tab), ignore.case = TRUE, value = TRUE)[1]
    if (!is.na(sym_col)) {

        ans <- clean_symbol(tab[[sym_col]][match(ids, tab[[id_col]])])

  } else if ("gene_assignment" %in% colnames(tab)) {

        ga <- as.character(tab$gene_assignment[match(ids, tab[[id_col]])])
        ans <- vapply(strsplit(ga, " // ", fixed = TRUE), function(z) if (length(z) >= 2) z[2] else NA_character_, character(1))
        ans <- clean_symbol(ans)

  } else {

        acc_col <- grep("GB_ACC|GENBANK|REFSEQ|ACCESSION", colnames(tab), ignore.case = TRUE, value = TRUE)[1]
        if (is.na(acc_col)) stop("No symbol/accession column for ", gpl)
        acc <- clean_symbol(tab[[acc_col]][match(ids, tab[[id_col]])])
        ans <- accession_to_symbol(acc, species)

  }
    ans

}

load_array <- function(gse, species) {

    es <- readRDS(file.path(audit_dir, paste0(gse, "_1_eset.rds")))
    mat <- exprs(es)
    pd <- read_pheno(gse)
    pd <- pd[colnames(mat), , drop = FALSE]
    sy <- array_probe_symbols(annotation(es), rownames(mat), species)
    mat <- collapse_matrix(mat, sy)
    if (quantile(mat, 0.99, na.rm = TRUE) > 100) mat <- log2(pmax(mat, 0) + 1)
    list(expr = mat, meta = pd, is_counts = FALSE, platform = annotation(es))

}

extract_tar_to <- function(tarfile, tag) {

    d <- file.path(analysis_dir, "tar_extract", tag)
    if (!dir.exists(d) || !length(list.files(d))) {

        dir.create(d, recursive = TRUE, showWarnings = FALSE)
        untar(tarfile, exdir = d)

  }
    d

}

load_tar_featurecounts <- function(gse, species) {

    pd <- read_pheno(gse)
    tarfile <- file.path(root, "geo_processed", gse, paste0(gse, "_RAW.tar"))
    d <- extract_tar_to(tarfile, gse)
    fs <- list.files(d, pattern = "\\.gz$", full.names = TRUE)
    mats <- lapply(fs, function(f) {

        x <- fread(cmd = paste("gzip -cd", shQuote(f)), skip = 1)
        setNames(as.numeric(x[[ncol(x)]]), as.character(x[[1]]))

  })
    genes <- Reduce(intersect, lapply(mats, names))
    mat <- do.call(cbind, lapply(mats, function(x) x[genes]))
    gsms <- sub("_.*$", "", basename(fs))
    colnames(mat) <- gsms
    rownames(mat) <- genes
    pd <- pd[gsms, , drop = FALSE]
    sy <- ensembl_to_symbol(genes, species)
    list(expr = collapse_matrix(mat, sy), meta = pd, is_counts = TRUE, platform = "RNA-seq")

}

load_tar_twocol <- function(gse, species, value_col = 2, is_counts = FALSE) {

    pd <- read_pheno(gse)
    tarfile <- file.path(root, "geo_processed", gse, paste0(gse, "_RAW.tar"))
    d <- extract_tar_to(tarfile, gse)
    fs <- list.files(d, pattern = "\\.gz$", full.names = TRUE)
    mats <- lapply(fs, function(f) {

        x <- fread(cmd = paste("gzip -cd", shQuote(f)), header = FALSE)
        setNames(as.numeric(x[[value_col]]), as.character(x[[1]]))

  })
    genes <- Reduce(intersect, lapply(mats, names))
    mat <- do.call(cbind, lapply(mats, function(x) x[genes]))
    gsms <- sub("_.*$", "", basename(fs))
    colnames(mat) <- gsms
   rownames(mat) <- genes
    pd <- pd[gsms, , drop = FALSE]
    sy <- if (mean(grepl("^ENS", genes)) > 0.5) ensembl_to_symbol(genes, species) else genes
    list(expr = collapse_matrix(mat, sy), meta = pd, is_counts = is_counts, platform = "RNA-seq")

}

load_matrix_file <- function(file, species, id_col = 1, meta_cols = 0, sep = "auto",
                             transpose = FALSE, is_counts = TRUE, sample_map = NULL) {

    x <- if (grepl("\\.gz$", file)) {

        fread(cmd = paste("gzip -cd", shQuote(file)), sep = sep, check.names = FALSE)

  } else {

        fread(file, sep = sep, check.names = FALSE)

  }
    if (transpose) {

        rn <- as.character(x[[1]])
        m <- t(as.matrix(x[, -1, with = FALSE]))
        colnames(m) <- rn
        ids <- rownames(m)

  } else {

        ids <- as.character(x[[id_col]])
        value_idx <- setdiff(seq_len(ncol(x)), c(id_col, meta_cols))
        m <- as.matrix(x[, ..value_idx])
     storage.mode(m) <- "numeric"
        rownames(m) <- ids
     colnames(m) <- colnames(x)[value_idx]

  }
    sy <- if (mean(grepl("^ENS", ids)) > 0.5) ensembl_to_symbol(ids, species) else ids
    list(expr = collapse_matrix(m, sy), is_counts = is_counts)

}

fit_de <- function(mat, meta, is_counts, covariates = character()) {

    stopifnot(ncol(mat) == nrow(meta))
    meta$group <- factor(meta$group, levels = c("Control", "Case"))
    covariates <- covariates[covariates %in% colnames(meta)]
    for (v in covariates) {

        if (all(is.na(meta[[v]])) || length(unique(na.omit(meta[[v]]))) < 2) covariates <- setdiff(covariates, v)

  }
    keep_samples <- complete.cases(meta[, c("group", covariates), drop = FALSE])
    mat <- mat[, keep_samples, drop = FALSE]
    meta <- meta[keep_samples, , drop = FALSE]
    rhs <- paste(c("group", covariates), collapse = " + ")
    design <- model.matrix(as.formula(paste("~", rhs)), data = meta)
    if (qr(design)$rank < ncol(design)) {

        log_msg("Design rank deficient; dropping covariates")
        design <- model.matrix(~ group, data = meta)

  }
    coef_name <- grep("groupCase", colnames(design), value = TRUE)[1]
    if (is_counts) {

        d <- DGEList(round(pmax(mat, 0)))
        keep <- filterByExpr(d, group = meta$group)
        d <- calcNormFactors(d[keep, , keep.lib.sizes = FALSE])
        v <- voom(d, design, plot = FALSE)
        norm <- v$E
        fit <- eBayes(lmFit(v, design), trend = FALSE, robust = TRUE)

  } else {

        norm <- mat
        if (quantile(norm, 0.99, na.rm = TRUE) > 100) norm <- log2(pmax(norm, 0) + 1)
        fit <- eBayes(lmFit(norm, design), trend = TRUE, robust = TRUE)

  }
    tt <- topTable(fit, coef = coef_name, number = Inf, sort.by = "none")
    tt$gene <- rownames(tt)
    tt <- tt[, c("gene", setdiff(colnames(tt), "gene"))]
    list(table = tt, norm = norm, meta = meta, design = design)

}

cohorts <- list()
manifest <- list()
add_cohort <- function(id, species, tissue, source_type, platform, obj, keep, group,
                       covariates = list(), deconv = FALSE, notes = "") {

    meta <- obj$meta
    keep <- as.logical(keep) & !is.na(group)
    meta <- meta[keep, , drop = FALSE]
    mat <- obj$expr[, keep, drop = FALSE]
    meta$group <- group[keep]
    for (nm in names(covariates)) meta[[nm]] <- covariates[[nm]][keep]
    if (sum(meta$group == "Case") < 2 || sum(meta$group == "Control") < 2) stop("Too few samples in ", id)
    fit <- fit_de(mat, meta, obj$is_counts, names(covariates))
    fit$species <- species
   fit$tissue <- tissue
   fit$source_type <- source_type
    fit$platform <- platform
   fit$deconv <- deconv
   fit$notes <- notes
   fit$id <- id
    cohorts[[id]] <<- fit
    write.csv(fit$table, file.path(table_dir, paste0(id, "_DE.csv")), row.names = FALSE)
    saveRDS(fit, file.path(proc_dir, paste0(id, ".rds")), compress = FALSE)
    manifest[[id]] <<- data.frame(
      cohort = id, species = species, tissue = tissue, data_type = source_type,
      platform = platform, n_case = sum(fit$meta$group == "Case"),
      n_control = sum(fit$meta$group == "Control"), genes_tested = nrow(fit$table),
      deconvolution = deconv, notes = notes
    )
    log_msg(id, " complete: ", ncol(fit$norm), " samples, ", nrow(fit$table), " genes")

}

safe <- function(id, expr) {

    tryCatch(force(expr), error = function(e) {

        log_msg(id, " ERROR: ", conditionMessage(e))
        manifest[[id]] <<- data.frame(cohort = id, species = NA, tissue = NA,
          data_type = NA, platform = NA, n_case = NA, n_control = NA,
          genes_tested = NA, deconvolution = FALSE, notes = paste("ERROR", conditionMessage(e)))

  })

}

log_msg("Starting human cohorts")
safe("GSE108754", {

    o <- load_array("GSE108754", "human")
   dx <- char_value(o$meta, "diagnosis")
    add_cohort("GSE108754", "human", "whole blood", "microarray", o$platform, o,
               rep(TRUE, nrow(o$meta)), ifelse(grepl("BPD", dx), "Case", "Control"),
               notes = "Clinical BPD versus normal preterm infants; lung deconvolution not applied")

})
safe("GSE188944", {

    o <- load_array("GSE188944", "human")
   dx <- char_value(o$meta, "disease status")
    add_cohort("GSE188944", "human", "cord blood", "microarray", o$platform, o,
               rep(TRUE, nrow(o$meta)), ifelse(dx == "BPD", "Case", "Control"),
               notes = "Cord blood BPD versus non-BPD; lung deconvolution not applied")

})
safe("GSE225881", {

    o <- load_array("GSE225881", "human")
   dx <- char_value(o$meta, "disease state")
    subject <- sub("\\.[0-9]+$", "", o$meta$title)
    keep <- !duplicated(subject)
    ga <- as.numeric(char_value(o$meta, "gestational age (weeks)"))
   sex <- factor(char_value(o$meta, "gender (0=male; 1=female)"))
    add_cohort("GSE225881", "human", "cord blood", "microarray", o$platform, o, keep,
               ifelse(dx == "No BPD", "Control", "Case"), list(ga = ga, sex = sex),
               notes = "One array per infant retained; adjusted for gestational age and sex")

})
safe("GSE8586", {

    o <- load_array("GSE8586", "human")
   s <- o$meta$title
    ga <- as.numeric(sub(".*?(2[3-7]) weeks.*", "\\1", o$meta$all_characteristics_audit))
    sex <- factor(ifelse(grepl("female", o$meta$all_characteristics_audit, TRUE), "F", "M"))
    add_cohort("GSE8586", "human", "umbilical cord tissue", "microarray", o$platform, o,
               rep(TRUE, nrow(o$meta)), ifelse(grepl("_bpd", s, TRUE), "Case", "Control"),
               list(ga = ga, sex = sex), notes = "Adjusted for gestational age and sex")

})
safe("GSE125873_PMA36", {

    o <- load_tar_featurecounts("GSE125873", "human")
    age <- char_value(o$meta, "age")
   dx <- char_value(o$meta, "disease")
    sex <- factor(char_value(o$meta, "gender"))
   trt <- factor(char_value(o$meta, "treatment"))
    add_cohort("GSE125873_PMA36", "human", "peripheral blood", "bulk RNA-seq", o$platform, o,
               age == "Postmenstrual age 36 weeks", ifelse(dx == "BPD", "Case", "Control"),
               list(sex = sex, treatment = trt), notes = "PMA36 only; adjusted for sex and DHA treatment")

})
safe("GSE220135_Day28", {

    o <- load_tar_twocol("GSE220135", "human", is_counts = TRUE)
   tm <- char_value(o$meta, "variable-time")
    dx <- char_value(o$meta, "variable-disease")
   ga <- as.numeric(char_value(o$meta, "covariate-ga"))
    sex <- factor(char_value(o$meta, "covariate-sex"))
    add_cohort("GSE220135_Day28", "human", "peripheral blood", "bulk RNA-seq", o$platform, o,
               tm == "Day28", ifelse(dx == "BPD", "Case", "Control"), list(ga = ga, sex = sex),
               notes = "Day28 only; adjusted for gestational age and sex")

})
safe("GSE305315", {

    f <- file.path(root, "geo_processed/GSE305315/GSE305315_counts_all_samples.csv.gz")
    o <- load_matrix_file(f, "human", is_counts = TRUE)
    pd <- read_pheno("GSE305315")
    nums <- as.integer(sub("Sample ", "", colnames(o$expr)))
    o$meta <- pd[c(seq_len(12), 12 + seq_len(10))[nums], , drop = FALSE]
    rownames(o$meta) <- colnames(o$expr)
    group <- ifelse(nums <= 12, "Case", "Control")
    add_cohort("GSE305315", "human", "purified blood neutrophils", "bulk RNA-seq", "RNA-seq", o,
               rep(TRUE, length(group)), group,
               notes = "Purified neutrophils; sample numbers 1-12 BPD and 13-22 controls; no deconvolution")

})
safe("GSE106910_MSC", {

    f <- file.path(root, "geo_processed/GSE106910/GSE106910_combined_counts_geo.txt.gz")
    o <- load_matrix_file(f, "human", is_counts = TRUE)
    pd <- read_pheno("GSE106910")
    m <- match(colnames(o$expr), pd$title)
   o$meta <- pd[m, , drop = FALSE]
   rownames(o$meta) <- colnames(o$expr)
    sev <- char_value(o$meta, "bronchopulmonary dysplasia severity")
    donor <- sub(" rep.*$", "", o$meta$title)
   passage <- as.numeric(char_value(o$meta, "passages in-vitro"))
    keep <- !is.na(sev) & sev != "N/A" & ave(passage, donor, FUN = function(z) z == min(z))
    add_cohort("GSE106910_MSC", "human", "cultured lung-derived MSC", "bulk RNA-seq", "RNA-seq", o,
               keep, ifelse(sev == "No BPD", "Control", "Case"),
               notes = "Lowest available passage per donor; cellular program cohort, not tissue composition")

})

load_transposed_geo <- function(gse, filename) {

    f <- file.path(root, "geo_processed", gse, filename)
    x <- fread(cmd = paste("gzip -cd", shQuote(f)), check.names = FALSE)
    sample_names <- as.character(x[[1]])
    mat <- t(as.matrix(x[, -1, with = FALSE]))
   storage.mode(mat) <- "numeric"
    rownames(mat) <- colnames(x)[-1]
   colnames(mat) <- sample_names
    sy <- ensembl_to_symbol(rownames(mat), "human")
    pd <- read_pheno(gse)
   m <- match(colnames(mat), pd$title)
    if (anyNA(m)) {

        m <- match(make.names(colnames(mat)), make.names(pd$title))

  }
    if (mean(is.na(m)) > 0.5 && ncol(mat) == nrow(pd)) m <- seq_len(nrow(pd))
    list(expr = collapse_matrix(mat, sy), meta = pd[m, , drop = FALSE], is_counts = TRUE, platform = "RNA-seq")

}
safe("GSE318544_AEC", {

    o <- load_transposed_geo("GSE318544", "GSE318544_P199_9_RawCounts.csv.gz")
    grp <- char_value(o$meta, "study group")
   morph <- char_value(o$meta, "cell morphology")
   trt <- char_value(o$meta, "treatment")
    donor <- char_value(o$meta, "donorid")
   keep0 <- morph == "AEC" & trt == "none"
    keep <- keep0 & !duplicated(donor)
    add_cohort("GSE318544_AEC", "human", "cultured airway epithelial cells", "bulk RNA-seq", "RNA-seq", o,
               keep, ifelse(grp == "BPD", "Case", "Control"), deconv = TRUE,
               notes = "Untreated AEC; one sample per donor; epithelial reference projection only")

})
safe("GSE318575_AEC", {

    o <- load_transposed_geo("GSE318575", "GSE318575_P199_7_RawCounts.csv.gz")
    grp <- char_value(o$meta, "studygroup")
   morph <- char_value(o$meta, "cell morphology")
   trt <- char_value(o$meta, "treatment")
    donor <- char_value(o$meta, "donorid")
   keep0 <- morph == "AEC" & trt == "none"
    keep <- keep0 & !duplicated(donor)
    add_cohort("GSE318575_AEC", "human", "cultured airway epithelial cells", "bulk RNA-seq", "RNA-seq", o,
               keep, ifelse(grp == "BPD", "Case", "Control"), deconv = TRUE,
               notes = "Untreated AEC; one sample per donor; epithelial reference projection only")

})

log_msg("Starting mouse cohorts")
safe("GSE25286_P14", {

    o <- load_array("GSE25286", "mouse")
   age <- char_value(o$meta, "age")
   tr <- char_value(o$meta, "treatment")
    add_cohort("GSE25286_P14", "mouse", "whole lung", "microarray", o$platform, o, grepl("14", age), ifelse(tr == "hyperoxia", "Case", "Control"), deconv = TRUE)

})
safe("GSE25286_P29", {

    o <- load_array("GSE25286", "mouse")
   age <- char_value(o$meta, "age")
   tr <- char_value(o$meta, "treatment")
    add_cohort("GSE25286_P29", "mouse", "whole lung", "microarray", o$platform, o, grepl("29", age), ifelse(tr == "hyperoxia", "Case", "Control"), deconv = TRUE)

})
safe("GSE29632_D3", {

    o <- load_array("GSE29632", "mouse")
   s <- o$meta$title
    keep <- grepl("Wild type day 3", s, TRUE)
    add_cohort("GSE29632_D3", "mouse", "whole lung", "microarray", o$platform, o, keep, ifelse(grepl("O2", s), "Case", "Control"), deconv = TRUE,
               notes = "Wild-type day-3 contrast")

})
safe("GSE116485_P5", {

    o <- load_array("GSE116485", "mouse")
   s <- o$meta$title
    # Anchor P5 so the pattern does not also retain the P56 samples.
  keep <- grepl("^Gsr-WT_P5-", s)
    add_cohort("GSE116485_P5", "mouse", "whole lung", "microarray", o$platform, o, keep, ifelse(grepl("Hyperoxia", s), "Case", "Control"), deconv = TRUE,
               notes = "Gsr wild-type P5 contrast")

})
safe("GSE125489_P14", {

    o <- load_array("GSE125489", "mouse")
   tissue <- char_value(o$meta, "tissue")
   tr <- char_value(o$meta, "treatment")
    add_cohort("GSE125489_P14", "mouse", "whole lung", "microarray", o$platform, o, tissue == "lung", ifelse(tr == "hyperoxia", "Case", "Control"), deconv = TRUE)

})
safe("GSE164699_WT_PBS", {

    o <- load_array("GSE164699", "mouse")
   gt <- char_value(o$meta, "genotype")
   pre <- char_value(o$meta, "prenatal treatment")
   ex <- char_value(o$meta, "postnatal exposure")
    keep <- grepl("WT", gt) & pre == "PBS"
    add_cohort("GSE164699_WT_PBS", "mouse", "whole lung", "microarray", o$platform, o, keep, ifelse(grepl("hyperoxia", ex, TRUE), "Case", "Control"), deconv = TRUE)

})
safe("GSE87350_WT", {

    o <- load_array("GSE87350", "mouse")
   gt <- char_value(o$meta, "genotype/variation")
   tr <- char_value(o$meta, "treatment")
    add_cohort("GSE87350_WT", "mouse", "whole lung", "microarray", o$platform, o, gt == "wild type", ifelse(tr == "hyperoxia", "Case", "Control"), deconv = TRUE)

})
safe("GSE89730_P5", {

    o <- load_array("GSE89730", "mouse")
   trt <- char_value(o$meta, "treatment")
   ex <- char_value(o$meta, "exposed")
   tp <- char_value(o$meta, "time point")
    keep <- trt == "scrambled" & tp == "p5"
    add_cohort("GSE89730_P5", "mouse", "whole lung", "microarray", o$platform, o, keep, ifelse(ex == "hyperoxia", "Case", "Control"), deconv = TRUE)

})
safe("GSE89730_P14", {

    o <- load_array("GSE89730", "mouse")
   trt <- char_value(o$meta, "treatment")
   ex <- char_value(o$meta, "exposed")
   tp <- char_value(o$meta, "time point")
    keep <- trt == "scrambled" & tp == "p14"
    add_cohort("GSE89730_P14", "mouse", "whole lung", "microarray", o$platform, o, keep, ifelse(ex == "hyperoxia", "Case", "Control"), deconv = TRUE)

})
safe("GSE97804_PND7", {

    f <- file.path(root, "geo_processed/GSE97804/GSE97804_KL-Disparity-O2-Feb2017.coding-genes.qn.txt.gz")
    x <- fread(cmd = paste("gzip -cd", shQuote(f)))
   ids <- x$GeneSymbol
    mat <- as.matrix(x[, -(1:2), with = FALSE])
   storage.mode(mat) <- "numeric"
   rownames(mat) <- ids
    o <- list(expr = collapse_matrix(mat, ids), meta = read_pheno("GSE97804"), is_counts = FALSE, platform = "RNA-seq QN")
    o$meta <- o$meta[match(colnames(o$expr), o$meta$title), , drop = FALSE]
    day <- char_value(o$meta, "day")
   ox <- char_value(o$meta, "oxygen status")
   sex <- factor(char_value(o$meta, "Sex"))
    add_cohort("GSE97804_PND7", "mouse", "whole lung", "bulk RNA-seq", o$platform, o, day == "PND7", ifelse(ox == "Hyperoxia", "Case", "Control"), list(sex = sex), deconv = TRUE)

})
safe("GSE97804_PND21", {

    f <- file.path(root, "geo_processed/GSE97804/GSE97804_KL-Disparity-O2-Feb2017.coding-genes.qn.txt.gz")
    x <- fread(cmd = paste("gzip -cd", shQuote(f)))
   ids <- x$GeneSymbol
    mat <- as.matrix(x[, -(1:2), with = FALSE])
   storage.mode(mat) <- "numeric"
   rownames(mat) <- ids
    o <- list(expr = collapse_matrix(mat, ids), meta = read_pheno("GSE97804"), is_counts = FALSE, platform = "RNA-seq QN")
    o$meta <- o$meta[match(colnames(o$expr), o$meta$title), , drop = FALSE]
    day <- char_value(o$meta, "day")
   ox <- char_value(o$meta, "oxygen status")
   sex <- factor(char_value(o$meta, "Sex"))
    add_cohort("GSE97804_PND21", "mouse", "whole lung", "bulk RNA-seq", o$platform, o, day == "PND21", ifelse(ox == "Hyperoxia", "Case", "Control"), list(sex = sex), deconv = TRUE)

})
safe("GSE145912_Saline", {

    f <- file.path(root, "geo_processed/GSE145912/GSE145912_Raw.counts.txt.gz")
    o <- load_matrix_file(f, "mouse", is_counts = TRUE)
    o$meta <- read_pheno("GSE145912")[match(c(paste0("Saline/Room_Air_",1:3),paste0("Saline/Hyperoxia_",1:3)), read_pheno("GSE145912")$title),,drop=FALSE]
    idx <- c(1:3,7:9)
   o$expr <- o$expr[,idx,drop=FALSE]
   rownames(o$meta) <- colnames(o$expr)
    add_cohort("GSE145912_Saline", "mouse", "whole lung", "bulk RNA-seq", "RNA-seq", o, rep(TRUE,6), c(rep("Control",3),rep("Case",3)), deconv = TRUE)

})
safe("GSE162853_PND5", {

    f <- file.path(root, "geo_processed/GSE162853/GSE162853_FCG_RNAseq_combine.featureCounts-genes.txt.gz")
    x <- fread(cmd = paste("gzip -cd", shQuote(f)))
   ids <- x$GeneSymbol
    mat <- as.matrix(x[, -(1:3), with=FALSE])
   storage.mode(mat)<-"numeric"
   rownames(mat)<-ids
    o <- list(expr=collapse_matrix(mat,ids),meta=read_pheno("GSE162853"),is_counts=TRUE,platform="RNA-seq")
    o$meta<-o$meta[match(colnames(o$expr),o$meta$title),,drop=FALSE]
    age<-char_value(o$meta,"age")
   ox<-char_value(o$meta,"treatment")
   gt<-factor(char_value(o$meta,"genotype"))
    add_cohort("GSE162853_PND5","mouse","whole lung","bulk RNA-seq","RNA-seq",o,age=="Postnatal day 5",ifelse(ox=="Hyperoxia","Case","Control"),list(genotype=gt),deconv=TRUE)

})
safe("GSE162853_PND21", {

    f <- file.path(root, "geo_processed/GSE162853/GSE162853_FCG_RNAseq_combine.featureCounts-genes.txt.gz")
    x <- fread(cmd = paste("gzip -cd", shQuote(f)))
   ids <- x$GeneSymbol
    mat <- as.matrix(x[, -(1:3), with=FALSE])
   storage.mode(mat)<-"numeric"
   rownames(mat)<-ids
    o <- list(expr=collapse_matrix(mat,ids),meta=read_pheno("GSE162853"),is_counts=TRUE,platform="RNA-seq")
    o$meta<-o$meta[match(colnames(o$expr),o$meta$title),,drop=FALSE]
    age<-char_value(o$meta,"age")
   ox<-char_value(o$meta,"treatment")
   gt<-factor(char_value(o$meta,"genotype"))
    add_cohort("GSE162853_PND21","mouse","whole lung","bulk RNA-seq","RNA-seq",o,age=="Postnatal day 21",ifelse(ox=="Hyperoxia","Case","Control"),list(genotype=gt),deconv=TRUE)

})
safe("GSE206087_WT", {

    f <- file.path(root,"geo_processed/GSE206087/GSE206087_lung_counts.txt.gz")
    o<-load_matrix_file(f,"mouse",is_counts=TRUE)
   pd<-read_pheno("GSE206087")
    ids<-sub(".*GSD","GSD",pd$title)
   o$meta<-pd[match(colnames(o$expr),ids),,drop=FALSE]
    gt<-char_value(o$meta,"genotype")
   tr<-char_value(o$meta,"treatment")
    add_cohort("GSE206087_WT","mouse","whole lung","bulk RNA-seq","RNA-seq",o,gt=="WT",ifelse(tr=="Hyperoxia","Case","Control"),deconv=TRUE)

})
safe("GSE228125_WT", {

    o<-load_tar_twocol("GSE228125","mouse")
   gt<-char_value(o$meta,"genotype")
   tr<-char_value(o$meta,"treatment")
    add_cohort("GSE228125_WT","mouse","whole lung","bulk RNA-seq","RNA-seq",o,gt=="Wild Type",ifelse(tr=="Hyperoxia","Case","Control"),deconv=TRUE)

})
safe("GSE255744_SeS_PN3", {

    f<-file.path(root,"geo_processed/GSE255744/GSE255744_gene_expression.xlsx")
    x<-read.xlsx(f,sheet="raw_count")
   gi<-read.xlsx(f,sheet="group_information")
    ids<-x[[1]]
   mat<-as.matrix(x[,-1])
   storage.mode(mat)<-"numeric"
   rownames(mat)<-ids
    sy<-ensembl_to_symbol(ids,"mouse")
   o<-list(expr=collapse_matrix(mat,sy),meta=gi,is_counts=TRUE,platform="RNA-seq")
    rownames(o$meta)<-as.character(gi$Mouse)
   o$meta<-o$meta[colnames(o$expr),,drop=FALSE]
    keep<-o$meta[["P.@.Sac.Date"]]==3 & o$meta$Treat=="SeS"
    add_cohort("GSE255744_SeS_PN3","mouse","whole lung","bulk RNA-seq","RNA-seq",o,keep,ifelse(o$meta$Hyperoxia=="O2","Case","Control"),deconv=TRUE)

})

manifest_df <- do.call(rbind, manifest)
rownames(manifest_df) <- NULL
write.csv(manifest_df, file.path(table_dir, "cohort_manifest.csv"), row.names = FALSE)

make_programs <- function(species) {

    gmt <- if (species == "human") {

        file.path(analysis_dir, "gene_sets", "h.all.v2026.1.Hs.symbols.gmt")

  } else {

        file.path(analysis_dir, "gene_sets", "mh.all.v2025.1.Mm.symbols.gmt")

  }
    h <- gmtPathways(gmt)
    get <- function(n) unique(h[[paste0("HALLMARK_", n)]])
    p <- list(
      Hypoxia=get("HYPOXIA"), ROS=get("REACTIVE_OXYGEN_SPECIES_PATHWAY"),
      Inflammation=get("INFLAMMATORY_RESPONSE"), IFN_alpha=get("INTERFERON_ALPHA_RESPONSE"),
      IFN_gamma=get("INTERFERON_GAMMA_RESPONSE"), TNF_NFkB=get("TNFA_SIGNALING_VIA_NFKB"),
      EMT_ECM=get("EPITHELIAL_MESENCHYMAL_TRANSITION"), Angiogenesis=get("ANGIOGENESIS"),
      UPR=get("UNFOLDED_PROTEIN_RESPONSE"), Apoptosis=get("APOPTOSIS"),
      Proliferation=unique(c(get("E2F_TARGETS"),get("G2M_CHECKPOINT"),get("MYC_TARGETS_V1"))),
      Complement=get("COMPLEMENT"), Coagulation=get("COAGULATION"),
      IL6_STAT3=get("IL6_JAK_STAT3_SIGNALING"), TGF_beta=get("TGF_BETA_SIGNALING")
    )
    custom_h <- list(
      Fibrosis=c("COL1A1","COL1A2","COL3A1","COL5A1","FN1","POSTN","THBS1","LOX","ACTA2","TAGLN","CTGF","SERPINE1","TIMP1","MMP2","MMP9","PDGFRA","PDGFRB"),
      Senescence_SASP=c("CDKN1A","CDKN2A","TP53","GLB1","IL1A","IL1B","IL6","CXCL8","CXCL1","CXCL2","CCL2","MMP3","MMP9","SERPINE1","IGFBP3","IGFBP7"),
      NRF2_antioxidant=c("NFE2L2","KEAP1","NQO1","HMOX1","GCLC","GCLM","SLC7A11","TXNRD1","SRXN1","PRDX1","FTH1","FTL","ABCC1","GSR","GPX2","CAT","SOD1","SOD2"),
      Macrophage_activation=c("CD68","ADGRE1","CSF1R","FCGR1A","FCGR3A","ITGAM","LYZ","MARCO","PPARG","MERTK","TREM2","TYROBP","LST1","CTSS","IL1B","TNF","NOS2","ARG1","MRC1","CCL2")
    )
    if (species == "human") p <- c(p, custom_h) else {

        manual <- c(FCGR1A="Fcgr1", FCGR3A="Fcgr3", ADGRE1="Adgre1")
        valid <- keys(org.Mm.eg.db, keytype = "SYMBOL")
        custom_m <- lapply(custom_h, function(g) {

            z <- paste0(substr(g,1,1),tolower(substr(g,2,nchar(g))))
            z[g %in% names(manual)] <- manual[g[g %in% names(manual)]]
            unique(z[z %in% valid])

    })
        p <- c(p, custom_m)

  }
    p[lengths(p) >= 5]

}

programs <- list(human = make_programs("human"), mouse = make_programs("mouse"))
gsea_all <- list()
for (id in names(cohorts)) {

    z <- cohorts[[id]]
   tt <- z$table
    stat_col <- if ("t" %in% colnames(tt)) "t" else "logFC"
    ranks <- tt[[stat_col]]
   names(ranks) <- tt$gene
    ranks <- sort(ranks[is.finite(ranks) & !duplicated(names(ranks))], decreasing = TRUE)
    fg <- suppressWarnings(fgseaMultilevel(programs[[z$species]], ranks, minSize = 8, maxSize = 500, eps = 1e-20))
    fg$cohort <- id
   fg$species <- z$species
   fg$tissue <- z$tissue
    fg$leadingEdge <- vapply(fg$leadingEdge, paste, collapse = ";", FUN.VALUE = character(1))
    gsea_all[[id]] <- as.data.frame(fg)

}
gsea_df <- do.call(rbind, gsea_all)
 rownames(gsea_df) <- NULL
write.csv(gsea_df, file.path(table_dir, "spatial_program_GSEA_all_cohorts.csv"), row.names = FALSE)

meta_genes <- function(ids, label) {

    tabs <- lapply(ids, function(id) {

        x <- cohorts[[id]]$table[, c("gene","logFC","P.Value","adj.P.Val")]
        names(x)[-1] <- paste0(names(x)[-1], "_", id)
     x

  })
    merged <- Reduce(function(x,y) merge(x,y,by="gene",all=TRUE), tabs)
    out <- lapply(seq_len(nrow(merged)), function(i) {

        lf <- as.numeric(merged[i, grep("^logFC_",names(merged))])
     pv <- as.numeric(merged[i, grep("^P.Value_",names(merged))])
        ok <- is.finite(lf)&is.finite(pv)&pv>0
        if (!any(ok)) return(NULL)
        z <- sign(lf[ok]) * qnorm(pmax(pv[ok],1e-300)/2, lower.tail=FALSE)
        zm <- sum(z)/sqrt(length(z))
     pm <- 2*pnorm(-abs(zm))
        data.frame(gene=merged$gene[i],group=label,n_cohorts=sum(ok),n_up=sum(lf[ok]>0),n_down=sum(lf[ok]<0),
                   consistency=max(sum(lf[ok]>0),sum(lf[ok]<0))/sum(ok),mean_logFC=mean(lf[ok]),meta_z=zm,meta_p=pm)

  })
    out <- do.call(rbind,out)
   out$meta_FDR <- p.adjust(out$meta_p,"BH")
    out[order(out$meta_FDR,-abs(out$meta_z)),]

}

groups <- list(
  human_blood = names(cohorts)[vapply(cohorts,function(x)x$species=="human" && grepl("blood|cord tissue",x$tissue),logical(1))],
  human_lung_cells = names(cohorts)[vapply(cohorts,function(x)x$species=="human" && grepl("lung-derived|airway",x$tissue),logical(1))],
  mouse_whole_lung = names(cohorts)[vapply(cohorts,function(x)x$species=="mouse" && x$tissue=="whole lung",logical(1))]
)
meta_gene_all <- do.call(rbind,lapply(names(groups),function(g) meta_genes(groups[[g]],g)))
write.csv(meta_gene_all,file.path(table_dir,"cross_cohort_gene_meta_analysis.csv"),row.names=FALSE)
consistent_genes <- subset(meta_gene_all,n_cohorts>=3 & consistency>=0.70 & meta_FDR<0.05)
write.csv(consistent_genes,file.path(table_dir,"cross_cohort_consistent_genes.csv"),row.names=FALSE)

meta_path <- do.call(rbind,lapply(names(groups),function(g){

    x<-subset(gsea_df,cohort%in%groups[[g]])
    do.call(rbind,lapply(split(x,x$pathway),function(d){

        ok<-is.finite(d$NES)&is.finite(d$pval)&d$pval>0
        z<-sign(d$NES[ok])*qnorm(pmax(d$pval[ok],1e-300)/2,lower.tail=FALSE)
     zm<-sum(z)/sqrt(length(z))
        data.frame(group=g,pathway=d$pathway[1],n_cohorts=sum(ok),n_up=sum(d$NES[ok]>0),n_down=sum(d$NES[ok]<0),consistency=max(sum(d$NES[ok]>0),sum(d$NES[ok]<0))/sum(ok),mean_NES=mean(d$NES[ok]),meta_z=zm,meta_p=2*pnorm(-abs(zm)))

  }))

}))
meta_path$meta_FDR<-ave(meta_path$meta_p,meta_path$group,FUN=function(x)p.adjust(x,"BH"))
meta_path<-meta_path[order(meta_path$group,meta_path$meta_FDR),]
write.csv(meta_path,file.path(table_dir,"cross_cohort_spatial_program_meta_analysis.csv"),row.names=FALSE)

membership <- do.call(rbind,lapply(c("human","mouse"),function(sp){

    do.call(rbind,lapply(names(programs[[sp]]),function(p)data.frame(species=sp,program=p,gene=programs[[sp]][[p]])))

}))
write.csv(membership,file.path(table_dir,"spatial_program_gene_sets.csv"),row.names=FALSE)

for (g in names(groups)) {

    d<-subset(meta_path,group==g)
   d$score<-sign(d$mean_NES)*pmin(-log10(d$meta_FDR+1e-300),20)
    p<-ggplot(d,aes(x=1,y=reorder(pathway,score),fill=score))+geom_tile()+geom_text(aes(label=sprintf("%.2f",mean_NES)),size=3)+
      scale_fill_gradient2(low="#2166AC",mid="white",high="#B2182B",midpoint=0)+theme_bw(base_size=10)+
      theme(axis.text.x=element_blank(),axis.ticks.x=element_blank())+labs(x=NULL,y=NULL,fill="signed -log10 FDR",title=paste("Consistent spatial programs:",g))
    ggsave(file.path(plot_dir,paste0(g,"_spatial_programs.png")),p,width=7,height=8,dpi=200)

}

wb<-createWorkbook()
for(nm in c("Cohort manifest","Consistent genes","Gene meta-analysis","Program meta-analysis","Program GSEA")) addWorksheet(wb,nm)
writeData(wb,"Cohort manifest",manifest_df)
writeData(wb,"Consistent genes",consistent_genes)
writeData(wb,"Gene meta-analysis",meta_gene_all)
writeData(wb,"Program meta-analysis",meta_path)
writeData(wb,"Program GSEA",gsea_df)
saveWorkbook(wb,file.path(out_dir,"BPD_bulk_differential_enrichment_summary.xlsx"),overwrite=TRUE)
writeLines(capture.output(sessionInfo()),file.path(out_dir,"sessionInfo.txt"))
log_msg("DIFF_ENRICHMENT_COMPLETE: ",length(cohorts)," contrasts")

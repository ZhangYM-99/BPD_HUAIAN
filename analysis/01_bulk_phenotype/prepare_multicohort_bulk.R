# Analysis: 01_bulk_phenotype
# Purpose: Build and audit the six-study, eight-contrast bulk phenotype.
# Status: retained. See docs/WORKFLOW.md before running.
# Execute from the repository root; data paths are documented in config/path_layout.json.

set.seed(20261023)
suppressPackageStartupMessages({

    library(data.table)
    library(openxlsx)
    library(edgeR)
    library(limma)
    library(sva)
    library(AnnotationDbi)
    library(org.Mm.eg.db)
    library(ggplot2)
    library(patchwork)

})

root <- "data/server/BPD_HUAIAN/Scissor_BPD_multicohort_PublicP14_20261023"
data_dir <- file.path(root, "data")
audit_dir <- file.path(root, "audit")
processed_dir <- file.path(root, "processed")
figure_dir <- file.path(root, "bulk_qc/figures")
table_dir <- file.path(root, "bulk_qc/tables")
dir.create(processed_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)

read_pheno <- function(gse) {

    x <- read.csv(file.path(audit_dir, paste0(gse, "_1_pheno.csv")), check.names = FALSE)
    rownames(x) <- x$geo_accession_audit
    x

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

clean_symbol <- function(x) {

    x <- trimws(as.character(x))
    x <- sub("///.*$", "", x)
    x <- sub("//.*$", "", x)
    x <- sub(";.*$", "", x)
    x <- sub("\\|.*$", "", x)
    x[x %in% c("", "---", "NA", "na")] <- NA_character_
    x

}

ensembl_to_symbol <- function(ids) {

    ids0 <- sub("\\..*$", "", ids)
    suppressMessages(unname(mapIds(org.Mm.eg.db, keys = unique(ids0), column = "SYMBOL",
      keytype = "ENSEMBL", multiVals = "first")[ids0]))

}

collapse_symbols <- function(mat, symbols, counts = FALSE) {

    symbols <- clean_symbol(symbols)
    keep <- !is.na(symbols) & nzchar(symbols) & rowSums(is.finite(mat)) > 0
    mat <- mat[keep, , drop = FALSE]
    symbols <- symbols[keep]
    if (counts) {

        out <- rowsum(mat, group = symbols, reorder = FALSE, na.rm = TRUE)

  } else {

        out <- avereps(mat, ID = symbols)

  }
    out[!is.finite(out)] <- 0
    out

}

voom_expression <- function(counts, group, covariates = NULL) {

    group <- factor(group, levels = c("Control", "Case"))
    md <- data.frame(group = group)
    if (!is.null(covariates)) md <- cbind(md, covariates)
    design <- model.matrix(~ ., data = md)
    if (qr(design)$rank < ncol(design)) design <- model.matrix(~ group)
    d <- DGEList(round(pmax(counts, 0)))
    keep <- filterByExpr(d, design = design)
    d <- calcNormFactors(d[keep, , keep.lib.sizes = FALSE])
    voom(d, design, plot = FALSE)$E

}

make_entry <- function(expr, sample, group, cohort, study, age, source,
                       covariate = NULL, residualize = FALSE) {

    stopifnot(length(sample) == ncol(expr), length(group) == ncol(expr))
    meta <- data.frame(
      original_sample = sample,
      group = factor(group, levels = c("Control", "Case")),
      phenotype = as.integer(group == "Case"),
      cohort = cohort,
      study = study,
      age = age,
      source = source,
      stringsAsFactors = FALSE
    )
    if (!is.null(covariate)) meta$covariate <- as.character(covariate)
    if (residualize && !is.null(covariate) && length(unique(covariate)) > 1) {

        design_keep <- model.matrix(~ group, data = meta)
        expr <- removeBatchEffect(expr, batch = factor(covariate), design = design_keep)

  }
    new_names <- paste0(cohort, "__", make.names(sample, unique = TRUE))
    colnames(expr) <- new_names
    meta$sample_id <- new_names
    rownames(meta) <- new_names
    list(expr = expr, meta = meta)

}

entries <- list()

message("[1/8] GSE97804 PND7 and PND21")
f <- file.path(data_dir, "GSE97804/GSE97804_KL-Disparity-O2-Feb2017.coding-genes.qn.txt.gz")
x <- fread(cmd = paste("gzip -cd", shQuote(f)), check.names = FALSE)
sample_cols <- setdiff(colnames(x), c("GeneId", "GeneSymbol"))
m <- as.matrix(x[, ..sample_cols])
 storage.mode(m) <- "double"
m <- collapse_symbols(m, x$GeneSymbol, counts = FALSE)
if (quantile(m, 0.99, na.rm = TRUE) > 100) m <- log2(pmax(m, 0) + 1)
pd <- read_pheno("GSE97804")
pd <- pd[match(sample_cols, pd$title), , drop = FALSE]
day <- char_value(pd, "day")
 oxygen <- char_value(pd, "oxygen status")
 sex <- char_value(pd, "Sex")
for (d in c("PND7", "PND21")) {

    keep <- day == d
    nm <- paste0("GSE97804_", d)
    entries[[nm]] <- make_entry(m[, keep, drop = FALSE], sample_cols[keep],
      ifelse(oxygen[keep] == "Hyperoxia", "Case", "Control"), nm, "GSE97804", d,
      "RNA-seq QN", covariate = sex[keep], residualize = TRUE)

}

message("[2/8] GSE145912 saline contrast")
f <- file.path(data_dir, "GSE145912/GSE145912_Raw.counts.txt.gz")
x <- fread(cmd = paste("gzip -cd", shQuote(f)), check.names = FALSE)
use <- c("SAL/RA_1", "SAL/RA_2", "SAL/RA_3", "SAL/HYP_1", "SAL/HYP_2", "SAL/HYP_3")
m <- as.matrix(x[, ..use])
 storage.mode(m) <- "double"
m <- collapse_symbols(m, x$GID, counts = TRUE)
grp <- c(rep("Control", 3), rep("Case", 3))
m <- voom_expression(m, grp)
entries[["GSE145912_Saline"]] <- make_entry(m, use, grp, "GSE145912_Saline", "GSE145912",
  "neonatal", "bulk RNA-seq")

message("[3/8] GSE162853 PND5 and PND21")
f <- file.path(data_dir, "GSE162853/GSE162853_FCG_RNAseq_combine.featureCounts-genes.txt.gz")
x <- fread(cmd = paste("gzip -cd", shQuote(f)), check.names = FALSE)
sample_cols <- setdiff(colnames(x), c("GeneID", "GeneSymbol", "GeneBiotype"))
sample_cols[sample_cols == "PND1_XXF_RA_34"] <- "PND21_XXF_RA_34"
setnames(x, old = "PND1_XXF_RA_34", new = "PND21_XXF_RA_34", skip_absent = TRUE)
m0 <- as.matrix(x[, ..sample_cols])
 storage.mode(m0) <- "double"
m0 <- collapse_symbols(m0, x$GeneSymbol, counts = TRUE)
for (d in c("PND5", "PND21")) {

    keep <- grepl(paste0("^", d, "_"), sample_cols)
    ss <- sample_cols[keep]
    tokens <- strsplit(ss, "_", fixed = TRUE)
    genotype <- vapply(tokens, `[`, character(1), 2)
    exposure <- vapply(tokens, `[`, character(1), 3)
    grp <- ifelse(exposure == "O2", "Case", "Control")
    m <- voom_expression(m0[, keep, drop = FALSE], grp, data.frame(genotype = factor(genotype)))
    nm <- paste0("GSE162853_", d)
    entries[[nm]] <- make_entry(m, ss, grp, nm, "GSE162853", d, "bulk RNA-seq",
      covariate = genotype, residualize = TRUE)

}

message("[4/8] GSE206087 WT lung")
f <- file.path(data_dir, "GSE206087/GSE206087_lung_counts.txt.gz")
x <- fread(cmd = paste("gzip -cd", shQuote(f)), check.names = FALSE)
ids <- x[[1]]
 sample_cols <- colnames(x)[-1]
m0 <- as.matrix(x[, -1, with = FALSE])
 storage.mode(m0) <- "double"
m0 <- collapse_symbols(m0, ensembl_to_symbol(ids), counts = TRUE)
pd <- read_pheno("GSE206087")
sample_key <- sub("^.*(GSD[0-9]+)$", "\\1", pd$title)
pd <- pd[match(sample_cols, sample_key), , drop = FALSE]
gt <- char_value(pd, "genotype")
 tr <- char_value(pd, "treatment")
 tissue <- char_value(pd, "tissue")
keep <- gt == "WT" & tolower(tissue) == "lung"
grp <- ifelse(tr[keep] == "Hyperoxia", "Case", "Control")
m <- voom_expression(m0[, keep, drop = FALSE], grp)
entries[["GSE206087_WT"]] <- make_entry(m, sample_cols[keep], grp, "GSE206087_WT", "GSE206087",
  "neonatal", "bulk RNA-seq")

message("[5/8] GSE228125 WT lung")
tarfile <- file.path(data_dir, "GSE228125/GSE228125_RAW.tar")
extract_dir <- file.path(root, "work_extract/GSE228125")
dir.create(extract_dir, recursive = TRUE, showWarnings = FALSE)
if (!length(list.files(extract_dir, pattern = "\\.gz$"))) untar(tarfile, exdir = extract_dir)
fs <- sort(list.files(extract_dir, pattern = "\\.txt\\.gz$", full.names = TRUE))
vals <- lapply(fs, function(ff) {

    z <- fread(cmd = paste("gzip -cd", shQuote(ff)), check.names = FALSE)
    ans <- setNames(as.numeric(z[[2]]), as.character(z[[1]]))
    attr(ans, "internal_sample") <- colnames(z)[2]
    ans

})
internal_names <- vapply(vals, function(z) attr(z, "internal_sample"), character(1))
genes <- Reduce(intersect, lapply(vals, names))
m0 <- do.call(cbind, lapply(vals, function(z) z[genes]))
rownames(m0) <- genes
gsms <- sub("_.*$", "", basename(fs))
 colnames(m0) <- gsms
m0 <- collapse_symbols(m0, genes, counts = FALSE)
if (quantile(m0, 0.99, na.rm = TRUE) > 100) m0 <- log2(pmax(m0, 0) + 1)
# The GEO sample titles are mismatched to the supplementary files in this series.
# Use the expression-file header (WT_HO / WT_NO), not the GEO title, to identify
# genotype and oxygen exposure. This also resolves the previously inverted signal.
keep <- grepl("^WT_", internal_names)
grp <- ifelse(grepl("_HO_", internal_names[keep]), "Case", "Control")
sample_names <- paste(gsms[keep], internal_names[keep], sep = "_")
entries[["GSE228125_WT"]] <- make_entry(m0[, keep, drop = FALSE], sample_names, grp,
  "GSE228125_WT", "GSE228125", "neonatal", "normalized bulk RNA-seq")

message("[6/8] GSE255744 SeS PN3")
f <- file.path(data_dir, "GSE255744/GSE255744_gene_expression.xlsx")
x <- read.xlsx(f, sheet = "raw_count", check.names = FALSE)
gi <- read.xlsx(f, sheet = "group_information", check.names = FALSE)
sample_cols <- intersect(colnames(x)[-1], as.character(gi$Mouse))
m0 <- as.matrix(x[, sample_cols, drop = FALSE])
 storage.mode(m0) <- "double"
m0 <- collapse_symbols(m0, ensembl_to_symbol(x[[1]]), counts = TRUE)
gi <- gi[match(sample_cols, as.character(gi$Mouse)), , drop = FALSE]
keep <- gi[["P.@.Sac.Date"]] == 3 & gi$Treat == "SeS"
grp <- ifelse(gi$Hyperoxia[keep] == "O2", "Case", "Control")
m <- voom_expression(m0[, keep, drop = FALSE], grp)
entries[["GSE255744_SeS_PN3"]] <- make_entry(m, sample_cols[keep], grp,
  "GSE255744_SeS_PN3", "GSE255744", "PN3", "bulk RNA-seq")

message("[7/8] Harmonizing 8 contrasts")
stopifnot(length(entries) == 8L)
manifest <- do.call(rbind, lapply(entries, function(z) {

    data.frame(
      cohort = unique(z$meta$cohort), study = unique(z$meta$study), age = unique(z$meta$age),
      source = unique(z$meta$source), n_control = sum(z$meta$group == "Control"),
      n_case = sum(z$meta$group == "Case"), genes = nrow(z$expr), stringsAsFactors = FALSE
    )

}))
rownames(manifest) <- NULL
stopifnot(all(manifest$n_case >= 3), all(manifest$n_control >= 3))

common_genes <- Reduce(intersect, lapply(entries, function(z) rownames(z$expr)))
combined <- do.call(cbind, lapply(entries, function(z) z$expr[common_genes, , drop = FALSE]))
meta <- as.data.frame(rbindlist(lapply(entries, `[[`, "meta"), fill = TRUE), stringsAsFactors = FALSE)
rownames(meta) <- meta$sample_id
meta <- meta[colnames(combined), , drop = FALSE]
keep_gene <- apply(combined, 1, sd, na.rm = TRUE) > 1e-6 & rowSums(is.finite(combined)) == ncol(combined)
combined <- combined[keep_gene, , drop = FALSE]

# Put all RNA-seq samples on one distribution before empirical-Bayes batch correction.
bulk_qn <- normalizeBetweenArrays(combined, method = "quantile")
mod <- model.matrix(~ phenotype, data = meta)
bulk_corrected <- ComBat(dat = bulk_qn, batch = factor(meta$cohort), mod = mod,
  par.prior = TRUE, prior.plots = FALSE)
stopifnot(identical(colnames(bulk_corrected), rownames(meta)), all(is.finite(bulk_corrected)))

phenotype <- setNames(meta$phenotype, meta$sample_id)
stopifnot(sum(phenotype == 0) == sum(phenotype == 1), length(phenotype) == 94L)
manifest$included_genes_common <- nrow(bulk_corrected)
write.csv(manifest, file.path(table_dir, "multicohort_manifest.csv"), row.names = FALSE)
write.csv(meta, file.path(table_dir, "multicohort_sample_metadata.csv"), row.names = FALSE)

saveRDS(list(
  bulk_expr = bulk_corrected,
  phenotype = phenotype,
  sample_metadata = meta,
  manifest = manifest,
  bulk_qn_before_combat = bulk_qn,
  preparation = list(
    studies = 6L, contrasts = 8L, samples = 94L,
    batch_correction = "bulk-only quantile normalization followed by ComBat; phenotype preserved",
    gse162853_note = "Corrected deposited sample-name typo PND1_XXF_RA_34 to PND21_XXF_RA_34",
    gse228125_note = "Used internal WT_HO/WT_NO expression-file headers because GEO sample titles are mismatched to supplementary files",
    generated = as.character(Sys.time())
  )
), file.path(processed_dir, "BPD_multicohort_RNAseq_8contrasts_94samples.rds"), compress = FALSE)

message("[8/8] Bulk QC and differential signal")
pca_df <- function(mat, stage) {

    vv <- head(order(apply(mat, 1, var), decreasing = TRUE), min(3000L, nrow(mat)))
    pc <- prcomp(t(mat[vv, , drop = FALSE]), center = TRUE, scale. = FALSE)
    ve <- 100 * pc$sdev^2 / sum(pc$sdev^2)
    out <- cbind(meta, PC1 = pc$x[, 1], PC2 = pc$x[, 2])
    out$stage <- stage
    attr(out, "ve") <- ve[1:2]
    out

}
p_before <- pca_df(bulk_qn, "Before ComBat")
p_after <- pca_df(bulk_corrected, "After ComBat")
write.csv(p_after, file.path(table_dir, "bulk_PCA_after_correction.csv"), row.names = FALSE)

design <- model.matrix(~ factor(meta$phenotype, levels = c(0, 1)))
fit <- eBayes(lmFit(bulk_corrected, design), trend = TRUE, robust = TRUE)
de <- topTable(fit, coef = 2, number = Inf, sort.by = "P")
de$gene <- rownames(de)
write.csv(de, file.path(table_dir, "multicohort_corrected_case_vs_control_DE.csv"), row.names = FALSE)

counts <- rbind(
  data.frame(cohort = manifest$cohort, group = "Control", n = manifest$n_control),
  data.frame(cohort = manifest$cohort, group = "Case", n = manifest$n_case)
)
p1 <- ggplot(counts, aes(cohort, n, fill = group)) +
  geom_col(position = "stack", width = 0.75) + coord_flip() +
  scale_fill_manual(values = c(Control = "#4C78A8", Case = "#E45756")) +
  labs(title = "A  Multi-cohort BPD RNA-seq design", x = NULL, y = "Samples", fill = NULL) +
  theme_bw(base_size = 10) + theme(panel.grid.minor = element_blank())

ve0 <- attr(p_before, "ve")
 ve1 <- attr(p_after, "ve")
p2 <- ggplot(p_before, aes(PC1, PC2, colour = cohort, shape = group)) +
  geom_point(size = 2.5, alpha = 0.9) +
  labs(title = "B  Before cohort correction", x = sprintf("PC1 (%.1f%%)", ve0[1]),
       y = sprintf("PC2 (%.1f%%)", ve0[2]), colour = "Cohort", shape = NULL) +
  theme_bw(base_size = 10) + theme(legend.position = "right")
p3 <- ggplot(p_after, aes(PC1, PC2, colour = group, shape = cohort)) +
  geom_point(size = 2.5, alpha = 0.9) +
  scale_colour_manual(values = c(Control = "#4C78A8", Case = "#E45756")) +
  scale_shape_manual(values = c(16, 17, 15, 18, 3, 7, 8, 4)) +
  labs(title = "C  After ComBat (phenotype preserved)", x = sprintf("PC1 (%.1f%%)", ve1[1]),
       y = sprintf("PC2 (%.1f%%)", ve1[2]), colour = NULL, shape = "Cohort") +
  theme_bw(base_size = 10) + theme(legend.position = "right")

vol <- transform(de, neglog10FDR = -log10(pmax(adj.P.Val, 1e-300)),
                 direction = ifelse(adj.P.Val < 0.05 & logFC > 0, "Case up",
                   ifelse(adj.P.Val < 0.05 & logFC < 0, "Control up", "NS")))
p4 <- ggplot(vol, aes(logFC, neglog10FDR, colour = direction)) +
  geom_point(size = 0.7, alpha = 0.6) +
  scale_colour_manual(values = c("Case up" = "#D7191C", "Control up" = "#2C7BB6", NS = "#BDBDBD")) +
  labs(title = "D  Preserved hyperoxia/BPD signal", x = "Corrected log2 fold change",
       y = expression(-log[10](FDR)), colour = NULL) +
  theme_bw(base_size = 10) + theme(legend.position = "top")

fig <- (p1 | p2) / (p3 | p4) +
  plot_annotation(title = "Public BPD bulk RNA-seq phenotype used for Scissor",
    subtitle = sprintf("6 independent studies | 8 contrasts | 94 whole-lung samples (47 case, 47 control) | %s common genes", format(nrow(bulk_corrected), big.mark = ",")))
ggsave(file.path(figure_dir, "Figure_Bulk_Multicohort_QC.png"), fig, width = 15, height = 11, dpi = 300, bg = "white")
ggsave(file.path(figure_dir, "Figure_Bulk_Multicohort_QC.pdf"), fig, width = 15, height = 11, device = cairo_pdf, bg = "white")

cat("PREP_COMPLETE\n")
print(manifest)
cat("Common genes:", nrow(bulk_corrected), "\n")
cat("Samples:", ncol(bulk_corrected), "control", sum(phenotype == 0), "case", sum(phenotype == 1), "\n")

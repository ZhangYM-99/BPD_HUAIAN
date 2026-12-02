# Analysis: 07_cross_omics
# Purpose: run cross omics analysis
# Status: retained. See docs/WORKFLOW.md before running.
# Execute from the repository root; data paths are documented in config/path_layout.json.

options(stringsAsFactors = FALSE, warn = 1)
.libPaths(c("cross_omics_20261019/Rlib", .libPaths()))

suppressPackageStartupMessages({

    library(data.table)
    library(dplyr)
    library(tidyr)
    library(stringr)
    library(limma)
    library(edgeR)
    library(AnnotationDbi)
    library(org.Hs.eg.db)
    library(illuminaHumanv4.db)
    library(hugene10sttranscriptcluster.db)
    library(hugene20sttranscriptcluster.db)
    library(readxl)
    library(openxlsx)
    library(ggplot2)
    library(ggrepel)
    library(patchwork)
    library(scales)
    library(igraph)
    library(ggraph)

})

set.seed(20261019)
base_dir <- "cross_omics_20261019"
dl_dir <- file.path(base_dir, "downloads")
tab_dir <- file.path(base_dir, "tables")
fig_dir <- file.path(base_dir, "figures")
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

clean_key <- function(x) {

    x <- tolower(trimws(x))
    x <- gsub("[^a-z0-9]+", "_", x)
    gsub("^_|_$", "", x)

}

norm_sample <- function(x) toupper(gsub("[^A-Z0-9]", "", x))

parse_geo_meta <- function(path) {

    con <- gzfile(path, "rt")
    on.exit(close(con), add = TRUE)
    lines <- character()
    repeat {

        z <- readLines(con, n = 1, warn = FALSE)
        if (!length(z) || grepl("^!series_matrix_table_begin", z)) break
        if (grepl("^!Sample_", z)) lines <- c(lines, z)

  }
    split_line <- function(z) {

        v <- strsplit(z, "\t", fixed = TRUE)[[1]]
        gsub('^"|"$', "", v)

  }
    parsed <- lapply(lines, split_line)
    access <- parsed[[which(vapply(parsed, function(v) identical(v[1], "!Sample_geo_accession"), logical(1)))[1]]][-1]
    meta <- data.frame(geo_accession = access, stringsAsFactors = FALSE)
    used <- character()
    for (v in parsed) {

        label <- sub("^!Sample_", "", v[1])
        vals <- v[-1]
        if (length(vals) != nrow(meta)) next
        if (label == "characteristics_ch1") {

            first <- vals[which(nzchar(vals))[1]]
            key <- if (grepl(":", first, fixed = TRUE)) sub(":.*$", "", first) else "characteristic"
            key <- clean_key(key)
            vals <- ifelse(grepl(":", vals, fixed = TRUE), sub("^[^:]+:\\s*", "", vals), vals)

    } else {

            key <- clean_key(label)

    }
        original <- key
        k <- 1
        while (key %in% used || key %in% names(meta)) {

            k <- k + 1
            key <- paste0(original, "_", k)

    }
        used <- c(used, key)
        meta[[key]] <- vals

  }
    meta

}

read_series_expr <- function(path) {

    x <- fread(path, skip = '"ID_REF"', showProgress = FALSE)
    x <- x[!grepl("^!", ID_REF)]
    ids <- as.character(x[[1]])
    mat <- as.matrix(x[, -1, with = FALSE])
    storage.mode(mat) <- "numeric"
    rownames(mat) <- ids
    mat

}

collapse_expr <- function(mat, symbols) {

    ok <- !is.na(symbols) & nzchar(symbols)
    mat <- mat[ok, , drop = FALSE]
    symbols <- toupper(symbols[ok])
    limma::avereps(mat, ID = symbols)

}

collapse_counts <- function(mat, symbols) {

    ok <- !is.na(symbols) & nzchar(symbols)
    mat <- mat[ok, , drop = FALSE]
    symbols <- toupper(symbols[ok])
    rowsum(mat, group = symbols, reorder = FALSE)

}

make_design <- function(meta, covariates = character()) {

    meta$group <- factor(meta$group, levels = c("Control", "BPD"))
    terms <- "group"
    for (cv in covariates) {

        if (!cv %in% names(meta)) next
        x <- meta[[cv]]
        if (is.numeric(x)) {

            if (sum(is.finite(x)) >= 4 && sd(x, na.rm = TRUE) > 0) {

                x[!is.finite(x)] <- median(x[is.finite(x)], na.rm = TRUE)
                meta[[cv]] <- as.numeric(scale(x))
                terms <- c(terms, cv)

      }

    } else {

            x[is.na(x) | !nzchar(x)] <- "Unknown"
            if (length(unique(x)) > 1) {

                meta[[cv]] <- factor(x)
                terms <- c(terms, cv)

      }

    }

  }
    form <- as.formula(paste("~", paste(terms, collapse = "+")))
    model.matrix(form, data = meta)

}

format_de <- function(tt, dataset, tissue, timepoint, n_bpd, n_ctrl, quality = "primary") {

    tt$gene <- rownames(tt)
    coef_col <- intersect(c("logFC", "coef"), names(tt))[1]
    p_col <- intersect(c("P.Value", "p_value", "PValue"), names(tt))[1]
    fdr_col <- intersect(c("adj.P.Val", "FDR", "padj"), names(tt))[1]
    data.frame(
      gene = toupper(tt$gene), logFC = as.numeric(tt[[coef_col]]),
      p_value = as.numeric(tt[[p_col]]), FDR = as.numeric(tt[[fdr_col]]),
      dataset = dataset, tissue = tissue, timepoint = timepoint,
      n_BPD = n_bpd, n_control = n_ctrl, quality = quality,
      stringsAsFactors = FALSE
    )

}

run_limma <- function(expr, meta, dataset, tissue, timepoint, covariates = character(), quality = "primary") {

    stopifnot(all(meta$geo_accession %in% colnames(expr)))
    expr <- expr[, meta$geo_accession, drop = FALSE]
    design <- make_design(meta, covariates)
    cf <- grep("^groupBPD$", colnames(design))
    fit <- eBayes(lmFit(expr, design), robust = TRUE)
    tt <- topTable(fit, coef = cf, number = Inf, sort.by = "none")
    format_de(tt, dataset, tissue, timepoint, sum(meta$group == "BPD"), sum(meta$group == "Control"), quality)

}

run_edger <- function(counts, meta, dataset, tissue, timepoint, covariates = character(), quality = "primary") {

    stopifnot(all(meta$geo_accession %in% colnames(counts)))
    counts <- counts[, meta$geo_accession, drop = FALSE]
    design <- make_design(meta, covariates)
    y <- DGEList(counts = counts)
    keep <- filterByExpr(y, design = design)
    y <- calcNormFactors(y[keep, , keep.lib.sizes = FALSE])
    v <- voom(y, design, plot = FALSE)
    cf <- grep("^groupBPD$", colnames(design))
    fit <- eBayes(lmFit(v, design), robust = TRUE)
    tt <- topTable(fit, coef = cf, number = Inf, sort.by = "none")
    format_de(tt, dataset, tissue, timepoint, sum(meta$group == "BPD"), sum(meta$group == "Control"), quality)

}

extract_tar <- function(tar_path, out_dir) {

    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    if (!length(list.files(out_dir, recursive = TRUE))) untar(tar_path, exdir = out_dir)
    invisible(out_dir)

}

build_count_matrix <- function(files, type = c("featurecounts", "two_column")) {

    type <- match.arg(type)
    mats <- lapply(files, function(f) {

        if (type == "featurecounts") {

            z <- fread(f, skip = "Geneid", showProgress = FALSE)
            data.frame(gene = z[[1]], value = z[[ncol(z)]])

    } else {

            z <- fread(f, header = FALSE, showProgress = FALSE)
            data.frame(gene = z[[1]], value = z[[2]])

    }

  })
    common <- Reduce(intersect, lapply(mats, `[[`, "gene"))
    mat <- sapply(mats, function(z) z$value[match(common, z$gene)])
    rownames(mat) <- common
    gsm <- sub("_.*$", "", basename(files))
    colnames(mat) <- gsm
    storage.mode(mat) <- "numeric"
    mat

}

if (!file.exists(file.path(tab_dir, "human_tissue_transcriptome_meta_analysis.csv"))) {

  all_de <- list()
  cohort_summary <- list()
  add_result <- function(x) {

      all_de[[length(all_de) + 1]] <<- x
      cohort_summary[[length(cohort_summary) + 1]] <<- unique(x[, c("dataset", "tissue", "timepoint", "n_BPD", "n_control", "quality")])

  }

  message("GSE188944 cord blood array")
  m <- parse_geo_meta(file.path(dl_dir, "GSE188944", "GSE188944_series_matrix.txt.gz"))
  e <- read_series_expr(file.path(dl_dir, "GSE188944", "GSE188944_series_matrix.txt.gz"))
  if (max(e, na.rm = TRUE) > 100) e <- log2(pmax(e, 0) + 1)
  sym <- mapIds(illuminaHumanv4.db, keys = rownames(e), column = "SYMBOL", keytype = "PROBEID", multiVals = "first")
  e <- collapse_expr(e, sym)
  m$group <- ifelse(grepl("^BPD$", m$disease_status, ignore.case = TRUE), "BPD", "Control")
  add_result(run_limma(e, m, "GSE188944", "Cord blood", "Birth", quality = "primary"))

  message("GSE32472 longitudinal peripheral blood array")
  m <- parse_geo_meta(file.path(dl_dir, "GSE32472", "GSE32472_series_matrix.txt.gz"))
  e <- read_series_expr(file.path(dl_dir, "GSE32472", "GSE32472_series_matrix.txt.gz"))
  sym <- mapIds(hugene10sttranscriptcluster.db, keys = rownames(e), column = "SYMBOL", keytype = "PROBEID", multiVals = "first")
  e <- collapse_expr(e, sym)
  m$group <- ifelse(grepl("^0", m$bronchopulmonary_dysplasia_bpd_group), "Control", "BPD")
  m$ga <- suppressWarnings(as.numeric(m$gestational_age_weeks))
  m$sex <- ifelse(grepl("1", m$gender), "Female", "Male")
  m$time <- ifelse(grepl("timeA", m$title, ignore.case = TRUE), "Day 4-7",
                   ifelse(grepl("timeB", m$title, ignore.case = TRUE), "Day 12-19", "Day 23-33"))
  for (tp in unique(m$time)) {

      mm <- m[m$time == tp, ]
      add_result(run_limma(e, mm, "GSE32472", "Peripheral blood", tp, c("ga", "sex"), "primary"))

  }

  message("GSE108754 peripheral blood array")
  m <- parse_geo_meta(file.path(dl_dir, "GSE108754", "GSE108754_series_matrix.txt.gz"))
  e <- read_series_expr(file.path(dl_dir, "GSE108754", "GSE108754_series_matrix.txt.gz"))
  raw_dir <- file.path(dl_dir, "GSE108754", "raw_extracted")
  extract_tar(file.path(dl_dir, "GSE108754", "GSE108754_RAW.tar"), raw_dir)
  rf <- list.files(raw_dir, pattern = "txt.gz$", full.names = TRUE)[1]
  ann <- fread(rf, skip = "FEATURES", showProgress = FALSE)
  ann <- ann[ProbeName %in% rownames(e), c("ProbeName", "SystematicName")]
  ref <- sub("\\..*$", "", ann$SystematicName)
  ref_keys <- unique(ref[grepl("^[NX][MR]_", ref)])
  sym_ref <- if (length(ref_keys)) mapIds(org.Hs.eg.db, keys = ref_keys, column = "SYMBOL", keytype = "REFSEQ", multiVals = "first") else setNames(character(), character())
  ens <- sub("\\..*$", "", ann$SystematicName)
  ens_keys <- unique(ens[grepl("^ENSG", ens)])
  sym_ens <- if (length(ens_keys)) mapIds(org.Hs.eg.db, keys = ens_keys, column = "SYMBOL", keytype = "ENSEMBL", multiVals = "first") else setNames(character(), character())
  ann$symbol <- unname(sym_ref[ref])
  ann$symbol[is.na(ann$symbol)] <- unname(sym_ens[ens[is.na(ann$symbol)]])
  sym <- ann$symbol[match(rownames(e), ann$ProbeName)]
  e <- collapse_expr(e, sym)
  m$group <- ifelse(grepl("BPD", m$diagnosis, ignore.case = TRUE), "BPD", "Control")
  add_result(run_limma(e, m, "GSE108754", "Peripheral blood", "Single timepoint", quality = "small cohort"))

  if (FALSE) {

    message("GSE149490 tracheal aspirate macrophage array")
    m <- parse_geo_meta(file.path(dl_dir, "GSE149490", "GSE149490_series_matrix.txt.gz"))
    e0 <- fread(file.path(dl_dir, "GSE149490", "GSE149490_log2_RMA.txt.gz"), skip = "ID_REF\t", showProgress = FALSE)
    ids <- as.character(e0[[1]])
    e <- as.matrix(e0[, -1, with = FALSE])
     storage.mode(e) <- "numeric"
     rownames(e) <- ids
    sym <- mapIds(hugene20sttranscriptcluster.db, keys = rownames(e), column = "SYMBOL", keytype = "PROBEID", multiVals = "first")
    e <- collapse_expr(e, sym)
    match_col <- match(norm_sample(m$title), norm_sample(colnames(e)))
    keep_match <- !is.na(match_col)
    m <- m[keep_match, ]
     m$geo_accession <- colnames(e)[match_col[keep_match]]
    m$day <- suppressWarnings(as.numeric(m$collection_place_2))
    m$group <- ifelse(tolower(m$severity) == "severe", "BPD", "Control")
    m <- m[toupper(m$treatment) == "CTRL" & m$severity %in% c("Severe", "Mild", "None") & is.finite(m$day) & m$day <= 7, ]
    add_result(run_limma(e, m, "GSE149490", "Tracheal aspirate macrophages", "Day 1-7 severe vs none/mild", c("day", "nicu"), "primary"))

  }

  message("GSE156028 tracheal aspirate RNA-seq")
  x <- fread(file.path(dl_dir, "GSE156028", "GSE156028_NGSCSVBPDwCfirst.csv.gz"), showProgress = FALSE)
  genes <- x[[1]]
   cnt <- as.matrix(x[, -1, with = FALSE])
   storage.mode(cnt) <- "numeric"
   rownames(cnt) <- toupper(genes)
  cnt <- rowsum(cnt, rownames(cnt), reorder = FALSE)
  m <- data.frame(geo_accession = colnames(cnt), group = ifelse(grepl("^B", colnames(cnt)), "BPD", "Control"))
  add_result(run_edger(cnt, m, "GSE156028", "Tracheal aspirate", "Single timepoint", quality = "sensitivity: prematurity-confounded"))

  message("GSE125873 peripheral blood RNA-seq")
  m <- parse_geo_meta(file.path(dl_dir, "GSE125873", "GSE125873_series_matrix.txt.gz"))
  raw_dir <- file.path(dl_dir, "GSE125873", "raw_extracted")
  extract_tar(file.path(dl_dir, "GSE125873", "GSE125873_RAW.tar"), raw_dir)
  files <- list.files(raw_dir, pattern = "featureCounts.txt.gz$", full.names = TRUE)
  cnt <- build_count_matrix(files, "featurecounts")
  ens <- sub("\\..*$", "", rownames(cnt))
  sym <- mapIds(org.Hs.eg.db, keys = unique(ens), column = "SYMBOL", keytype = "ENSEMBL", multiVals = "first")
  cnt <- collapse_counts(cnt, unname(sym[ens]))
  m$group <- ifelse(toupper(m$disease) == "BPD", "BPD", "Control")
  m$sex <- m$gender
  for (tp in unique(m$age)) {

      mm <- m[m$age == tp, ]
      add_result(run_edger(cnt, mm, "GSE125873", "Peripheral blood", tp, c("treatment", "sex"), "primary"))

  }

  message("GSE220135 longitudinal peripheral blood RNA-seq")
  m <- parse_geo_meta(file.path(dl_dir, "GSE220135", "GSE220135_series_matrix.txt.gz"))
  raw_dir <- file.path(dl_dir, "GSE220135", "raw_extracted")
  extract_tar(file.path(dl_dir, "GSE220135", "GSE220135_RAW.tar"), raw_dir)
  files <- list.files(raw_dir, pattern = "counts.txt.gz$", full.names = TRUE)
  cnt <- build_count_matrix(files, "two_column")
  ens_rows <- grepl("^ENSG", rownames(cnt))
  map_ens <- mapIds(org.Hs.eg.db, keys = unique(sub("\\..*$", "", rownames(cnt)[ens_rows])), column = "SYMBOL", keytype = "ENSEMBL", multiVals = "first")
  symbols <- toupper(rownames(cnt))
   symbols[ens_rows] <- unname(map_ens[sub("\\..*$", "", rownames(cnt)[ens_rows])])
  cnt <- collapse_counts(cnt, symbols)
  m$group <- ifelse(toupper(m$variable_disease) == "BPD", "BPD", "Control")
  m$ga <- suppressWarnings(as.numeric(m$covariate_ga))
   m$sex <- m$covariate_sex
  for (tp in unique(m$variable_time)) {

      mm <- m[m$variable_time == tp, ]
      add_result(run_edger(cnt, mm, "GSE220135", "Peripheral blood", tp, c("ga", "sex"), "primary"))

  }

  message("GSE302178 cord blood RNA-seq")
  x <- fread(file.path(dl_dir, "GSE302178", "GSE302178_RawCount.csv.gz"), showProgress = FALSE)
  genes <- toupper(x[[1]])
   cnt <- as.matrix(x[, -1, with = FALSE])
   storage.mode(cnt) <- "numeric"
   rownames(cnt) <- genes
  cnt <- rowsum(cnt, rownames(cnt), reorder = FALSE)
  nm <- colnames(cnt)
  keep <- grepl("^(BPD|Preterm)", nm)
  cnt <- cnt[, keep, drop = FALSE]
  nm <- colnames(cnt)
  m <- data.frame(geo_accession = nm,
                  group = ifelse(grepl("^BPD", nm), "BPD", "Control"),
                  infection = ifelse(grepl("-c", nm, ignore.case = TRUE), "Chorioamnionitis", "Uninfected"))
  add_result(run_edger(cnt, m, "GSE302178", "Cord blood", "Birth", "infection", "primary"))

  de <- bind_rows(all_de)
  de <- de %>% filter(is.finite(logFC), is.finite(p_value))
  write.csv(de, file.path(tab_dir, "all_transcriptome_differential_results.csv"), row.names = FALSE)
  cohorts <- bind_rows(cohort_summary) %>% distinct()
  write.csv(cohorts, file.path(tab_dir, "transcriptome_cohort_summary.csv"), row.names = FALSE)

  meta_stouffer <- function(d, tissue_group) {

      d %>%
        group_by(gene) %>%
        summarise(
          group = tissue_group,
          n_contrasts = n(), n_datasets = n_distinct(dataset),
          n_up = sum(logFC > 0), n_down = sum(logFC < 0),
          consistency = pmax(n_up, n_down) / n_contrasts,
          mean_logFC = weighted.mean(logFC, w = sqrt(n_BPD + n_control), na.rm = TRUE),
          meta_z = sum(sqrt(n_BPD + n_control) * qnorm(pmax(p_value / 2, 1e-300), lower.tail = FALSE) * sign(logFC)) /
            sqrt(sum(n_BPD + n_control)),
          meta_p = 2 * pnorm(-abs(meta_z)),
          .groups = "drop"
        ) %>% mutate(meta_FDR = p.adjust(meta_p, "BH"), direction = ifelse(meta_z > 0, "increased", "decreased"))

  }

  blood_de <- de %>% filter(tissue %in% c("Peripheral blood", "Cord blood"), quality != "sensitivity: prematurity-confounded")
  ta_de <- de %>% filter(grepl("Tracheal", tissue)) %>% mutate(n_BPD = ifelse(grepl("prematurity", quality), n_BPD * 0.35, n_BPD), n_control = ifelse(grepl("prematurity", quality), n_control * 0.35, n_control))
  blood_meta <- meta_stouffer(blood_de, "Human blood")
  ta_meta <- meta_stouffer(ta_de, "Human tracheal aspirate")
  human_meta <- bind_rows(blood_meta, ta_meta)
  write.csv(human_meta, file.path(tab_dir, "human_tissue_transcriptome_meta_analysis.csv"), row.names = FALSE)

} else {

    message("Using cached transcriptome differential results")
    de <- read.csv(file.path(tab_dir, "all_transcriptome_differential_results.csv"))
    cohorts <- read.csv(file.path(tab_dir, "transcriptome_cohort_summary.csv"))
    human_meta <- read.csv(file.path(tab_dir, "human_tissue_transcriptome_meta_analysis.csv"))
    blood_meta <- human_meta %>% filter(group == "Human blood")
    ta_meta <- human_meta %>% filter(group == "Human tracheal aspirate")

}

message("Human lung proteome")
lung_dir <- file.path(dl_dir, "human_lung_proteome_MSV000091493")
pg <- fread(file.path(lung_dir, "proteinGroups.txt"), showProgress = FALSE)
pg <- pg[(is.na(Reverse) | Reverse != "+") & (is.na(`Potential contaminant`) | `Potential contaminant` != "+")]
reporter_cols <- grep("^Reporter intensity corrected [0-9]+ Lmap_BPD_TMT$", names(pg), value = TRUE)
mx <- fread(file.path(lung_dir, "metadata.csv"))
meta_rows <- setNames(lapply(seq_len(nrow(mx)), function(i) as.character(unlist(mx[i, -1, with = FALSE]))), mx$ID)
sample_name <- meta_rows[["Sample_name"]]
 disease <- meta_rows[["Disease_status"]]
channels <- as.integer(sub(".*corrected ([0-9]+).*", "\\1", reporter_cols))
sel <- channels <= length(sample_name) & disease[channels] %in% c("ctrl", "Severe")
reporter_cols <- reporter_cols[sel]
 channels <- channels[sel]
prot <- as.matrix(pg[, ..reporter_cols])
 storage.mode(prot) <- "numeric"
 prot[prot <= 0] <- NA
prot <- log2(prot)
 prot <- sweep(prot, 2, apply(prot, 2, median, na.rm = TRUE), "-")
genes <- sub(".*GN=([A-Za-z0-9.-]+).*", "\\1", pg$`Fasta headers`)
no_gn <- genes == pg$`Fasta headers`
unip <- sub(".*sp\\|([^|]+)\\|.*", "\\1", pg$`Majority protein IDs`)
valid_unip <- intersect(unique(unip[no_gn]), keys(org.Hs.eg.db, keytype = "UNIPROT"))
unip_map <- if (length(valid_unip)) mapIds(org.Hs.eg.db, keys = valid_unip, column = "SYMBOL", keytype = "UNIPROT", multiVals = "first") else setNames(character(), character())
genes[no_gn] <- unname(unip_map[unip[no_gn]])
keep <- !is.na(genes) & nzchar(genes)
prot <- prot[keep, , drop = FALSE]
 genes <- toupper(genes[keep])
prot <- limma::avereps(prot, genes)
colnames(prot) <- sample_name[channels]
pm <- data.frame(geo_accession = sample_name[channels], group = ifelse(disease[channels] == "Severe", "BPD", "Control"))
lung_prot <- run_limma(prot, pm, "MSV000091493", "Human lung tissue proteome", "Established BPD", quality = "primary")

message("Tracheal aspirate and serum/plasma proteomics")
ta_raw <- read_excel(file.path(dl_dir, "plos_supp", "s008.bin"), col_names = FALSE)
ta_prot <- data.frame(
  gene = toupper(as.character(ta_raw[[2]][6:nrow(ta_raw)])),
  logFC = log2(suppressWarnings(as.numeric(ta_raw[[7]][6:nrow(ta_raw)]))),
  p_value = suppressWarnings(as.numeric(ta_raw[[8]][6:nrow(ta_raw)])),
  FDR = NA_real_, dataset = "PXD021966", tissue = "Tracheal aspirate proteome",
  timepoint = "Day 7-14; persistent pulmonary morbidity", n_BPD = 20, n_control = 17,
  quality = "exploratory; outcome is persistent pulmonary morbidity"
)
ta_prot <- ta_prot %>% filter(!is.na(gene), nzchar(gene), is.finite(logFC), is.finite(p_value))
ta_prot <- bind_rows(ta_prot, data.frame(gene = "SPARC", logFC = log2(2.07), p_value = 0.0185, FDR = NA_real_, dataset = "Popova_2015", tissue = "Tracheal aspirate proteome", timepoint = "First week; BPD/death", n_BPD = 54, n_control = 35, quality = "targeted protein validation"))

serum_selected <- tribble(
  ~gene, ~direction, ~note,
  "ICAM1", 1, "higher longitudinal trajectory",
  "SCGB3A2", 1, "higher longitudinal trajectory",
  "SFTPD", 1, "higher longitudinal trajectory",
  "MCFD2", 1, "higher longitudinal trajectory",
  "SCGB3A1", -1, "lower longitudinal trajectory",
  "CD84", -1, "lower longitudinal trajectory",
  "KITLG", -1, "lower longitudinal trajectory (SCF)",
  "SDC4", -1, "lower longitudinal trajectory",
  "TGFB1", -1, "lower early trajectory (LAP TGF-beta1)",
  "APP", -1, "lower early trajectory",
  "CCL7", 1, "higher main effect (MCP-3)",
  "TFPI", 1, "higher main effect"
) %>% mutate(logFC = direction, p_value = NA_real_, FDR = NA_real_, dataset = "Klevebro_2026", tissue = "Serum proteome", timepoint = "Postnatal weeks 1-5 trajectories", n_BPD = 98, n_control = 78, quality = "adjusted longitudinal targeted proteomics")

plasma_2019 <- tribble(
  ~gene, ~logFC, ~p_value, ~timepoint,
  "AFM", log2(0.694), 0.048, "Cord blood",
  "GSN", log2(0.935), 0.044, "Cord blood",
  "CPN2", log2(0.694), 0.048, "Cord blood",
  "LGALS3BP", log2(0.786), 0.025, "36 weeks PMA",
  "HBG1", log2(0.776), 0.038, "36 weeks PMA",
  "TF", log2(1.284), 0.023, "36 weeks PMA"
) %>% mutate(FDR = NA_real_, dataset = "Kaminska_2019", tissue = "Plasma proteome", n_BPD = 36, n_control = 21, quality = "GA-adjusted iTRAQ")

protein_de <- bind_rows(lung_prot, ta_prot, serum_selected %>% dplyr::select(-direction, -note), plasma_2019)
write.csv(protein_de, file.path(tab_dir, "public_proteomics_differential_results.csv"), row.names = FALSE)

message("Cross-species and cross-tissue integration")
cross_old <- read.csv("manuscript_figures_1_7_20261018/Figure1_Integrated_atlas/source_data/human_mouse_same_direction_genes.csv", check.names = FALSE)
cross_species <- cross_old %>%
  mutate(gene = toupper(gene_human)) %>%
  left_join(blood_meta %>% dplyr::select(gene, new_blood_z = meta_z, new_blood_FDR = meta_FDR, new_blood_consistency = consistency, new_blood_n = n_contrasts), by = "gene") %>%
  left_join(ta_meta %>% dplyr::select(gene, ta_z = meta_z, ta_FDR = meta_FDR, ta_consistency = consistency, ta_n = n_contrasts), by = "gene") %>%
  mutate(new_blood_same = sign(new_blood_z) == sign(meta_z_mouse),
         ta_same = sign(ta_z) == sign(meta_z_mouse),
         compartments_supported = 2 + ifelse(new_blood_same %in% TRUE, 1, 0) + ifelse(ta_same %in% TRUE, 1, 0),
         updated_priority = joint_evidence + 3 * ifelse(new_blood_same %in% TRUE, 1, 0) + 2 * ifelse(ta_same %in% TRUE, 1, 0)) %>%
  arrange(desc(updated_priority))
write.csv(cross_species, file.path(tab_dir, "cross_species_same_direction_candidates_updated.csv"), row.names = FALSE)

tx_sig <- bind_rows(
  blood_meta %>% filter(meta_FDR < 0.1, consistency >= 0.6) %>% transmute(gene, compartment = "Blood transcriptome", effect = meta_z, direction = sign(meta_z), evidence_p = meta_p),
  ta_meta %>% filter(meta_FDR < 0.2, consistency >= 0.5) %>% transmute(gene, compartment = "Tracheal aspirate transcriptome", effect = meta_z, direction = sign(meta_z), evidence_p = meta_p)
)
prot_sig <- protein_de %>%
  filter((is.na(p_value) | p_value < 0.1) & (is.na(FDR) | FDR < 0.2)) %>%
  transmute(gene = toupper(gene), compartment = case_when(
    grepl("lung", tissue, ignore.case = TRUE) ~ "Lung tissue proteome",
    grepl("Tracheal", tissue) ~ "Tracheal aspirate proteome",
    TRUE ~ "Blood protein"
  ), effect = logFC, direction = sign(logFC), evidence_p = p_value)
evidence_long <- bind_rows(tx_sig, prot_sig) %>% filter(!is.na(gene), nzchar(gene), is.finite(effect))
cross_tissue <- evidence_long %>%
  group_by(gene) %>%
  summarise(n_compartments = n_distinct(compartment), compartments = paste(sort(unique(compartment)), collapse = "; "),
            n_up = sum(direction > 0), n_down = sum(direction < 0), consistency = max(n_up, n_down) / n(),
            consensus_direction = ifelse(n_up >= n_down, "increased", "decreased"),
            mean_signed_effect = mean(sign(effect) * pmin(abs(effect), 8)), .groups = "drop") %>%
  filter(n_compartments >= 2, consistency == 1) %>% arrange(desc(n_compartments), desc(abs(mean_signed_effect)))
write.csv(evidence_long, file.path(tab_dir, "cross_tissue_evidence_long.csv"), row.names = FALSE)
write.csv(cross_tissue, file.path(tab_dir, "cross_tissue_same_direction_candidates.csv"), row.names = FALSE)

message("Metabolite evidence catalog")
metabolites <- tribble(
  ~metabolite, ~biospecimen, ~direction, ~evidence,
  "Glutamine", "Tracheal aspirate", 1, "Piersigilli 2019",
  "Glutamine", "Dried blood spot", 1, "Li 2019; pooled with TA in meta-analysis",
  "Glutamate", "Tracheal aspirate", 1, "Piersigilli 2019",
  "Glutamate", "Dried blood spot", -1, "Ye 2022",
  "Glutamate", "Dried blood spot", 1, "Wang 2022",
  "Glycine", "Tracheal aspirate", 1, "Piersigilli 2019",
  "Glycine", "Dried blood spot", -1, "Wang 2022",
  "Citrulline", "Tracheal aspirate", 1, "Piersigilli 2019",
  "Citrulline", "Dried blood spot", -1, "Ye 2022",
  "Histidine", "Tracheal aspirate", 1, "Piersigilli 2019",
  "Histidine", "Exhaled breath condensate", -1, "Course 2023",
  "Serine", "Tracheal aspirate", 1, "Piersigilli 2019",
  "Serine", "Exhaled breath condensate", -1, "Course 2023",
  "Sphingosine-1-phosphate", "Tracheal aspirate", 1, "Hendricks-Munoz 2018",
  "Ceramides", "Tracheal aspirate", 1, "Hendricks-Munoz 2018",
  "Phosphatidylcholines", "Tracheal aspirate", 1, "Piersigilli 2019",
  "Phosphatidylcholines", "Cord blood", -1, "La Frano 2018",
  "Choline", "Cord blood", 1, "La Frano 2018",
  "Acetylcarnitine (C2)", "Dried blood spot", 1, "Wang 2022",
  "Acetylcarnitine (C2)", "Dried blood spot", -1, "Ye 2022",
  "sn-Glycerol-3-phosphoethanolamine", "Tracheal aspirate", 1, "Xu 2022"
)
write.csv(metabolites, file.path(tab_dir, "metabolite_direction_catalog.csv"), row.names = FALSE)

message("CellChat and spatial program annotation")
cc <- read.csv("manuscript_figures_1_7_20261018/Figure5_CellChat_networks/source_data/top_cellchat_differential_interactions.csv")
cc$ligand_u <- toupper(cc$ligand)
 cc$receptor_u <- toupper(cc$receptor)
cc_long <- bind_rows(
  cc %>% transmute(gene = ligand_u, role = "ligand", pathway = pathway_name, interaction = interaction_name, delta_prob),
  cc %>% transmute(gene = receptor_u, role = "receptor", pathway = pathway_name, interaction = interaction_name, delta_prob)
) %>% separate_rows(gene, sep = "_") %>% group_by(gene) %>% summarise(cellchat_role = paste(unique(role), collapse = ";"), cellchat_pathway = paste(unique(pathway), collapse = ";"), max_delta_prob = max(delta_prob, na.rm = TRUE), .groups = "drop")

programs <- list(
  NRF2_antioxidant = c("NFE2L2","NQO1","HMOX1","GCLC","GCLM","GSR","TXNRD1","SRXN1","PRDX1","PRDX6","GPX2","GPX4","SLC7A11","FTH1","FTL"),
  ROS = c("GDF15","PRDX6","GSR","GCLM","SRXN1","HMOX1","NQO1","TXN","SOD1","SOD2","CAT","GPX1","GPX4"),
  Hypoxia = c("HIF1A","VEGFA","CA9","SLC2A1","LDHA","BNIP3","PDK1","EGLN3","ADM"),
  TNF_NFkB = c("TNF","NFKBIA","RELA","IL1B","CCL2","CCL7","CXCL1","CXCL2","CXCL8","ICAM1"),
  ECM_fibrosis = c("COL1A1","COL1A2","COL3A1","COL4A1","COL4A2","COL6A1","FN1","THBS1","LAMC2","LAMB3","TNC","SPARC","SPP1","TGFB1","SERPINE1","SDC4","MMP2","MMP9","TIMP1"),
  Angiogenesis = c("VEGFA","KDR","FLT1","ANGPT1","ANGPT2","TEK","PECAM1","VWF","ENG","KITLG"),
  Complement_coagulation = c("C3","C4A","C4B","C5","CFB","CFD","SERPING1","FGA","FGB","FGG","TFPI","THBD","MCFD2"),
  Macrophage_activation = c("SPP1","LGALS3","VSIG4","TYMP","CCL2","CCL7","IL1B","TNF","FCGR3A","CTSS","LGMN")
)
program_map <- bind_rows(lapply(names(programs), function(p) data.frame(gene = programs[[p]], spatial_program = p))) %>%
  group_by(gene) %>% summarise(spatial_program = paste(unique(spatial_program), collapse = ";"), .groups = "drop")

candidate_universe <- unique(c(head(cross_species$gene, 40), cross_tissue$gene, protein_de$gene[protein_de$p_value < 0.05], serum_selected$gene))
annot <- data.frame(gene = toupper(candidate_universe)) %>% distinct() %>%
  left_join(cc_long, by = "gene") %>% left_join(program_map, by = "gene") %>%
  left_join(cross_species %>% dplyr::select(gene, direction, updated_priority, new_blood_same, ta_same), by = "gene") %>%
  left_join(cross_tissue %>% dplyr::select(gene, n_compartments, compartments, consensus_direction), by = "gene") %>%
  mutate(mechanistic_link = case_when(!is.na(cellchat_pathway) & !is.na(spatial_program) ~ "CellChat + spatial program", !is.na(cellchat_pathway) ~ "CellChat", !is.na(spatial_program) ~ "Spatial program", TRUE ~ "No direct predefined link")) %>%
  arrange(factor(mechanistic_link, levels = c("CellChat + spatial program","CellChat","Spatial program","No direct predefined link")), desc(updated_priority))
write.csv(annot, file.path(tab_dir, "candidate_links_to_cellchat_and_spatial_programs.csv"), row.names = FALSE)

study_inventory <- tribble(
  ~accession, ~species, ~biospecimen, ~omics, ~design_note,
  "GSE149490", "Human", "Tracheal aspirate macrophages", "Transcriptome", "Catalogued; not pooled because vendor TC identifiers lack a stable public gene map",
  "GSE156028", "Human", "Tracheal aspirate", "Transcriptome", "BPD vs term control; sensitivity only because prematurity is perfectly confounded",
  "GSE108754", "Human", "Peripheral blood", "Transcriptome", "5 BPD vs 6 controls; small-cohort sensitivity",
  "GSE125873", "Human", "Peripheral blood", "Transcriptome", "Birth and 36 weeks; treatment/sex adjusted",
  "GSE220135", "Human", "Peripheral blood", "Transcriptome", "Cord/Day14/Day28; GA/sex adjusted",
  "GSE32472", "Human", "Peripheral blood", "Transcriptome", "Three postnatal windows; GA/sex adjusted",
  "GSE188944", "Human", "Cord blood", "Transcriptome", "6 BPD vs 17 non-BPD",
  "GSE302178", "Human", "Cord blood", "Transcriptome", "BPD vs preterm; chorioamnionitis adjusted",
  "17 mouse contrasts (prior analysis)", "Mouse", "Whole lung", "Transcriptome", "Hyperoxia/BPD model meta-analysis",
  "PXD021966", "Human", "Tracheal aspirate", "Proteome", "Persistent pulmonary morbidity vs no morbidity; exploratory p<0.10",
  "MSV000091493", "Human", "Lung tissue", "Proteome", "Established BPD vs term controls; reanalysed reporter intensities",
  "Klevebro 2026", "Human", "Serum", "Proteome", "825 longitudinal samples; adjusted BPD-time trajectories",
  "Kaminska 2019", "Human", "Cord/peripheral plasma", "Proteome", "GA-adjusted iTRAQ results",
  "Wang systematic synthesis 2024", "Human", "TA/blood/other", "Metabolome", "Literature-level directions; individual raw matrices mostly unavailable"
)
write.csv(study_inventory, file.path(tab_dir, "study_inventory.csv"), row.names = FALSE)

theme_pub <- theme_bw(base_size = 10, base_family = "Arial") +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(color = "#E7E7E7", linewidth = 0.25),
        plot.title = element_text(face = "bold", size = 11), axis.title = element_text(face = "bold"),
        strip.text = element_text(face = "bold"), legend.title = element_text(face = "bold"))

save_plot <- function(p, name, width = 7, height = 5) {

    ggsave(file.path(fig_dir, paste0(name, ".png")), p, width = width, height = height, dpi = 400, bg = "white")
    ggsave(file.path(fig_dir, paste0(name, ".pdf")), p, width = width, height = height, device = cairo_pdf, bg = "white")

}

# A: study landscape
pA <- study_inventory %>% count(biospecimen, omics, wt = 1, name = "n_datasets") %>%
  ggplot(aes(omics, reorder(biospecimen, n_datasets), size = n_datasets, color = omics)) +
  geom_point(alpha = 0.85) + scale_size(range = c(3, 10), breaks = 1:5) +
  scale_color_manual(values = c(Transcriptome = "#2A6FBB", Proteome = "#D55E00", Metabolome = "#009E73")) +
  labs(title = "A  Public BPD multi-omics evidence landscape", x = NULL, y = NULL, size = "Datasets", color = "Omics") + theme_pub + theme(legend.position = "bottom")
save_plot(pA, "FigA_study_landscape", 7.2, 4.8)

# B: cross-species effects
top_cs <- cross_species %>% filter(new_blood_same %in% TRUE) %>% slice_max(updated_priority, n = 22) %>%
  dplyr::select(gene, Human = new_blood_z, Mouse = meta_z_mouse) %>% pivot_longer(-gene, names_to = "species", values_to = "z")
gene_order <- cross_species %>% filter(gene %in% top_cs$gene) %>% arrange(updated_priority) %>% pull(gene)
pB <- top_cs %>% mutate(gene = factor(gene, levels = gene_order)) %>%
  ggplot(aes(z, gene, color = species)) + geom_vline(xintercept = 0, color = "grey70") +
  geom_segment(aes(x = 0, xend = z, yend = gene), linewidth = 0.55, alpha = 0.7) + geom_point(size = 2.4) +
  scale_color_manual(values = c(Human = "#7B2CBF", Mouse = "#E76F51")) +
  labs(title = "B  Concordant human-blood and mouse-lung signals", x = "Signed meta-analysis Z", y = NULL, color = NULL) + theme_pub + theme(legend.position = "top")
save_plot(pB, "FigB_cross_species_forest", 7.2, 6.3)

# C: transcript/protein cross-compartment heatmap-like dot plot
top_ct_genes <- unique(c(head(cross_tissue$gene, 24), c("GDF15","SRXN1","PRDX6","GSR","GCLM","SPARC","ICAM1","SDC4","TF","SFTPD")))
ct <- evidence_long %>% filter(gene %in% top_ct_genes) %>%
  group_by(gene, compartment) %>% summarise(effect = mean(effect), .groups = "drop") %>%
  mutate(effect_scaled = pmax(pmin(effect, 6), -6), gene = factor(gene, levels = rev(unique(top_ct_genes))))
pC <- ggplot(ct, aes(compartment, gene, fill = effect_scaled)) + geom_tile(color = "white", linewidth = 0.35) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0, limits = c(-6, 6), oob = squish) +
  labs(title = "C  Same-direction signals across tissues and omics", x = NULL, y = NULL, fill = "Signed\neffect") +
  theme_pub + theme(axis.text.x = element_text(angle = 35, hjust = 1))
save_plot(pC, "FigC_cross_tissue_heatmap", 9.0, 7.2)

# D: protein results
prot_plot <- bind_rows(
  lung_prot %>% filter(p_value < 0.05) %>% slice_max(abs(logFC), n = 12),
  ta_prot %>% filter(p_value < 0.10) %>% slice_max(abs(logFC), n = 10),
  plasma_2019,
  serum_selected %>% transmute(gene, logFC = direction, p_value = 0.03, FDR = NA_real_, dataset, tissue, timepoint, n_BPD, n_control, quality)
) %>% mutate(label = paste0(gene, " | ", sub(" proteome", "", tissue)), dir = ifelse(logFC > 0, "Increased", "Decreased")) %>%
  group_by(label) %>% slice_max(abs(logFC), n = 1) %>% ungroup() %>% slice_max(abs(logFC), n = 32)
pD <- prot_plot %>% mutate(label = factor(label, levels = label[order(logFC)])) %>%
  ggplot(aes(logFC, label, color = dir)) + geom_vline(xintercept = 0, color = "grey60") +
  geom_segment(aes(x = 0, xend = logFC, yend = label), linewidth = 0.5, alpha = 0.6) + geom_point(size = 2.3) +
  scale_color_manual(values = c(Increased = "#B2182B", Decreased = "#2166AC")) +
  labs(title = "D  Protein evidence in airway, blood and lung", x = "log2 fold change / qualitative trajectory sign", y = NULL, color = NULL) + theme_pub + theme(legend.position = "top", axis.text.y = element_text(size = 7.5))
save_plot(pD, "FigD_protein_evidence", 8.4, 8.2)

# E: metabolite directions
met_plot <- metabolites %>% group_by(metabolite, biospecimen) %>% summarise(direction = mean(direction), heterogeneous = n_distinct(direction) > 1, .groups = "drop") %>%
  mutate(direction = ifelse(heterogeneous, 0, sign(direction)))
pE <- ggplot(met_plot, aes(biospecimen, reorder(metabolite, direction), fill = factor(direction))) +
  geom_tile(color = "white", linewidth = 0.45) +
  scale_fill_manual(values = c(`-1` = "#2166AC", `0` = "#BDBDBD", `1` = "#B2182B"), labels = c("Lower", "Heterogeneous", "Higher")) +
  labs(title = "E  Metabolite directions are strongly biospecimen-dependent", x = NULL, y = NULL, fill = "BPD direction") +
  theme_pub + theme(axis.text.x = element_text(angle = 35, hjust = 1))
save_plot(pE, "FigE_metabolite_direction_heatmap", 8.0, 6.5)

# F: candidate-to-program and CellChat graph
links_prog <- annot %>% filter(!is.na(spatial_program)) %>% separate_rows(spatial_program, sep = ";") %>% transmute(from = gene, to = spatial_program, type = "Spatial program")
links_cc <- annot %>% filter(!is.na(cellchat_pathway)) %>% separate_rows(cellchat_pathway, sep = ";") %>% transmute(from = gene, to = cellchat_pathway, type = "CellChat pathway")
edges <- bind_rows(links_prog, links_cc) %>% distinct() %>% filter(from %in% head(annot$gene[annot$mechanistic_link != "No direct predefined link"], 30))
vertices <- data.frame(name = unique(c(edges$from, edges$to))) %>% mutate(class = ifelse(name %in% edges$from, "Candidate", ifelse(name %in% links_cc$to, "CellChat pathway", "Spatial program")))
if (nrow(edges) > 0) {

    graph <- graph_from_data_frame(edges, directed = FALSE, vertices = vertices)
    pF <- ggraph(graph, layout = "fr") + geom_edge_link(aes(color = type), alpha = 0.45, linewidth = 0.6) +
      geom_node_point(aes(color = class, size = class), alpha = 0.95) + geom_node_text(aes(label = name), repel = TRUE, size = 2.7) +
      scale_size_manual(values = c(Candidate = 3.2, `CellChat pathway` = 5.5, `Spatial program` = 5.5)) +
      scale_color_manual(values = c(Candidate = "#333333", `CellChat pathway` = "#D55E00", `Spatial program` = "#2A9D8F")) +
      labs(title = "F  Candidate genes connect public validation to prior spatial programs and CellChat", color = NULL, size = NULL) +
      theme_void(base_family = "Arial", base_size = 10) + theme(plot.title = element_text(face = "bold", size = 11), legend.position = "bottom")

} else pF <- ggplot() + annotate("text", x = 0, y = 0, label = "No direct graph links") + theme_void()
save_plot(pF, "FigF_candidate_mechanistic_network", 9.0, 7.0)

# G: evidence matrix for top prioritized genes
top_genes <- unique(c(head(cross_species$gene[cross_species$new_blood_same %in% TRUE], 18), head(cross_tissue$gene, 12), "ICAM1","SDC4","SPARC","SFTPD","TF"))
ev_mat <- evidence_long %>% filter(gene %in% top_genes) %>% group_by(gene, compartment) %>% summarise(direction = sign(mean(effect)), .groups = "drop")
cs_ev <- cross_species %>% filter(gene %in% top_genes) %>% transmute(gene, compartment = "Mouse whole-lung transcriptome", direction = sign(meta_z_mouse))
ev_mat <- bind_rows(ev_mat, cs_ev) %>% mutate(gene = factor(gene, levels = rev(top_genes)))
pG <- ggplot(ev_mat, aes(compartment, gene, fill = factor(direction))) + geom_tile(color = "white") +
  scale_fill_manual(values = c(`-1` = "#2166AC", `1` = "#B2182B"), labels = c("Decreased", "Increased")) +
  labs(title = "G  Directional evidence matrix for prioritized candidates", x = NULL, y = NULL, fill = NULL) +
  theme_pub + theme(axis.text.x = element_text(angle = 35, hjust = 1), legend.position = "top")
save_plot(pG, "FigG_candidate_evidence_matrix", 9.0, 7.3)

# H: selected pathways from prior spatial analysis and CellChat
sp <- read.csv("manuscript_figures_1_7_20261018/Figure1_Integrated_atlas/source_data/spatial_programs_interpreted.csv") %>%
  filter(group %in% c("human_blood", "mouse_whole_lung"), pathway %in% names(programs)) %>%
  mutate(group = recode(group, human_blood = "Human blood", mouse_whole_lung = "Mouse lung"))
ccp <- read.csv("manuscript_figures_1_7_20261018/Figure5_CellChat_networks/source_data/cellchat_pathway_strength_differences.csv") %>%
  filter(pathway_name %in% unique(c(cc_long$cellchat_pathway, "COLLAGEN","FN1","CypA","CCL","GALECTIN","ICAM"))) %>%
  group_by(pathway_name) %>% summarise(delta = median(delta_hyperoxia_minus_normoxia), .groups = "drop") %>% slice_max(abs(delta), n = 12)
pH1 <- ggplot(sp, aes(mean_NES, reorder(pathway, mean_NES), color = group, size = -log10(pmax(meta_FDR, 1e-50)))) + geom_vline(xintercept = 0, color = "grey70") + geom_point(alpha = 0.85) +
  scale_color_manual(values = c(`Human blood` = "#7B2CBF", `Mouse lung` = "#E76F51")) + labs(title = "H1  Prior spatial-program meta-signals", x = "Mean NES", y = NULL, size = "-log10 FDR", color = NULL) + theme_pub + theme(legend.position = "bottom")
pH2 <- ggplot(ccp, aes(delta, reorder(pathway_name, delta), fill = delta > 0)) + geom_col(width = 0.7) + scale_fill_manual(values = c(`TRUE` = "#B2182B", `FALSE` = "#2166AC"), guide = "none") +
  labs(title = "H2  Prior CellChat pathway strength", x = "Hyperoxia - normoxia", y = NULL) + theme_pub
pH <- pH1 | pH2
save_plot(pH, "FigH_prior_program_and_cellchat_context", 10.5, 5.4)

fig_main <- (pA | pB) / (pC | pD) + plot_annotation(title = "Cross-species and cross-tissue multi-omics validation of BPD", tag_levels = NULL) & theme(plot.title = element_text(family = "Arial"))
ggsave(file.path(fig_dir, "Figure_cross_species_cross_tissue_BPD.png"), fig_main, width = 17.5, height = 12.0, dpi = 400, bg = "white")
ggsave(file.path(fig_dir, "Figure_cross_species_cross_tissue_BPD.pdf"), fig_main, width = 17.5, height = 12.0, device = cairo_pdf, bg = "white")
ggsave(file.path(fig_dir, "Figure_cross_species_cross_tissue_BPD.tiff"), fig_main, width = 17.5, height = 12.0, dpi = 300, compression = "lzw", bg = "white")

fig_mech <- (pE | pF) / (pG | pH) + plot_annotation(title = "Metabolic context and links to spatial programs and cell-cell communication") & theme(plot.title = element_text(family = "Arial"))
ggsave(file.path(fig_dir, "Figure_metabolism_mechanistic_links_BPD.png"), fig_mech, width = 17.5, height = 12.0, dpi = 400, bg = "white")
ggsave(file.path(fig_dir, "Figure_metabolism_mechanistic_links_BPD.pdf"), fig_mech, width = 17.5, height = 12.0, device = cairo_pdf, bg = "white")
ggsave(file.path(fig_dir, "Figure_metabolism_mechanistic_links_BPD.tiff"), fig_mech, width = 17.5, height = 12.0, dpi = 300, compression = "lzw", bg = "white")

wb <- createWorkbook()
tables <- list(
  Study_inventory = study_inventory, Cohort_summary = cohorts,
  Human_tissue_meta = human_meta, Cross_species = cross_species,
  Cross_tissue = cross_tissue, Cross_tissue_long = evidence_long,
  Proteomics = protein_de, Metabolites = metabolites,
  Mechanistic_annotation = annot
)
for (nm in names(tables)) {

    addWorksheet(wb, substr(nm, 1, 31))
   writeData(wb, substr(nm, 1, 31), tables[[nm]])
   freezePane(wb, substr(nm, 1, 31), firstRow = TRUE)
   setColWidths(wb, substr(nm, 1, 31), cols = 1:min(ncol(tables[[nm]]), 20), widths = "auto")

}
saveWorkbook(wb, file.path(tab_dir, "BPD_cross_omics_source_data.xlsx"), overwrite = TRUE)

writeLines(capture.output(sessionInfo()), file.path(base_dir, "sessionInfo.txt"))
message("Analysis complete")

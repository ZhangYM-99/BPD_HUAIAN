# Analysis: 03_single_cell
# Purpose: mouse sc integration
# Status: retained. See docs/WORKFLOW.md before running.
# Execute from the repository root; data paths are documented in config/path_layout.json.

options(stringsAsFactors = FALSE)
options(future.globals.maxSize = 1000 * 1024^3)

suppressPackageStartupMessages({

    library(Seurat)
    library(Matrix)
    library(data.table)
    library(harmony)
    library(ggplot2)
    library(openxlsx)

})

root <- path.expand("~/BPD")
analysis_dir <- file.path(root, "analysis_scRNA", "mouse")
prep_dir <- file.path(analysis_dir, "prepared_datasets")
result_dir <- file.path(analysis_dir, "results")
plot_dir <- file.path(result_dir, "plots")
table_dir <- file.path(result_dir, "tables")
staging <- file.path(root, "analysis_scRNA", "staging")
dir.create(prep_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(staging, recursive = TRUE, showWarnings = FALSE)

log_file <- file.path(analysis_dir, "mouse_pipeline_messages.log")
log_msg <- function(...) {

    msg <- paste0(format(Sys.time(), "%F %T"), " | ", paste0(..., collapse = ""))
    cat(msg, "\n")
    cat(msg, "\n", file = log_file, append = TRUE)

}

extract_tar <- function(tar_path, out_dir) {

    if (!dir.exists(out_dir) || length(list.files(out_dir)) == 0) {

        dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
        untar(tar_path, exdir = out_dir)

  }

}

first_existing <- function(paths) {

    hit <- paths[file.exists(paths)]
    if (!length(hit)) stop("Missing file among: ", paste(paths, collapse = ", "))
    hit[[1]]

}

read_mtx_triplet <- function(dir, gsm) {

    mtx <- first_existing(Sys.glob(file.path(dir, paste0(gsm, "*matrix.mtx.gz"))))
    feat <- c(Sys.glob(file.path(dir, paste0(gsm, "*features.tsv.gz"))), Sys.glob(file.path(dir, paste0(gsm, "*genes.tsv.gz"))))
    feat <- first_existing(feat)
    bc <- first_existing(Sys.glob(file.path(dir, paste0(gsm, "*barcodes.tsv.gz"))))
    ReadMtx(mtx = mtx, cells = bc, features = feat, feature.column = 2)

}

read_dense_count <- function(path, sep = "\t") {

    log_msg("Reading dense count matrix: ", basename(path))
    dt <- fread(path, sep = sep, header = TRUE, data.table = FALSE, check.names = FALSE)
    genes <- dt[[1]]
    dt[[1]] <- NULL
    mat <- as.matrix(dt)
    storage.mode(mat) <- "numeric"
    rownames(mat) <- make.unique(genes)
    Matrix(mat, sparse = TRUE)

}

make_seurat <- function(mat, dataset, sample_id, condition, age, platform = "10x Chromium", sex = NA_character_, author_celltype = NA_character_) {

    colnames(mat) <- paste(dataset, sample_id, colnames(mat), sep = "|")
    obj <- CreateSeuratObject(mat, project = dataset, min.cells = 3, min.features = 100)
    obj$dataset <- dataset
    obj$sample_id <- sample_id
    obj$condition <- condition
    obj$age <- age
    obj$platform <- platform
    obj$sex <- sex
    obj$author_celltype <- author_celltype
    obj

}

qc_one <- function(obj) {

    obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = "^mt-")
    md <- obj@meta.data
    by_sample <- split(seq_len(nrow(md)), md$sample_id)
    keep <- logical(nrow(md))
    for (idx in by_sample) {

        nf <- md$nFeature_RNA[idx]
        nc <- md$nCount_RNA[idx]
        upper_nf <- median(nf) + 4 * mad(nf)
        upper_nc <- median(nc) + 4 * mad(nc)
        keep[idx] <- nf >= 200 & nf <= min(8000, upper_nf) & nc <= upper_nc & md$percent.mt[idx] <= 20

  }
    subset(obj, cells = rownames(md)[keep])

}

save_prepared <- function(name, builder) {

    path <- file.path(prep_dir, paste0(name, ".rds"))
    if (file.exists(path)) {

        log_msg("Using checkpoint ", name)
        return(readRDS(path))

  }
    log_msg("Preparing ", name)
    obj <- qc_one(builder())
    saveRDS(obj, path, compress = FALSE)
    log_msg(name, " cells after QC: ", ncol(obj))
    obj

}

find_meta_col <- function(md, patterns, min_unique = 2, max_unique = 100) {

    candidates <- unique(unlist(lapply(patterns, function(p) grep(p, colnames(md), ignore.case = TRUE, value = TRUE))))
    for (nm in candidates) {

        n <- length(unique(as.character(md[[nm]])))
        if (n >= min_unique && n <= max_unique) return(nm)

  }
    NULL

}

map_author_broad <- function(x) {

    y <- tolower(as.character(x))
    out <- rep(NA_character_, length(y))
    rules <- list(
      "AT1" = "(^|[^a-z])at1|alveolar.*type.?1|aerocyte epithelial",
      "AT2" = "(^|[^a-z])at2|alveolar.*type.?2",
      "Ciliated" = "ciliat",
      "Club" = "club|scgb1a1",
      "Basal" = "basal",
      "Secretory" = "secret|goblet",
      "Endothelial" = "endothel|capillary|arterial|venous",
      "Lymphatic endothelial" = "lymphatic",
      "Fibroblast" = "fibro|stroma",
      "Myofibroblast/SMC" = "myofib|smooth muscle|smc|fibromyocyte",
      "Pericyte" = "pericyte|mural",
      "Mesothelial" = "mesothel",
      "Alveolar macrophage" = "alveolar.*mac|am$|mac.*alveolar",
      "Macrophage" = "macrophage|(^|[^a-z])mac([^a-z]|$)",
      "Monocyte" = "monocyte|mono ",
      "Neutrophil" = "neut",
      "Dendritic" = "dendritic|(^|[^a-z])dc([^a-z]|$)",
      "T cell" = "t cell|t-cell|(^|[^a-z])tcell",
      "B cell" = "b cell|b-cell|(^|[^a-z])bcell",
      "NK cell" = "nk cell|natural killer",
      "Mast/Basophil" = "mast|basophil",
      "Erythroid" = "eryth|red blood"
    )
    for (nm in names(rules)) out[is.na(out) & grepl(rules[[nm]], y, perl = TRUE)] <- nm
    out

}

# GSE151974: unselected whole-lung MULTI-seq/10x.
gse151974 <- save_prepared("GSE151974", function() {

    counts_path <- file.path(root, "geo_processed/GSE151974/GSE151974_raw_umi_matrix_postfilter.csv.gz")
    meta_path <- file.path(root, "geo_processed/GSE151974/GSE151974_cell_metadata_postfilter.csv.gz")
    mat <- read_dense_count(counts_path, sep = ",")
    md <- fread(meta_path, data.table = FALSE, check.names = FALSE)
    rownames(md) <- md[[1]]
   md[[1]] <- NULL
    common <- intersect(colnames(mat), rownames(md))
    mat <- mat[, common, drop = FALSE]
    md <- md[common, , drop = FALSE]
    colnames(mat) <- paste0("GSE151974|", colnames(mat))
    obj <- CreateSeuratObject(mat, min.cells = 3, min.features = 100, project = "GSE151974")
    obj$dataset <- "GSE151974"
    # MULTI-seq tag plus condition/age identifies the multiplexed biological sample;
  # orig.ident is the pooled sequencing library and must not be treated as a donor.
  obj$sample_id <- paste("GSE151974", md$Sample, md$Barcode, sep = "_")
    obj$condition <- ifelse(grepl("hyper", md$Oxygen, ignore.case = TRUE), "BPD_model", "Control")
    obj$condition_detail <- md$Oxygen
    obj$age <- md$Age
    obj$platform <- "10x Chromium 3' + MULTI-seq"
    obj$sex <- NA_character_
    obj$author_celltype <- md$CellType
    obj

})

# GSE181497: whole-lung 10x; exclude HMGB1 treatment arm.
gse181497 <- save_prepared("GSE181497", function() {

    tar_path <- file.path(root, "geo_processed/GSE181497/GSE181497_RAW.tar")
    d <- file.path(staging, "GSE181497")
    extract_tar(tar_path, d)
    specs <- list(
      list(gsm="GSM5503580", sample="GSE181497_HOX_saline", condition="BPD_model"),
      list(gsm="GSM5503582", sample="GSE181497_RA_saline", condition="Control")
    )
    objs <- lapply(specs, function(s) {

        f <- first_existing(Sys.glob(file.path(d, paste0(s$gsm, "*raw_gene_counts.txt.gz"))))
        make_seurat(read_dense_count(f), "GSE181497", s$sample, s$condition, "P14", "10x Chromium 3' v3.1")

  })
    Reduce(function(x,y) merge(x,y), objs)

})

# GSE209664: whole lung, 12 biological samples; author Seurat object.
gse209664 <- save_prepared("GSE209664", function() {

    obj <- readRDS(gzfile(file.path(staging, "GSE209664_inner.rds.gz"), "rb"))
    DefaultAssay(obj) <- "RNA"
    md <- obj@meta.data
    sample_col <- "individual"
    author_col <- "CellType_finename"
    obj$dataset <- "GSE209664"
    obj$sample_id <- paste0("GSE209664_", md[[sample_col]])
    obj$condition <- ifelse(tolower(md$condition) == "hyperoxia", "BPD_model", "Control")
    obj$condition_detail <- as.character(md$condition)
    obj$age <- "P14"
    obj$platform <- "10x Chromium"
    sex_col <- find_meta_col(md, c("^sex$", "gender"), 2, 3)
    obj$sex <- if (is.null(sex_col)) NA_character_ else as.character(md[[sex_col]])
    obj$author_celltype <- if (is.null(author_col)) NA_character_ else as.character(md[[author_col]])
    obj

})

# Standard 10x whole-lung datasets.
build_triplet_dataset <- function(gse, specs, platform = "10x Chromium") {

    tar_path <- file.path(root, "geo_processed", gse, paste0(gse, "_RAW.tar"))
    d <- file.path(staging, gse)
    extract_tar(tar_path, d)
    objs <- lapply(specs, function(s) {

        make_seurat(read_mtx_triplet(d, s$gsm), gse, s$sample, s$condition, s$age, platform, s$sex %||% NA_character_)

  })
    Reduce(function(x,y) merge(x,y), objs)

}
`%||%` <- function(a,b) if (is.null(a)) b else a

gse211356 <- save_prepared("GSE211356", function() build_triplet_dataset("GSE211356", list(
  list(gsm="GSM6467309",sample="GSE211356_F_HOX",condition="BPD_model",age="P7",sex="Female"),
  list(gsm="GSM6467310",sample="GSE211356_M_HOX",condition="BPD_model",age="P7",sex="Male"),
  list(gsm="GSM6467311",sample="GSE211356_F_RA",condition="Control",age="P7",sex="Female"),
  list(gsm="GSM6467312",sample="GSE211356_M_RA",condition="Control",age="P7",sex="Male")
)))

gse217488 <- save_prepared("GSE217488", function() build_triplet_dataset("GSE217488", list(
  list(gsm="GSM6720373",sample="GSE217488_RA",condition="Control",age="P14"),
  list(gsm="GSM6720374",sample="GSE217488_HOX",condition="BPD_model",age="P14")
)))

# GSE243129: author-labeled Seurat object; restrict to WT room-air/hyperoxia samples.
gse243129 <- save_prepared("GSE243129", function() {

    obj <- readRDS(gzfile(file.path(staging, "GSE243129_inner.rds.gz"), "rb"))
    DefaultAssay(obj) <- "RNA"
    md <- obj@meta.data
    keep <- as.character(md$Type) == "CTRL"
    obj <- subset(obj, cells = rownames(md)[keep])
    md <- obj@meta.data
    sample_text <- paste(md$Time, md$Type, md$Ex, paste0("Rep", md$Rep), sep = "_")
    author_col <- find_meta_col(md, c("cell.?type", "annotation", "subtype", "cluster.*name"), 2, 100)
    obj$dataset <- "GSE243129"
    obj$sample_id <- paste0("GSE243129_", sample_text)
    obj$condition <- ifelse(as.character(md$Ex) == "O2", "BPD_model", "Control")
    obj$condition_detail <- as.character(md$Ex)
    obj$age <- as.character(md$Time)
    obj$platform <- "10x Chromium"
    obj$sex <- NA_character_
    obj$author_celltype <- if (is.null(author_col)) NA_character_ else as.character(md[[author_col]])
    obj

})

gse311141 <- save_prepared("GSE311141", function() build_triplet_dataset("GSE311141", list(
  list(gsm="GSM9317662",sample="GSE311141_Control_1",condition="Control",age="PN1"),
  list(gsm="GSM9317664",sample="GSE311141_Control_2",condition="Control",age="PN1"),
  list(gsm="GSM9317666",sample="GSE311141_Control_3",condition="Control",age="PN1"),
  list(gsm="GSM9317668",sample="GSE311141_LPS_1",condition="BPD_model",age="PN1"),
  list(gsm="GSM9317669",sample="GSE311141_LPS_2",condition="BPD_model",age="PN1"),
  list(gsm="GSM9317671",sample="GSE311141_LPS_3",condition="BPD_model",age="PN1")
)))

objects <- list(gse151974, gse181497, gse209664, gse211356, gse217488, gse243129, gse311141)
rm(gse151974, gse181497, gse209664, gse211356, gse217488, gse243129, gse311141)
 gc()

cell_manifest <- do.call(rbind, lapply(objects, function(o) {

    z <- as.data.frame(table(dataset=o$dataset, sample_id=o$sample_id, condition=o$condition, age=o$age))
    z[z$Freq > 0, , drop = FALSE]

}))
write.csv(cell_manifest, file.path(table_dir, "mouse_input_cell_manifest.csv"), row.names = FALSE)

preharmony <- file.path(analysis_dir, "mouse_pca_checkpoint.rds")
if (file.exists(preharmony)) {

    log_msg("Loading mouse PCA checkpoint")
    mouse <- readRDS(preharmony)
    rm(objects)
   gc()

} else {

    log_msg("Merging ", length(objects), " datasets")
    mouse <- Reduce(function(x,y) merge(x,y, merge.data = FALSE), objects)
    rm(objects)
   gc()
    DefaultAssay(mouse) <- "RNA"
    mouse <- NormalizeData(mouse, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
    mouse <- FindVariableFeatures(mouse, selection.method = "vst", nfeatures = 3000, verbose = FALSE)
    mouse <- ScaleData(mouse, features = VariableFeatures(mouse), vars.to.regress = "percent.mt", verbose = FALSE)
    mouse <- RunPCA(mouse, features = VariableFeatures(mouse), npcs = 50, verbose = FALSE)
    saveRDS(mouse, preharmony, compress = FALSE)
    log_msg("Saved mouse PCA checkpoint")

}
log_msg("Running Harmony by dataset/platform; biological condition is not regressed")
mouse <- RunHarmony(mouse, group.by.vars = c("dataset", "platform"), reduction.use = "pca", dims.use = 1:40, reduction.save = "harmony", project.dim = FALSE, verbose = FALSE)
mouse <- FindNeighbors(mouse, reduction = "harmony", dims = 1:35, verbose = FALSE)
mouse <- FindClusters(mouse, resolution = 0.6, random.seed = 20261008, verbose = FALSE)
mouse <- RunUMAP(mouse, reduction = "harmony", dims = 1:35, seed.use = 20261008, verbose = FALSE)

marker_sets <- list(
  AT1=c("Ager","Pdpn","Hopx","Cav1"), AT2=c("Sftpc","Sftpb","Abca3","Etv5"),
  Ciliated=c("Foxj1","Pifo","Tppp3","Dynlrb2"), Club=c("Scgb1a1","Scgb3a1","Cyp2f2"),
  Basal=c("Krt5","Krt14","Trp63"), Secretory=c("Scgb3a2","Clca1","Muc5b"),
  Endothelial=c("Pecam1","Cdh5","Kdr","Emcn"), `Lymphatic endothelial`=c("Prox1","Lyve1","Flt4"),
  Fibroblast=c("Col1a1","Col1a2","Dcn","Pdgfra"), `Myofibroblast/SMC`=c("Acta2","Tagln","Myh11","Cnn1"),
  Pericyte=c("Rgs5","Pdgfrb","Cspg4","Des"), Mesothelial=c("Msln","Upk3b","Wt1"),
  `Alveolar macrophage`=c("Marco","Pparg","Siglecf","Fabp4"), Macrophage=c("Adgre1","Lyz2","Csf1r","Fcgr1"),
  Monocyte=c("Ly6c2","Ccr2","S100a8"), Neutrophil=c("S100a8","S100a9","Retnlg"),
  Dendritic=c("Flt3","Cd74","H2-Ab1","Itgax"), `T cell`=c("Cd3d","Cd3e","Trac"),
  `B cell`=c("Cd79a","Ms4a1","Cd37"), `NK cell`=c("Nkg7","Klrd1","Prf1"),
  `Mast/Basophil`=c("Kit","Cpa3","Mcpt4"), Erythroid=c("Alas2","Hbb-bs","Gypa")
)
marker_sets <- lapply(marker_sets, function(g) intersect(g, rownames(mouse)))
marker_sets <- marker_sets[lengths(marker_sets) >= 2]
mouse <- AddModuleScore(mouse, features = marker_sets, name = "CTScore", assay = "RNA", seed = 20261008)
score_cols <- paste0("CTScore", seq_along(marker_sets))
score_df <- cbind(cluster = mouse$seurat_clusters, mouse@meta.data[, score_cols, drop = FALSE])
cluster_scores <- aggregate(score_df[, score_cols, drop = FALSE], list(cluster=score_df$cluster), mean)
score_choice <- names(marker_sets)[max.col(as.matrix(cluster_scores[, score_cols, drop = FALSE]), ties.method = "first")]
names(score_choice) <- cluster_scores$cluster

author_broad <- map_author_broad(mouse$author_celltype)
cluster_author <- lapply(split(author_broad, mouse$seurat_clusters), function(x) {

    x <- x[!is.na(x)]
    if (length(x) < 30) return(c(label=NA, frac=0, n=length(x)))
    tt <- sort(table(x), decreasing=TRUE)
    c(label=names(tt)[1], frac=as.numeric(tt[1])/sum(tt), n=sum(tt))

})
cluster_label <- score_choice
for (cl in names(cluster_author)) {

    info <- cluster_author[[cl]]
    if (!is.na(info[["label"]]) && as.numeric(info[["frac"]]) >= 0.5) cluster_label[[cl]] <- info[["label"]]

}
mouse$cell_type_broad <- unname(cluster_label[as.character(mouse$seurat_clusters)])
mouse$author_celltype_broad <- author_broad

markers <- FindAllMarkers(mouse, assay = "RNA", only.pos = TRUE, min.pct = 0.20, logfc.threshold = 0.25, max.cells.per.ident = 5000, random.seed = 20261008, verbose = FALSE)
markers_top <- markers[order(markers$cluster, -markers$avg_log2FC), ]
markers_top <- do.call(rbind, lapply(split(markers_top, markers_top$cluster), head, 20))
write.csv(markers_top, file.path(table_dir, "mouse_cluster_top_markers.csv"), row.names = FALSE)
write.csv(cluster_scores, file.path(table_dir, "mouse_cluster_marker_scores.csv"), row.names = FALSE)

roe_tables <- function(meta, cell_col, group_col, prefix) {

    tab <- table(meta[[cell_col]], meta[[group_col]])
    exp <- outer(rowSums(tab), colSums(tab)) / sum(tab)
    roe <- tab / exp
    resid <- (tab - exp) / sqrt(exp)
    write.csv(as.data.frame.matrix(tab), file.path(table_dir, paste0(prefix, "_observed.csv")))
    write.csv(as.data.frame.matrix(roe), file.path(table_dir, paste0(prefix, "_roe.csv")))
    write.csv(as.data.frame.matrix(resid), file.path(table_dir, paste0(prefix, "_pearson_residual.csv")))
    list(tab=tab, roe=roe, residual=resid)

}

roe_overall <- roe_tables(mouse@meta.data, "cell_type_broad", "condition", "mouse_condition")
mouse$dataset_condition <- paste(mouse$dataset, mouse$condition, sep = ":")
roe_study <- roe_tables(mouse@meta.data, "cell_type_broad", "dataset_condition", "mouse_study_condition")

donor_tab <- as.data.frame(table(sample_id=mouse$sample_id, dataset=mouse$dataset, condition=mouse$condition, age=mouse$age, cell_type=mouse$cell_type_broad))
donor_tab <- donor_tab[donor_tab$Freq > 0, ]
totals <- aggregate(Freq ~ sample_id, donor_tab, sum)
names(totals)[2] <- "sample_total"
donor_tab <- merge(donor_tab, totals, by="sample_id")
donor_tab$proportion <- donor_tab$Freq / donor_tab$sample_total
write.csv(donor_tab, file.path(table_dir, "mouse_sample_celltype_proportions.csv"), row.names = FALSE)

theme_set(theme_bw(base_size=11))
p1 <- DimPlot(mouse, reduction="umap", group.by="cell_type_broad", label=TRUE, repel=TRUE, raster=TRUE) + ggtitle("Mouse whole-lung integrated cell types")
p2 <- DimPlot(mouse, reduction="umap", group.by="dataset", raster=TRUE) + ggtitle("Mouse datasets after Harmony")
p3 <- DimPlot(mouse, reduction="umap", group.by="condition", raster=TRUE) + ggtitle("Mouse control and BPD-model cells")
ggsave(file.path(plot_dir,"mouse_umap_celltypes.png"),p1,width=12,height=9,dpi=180)
ggsave(file.path(plot_dir,"mouse_umap_dataset.png"),p2,width=12,height=9,dpi=180)
ggsave(file.path(plot_dir,"mouse_umap_condition.png"),p3,width=10,height=8,dpi=180)

roe_long <- as.data.frame(as.table(roe_overall$roe))
 names(roe_long) <- c("cell_type","condition","roe")
roe_long$log2roe <- log2(roe_long$roe)
p4 <- ggplot(roe_long, aes(condition, cell_type, fill=log2roe)) + geom_tile(color="white") + scale_fill_gradient2(low="#2166AC",mid="white",high="#B2182B",midpoint=0,limits=c(-1.5,1.5),oob=scales::squish) + labs(x=NULL,y=NULL,fill="log2 Ro/e",title="Mouse cell-type Ro/e")
ggsave(file.path(plot_dir,"mouse_roe_heatmap.png"),p4,width=7,height=9,dpi=220)

dot_features <- unique(unlist(marker_sets))
dot_features <- dot_features[dot_features %in% rownames(mouse)]
p5 <- DotPlot(mouse, features=dot_features, group.by="cell_type_broad") + RotatedAxis() + ggtitle("Mouse canonical marker validation")
ggsave(file.path(plot_dir,"mouse_marker_dotplot.png"),p5,width=18,height=9,dpi=180)

summary <- data.frame(
  metric=c("cells","genes","datasets","samples","clusters","broad_cell_types"),
  value=c(ncol(mouse),nrow(mouse),length(unique(mouse$dataset)),length(unique(mouse$sample_id)),length(unique(mouse$seurat_clusters)),length(unique(mouse$cell_type_broad)))
)
write.csv(summary, file.path(table_dir,"mouse_object_summary.csv"), row.names=FALSE)

wb <- createWorkbook()
addWorksheet(wb,"Summary")
 writeData(wb,"Summary",summary)
addWorksheet(wb,"Input manifest")
 writeData(wb,"Input manifest",cell_manifest)
addWorksheet(wb,"Sample proportions")
 writeData(wb,"Sample proportions",donor_tab)
addWorksheet(wb,"RoE overall")
 writeData(wb,"RoE overall",cbind(cell_type=rownames(roe_overall$roe),as.data.frame.matrix(roe_overall$roe)))
addWorksheet(wb,"RoE by study")
 writeData(wb,"RoE by study",cbind(cell_type=rownames(roe_study$roe),as.data.frame.matrix(roe_study$roe)))
addWorksheet(wb,"Top markers")
 writeData(wb,"Top markers",markers_top)
saveWorkbook(wb,file.path(result_dir,"mouse_scRNA_summary.xlsx"),overwrite=TRUE)

mouse <- DietSeurat(mouse, assays="RNA", counts=TRUE, data=TRUE, scale.data=FALSE, dimreducs=c("pca","harmony","umap"), graphs=NULL)
saveRDS(mouse, file.path(analysis_dir,"mouse_whole_lung_integrated_seurat.rds"), compress=FALSE)
log_msg("Mouse integration complete: ", ncol(mouse), " cells")
writeLines(capture.output(sessionInfo()), file.path(result_dir,"sessionInfo.txt"))

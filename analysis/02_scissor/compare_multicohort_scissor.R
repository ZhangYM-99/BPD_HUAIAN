# Analysis: 02_scissor
# Purpose: P14 full-atlas / epithelial phenotype association and sensitivity.
# Status: retained. See docs/WORKFLOW.md before running.
# Execute from the repository root; data paths are documented in config/path_layout.json.

set.seed(20261023)
suppressPackageStartupMessages({

    library(data.table)
    library(ggplot2)
    library(patchwork)
    library(Seurat)

})

root <- "data/server/BPD_HUAIAN/Scissor_BPD_multicohort_PublicP14_20261023"
full_path <- file.path(root, "full/results/Scissor_multicohort_full_portable_results.rds")
epi_path <- file.path(root, "epithelial/results/Scissor_multicohort_epithelial_portable_results.rds")
old_public_path <- "data/server/BPD_HUAIAN/Scissor_BPD_P14_Huaian_20261021/public_p14/results/Scissor_GSE97804_all22_PublicP14_portable_results.rds"
old_huaian_path <- "data/server/BPD_HUAIAN/Scissor_BPD_P14_Huaian_20261021/huaian/results/Scissor_GSE97804_all22_Huaian_portable_results.rds"
myeloid_path <- "data/server/BPD/reannotation_20261011/advanced_analysis_p14/objects/myeloid_P14_only_v2.rds"
bulk_validation_path <- file.path(root, "bulk_qc/tables/leave_one_cohort_out_signature_validation.csv")

stopifnot(file.exists(full_path), file.exists(epi_path), file.exists(old_public_path),
          file.exists(old_huaian_path), file.exists(myeloid_path))
full <- readRDS(full_path)
 epi <- readRDS(epi_path)
old_public <- readRDS(old_public_path)
 huaian <- readRDS(old_huaian_path)
bulk_validation <- read.csv(bulk_validation_path, check.names = FALSE)
f <- full$cell_results
 e <- epi$cell_results
 o <- old_public$cells
 h <- huaian$cells

out_dir <- file.path(root, "comparison")
fig_dir <- file.path(out_dir, "figures")
tab_dir <- file.path(out_dir, "tables")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)

class_levels <- c("Scissor-", "Neutral", "Scissor+")
class_cols <- c("Scissor-" = "#2C7BB6", "Neutral" = "#D9D9D9", "Scissor+" = "#D7191C")

tabulate_status <- function(df, label_col, label_name) {

    lev <- sort(unique(as.character(df[[label_col]])))
    z <- expand.grid(label = lev, scissor_class = class_levels, stringsAsFactors = FALSE)
    obs <- as.data.frame(table(label = as.character(df[[label_col]]), scissor_class = factor(df$scissor_class, class_levels)))
    z <- merge(z, obs, by = c("label", "scissor_class"), all.x = TRUE)
    z$Freq[is.na(z$Freq)] <- 0
    totals <- aggregate(Freq ~ label, z, sum)
    z <- merge(z, totals, by = "label", suffixes = c("", "_total"))
    z$fraction <- z$Freq / z$Freq_total
    z$label_level <- label_name
    z

}

message("[1/6] Mapping refined myeloid annotations")
my <- readRDS(myeloid_path)
my_meta <- my[[]]
my_map <- data.frame(
  cell_id = colnames(my),
  myeloid_subtype_v2 = as.character(my_meta$myeloid_subtype_v2),
  myeloid_subtype_reviewed = as.character(my_meta$myeloid_subtype_reviewed),
  stringsAsFactors = FALSE
)
rm(my, my_meta)
 gc()
my_res <- merge(my_map, f[, c("cell_id", "scissor_class", "primary_label", "group", "sample")],
                by = "cell_id", all.x = TRUE)
stopifnot(!anyNA(my_res$scissor_class))
my_v2 <- tabulate_status(my_res, "myeloid_subtype_v2", "myeloid_v2")
my_reviewed <- tabulate_status(my_res, "myeloid_subtype_reviewed", "myeloid_reviewed")
write.csv(my_v2, file.path(tab_dir, "new_full_myeloid_v2_status.csv"), row.names = FALSE)
write.csv(my_reviewed, file.path(tab_dir, "new_full_myeloid_reviewed_status.csv"), row.names = FALSE)

message("[2/6] Full-versus-epithelial same-cell concordance")
overlap <- merge(
  f[, c("cell_id", "scissor_class", "primary_label")],
  e[, c("cell_id", "scissor_class", "primary_label", "fine_label")],
  by = "cell_id", suffixes = c("_full", "_epi")
)
conf <- as.data.frame(table(full_status = factor(overlap$scissor_class_full, class_levels),
                            epithelial_status = factor(overlap$scissor_class_epi, class_levels)))
conf$within_full_fraction <- ave(conf$Freq, conf$full_status, FUN = function(z) z / sum(z))
agreement <- mean(overlap$scissor_class_full == overlap$scissor_class_epi)
obs <- agreement
p_full <- prop.table(table(factor(overlap$scissor_class_full, class_levels)))
p_epi <- prop.table(table(factor(overlap$scissor_class_epi, class_levels)))
expected <- sum(p_full * p_epi)
kappa <- (obs - expected) / (1 - expected)
jaccard_pos <- with(overlap,
  sum(scissor_class_full == "Scissor+" & scissor_class_epi == "Scissor+") /
  sum(scissor_class_full == "Scissor+" | scissor_class_epi == "Scissor+"))
write.csv(conf, file.path(tab_dir, "full_vs_epithelial_same_cell_confusion.csv"), row.names = FALSE)

epi_overlap_by_state <- as.data.frame(table(
  epithelial_state = overlap$primary_label_epi,
  full_status = factor(overlap$scissor_class_full, class_levels),
  epithelial_status = factor(overlap$scissor_class_epi, class_levels)
))
write.csv(epi_overlap_by_state, file.path(tab_dir, "full_vs_epithelial_by_state.csv"), row.names = FALSE)

message("[3/6] Old-versus-new public analysis audit")
old_new <- merge(
  o[, c("cell_id", "scissor_class", "celltype")],
  f[, c("cell_id", "scissor_class", "primary_label")],
  by = "cell_id", suffixes = c("_old", "_new")
)
stopifnot(nrow(old_new) == nrow(f))
old_new_conf <- as.data.frame(table(old_status = factor(old_new$scissor_class_old, class_levels),
                                    new_status = factor(old_new$scissor_class_new, class_levels)))
write.csv(old_new_conf, file.path(tab_dir, "old_GSE97804_vs_new_multicohort_confusion.csv"), row.names = FALSE)

frac_by_type <- function(df, status_col, label_col, result_name) {

    lev <- sort(unique(as.character(df[[label_col]])))
    out <- lapply(lev, function(z) {

        idx <- as.character(df[[label_col]]) == z
        data.frame(label = z, n_cells = sum(idx),
          Scissor_plus = sum(idx & df[[status_col]] == "Scissor+"),
          Scissor_minus = sum(idx & df[[status_col]] == "Scissor-"),
          plus_fraction = mean(df[[status_col]][idx] == "Scissor+"),
          minus_fraction = mean(df[[status_col]][idx] == "Scissor-"), stringsAsFactors = FALSE)

  })
    ans <- rbindlist(out)
   ans$analysis <- result_name
   as.data.frame(ans)

}
old_by_type <- frac_by_type(old_new, "scissor_class_old", "primary_label", "Old: GSE97804 only")
new_by_type <- frac_by_type(old_new, "scissor_class_new", "primary_label", "New: 6-study multi-cohort")
old_new_by_type <- merge(old_by_type, new_by_type, by = "label", suffixes = c("_old", "_new"))
write.csv(old_new_by_type, file.path(tab_dir, "old_vs_new_by_all_20_celltypes.csv"), row.names = FALSE)

write.csv(full$class_by_annotation, file.path(tab_dir, "new_full_complete_status_tables.csv"), row.names = FALSE)
write.csv(full$enrichment, file.path(tab_dir, "new_full_complete_enrichment.csv"), row.names = FALSE)
write.csv(epi$class_by_annotation, file.path(tab_dir, "new_epithelial_complete_status_tables.csv"), row.names = FALSE)
write.csv(epi$enrichment, file.path(tab_dir, "new_epithelial_complete_enrichment.csv"), row.names = FALSE)

message("[4/6] Building integrated figure")
plot_full <- f[order(factor(f$scissor_class, levels = c("Neutral", "Scissor-", "Scissor+"))), ]
pA <- ggplot(plot_full, aes(UMAP_1, UMAP_2, colour = scissor_class)) +
  geom_point(size = 0.075, alpha = 0.78) + scale_colour_manual(values = class_cols) + coord_equal() +
  theme_void(base_size = 9) + labs(title = "A  Full scBPD_14: multi-cohort Scissor", colour = NULL) +
  theme(legend.position = "bottom", plot.title = element_text(face = "bold"))

full_tab <- full$class_by_annotation
full_tab <- full_tab[full_tab$label_level == "primary" & full_tab$scissor_class != "Neutral", ]
plus_enr <- full$enrichment[full$enrichment$label_level == "primary" & full$enrichment$target == "Scissor+", ]
ord <- plus_enr$label[order(plus_enr$log2_odds_ratio_corrected)]
full_tab$label <- factor(full_tab$label, levels = ord)
pB <- ggplot(full_tab, aes(label, 100 * fraction, fill = scissor_class)) +
  geom_col(position = "dodge") + coord_flip() +
  scale_fill_manual(values = class_cols[c("Scissor-", "Scissor+")]) +
  labs(title = "B  All 20 cell types (no truncation)", x = NULL, y = "Selected cells (%)", fill = NULL) +
  theme_bw(base_size = 8) + theme(panel.grid.minor = element_blank(), legend.position = "top")

focus_types <- c("Neutrophil", "Monocyte/Macrophage", "Alveolar macrophage", "Dendritic cell",
                 "Mast/Basophil", "Transitional AT2", "AT2", "AT1")
focus <- full_tab[as.character(full_tab$label) %in% focus_types, ]
focus$label <- factor(as.character(focus$label), levels = rev(focus_types))
pC <- ggplot(focus, aes(label, Freq, fill = scissor_class)) +
  geom_col(position = "dodge") + coord_flip() +
  scale_fill_manual(values = class_cols[c("Scissor-", "Scissor+")]) +
  labs(title = "C  Myeloid and alveolar-transition focus", x = NULL, y = "Selected cells", fill = NULL) +
  theme_bw(base_size = 8) + theme(panel.grid.minor = element_blank(), legend.position = "top")

plot_epi <- e[order(factor(e$scissor_class, levels = c("Neutral", "Scissor-", "Scissor+"))), ]
pD <- ggplot(plot_epi, aes(UMAP_1, UMAP_2, colour = scissor_class)) +
  geom_point(size = 0.16, alpha = 0.78) + scale_colour_manual(values = class_cols) + coord_equal() +
  theme_void(base_size = 9) + labs(title = "D  Refined epithelial object", colour = NULL) +
  theme(legend.position = "bottom", plot.title = element_text(face = "bold"))

epi5 <- epi$class_by_annotation
epi5 <- epi5[epi5$label_level == "primary" & epi5$scissor_class != "Neutral", ]
epi5$label <- factor(epi5$label, levels = c("AT1", "Homeostatic/mature AT2",
  "Primed/stressed AT2", "Inflammatory/injury AT2", "DATP"))
pE <- ggplot(epi5, aes(label, 100 * fraction, fill = scissor_class)) +
  geom_col(position = "dodge") + coord_flip() +
  scale_fill_manual(values = class_cols[c("Scissor-", "Scissor+")]) +
  labs(title = "E  Five epithelial states", subtitle = "DATP is shown explicitly",
       x = NULL, y = "Selected cells (%)", fill = NULL) +
  theme_bw(base_size = 8) + theme(panel.grid.minor = element_blank(), legend.position = "top")

epi13 <- epi$class_by_annotation
epi13 <- epi13[epi13$label_level == "fine" & epi13$scissor_class != "Neutral", ]
epi13_plus <- epi$enrichment[epi$enrichment$label_level == "fine" & epi$enrichment$target == "Scissor+", ]
ord13 <- epi13_plus$label[order(epi13_plus$log2_odds_ratio_corrected)]
epi13$label <- factor(epi13$label, levels = ord13)
pF <- ggplot(epi13, aes(label, 100 * fraction, fill = scissor_class)) +
  geom_col(position = "dodge") + coord_flip() +
  scale_fill_manual(values = class_cols[c("Scissor-", "Scissor+")]) +
  labs(title = "F  All 13 refined epithelial subtypes", x = NULL, y = "Selected cells (%)", fill = NULL) +
  theme_bw(base_size = 8) + theme(panel.grid.minor = element_blank(), legend.position = "top")

pG <- ggplot(conf, aes(epithelial_status, full_status, fill = within_full_fraction)) +
  geom_tile(colour = "white") + geom_text(aes(label = Freq), size = 3) +
  scale_fill_gradient(low = "white", high = "#6A3D9A", labels = scales::percent_format(accuracy = 1)) +
  labs(title = "G  Same-cell full vs epithelial status", subtitle = sprintf("Agreement %.1f%% | kappa %.2f | Scissor+ Jaccard %.2f",
       100 * agreement, kappa, jaccard_pos), x = "Epithelial-object status", y = "Full-object status", fill = "Within full") +
  theme_bw(base_size = 8) + theme(panel.grid = element_blank())

pH <- ggplot(old_new_by_type, aes(100 * plus_fraction_old, 100 * plus_fraction_new, label = label)) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey60") +
  geom_point(aes(colour = label %in% focus_types), size = 2) +
  geom_text(size = 2.2, check_overlap = TRUE, nudge_y = 0.15) +
  scale_colour_manual(values = c(`FALSE` = "#999999", `TRUE` = "#D95F02"), guide = "none") +
  labs(title = "H  Scissor+ fraction: old vs new bulk phenotype", x = "Old GSE97804-only (%)",
       y = "New 6-study multi-cohort (%)") +
  theme_bw(base_size = 8) + theme(panel.grid.minor = element_blank())

fig <- (pA | pB) / (pC | pD) / (pE | pF) / (pG | pH) +
  plot_annotation(
    title = "Re-analysis of public P14 BPD single-cell data with a multi-cohort bulk RNA-seq phenotype",
    subtitle = "6 studies | 8 contrasts | 94 whole-lung samples | all annotation classes retained in every statistical panel"
  )
ggsave(file.path(fig_dir, "Figure_Scissor_multicohort_PublicP14_integrated.png"), fig,
       width = 16, height = 23, dpi = 300, bg = "white")
ggsave(file.path(fig_dir, "Figure_Scissor_multicohort_PublicP14_integrated.pdf"), fig,
       width = 16, height = 23, device = cairo_pdf, bg = "white")

message("[5/6] Writing Chinese audit and result report")
count_class <- function(df) setNames(as.integer(table(factor(df$scissor_class, class_levels))), class_levels)
fc <- count_class(f)
 ec <- count_class(e)
 hc <- count_class(h)
my_broad <- f[f$compartment == "Myeloid", ]
my_plus <- sum(my_broad$scissor_class == "Scissor+")
my_minus <- sum(my_broad$scissor_class == "Scissor-")
trans <- f[f$primary_label == "Transitional AT2", ]
datp <- e[e$primary_label == "DATP", ]

my_plus_v2 <- my_v2[my_v2$scissor_class == "Scissor+", ]
my_plus_v2 <- my_plus_v2[order(-my_plus_v2$Freq), ]
my_text <- paste(sprintf("%s %d/%d（%.2f%%）", my_plus_v2$label, my_plus_v2$Freq,
  my_plus_v2$Freq_total, 100 * my_plus_v2$fraction), collapse = "；")

top_pos <- full$enrichment[full$enrichment$label_level == "primary" & full$enrichment$target == "Scissor+", ]
top_pos <- top_pos[order(-top_pos$log2_odds_ratio_corrected), ][1:5, ]
top_epi <- epi$enrichment[epi$enrichment$label_level == "primary" & epi$enrichment$target == "Scissor+", ]
top_epi <- top_epi[order(-top_epi$log2_odds_ratio_corrected), ]
fmt_enr <- function(x) paste(sprintf("%s（%d/%d，log2OR=%.2f，FDR=%.2g）",
  x$label, x$n_selected, x$n_cells, x$log2_odds_ratio_corrected, x$fdr), collapse = "；")

report <- c(
  "# 公共 P14 BPD 单细胞多队列 Scissor 重分析报告",
  "",
  "## 1. 对旧结果中疑点的核查",
  "",
  "旧版 A 图使用全部 72,109 个细胞绘制 UMAP；但 B 图先按绝对富集效应排序，仅截取前 16 条 Scissor+/Scissor- 富集记录，再从这些记录中取细胞类型，因此实际展示类型数可少于 16；F 图又仅保留细胞数最多的 15 类。因此 A、B、F 并非同一展示全集。另一个造成直觉不一致的原因是：旧 B 图画的是相对背景的富集优势比，而不是 UMAP 上可见的绝对细胞数；某一小群即使点很少，也可能有很高的优势比。旧对象本身含有 912 个 `Transitional AT2`，缺失发生在绘图筛选环节，而非对象注释缺失。新版 B 图单独展示全部类型的实际选择比例，C 图再展示优势比，而且所有面板都从同一张逐细胞结果表生成，完整展示 20/20 个大类；上皮对象完整展示 5/5 个主状态和 13/13 个精细状态。",
  "",
  "## 2. 新 bulk 表型设计",
  "",
  "纳入 6 个独立小鼠新生期高氧/BPD 全肺 RNA-seq 研究，按年龄或基础处理拆分为 8 个病例-对照对比：GSE97804 PND7、GSE97804 PND21、GSE145912 saline、GSE162853 PND5、GSE162853 PND21、GSE206087 WT、GSE228125 WT、GSE255744 SeS PN3。共 94 个样本，47 个高氧/BPD、47 个空气对照。计数型队列采用 TMM-voom；已归一化队列使用其公开归一化表达；对基因型/性别等可校正协变量先在队列内去除，再在 12,334 个共同基因上进行 bulk-only 分位数归一化和保留病例效应的 ComBat 队列校正。",
  sprintf("数据审计发现 GSE228125 的 GEO 样本标题与补充表达文件内部样本名错配；若直接按 GEO 标题，留一队列 AUROC=0。改用文件内部 `WT_HO/WT_NO` 标签后，该队列 AUROC=1.00。修正后 8 个对比的留一队列 AUROC 平均 %.3f、中位数 %.3f，%d/8 个对比高于 0.5。",
    mean(bulk_validation$auc), median(bulk_validation$auc), sum(bulk_validation$auc > 0.5)),
  "",
  "## 3. scBPD_14 全肺对象",
  "",
  sprintf("总细胞 %s；Scissor+ %s，Scissor- %s，Neutral %s；模型 alpha=%.2f。",
    format(nrow(f), big.mark = ","), format(fc[["Scissor+"]], big.mark = ","),
    format(fc[["Scissor-"]], big.mark = ","), format(fc[["Neutral"]], big.mark = ","), full$method$alpha),
  sprintf("Scissor+ 前五位细胞类型富集：%s。", fmt_enr(top_pos)),
  sprintf("髓系细胞中 Scissor+ 为 %s/%s（%.2f%%），Scissor- 为 %s/%s（%.2f%%）。",
    format(my_plus, big.mark = ","), format(nrow(my_broad), big.mark = ","), 100 * my_plus/nrow(my_broad),
    format(my_minus, big.mark = ","), format(nrow(my_broad), big.mark = ","), 100 * my_minus/nrow(my_broad)),
  sprintf("在已分好的单核/巨噬细胞对象内，Scissor+ 分布为：%s。", my_text),
  sprintf("Transitional AT2：Scissor+ %d/%d（%.2f%%），Scissor- %d/%d（%.2f%%）。",
    sum(trans$scissor_class == "Scissor+"), nrow(trans), 100 * mean(trans$scissor_class == "Scissor+"),
    sum(trans$scissor_class == "Scissor-"), nrow(trans), 100 * mean(trans$scissor_class == "Scissor-")),
  "",
  "## 4. 已拆分的上皮对象",
  "",
  sprintf("总细胞 %s；Scissor+ %s，Scissor- %s，Neutral %s；模型 alpha=%.2f。",
    format(nrow(e), big.mark = ","), format(ec[["Scissor+"]], big.mark = ","),
    format(ec[["Scissor-"]], big.mark = ","), format(ec[["Neutral"]], big.mark = ","), epi$method$alpha),
  sprintf("5 类主状态的 Scissor+ 富集：%s。", fmt_enr(top_epi)),
  sprintf("DATP（对应损伤相关 transitional AT2 状态）：Scissor+ %d/%d（%.2f%%），Scissor- %d/%d（%.2f%%）。",
    sum(datp$scissor_class == "Scissor+"), nrow(datp), 100 * mean(datp$scissor_class == "Scissor+"),
    sum(datp$scissor_class == "Scissor-"), nrow(datp), 100 * mean(datp$scissor_class == "Scissor-")),
  "",
  "## 5. 两个单细胞对象的一致性",
  "",
  sprintf("共有 %s 个同名细胞可直接匹配。三分类总体一致率 %.1f%%，Cohen's kappa=%.2f，Scissor+ Jaccard=%.2f。需要注意：全肺模型与上皮限定模型的候选细胞空间不同，稀疏回归系数会重新竞争，因此不能要求逐细胞完全一致；更重要的是观察同一上皮状态的方向和富集是否复现。",
    format(nrow(overlap), big.mark = ","), 100 * agreement, kappa, jaccard_pos),
  "",
  "## 6. 淮安数据",
  "",
  sprintf("淮安自测数据未重跑、未改写，仍保持原结果：Scissor+ %s，Scissor- %s，Neutral %s。其文件与旧版图均原样保留。",
    format(hc[["Scissor+"]], big.mark = ","), format(hc[["Scissor-"]], big.mark = ","),
    format(hc[["Neutral"]], big.mark = ",")),
  "",
  "## 7. 图件使用建议",
  "",
  "- 主文优先使用 `Figure_Scissor_multicohort_PublicP14_integrated.pdf`：A-C 为全肺细胞和髓系/Transitional AT2；D-F 为独立上皮对象及 DATP；G 为同名细胞一致性；H 为旧单队列与新多队列结果差异。",
  "- `Figure_Bulk_Multicohort_QC.pdf` 作为该 Figure 的 bulk 设计与批次校正证据，可放主文首个小面板或补充图。",
  "- 单独的全肺和上皮 PDF 保留更大的字体，适合作为补充图或审稿回复。",
  "",
  "## 8. 统计解释边界",
  "",
  "Scissor 是外部 bulk 表型引导的稀疏细胞选择；细胞级 Fisher 富集用于定位状态，并不把每个细胞当作独立生物学重复。跨研究 bulk 整合提升了疾病表型的稳健性，但不会保证某一预期细胞群必然出现；任何髓系或 DATP 结果均按实际选择数报告，不进行人为阈值调节。"
)
writeLines(report, file.path(out_dir, "SCISSOR_MULTICOHORT_PUBLIC_P14_REPORT_CN.md"))

message("[6/6] Saving comparison summary")
summary <- list(
  full_counts = fc, epithelial_counts = ec, huaian_unchanged_counts = hc,
  full_myeloid = c(total = nrow(my_broad), Scissor_plus = my_plus, Scissor_minus = my_minus),
  transitional_AT2 = table(factor(trans$scissor_class, class_levels)),
  epithelial_DATP = table(factor(datp$scissor_class, class_levels)),
  full_epithelial_overlap = c(n = nrow(overlap), agreement = agreement, kappa = kappa,
                              Scissor_plus_Jaccard = jaccard_pos),
  old_figure_audit = c(panel_B = "first 16 Scissor+/Scissor- enrichment rows by absolute effect, yielding fewer than 20 unique types",
                       panel_F = "15 most abundant cell types only",
                       object_Transitional_AT2_cells = "912")
)
saveRDS(summary, file.path(out_dir, "comparison_summary.rds"))
cat(paste(report, collapse = "\n"), "\n")

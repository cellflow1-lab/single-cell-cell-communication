library(data.table)

# 1. 读取官方 v5.0.0 互作信息文件
interactions <- fread("~/test08/ne/v5.0.0_interaction_input.csv")

# 2. 筛选简单的配体-受体对 (排除多亚基复合物)
# 逻辑：partner_a 和 partner_b 中不包含 '_'，且基因名不为空
simple_lr <- interactions[
  !grepl("_", partner_a) & 
    !grepl("_", partner_b) & 
    protein_name_a != "" & 
    protein_name_b != ""
]

# 3. 提取关键列并重命名，生成目标参考表
# 注意：在 v5.0.0 中，Partner A 是配体，Partner B 是受体
simple_lr_ref <- simple_lr[, .(
  id_cp_interaction = id_cp_interaction,
  interacting_pair = paste(protein_name_a, protein_name_b, sep = " - "),
  ligand_human = protein_name_a,   # 提取配体
  receptor_human = protein_name_b, # 提取受体
  classification = classification,
  directionality = directionality,
  secreted = is_ppi # 可根据实际需求调整此列的映射逻辑
)]

simple_lr_ref[, ligand_human := gsub("_HUMAN", "", ligand_human)]
simple_lr_ref[, receptor_human := gsub("_HUMAN", "", receptor_human)]

# 4. 导出为你代码中读取的 TSV 文件
fwrite(simple_lr_ref, "cellphonedb_simple_lr_reference.tsv", sep = "\t")










suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(jsonlite)
})

set.seed(20260820)
root <- normalizePath(".", winslash = "/", mustWork = TRUE)
res_dir <- file.path(root, "analysis", "results")
comm_tab <- file.path(res_dir, "tables", "cell_communication")
comm_fig <- file.path(res_dir, "figures", "cell_communication")
neut_tab <- file.path(res_dir, "tables", "neutrophil")
neut_fig <- file.path(res_dir, "figures", "neutrophil")
prov_dir <- file.path(res_dir, "provenance")
dir.create(comm_tab, recursive = TRUE, showWarnings = FALSE)
dir.create(comm_fig, recursive = TRUE, showWarnings = FALSE)
dir.create(neut_tab, recursive = TRUE, showWarnings = FALSE)
dir.create(neut_fig, recursive = TRUE, showWarnings = FALSE)

fwrite_gzip <- function(x, gz_path) {
  plain_path <- sub("\\.gz$", "", gz_path)
  fwrite(x, plain_path, sep = "\t")
  code <- system2("gzip", c("-f", plain_path))
  if (!identical(code, 0L) || !file.exists(gz_path)) stop("gzip failed for ", plain_path)
}

# -----------------------------------------------------------------------------
# 1) All cell-type dialogues: sender -> receiver -> ligand-receptor
# -----------------------------------------------------------------------------
expr <- fread(file.path(comm_tab, "sample_celltype_lr_gene_expression.tsv"))
lr0 <- fread(file.path(comm_tab, "cellphonedb_simple_lr_pairs_mapped_to_mouse.tsv"))
pair_key <- unique(lr0[, .(
  interaction_id = id_cp_interaction,
  interacting_pair,
  ligand,
  receptor,
  classification,
  directionality,
  secreted
)])
sample_groups <- unique(expr[, .(sample_id, group)])

dialogue_list <- list()
counter <- 0L
for (sid in sample_groups$sample_id) {
  e <- expr[sample_id == sid]
  types <- sort(unique(e$celltype))
  grp <- sample_groups[sample_id == sid, group][1]
  for (src in types) {
    es <- e[celltype == src]
    lig_mean <- es$mean_log_normalized[match(pair_key$ligand, es$gene)]
    lig_det <- es$detection_fraction[match(pair_key$ligand, es$gene)]
    for (tgt in types) {
      et <- e[celltype == tgt]
      rec_mean <- et$mean_log_normalized[match(pair_key$receptor, et$gene)]
      rec_det <- et$detection_fraction[match(pair_key$receptor, et$gene)]
      score <- sqrt(pmax(lig_mean, 0) * pmax(rec_mean, 0)) *
        sqrt(pmax(lig_det, 0) * pmax(rec_det, 0))
      score[!is.finite(score) | lig_det < 0.05 | rec_det < 0.05] <- 0
      counter <- counter + 1L
      dialogue_list[[counter]] <- cbind(
        data.table(sample_id = sid, group = grp, source = src, target = tgt),
        pair_key,
        data.table(
          ligand_mean = lig_mean,
          receptor_mean = rec_mean,
          ligand_detection = lig_det,
          receptor_detection = rec_det,
          lr_score = score
        )
      )
    }
  }
}
dialogues <- rbindlist(dialogue_list, use.names = TRUE)
fwrite_gzip(
  dialogues,
  file.path(comm_tab, "sample_level_all_cell_dialogue_lr_scores.tsv.gz")
)

group_dialogues <- dialogues[, .(
  n_samples = uniqueN(sample_id),
  active_samples = sum(lr_score > 0),
  median_lr_score = median(lr_score),
  mean_lr_score = mean(lr_score),
  median_ligand_detection = median(ligand_detection),
  median_receptor_detection = median(receptor_detection)
), by = .(
  group, source, target, interaction_id, interacting_pair,
  ligand, receptor, classification, directionality, secreted
)]
fwrite_gzip(
  group_dialogues,
  file.path(comm_tab, "group_level_all_cell_dialogue_lr_scores.tsv.gz")
)

cell_pair_summary <- group_dialogues[, .(
  summed_median_lr_score = sum(median_lr_score),
  active_lr_pairs = sum(median_lr_score > 0),
  total_lr_pairs_evaluated = .N
), by = .(group, source, target)]
fwrite(cell_pair_summary, file.path(comm_tab, "all_cell_pair_dialogue_summary.tsv"), sep = "\t")

top_by_pair <- group_dialogues[median_lr_score > 0]
setorder(top_by_pair, group, source, target, -median_lr_score)
top_by_pair <- top_by_pair[, head(.SD, 10L), by = .(group, source, target)]
top_by_pair[, dialogue_rank_within_cell_pair := seq_len(.N), by = .(group, source, target)]
fwrite(top_by_pair, file.path(comm_tab, "top10_lr_dialogues_for_every_cell_pair.tsv"), sep = "\t")

test_keys <- c(
  "source", "target", "interaction_id", "interacting_pair",
  "ligand", "receptor", "classification"
)
test_input <- dialogues[group %in% c("M", "AM")]
test_input <- test_input[, if (
  uniqueN(sample_id[group == "M"]) == 3L &&
  uniqueN(sample_id[group == "AM"]) == 3L &&
  sum(lr_score > 0) >= 2L
) .SD, by = test_keys]

all_pair_tests <- test_input[, {
  m <- lr_score[group == "M"]
  am <- lr_score[group == "AM"]
  wt <- suppressWarnings(wilcox.test(am, m, alternative = "two.sided", exact = FALSE))
  list(
    n_M = length(m),
    n_AM = length(am),
    median_M = median(m),
    median_AM = median(am),
    median_difference_AM_minus_M = median(am) - median(m),
    log2_ratio_AM_vs_M = log2((median(am) + 1e-6) / (median(m) + 1e-6)),
    p_value = wt$p.value
  )
}, by = test_keys]
all_pair_tests[, fdr := p.adjust(p_value, method = "BH")]
setorder(all_pair_tests, p_value)
fwrite_gzip(
  all_pair_tests,
  file.path(comm_tab, "AM_vs_M_all_cell_dialogue_lr_tests.tsv.gz")
)

top_overall <- group_dialogues[group %in% c("M", "AM") & median_lr_score > 0]
setorder(top_overall, group, -median_lr_score)
top_overall <- top_overall[, head(.SD, 30L), by = group]
top_overall[, label := paste0(source, " → ", target, ": ", ligand, "–", receptor)]
p_dialogue <- ggplot(
  top_overall,
  aes(median_lr_score, reorder(label, median_lr_score), colour = active_samples, size = median_lr_score)
) +
  geom_point(alpha = 0.9) +
  facet_wrap(~group, scales = "free_y", ncol = 2) +
  scale_colour_viridis_c(option = "C") +
  labs(
    x = "Median sample-level ligand-receptor score",
    y = NULL,
    colour = "Active samples",
    size = "Median score",
    title = "Top cell-cell ligand-receptor dialogues in M and AM",
    subtitle = "All sender-receiver pairs evaluated; top 30 per group shown"
  ) +
  theme_bw(base_size = 9)
ggsave(
  file.path(comm_fig, "top_all_cell_dialogues_M_AM.png"),
  p_dialogue, width = 14, height = 11, dpi = 220
)










# ---------------------------------------------------------------------------
# 修复版：按方向拆分 top dialogue 点图
# ---------------------------------------------------------------------------

# 1. 改成你数据里真实的细胞类型！
# 例如：focus_types <- c("Macrophage", "Neutrophil")
focus_types <- c("Neutrophil")  # ← 请替换成你数据中真实的 celltype 名称

build_direction_table <- function(pattern = c("outgoing", "incoming")) {
  pattern <- match.arg(pattern)
  dt <- copy(group_dialogues)
  
  if (pattern == "outgoing") {
    dt <- dt[source %in% focus_types]
    dt[, focus := source]
    dt[, partner := target]
    dt[, label := paste0(focus, " → ", partner, ": ", ligand, "–", receptor)]
  } else {
    dt <- dt[target %in% focus_types]
    dt[, focus := target]
    dt[, partner := source]
    dt[, label := paste0(partner, " → ", focus, ": ", ligand, "–", receptor)]
  }
  
  dt <- dt[median_lr_score > 0]
  setorder(dt, group, focus, partner, -median_lr_score)
  
  # 【修复核心】：直接返回 head(.SD, 30L)，不要用 := 赋值给 .SD
  dt <- dt[, head(.SD, 30L), by = .(group, focus)]
  
  return(dt)
}

plot_direction <- function(pattern) {
  dt <- build_direction_table(pattern)
  
  if (nrow(dt) == 0) {
    stop(sprintf(
      "build_direction_table('%s') 返回空表！请检查 focus_types 是否匹配。",
      pattern
    ))
  }
  
  ggplot(
    dt,
    aes(median_lr_score, reorder(label, median_lr_score),
        colour = active_samples, size = median_lr_score)
  ) +
    geom_point(alpha = 0.9) +
    facet_wrap(~group, scales = "free_y", ncol = 2) +
    scale_colour_viridis_c(option = "C") +
    labs(
      x = "Median sample-level ligand-receptor score",
      y = NULL,
      colour = "Active samples",
      size = "Median score",
      title = sprintf("Top %s dialogues: %s", pattern, paste(focus_types, collapse=", ")),
      subtitle = sprintf(
        "%s: focus cell as %s; top 30 per group",
        pattern, if (pattern == "outgoing") "sender" else "receiver"
      )
    ) +
    theme_bw(base_size = 9)
}

# 生成并保存图形
p_out <- plot_direction("outgoing")
p_in  <- plot_direction("incoming")

ggsave(file.path(comm_fig, "top_outgoing_dialogues_M_AM.png"),
       p_out, width = 14, height = 11, dpi = 220)
ggsave(file.path(comm_fig, "top_incoming_dialogues_M_AM.png"),
       p_in, width = 14, height = 11, dpi = 220)






# -----------------------------------------------------------------------------
# 3) Overall signaling patterns (Top 20 Pathways, with barplots)
# -----------------------------------------------------------------------------
suppressPackageStartupMessages({
  library(ComplexHeatmap)
  library(circlize)
  library(grid)
  library(scales)
})

# 获取有活性的数据
plot_dat <- group_dialogues[group %in% c("M", "AM") & median_lr_score > 0]

# 1. 选出 Top 20 的 pathway（按总和排序）
pathway_totals <- plot_dat[, .(total_score = sum(median_lr_score)), by = classification]
setorder(pathway_totals, -total_score)
top20_classes_orig <- head(pathway_totals$classification, 20)

# 🔧 去掉 "Signaling by " 前缀，生成展示用的干净名字
top20_classes <- gsub("^Signaling by ", "", top20_classes_orig)

# 过滤数据，只保留这 Top 20 的通路
plot_dat_top <- plot_dat[classification %in% top20_classes_orig]

valid_classes <- top20_classes 
valid_cells <- sort(unique(plot_dat_top$source))

# 颜色映射
#cell_colors <- setNames(hue_pal()(length(valid_cells)), valid_cells)

library(RColorBrewer)
cell_colors <- setNames(colorRampPalette(brewer.pal(12, "Paired"))(length(valid_cells)), valid_cells)


# 定义绘图函数
make_pathway_heatmap <- function(grp) {
  d <- plot_dat_top[group == grp]
  
  # 1. 聚合数据
  agg <- dcast(
    d[, .(score = sum(median_lr_score)), by = .(classification, source)],
    classification ~ source, value.var = "score", fill = 0
  )
  
  mat <- as.matrix(agg[, -1, with = FALSE])
  # 🔧 把 row 名字也同步替换掉
  rownames(mat) <- gsub("^Signaling by ", "", as.character(agg$classification))
  
  # 2. 构建完整且全零的模板矩阵 (20 x 细胞数)
  mat_filled <- matrix(0,
                       nrow = length(valid_classes),
                       ncol = length(valid_cells),
                       dimnames = list(valid_classes, valid_cells))
  
  # 3. 核心修复：使用 match() 获取下标，彻底避免 subscript out of bounds
  row_idx <- match(rownames(mat), valid_classes)
  col_idx <- match(colnames(mat), valid_cells)
  
  valid_r <- !is.na(row_idx)
  valid_c <- !is.na(col_idx)
  
  if (any(valid_r) && any(valid_c)) {
    for (i in which(valid_r)) {
      for (j in which(valid_c)) {
        mat_filled[row_idx[i], col_idx[j]] <- mat[i, j]
      }
    }
  }
  
  # 4. 归一化
  max_vals <- apply(mat_filled, 1, max)
  max_vals[max_vals == 0] <- 1
  mat_norm <- sweep(mat_filled, 1, max_vals, "/")
  
  # 5. 注释
  # 顶部：Outgoing 柱状图
  outgoing_vals <- colSums(mat_filled)
  top_anno <- HeatmapAnnotation(
    "Outgoing\nintensity" = anno_barplot(
      outgoing_vals,
      gp = gpar(fill = cell_colors[colnames(mat_norm)], col = NA),
      border = FALSE,
      height = unit(1.5, "cm")
    ),
    show_annotation_name = c("Outgoing\nintensity" = TRUE),
    annotation_name_side = "left",
    gap = unit(0.2, "cm")
  )
  
  # 底部：细胞类型颜色条
  bottom_anno <- HeatmapAnnotation(
    "Cell Group" = colnames(mat_norm),
    col = list("Cell Group" = cell_colors),
    show_annotation_name = c("Cell Group" = FALSE), 
    annotation_name_side = "left",
    gap = unit(0.1, "cm")
  )
  
  # 右侧：Incoming 柱状图
  incoming_vals <- rowSums(mat_filled)
  right_anno <- rowAnnotation(
    "Incoming\nintensity" = anno_barplot(
      incoming_vals,
      gp = gpar(fill = "grey50", col = NA),
      border = FALSE,
      width = unit(1.5, "cm")
    ),
    gap = unit(0.2, "cm")
  )
  
  # 6. 绘制热图
  h <- Heatmap(
    mat_norm,
    name = "Relative\nstrength",
    col = colorRamp2(c(0, 0.5, 1), c("white", "#FDBF6F", "darkred")),
    cluster_rows = FALSE,
    cluster_columns = FALSE,
    top_annotation = top_anno,       
    bottom_annotation = bottom_anno, 
    right_annotation = right_anno,
    column_names_rot = 90,
    row_names_side = "left",
    rect_gp = gpar(col = "white", lwd = 1),
    column_title = paste0("Overall signaling patterns - ", grp),
    column_title_gp = gpar(fontsize = 12, fontface = "bold")
  )
  return(h)
}

# 生成图并拼接
ht_M <- make_pathway_heatmap("M")
ht_AM <- make_pathway_heatmap("AM")

png(
  file.path(comm_fig, "overall_pathway_patterns_top20_M_AM.png"),
  width = 16, height = 6, units = "in", res = 300
)
draw(
  ht_M + ht_AM,
  ht_gap = unit(1, "cm"),
  padding = unit(c(10, 10, 10, 10), "mm") # 顺序：下、左、上、右 (bottom, left, top, right)
  
)
dev.off()






















# -----------------------------------------------------------------------------
# 2) Preranked GSEA for KEGG mmu04613 NET formation
# -----------------------------------------------------------------------------
de <- as.data.table(read.delim(
  gzfile(file.path(neut_tab, "neutrophil_pseudobulk_edgeR_AM_vs_M.tsv.gz")),
  check.names = FALSE, stringsAsFactors = FALSE
))
net_genes <- unique(fread(file.path(neut_tab, "net_gene_set_kegg_detectable.tsv"))$gene)
de <- de[is.finite(logFC) & is.finite(F) & !duplicated(gene)]
de[, rank_metric := sign(logFC) * sqrt(pmax(F, 0))]
setorder(de, -rank_metric, gene)
de[, rank := .I]
stats <- de$rank_metric
names(stats) <- de$gene
hits <- names(stats) %in% net_genes
N <- length(stats)
Nh <- sum(hits)
stopifnot(Nh >= 10L, Nh < N)

running_es <- function(stats, hits, weight = 1) {
  hit_weights <- ifelse(hits, abs(stats) ^ weight, 0)
  hit_weights <- hit_weights / sum(hit_weights)
  miss_weights <- ifelse(hits, 0, 1 / sum(!hits))
  cumsum(hit_weights - miss_weights)
}

running <- running_es(stats, hits, weight = 1)
max_i <- which.max(running)
min_i <- which.min(running)
if (abs(running[max_i]) >= abs(running[min_i])) {
  ES <- running[max_i]
  peak_i <- max_i
  leading_idx <- which(hits & seq_along(hits) <= peak_i)
  direction <- "AM_enriched"
} else {
  ES <- running[min_i]
  peak_i <- min_i
  leading_idx <- which(hits & seq_along(hits) >= peak_i)
  direction <- "M_enriched"
}

es_from_positions <- function(pos, abs_stats, N, Nh) {
  pos <- sort(pos)
  w <- abs_stats[pos]
  if (sum(w) == 0) w[] <- 1
  cw <- cumsum(w / sum(w))
  k <- seq_len(Nh)
  after_hit <- cw - (pos - k) / (N - Nh)
  before_hit <- c(0, head(cw, -1)) - ((pos - 1) - (k - 1)) / (N - Nh)
  mx <- max(after_hit)
  mn <- min(before_hit)
  if (abs(mx) >= abs(mn)) mx else mn
}

nperm <- 50000L
abs_stats <- abs(stats)
null_es <- numeric(nperm)
for (i in seq_len(nperm)) {
  null_es[i] <- es_from_positions(sample.int(N, Nh, replace = FALSE), abs_stats, N, Nh)
}

if (ES >= 0) {
  same_sign_null <- null_es[null_es >= 0]
  NES <- ES / mean(same_sign_null)
  pval <- (1 + sum(same_sign_null >= ES)) / (1 + length(same_sign_null))
} else {
  same_sign_null <- null_es[null_es < 0]
  NES <- ES / mean(abs(same_sign_null))
  pval <- (1 + sum(same_sign_null <= ES)) / (1 + length(same_sign_null))
}

leading <- de[leading_idx, .(gene, rank, rank_metric, logFC, F, PValue, FDR)]
fwrite(leading, file.path(neut_tab, "net_gsea_leading_edge_genes_AM_vs_M.tsv"), sep = "\t")

gsea_result <- data.table(
  pathway = "KEGG_mmu04613_NET_formation",
  contrast = "AM_minus_M",
  rank_metric = "sign(logFC)*sqrt(edgeR_QLF_F)",
  total_ranked_genes = N,
  set_size = Nh,
  ES = ES,
  NES = NES,
  nominal_p = pval,
  FDR = pval,
  permutations = nperm,
  direction = direction,
  leading_edge_n = nrow(leading),
  leading_edge_genes = paste(leading$gene, collapse = ";")
)
fwrite(gsea_result, file.path(neut_tab, "net_gsea_mmu04613_AM_vs_M.tsv"), sep = "\t")

curve <- data.table(
  rank = seq_len(N),
  gene = names(stats),
  rank_metric = stats,
  is_net_gene = hits,
  running_ES = running
)
fwrite_gzip(curve, file.path(neut_tab, "net_gsea_running_enrichment_score.tsv.gz"))

yr <- range(running)
rug_y0 <- yr[1] - 0.08 * diff(yr)
rug_y1 <- yr[1] - 0.02 * diff(yr)
p_gsea <- ggplot(curve, aes(rank, running_ES)) +
  geom_hline(yintercept = 0, colour = "grey55", linewidth = 0.4) +
  geom_line(colour = "#2878B5", linewidth = 0.8) +
  geom_vline(xintercept = peak_i, linetype = 2, colour = "#C44E52") +
  geom_segment(
    data = curve[is_net_gene == TRUE],
    aes(x = rank, xend = rank, y = rug_y0, yend = rug_y1),
    inherit.aes = FALSE, colour = "#3C5488", alpha = 0.65, linewidth = 0.25
  ) +
  annotate(
    "label", x = 0.72 * N, y = yr[2], hjust = 0.5, vjust = 1,
    label = sprintf("ES = %.3f\nNES = %.3f\nP = %.4g\nFDR = %.4g\nset size = %d", ES, NES, pval, pval, Nh),
    size = 3.4
  ) +
  coord_cartesian(ylim = c(rug_y0, yr[2])) +
  labs(
    x = "Genes ranked from AM-high to M-high",
    y = "Running enrichment score",
    title = "Preranked GSEA: KEGG mmu04613 NET formation",
    subtitle = "Rank metric = sign(logFC) × sqrt(edgeR quasi-likelihood F); 50,000 gene-set permutations"
  ) +
  theme_bw(base_size = 11)
ggsave(file.path(neut_fig, "net_GSEA_mmu04613_AM_vs_M.png"), p_gsea, width = 10, height = 6.2, dpi = 240)

status <- list(
  timestamp = format(Sys.time(), tz = "Asia/Shanghai", usetz = TRUE),
  cell_dialogues = list(
    reference_pairs = nrow(pair_key),
    sample_level_rows = nrow(dialogues),
    group_level_rows = nrow(group_dialogues),
    cell_pair_group_rows = nrow(cell_pair_summary),
    top10_rows = nrow(top_by_pair),
    AM_vs_M_tested_dialogues = nrow(all_pair_tests),
    AM_vs_M_significant_dialogues_fdr_0_05 = sum(all_pair_tests$fdr < 0.05, na.rm = TRUE),
    inference_unit = "biological_sample",
    healthy_use = "exploratory_only_external_study_confounded"
  ),
  NET_GSEA = list(
    pathway = "KEGG_mmu04613",
    contrast = "AM_minus_M",
    rank_metric = "sign(logFC)*sqrt(edgeR_QLF_F)",
    ranked_genes = N,
    set_size = Nh,
    ES = unname(ES),
    NES = unname(NES),
    nominal_p = unname(pval),
    FDR = unname(pval),
    permutations = nperm,
    direction = direction,
    leading_edge_n = nrow(leading)
  )
)
write_json(status, file.path(prov_dir, "08_cell_dialogues_net_gsea_status.json"), pretty = TRUE, auto_unbox = TRUE)
message("All cell dialogues and NET GSEA complete")

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(data.table)
  library(ggplot2)
  library(jsonlite)
})

set.seed(20260819)
root <- normalizePath(".", winslash = "/", mustWork = TRUE)
res_dir <- file.path(root, "analysis", "results")
tab_dir <- file.path(res_dir, "tables", "cell_communication")
fig_dir <- file.path(res_dir, "figures", "cell_communication")
prov_dir <- file.path(res_dir, "provenance")
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

obj <- readRDS(file.path(res_dir, "checkpoints", "04_annotated.rds"))
obj <- subset(obj, cells = colnames(obj)[obj$annotation_use])
obj$celltype_coarse <- droplevels(obj$celltype_coarse)
meta <- as.data.table(obj@meta.data, keep.rownames = "cell")
meta[, celltype := as.character(celltype_coarse)]
sample_groups <- unique(meta[, .(sample_id, group)])

lr <- fread(file.path("~/test08/ne/cellphonedb_simple_lr_reference.tsv"))
all_genes <- rownames(obj)
gene_lookup <- data.table(gene = all_genes, upper = toupper(all_genes))
gene_lookup <- gene_lookup[!duplicated(upper)]
lr[, ligand_upper := toupper(ligand_human)]
lr[, receptor_upper := toupper(receptor_human)]
lr <- merge(lr, gene_lookup, by.x = "ligand_upper", by.y = "upper")
setnames(lr, "gene", "ligand")
lr <- merge(lr, gene_lookup, by.x = "receptor_upper", by.y = "upper")
setnames(lr, "gene", "receptor")
lr <- unique(lr[ligand != receptor])
fwrite(lr, file.path(tab_dir, "cellphonedb_simple_lr_pairs_mapped_to_mouse.tsv"), sep = "\t")

lr_genes <- intersect(unique(c(lr$ligand, lr$receptor)), rownames(obj))
logdata <- LayerData(obj, assay = "RNA", layer = "data")[lr_genes, , drop = FALSE]
counts <- LayerData(obj, assay = "RNA", layer = "counts")[lr_genes, , drop = FALSE]
strata <- unique(meta[, .(sample_id, group, celltype)])

expr_list <- vector("list", nrow(strata))
for (i in seq_len(nrow(strata))) {
  s <- strata[i]
  cells <- meta[sample_id == s$sample_id & celltype == s$celltype, cell]
  if (length(cells) < 20L) next
  idx <- match(cells, colnames(obj))
  expr_list[[i]] <- data.table(
    sample_id = s$sample_id,
    group = s$group,
    celltype = s$celltype,
    n_cells = length(cells),
    gene = lr_genes,
    mean_log_normalized = Matrix::rowMeans(logdata[, idx, drop = FALSE]),
    detection_fraction = Matrix::rowMeans(counts[, idx, drop = FALSE] > 0)
  )
}
expr <- rbindlist(expr_list, fill = TRUE)
fwrite(expr, file.path(tab_dir, "sample_celltype_lr_gene_expression.tsv"), sep = "\t")

pair_key <- lr[, .(
  interaction_id = id_cp_interaction,
  interacting_pair,
  ligand,
  receptor,
  classification,
  directionality,
  secreted
)]

edge_list <- list()
neut_pair_list <- list()
counter <- 0L
pair_counter <- 0L
for (sid in sample_groups$sample_id) {
  e <- expr[sample_id == sid]
  types <- unique(e$celltype)
  grp <- sample_groups[sample_id == sid, group][1]
  for (src in types) {
    es <- e[celltype == src]
    lig_mean <- es$mean_log_normalized[match(pair_key$ligand, es$gene)]
    lig_det <- es$detection_fraction[match(pair_key$ligand, es$gene)]
    for (tgt in types) {
      et <- e[celltype == tgt]
      rec_mean <- et$mean_log_normalized[match(pair_key$receptor, et$gene)]
      rec_det <- et$detection_fraction[match(pair_key$receptor, et$gene)]
      score <- sqrt(pmax(lig_mean, 0) * pmax(rec_mean, 0)) * sqrt(pmax(lig_det, 0) * pmax(rec_det, 0))
      score[!is.finite(score) | lig_det < 0.05 | rec_det < 0.05] <- 0
      counter <- counter + 1L
      edge_list[[counter]] <- data.table(
        sample_id = sid, group = grp, source = src, target = tgt,
        communication_score = sum(score), active_lr_pairs = sum(score > 0),
        source_cells = unique(es$n_cells), target_cells = unique(et$n_cells)
      )
      if (src == "Neutrophil" || tgt == "Neutrophil") {
        pair_counter <- pair_counter + 1L
        neut_pair_list[[pair_counter]] <- cbind(
          data.table(sample_id = sid, group = grp, source = src, target = tgt),
          pair_key,
          data.table(lr_score = score)
        )
      }
    }
  }
}
edges <- rbindlist(edge_list)
neut_pairs <- rbindlist(neut_pair_list)
fwrite(edges, file.path(tab_dir, "sample_level_cell_communication_edges.tsv"), sep = "\t")
fwrite(neut_pairs[lr_score > 0], file.path(tab_dir, "sample_level_neutrophil_centered_active_lr_pairs.tsv"), sep = "\t")

group_edges <- edges[, .(
  n_samples = uniqueN(sample_id),
  median_score = median(communication_score),
  mean_score = mean(communication_score),
  median_active_pairs = median(as.numeric(active_lr_pairs))
), by = .(group, source, target)]
fwrite(group_edges, file.path(tab_dir, "group_summary_cell_communication_edges.tsv"), sep = "\t")

compare_two_groups <- function(dt, value_col, key_cols) {
  work <- dt[group %in% c("M", "AM")]
  out <- work[, {
    m <- get(value_col)[group == "M"]
    am <- get(value_col)[group == "AM"]
    if (length(m) != 3L || length(am) != 3L || any(!is.finite(c(m, am)))) {
      list(n_M = length(m), n_AM = length(am), median_M = NA_real_, median_AM = NA_real_,
           median_difference_AM_minus_M = NA_real_, log2_ratio_AM_vs_M = NA_real_, p_value = NA_real_)
    } else {
      wt <- suppressWarnings(wilcox.test(am, m, alternative = "two.sided", exact = FALSE))
      list(
        n_M = length(m), n_AM = length(am),
        median_M = median(m), median_AM = median(am),
        median_difference_AM_minus_M = median(am) - median(m),
        log2_ratio_AM_vs_M = log2((median(am) + 1e-6) / (median(m) + 1e-6)),
        p_value = wt$p.value
      )
    }
  }, by = key_cols]
  out <- out[n_M == 3L & n_AM == 3L & is.finite(p_value)]
  out[, fdr := p.adjust(p_value, method = "BH")]
  setorder(out, p_value)
  out
}

edge_diff <- compare_two_groups(edges, "communication_score", c("source", "target"))
fwrite(edge_diff, file.path(tab_dir, "AM_vs_M_cell_communication_edge_tests.tsv"), sep = "\t")

# Every retained pair gets an explicit zero when source/target types are present,
# so sample-level effects are not selected only from positive observations.
neut_key <- c("source", "target", "interaction_id", "interacting_pair", "ligand", "receptor", "classification")
neut_test_input <- neut_pairs[, if (sum(lr_score > 0) >= 2L) .SD, by = neut_key]
neut_pair_diff <- compare_two_groups(
  neut_test_input,
  "lr_score",
  neut_key
)
fwrite(neut_pair_diff, file.path(tab_dir, "AM_vs_M_neutrophil_centered_lr_pair_tests.tsv"), sep = "\t")

celltype_levels <- sort(unique(expr$celltype))
group_edges[, source := factor(source, levels = rev(celltype_levels))]
group_edges[, target := factor(target, levels = celltype_levels)]
p_heat <- ggplot(group_edges, aes(target, source, fill = log1p(median_score))) +
  geom_tile() + facet_wrap(~group, nrow = 1) +
  scale_fill_viridis_c(option = "C") +
  labs(x = "Receiver", y = "Sender", fill = "log(1 + median score)",
       title = "Sample-level ligand-receptor communication potential") +
  theme_bw(base_size = 9) +
  theme(axis.text.x = element_text(angle = 60, hjust = 1))

p_heat 
ggsave(file.path(fig_dir, "cell_communication_group_heatmaps.png"), p_heat, width = 18, height = 7.5, dpi = 220)

edge_diff[, source := factor(source, levels = rev(celltype_levels))]
edge_diff[, target := factor(target, levels = celltype_levels)]
p_diff <- ggplot(edge_diff, aes(target, source, fill = pmax(-4, pmin(4, log2_ratio_AM_vs_M)))) +
  geom_tile() +
  scale_fill_gradient2(low = "#C44E52", mid = "white", high = "#4C72B0", midpoint = 0) +
  labs(x = "Receiver", y = "Sender", fill = "log2 AM/M\n(clipped ±4)",
       title = "AM versus M communication-potential effect sizes",
       subtitle = "Sample is the replicate; n=3 per group") +
  theme_bw(base_size = 9) +
  theme(axis.text.x = element_text(angle = 60, hjust = 1))

p_diff

ggsave(file.path(fig_dir, "AM_vs_M_cell_communication_effect_heatmap.png"), p_diff, width = 11, height = 9, dpi = 220)

top_neut <- neut_pair_diff[is.finite(log2_ratio_AM_vs_M) & (median_M > 0 | median_AM > 0)]
top_neut[, abs_effect := abs(median_difference_AM_minus_M)]
top_neut <- top_neut[order(-abs_effect)][seq_len(min(40L, .N))]
if (nrow(top_neut)) {
  top_neut[, label := paste0(source, " → ", target, ": ", ligand, "–", receptor)]
  p_neut <- ggplot(top_neut, aes(median_difference_AM_minus_M,
                                reorder(label, median_difference_AM_minus_M), colour = p_value)) +
    geom_point(size = 3) + geom_vline(xintercept = 0, linetype = 2, colour = "grey50") +
    scale_colour_viridis_c(option = "C", direction = -1) +
    labs(x = "Median score difference (AM − M)", y = NULL, colour = "Wilcoxon P",
         title = "Largest neutrophil-centred ligand-receptor effect sizes",
         subtitle = "Descriptive ranking; sample-level n=3 per group") +
    theme_bw(base_size = 9)
  ggsave(file.path(fig_dir, "AM_vs_M_neutrophil_centered_lr_effects2.png"), p_neut, width = 12, height = 9, dpi = 220)
}

status <- list(
  timestamp = format(Sys.time(), tz = "Asia/Shanghai", usetz = TRUE),
  method = "sample_level_simple_ligand_receptor_expression_potential",
  reference = "CellPhoneDB interaction identities embedded in vendor means.xlsx",
  vendor_scores_reused = FALSE,
  complex_interactions_included = FALSE,
  mapped_simple_lr_pairs = nrow(pair_key),
  lr_genes_in_matrix = length(lr_genes),
  minimum_cells_per_sample_celltype = 20,
  minimum_detection_fraction = 0.05,
  sample_is_statistical_replicate = TRUE,
  primary_contrast = "AM_vs_M",
  primary_samples_per_group = 3,
  healthy_use = "exploratory_only_external_study_confounded",
  tested_edges = nrow(edge_diff),
  significant_edges_fdr_0_05 = sum(edge_diff$fdr < 0.05, na.rm = TRUE),
  tested_neutrophil_centered_pairs = nrow(neut_pair_diff),
  significant_neutrophil_pairs_fdr_0_05 = sum(neut_pair_diff$fdr < 0.05, na.rm = TRUE)
)
write_json(status, file.path(prov_dir, "06_cell_communication_status.json"), pretty = TRUE, auto_unbox = TRUE)
message("Cell communication analysis complete")

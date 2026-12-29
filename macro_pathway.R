library(Seurat)
library(data.table)
library(dplyr)
library(tidyverse)
library(stringr)
library(Seurat)
library(ggplot2)
library(clustree)
library(cowplot)
library(data.table)
library(dplyr)
library(harmony)
library(patchwork)

target_celltypes <- c("Macrophage")


#> annotated@meta.data[["celltype_coarse"]]

scRNA_subset <- subset(annotated, subset = celltype_coarse %in% target_celltypes)

table(scRNA_subset@meta.data$group)  # 确认分组是否正确

Idents(scRNA_subset) <- "group"  # 设置分组为 active.ident


markers <- FindMarkers(
  scRNA_subset,
  ident.1 = "M",  # 比较组
  ident.2 = "Healthy", # 对比组
  test.use = "wilcox",  # 使用 Wilcoxon 秩和检验
  min.pct = 0.25,      # 基因在至少25%的细胞中表达0.25
  logfc.threshold = 1   # 差异倍数阈值
)
head(markers)
#write.csv(markers, "macro_diff_genes_M_vs_AM.csv")


gene_df <- markers

###GO,KEGG
library(org.Mm.eg.db)
library(clusterProfiler)
library(org.Mm.eg.db)
library(DOSE)
# 提取符合差异表达条件的基因
DEG_significant <- gene_df[gene_df$p_val_adj < 0.05 & abs(gene_df$avg_log2FC) >= 1, ]

DEG_significant$symbol <- row.names(DEG_significant)

# 转换为 ENTREZID（如果你的基因是 SYMBOL）
deg_entrez <- bitr(DEG_significant$symbol, fromType = "SYMBOL", 
                   toType = "ENTREZID", OrgDb = org.Mm.eg.db)#org.Mm.eg.db

# 检查转换结果
head(deg_entrez)






remotes::install_github("YuLab-SMU/createKEGGdb")
library("createKEGGdb")

# 下载小鼠(mmu)的KEGG数据并打包（会生成一个KEGG.db_1.0.tar.gz文件）
create_kegg_db("mmu") 

# 安装生成的本地包（请根据您的实际工作目录调整路径）
install.packages("KEGG.db_1.0.tar.gz", repos = NULL, type = "source")



library(KEGG.db)
library(clusterProfiler)

# 使用本地数据库进行富集分析
kegg_enrich <- enrichKEGG(gene = deg_entrez$ENTREZID,
                          organism = "mmu",
                          pvalueCutoff = 1,
                          qvalueCutoff = 1,
                          minGSSize = 1,
                          use_internal_data = TRUE) # 关键参数：调用本地数据

# 查看结果
summary(kegg_enrich)

kegg_enrich_results <- kegg_enrich@result

# 使用正则表达式匹配并删除 " - Mus musculus (house mouse)" 及其可能的变体
kegg_enrich_results$Description <- gsub(" - Mus musculus \\(house mouse\\)", "", kegg_enrich_results$Description)

#write.table(kegg_enrich_results, file = "kegg/KEGG_genes_M_vs_AM.csv", quote = FALSE, sep = ",", row.names = FALSE)



# 你已得到 kegg_enrich_results
#kegg_enrich_results <- read_csv("~/test08/ne/KEGG_genes_M_vs_AM.csv")

# 定义想展示的通路名称（注意 KEGG Description 的精确写法）
target_pathways <- c(
  "Efferocytosis",
  "Cytokine-cytokine receptor interaction",
  "MAPK signaling pathway",
  "PI3K-Akt signaling pathway",
  "NF-kappa B signaling pathway",
  "TNF signaling pathway",
  "Oxidative phosphorylation",
  "Glycolysis / Gluconeogenesis"
)



# 过滤出目标通路
kegg_plot_df <- kegg_enrich_results[
  kegg_enrich_results$Description %in% target_pathways,
]

# 若上一步筛不到，可能是名称细节差异，用模糊匹配代替：
# kegg_plot_df <- kegg_enrich_results[
#   grepl("Efferocytosis|Cytokine-cytokine receptor|MAPK signaling|PI3K-Akt",
#         kegg_enrich_results$Description, ignore.case = TRUE),
# ]

# 计算 GeneRatio 的数值形式（enrichKEGG 的 GeneRatio 是 "12/300" 这种字符串）
kegg_plot_df$GeneRatioNum <- sapply(strsplit(kegg_plot_df$GeneRatio, "/"),
                                    function(x) as.numeric(x[1]) / as.numeric(x[2]))

kegg_plot_df$pvalue<- as.numeric(kegg_plot_df$pvalue)
kegg_plot_df$Count<- as.numeric(kegg_plot_df$Count)

kegg_plot_df$logP <- -log10(kegg_plot_df$pvalue)

# 按 GeneRatio 排序，保证气泡图纵轴顺序美观
kegg_plot_df <- kegg_plot_df[order(kegg_plot_df$GeneRatioNum), ]
kegg_plot_df$Description <- factor(kegg_plot_df$Description,
                                   levels = kegg_plot_df$Description)

library(ggplot2)
p <- ggplot(kegg_plot_df, aes(x = GeneRatioNum, y = Description)) +
  geom_point(aes(size = Count, color = logP)) +
  scale_color_gradient(low = "#2B2D54", high = "#ED4F50", name = "-log10(pvalue)") +
  scale_size_continuous(name = "Count") +
  labs(x = "GeneRatio", y = NULL,
       title = "M vs Healthy KEGG result") +
  theme_bw() +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.text.y = element_text(size = 10)
  )

print(p)



# 可选：保存
ggsave("KEGG_selected_pathways_AM_vs_M.pdf",
        p, width = 8, height = 4)

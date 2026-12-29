# ==========================================
# 单细胞多组学 Marker 基因定制化绘图模板 (免疫细胞限定版)
# 目标基因: Mpo, Elane, Il33
# ==========================================

library(Seurat)
library(ggplot2)
library(dplyr)
library(patchwork)
library(RColorBrewer)

# 1. 准备数据与基因列表
genes_of_interest <- c("Mpo", "Elane", "Il33","Padi4")
available_genes <- intersect(genes_of_interest, rownames(annotated))

# ==========================================
# 2. 提取免疫细胞子集 (核心修改部分)
# ==========================================

# 【策略A】：如果你明确知道要展示哪些免疫细胞（推荐，最精准）
# 请根据你实际的 celltype_coarse 标签替换以下名称
immune_cells <- c("Neutrophil", "Macrophage", "T_cell", "B_cell", "Plasma_cell",
                  "Dendritic_cell", "Monocyte", "Cycling_immune B_cell", "Mast_cell")

# 使用 subset 函数提取免疫细胞子集
annotated_immue <- subset(annotated, subset = celltype_coarse %in% immune_cells)

# 【策略B】：如果你的细胞类型命名包含统一的规律（例如都带有 "T cell", "Macrophage" 等字样）
# 可以使用正则表达式进行模糊匹配提取
# annotated_immue <- subset(annotated, grepl("T cell|Macrophage|Neutrophil|B cell|NK", celltype_coarse))

# ==========================================
# 3. 定制化 UMAP 空间表达图 (FeaturePlot)
# ==========================================

p_umap <- FeaturePlot(annotated_immue, 
                      features = available_genes, 
                      cols = c("lightgrey", "red"), 
                      pt.size = 0.5,                 
                      order = TRUE,
                      split.by = "group",    # 【核心修改】：指定用于分组的 metadata 列名
                      keep.scale = "feature") + # 【建议添加】：确保同一基因在不同组间颜色标尺一致               
  theme_minimal() +
  theme(
    plot.title = element_text(face = "bold", size = 14, hjust = 0.5),
    axis.title = element_blank(),
    axis.text = element_blank(),
    axis.ticks = element_blank()
  )

p_umap

# ==========================================
# 4. 定制化小提琴图 (VlnPlot) - 动态配色
# ==========================================

# 动态获取提取后免疫细胞的实际数量
n_clusters <- length(unique(annotated_immue$celltype_coarse))

# 动态选择调色板
my_colors <- ifelse(n_clusters <= 8, 
                    brewer.pal(n_clusters, "Set2"), 
                    brewer.pal(n_clusters, "Paired"))

# 绘制小提琴图
p_vln <- VlnPlot(annotated_immue, 
                 features = available_genes, 
                 group.by = "celltype_coarse",
                 pt.size = 0,          
                 fill.by = "ident"#,    
                 #cols = my_colors
                 ) + 
  theme_classic() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
    legend.position = "none"
  )

p_vln 



library(patchwork) # 确保加载了 patchwork 包

p_vln <- VlnPlot(annotated_immue, 
                 features = available_genes, 
                 group.by = "celltype_coarse",
                 pt.size = 0,          
                 fill.by = "ident",
                 log = TRUE) + 
  theme_classic() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
    legend.position = "none"
  )

# 使用 & 将标题样式应用到所有基因的子图
p_vln <- p_vln & theme(
  plot.title = element_text(face = "bold", hjust = 0.5, size = 14)
)

print(p_vln)




library(patchwork)

# 1. 设置 combine = FALSE 获取独立的图形列表
p_vln_list <- VlnPlot(annotated_immue, 
                      features = available_genes, 
                      group.by = "celltype_coarse",
                      pt.size = 0,          
                      fill.by = "ident",
                      log = TRUE,
                      combine = FALSE) # 关键：不自动组合，返回一个列表

# 2. 循环统一美化每个子图
for (i in 1:length(p_vln_list)) {
  p_vln_list[[i]] <- p_vln_list[[i]] + 
    theme_classic() +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
      legend.position = "none",
      plot.title = element_text(face = "bold", hjust = 0.5, size = 14) # 标题加粗居中
    )
}

# 3. 使用 wrap_plots 进行 2 列布局拼接
p_vln_final <- wrap_plots(p_vln_list, ncol = 2)

print(p_vln_final)










library(dplyr)

# 1. 提取表达矩阵并转换为数据框
expr_data <- as.data.frame(t(as.matrix(GetAssayData(annotated_immue, layer = "data")[available_genes, ])))

# 2. 合并细胞类型信息
expr_data$celltype <- annotated_immue$celltype_coarse

# 3. 按细胞类型分组计算统计量
summary_table <- expr_data %>%
  group_by(celltype) %>%
  summarise(
    # 计算每个基因的平均值
    across(all_of(available_genes), list(Mean = ~mean(.x, na.rm = TRUE), Median = ~median(.x, na.rm = TRUE)), .names = "{col}_{fn}"),
    # 计算每个基因的阳性细胞比例 (表达量 > 0)
    across(all_of(available_genes), list(Pct = ~mean(.x > 0, na.rm = TRUE) * 100), .names = "{col}_PctPositive"),
    .groups = 'drop'
  ) %>%
  # 将比例保留两位小数
  mutate(across(ends_with("Pct"), round, 2))

# 4. 打印并导出
print(summary_table)
write.csv(summary_table, file = "Immune_Marker_Genes_Statistics.csv", row.names = FALSE)










p_vln <- VlnPlot(annotated_immue, 
                 features = available_genes, 
                 group.by = "celltype_coarse",
                 pt.size = 0,          
                 fill.by = "ident",
                 log = TRUE) + 
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
        legend.position = "none")

# 修正点：使用 & 连接，并使用 after_stat(y) 获取中位数
p_vln <- p_vln & stat_summary(
  fun = median, 
  geom = "text", 
  aes(label = round(after_stat(y), 2)), # 正确获取统计值
  vjust = -0.5, 
  size = 3, 
  fontface = "bold"
)

print(p_vln)

# ==========================================
# 5. 组合与出图
# ==========================================
final_plot <- (p_umap / p_vln) + 
  plot_annotation(tag_levels = 'A', title = "Immune Cell-specific Expression of NETs-related Genes")

print(final_plot)
# ggsave("Immune_NETs_genes.pdf", final_plot, width = 10, height = 12, dpi = 300)













library(Seurat)
library(ggplot2)
library(patchwork)

# 获取所有组别
groups <- unique(annotated_immue$group)

# 保存每组图片
p_list <- list()

for (g in groups) {
  
  # 提取当前组
  obj_sub <- subset(
    annotated_immue,
    subset = group == g
  )
  
  # 绘制当前组 UMAP
  p <- FeaturePlot(
    obj_sub,
    features = available_genes,
    reduction = "umap",       # 明确指定使用 UMAP
    cols = c("lightgrey", "red"),
    pt.size = 0.5,
    order = TRUE,
    keep.scale = "feature"
  ) +
    plot_annotation(
      title = paste("Group:", g)
    ) &
    theme_classic() &
    theme(
      plot.title = element_text(
        face = "bold",
        size = 14,
        hjust = 0.5
      ),
      axis.title = element_text(
        size = 12,
        face = "bold"
      ),
      axis.text = element_text(
        size = 10,
        color = "black"
      ),
      axis.ticks = element_line(
        color = "black"
      ),
      axis.line = element_line(
        color = "black"
      )
    )
  
  # 保存到列表
  p_list[[g]] <- p
  
  # 打印当前组图片
  #print(p)
  
  # 保存 PDF
  ggsave(
    filename = paste0("FeaturePlot_", g, ".pdf"),
    plot = p,
    width = 3.5 * length(available_genes),
    height = 3 * length(available_genes)#,
    #height = 5
  )
}














library(Seurat)
library(ggplot2)
library(patchwork)

# 1. 获取组别
groups <- unique(annotated_immue$group)

# 2. 保存每组图片
p_vln_group_list <- list()

for (g in groups) {
  
  # 提取当前组
  obj_sub <- subset(
    annotated_immue,
    subset = group == g
  )
  
  # 3. 获取每个基因的独立小提琴图
  p_vln_list <- VlnPlot(
    obj_sub,
    features = available_genes,
    group.by = "celltype_coarse",
    pt.size = 0,
    fill.by = "ident",
    log = TRUE,
    combine = FALSE
  )
  
  # 4. 统一美化
  for (i in seq_along(p_vln_list)) {
    
    p_vln_list[[i]] <- p_vln_list[[i]] +
      theme_classic() +
      theme(
        axis.title.x = element_blank(),
        axis.title.y = element_text(size = 12),
        axis.text.x = element_text(
          angle = 45,
          hjust = 1,
          size = 10,
          color = "black"
        ),
        axis.text.y = element_text(
          size = 10,
          color = "black"
        ),
        axis.line = element_line(color = "black"),
        axis.ticks = element_line(color = "black"),
        legend.position = "none",
        plot.title = element_text(
          face = "bold",
          hjust = 0.5,
          size = 14
        )
      )
  }
  
  # 5. 拼接当前组所有基因的小提琴图
  p_vln_final <- wrap_plots(
    p_vln_list,
    ncol = 2
  ) +
    plot_annotation(
      title = paste("Group:", g),
      theme = theme(
        plot.title = element_text(
          face = "bold",
          size = 16,
          hjust = 0.5
        )
      )
    )
  
  # 6. 保存图片
  p_vln_group_list[[g]] <- p_vln_final
  
  # 7. 打印当前组图片
  print(p_vln_final)
  
  # 8. 保存 PDF
  ggsave(
    filename = paste0("VlnPlot_", g, ".pdf"),
    plot = p_vln_final,
    width = 12,
    #height = ceiling(length(available_genes) / 2) * 4
    height = 12
  )
}







p_umap <- FeaturePlot(annotated_immue, 
                      features = available_genes, 
                      cols = c("lightgrey", "red"), 
                      pt.size = 0.5,                 
                      order = TRUE,
                      reduction = "umap", 
                      split.by = "group",    
                      keep.scale = "feature") & # 使用 & 统一应用到所有分面
  theme_minimal() +
  theme(
    plot.title = element_text(face = "bold", size = 14, hjust = 0.5),
    
    # 【修改1】：保留坐标轴标题、文本和刻度线（将原来的 element_blank 改为 element_text/element_line）
    axis.title = element_text(size = 10, color = "black"), # 保留坐标轴标题（如 UMAP_1, UMAP_2）
    axis.text = element_text(size = 8, color = "black"),   # 保留坐标轴刻度数字
    axis.line = element_line(
      color = "black"
    ),            # 保留坐标轴刻度线
    
    # 【修改2】：彻底去除背景网格线
    panel.grid = element_blank() 
  )


p_umap







library(patchwork)

# 1. 设置 combine = FALSE 获取独立的图形列表，并加入 split.by 按组分开
p_vln_list <- VlnPlot(annotated_immue, 
                      features = available_genes, 
                      group.by = "celltype_coarse",
                      split.by = "group",    # 【核心修改】：指定按组别拆分
                      pt.size = 0,          
                      fill.by = "ident",
                      log = TRUE,
                      combine = FALSE)       # 关键：不自动组合，返回一个列表

# 2. 循环统一美化每个子图
for (i in 1:length(p_vln_list)) {
  p_vln_list[[i]] <- p_vln_list[[i]] + 
    theme_classic() +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
      # 【建议】：如果 split.by 后图例重复，可以隐藏图例；如果需要区分组别颜色，可保留
      legend.position = "bottom", 
      plot.title = element_text(face = "bold", hjust = 0.5, size = 14) # 标题加粗居中
    )
}

# 3. 使用 wrap_plots 进行 2 列布局拼接
p_vln_final <- wrap_plots(p_vln_list, ncol = 2)

print(p_vln_final)
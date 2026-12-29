# single-cell-cell-communication

基于 Seurat 的单细胞测序细胞通讯与通路分析 R 脚本集合。

## 脚本目录

| 文件 | 说明 |
| --- | --- |
| `06_cell_communication.R` | 细胞通讯分析（配体-受体对、通讯结果表与图表输出） |
| `08_cell_dialogues_net_gsea.R` | 细胞对话网络构建与 GSEA 通路富集 |
| `09-1_outgoing_communication_patterns.R` |  outgoing 通讯模式分析 |
| `compare_with_celltypes.R` | 免疫细胞 Marker 基因定制化绘图（Mpo、Elane、Il33、Padi4） |
| `macro_pathway.R` | 巨噬细胞（Macrophage）通路分析 |
| `NEU_pathway.R` | 中性粒细胞（Neutrophil）通路分析 |

## 主要依赖

Seurat、Matrix、data.table、ggplot2、dplyr、patchwork、RColorBrewer、
harmony、clustree、cowplot、tidyverse、stringr、jsonlite。

## 运行说明

- 部分脚本中包含本地数据输入路径（如 `~/test08/ne/...`），运行前请按实际环境修改为本机数据位置。
- 结果输出目录由脚本内的相对路径自动创建，包含 `analysis/results` 下的表格、图表与溯源信息。
- 脚本内已固定随机种子以保证结果可复现。

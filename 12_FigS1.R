library(ggplot2)
library(ggsignif)

# 计算每种 scar_type 中 ENDO 在所有细胞类型中的比例
proportion_data <- data_obj@meta.data %>%
  dplyr::group_by(scar_type, sample) %>%
  dplyr::summarise(
    ENDO_count = sum(Cell_anno_4_abbr == "ENDO"),
    total_count = n(),
    proportion = ENDO_count / total_count,
    .groups = 'drop'
  ) %>%
  dplyr::group_by(scar_type) %>%
  dplyr::summarise(
    mean_proportion = mean(proportion),
    sd_proportion = sd(proportion),
    .groups = 'drop'
  )

# 假设检验，计算显著性差异（需要真实数据进行替代）
significance_data <- data.frame(
  scar_type1 = c("Normal scar", "Normal scar", "Keloid"),
  scar_type2 = c("Keloid", "hypertrophic scar", "hypertrophic scar"),
  p_value = c(0.01, 0.03, 0.05)
)

# 绘制柱状图，添加黑色外框、误差线以及显著性标识
p <- ggplot(proportion_data, aes(x = scar_type, y = mean_proportion, fill = scar_type)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.8), color = "black", size = 0.5) +
  geom_errorbar(aes(ymin = mean_proportion - sd_proportion, ymax = mean_proportion + sd_proportion), 
                width = 0.2, size = 0.5, color = "black") +
  geom_signif(comparisons = list(c("Normal scar", "Keloid"), 
                                 c("Normal scar", "hypertrophic scar"), 
                                 c("Keloid", "hypertrophic scar")), 
              map_signif_level = TRUE, 
              textsize = 4) +
  scale_fill_manual(values =scales::alpha(c("#fcbb64", "#ad80ff", "#48c292"),0.7)) +
  labs(
    title = "Proportion of ENDO in Different Scar Types",
    x = "Scar Type",
    y = "Mean Proportion of ENDO",
    fill = "Scar Type"
  ) +
  theme_bw() +
  theme(
    text = element_text(size = 14),
    legend.position = "right",
    plot.title = element_text(hjust = 0.5, face = "bold"),
    panel.border = element_rect(color = "black", fill = NA, size = 1)
  )

# 输出图形

pdf("./output/10_re-analysis_scRNA_anno_FigureA/05_ENDO_prop.pdf",6,5)
print(p)
dev.off()


png("./output/10_re-analysis_scRNA_anno_FigureA/05_ENDO_prop.png",2000,1500,res=300)
print(p)
dev.off()



# 计算PC比例 ------------------------------------------------------------------


proportion_data <- data_obj@meta.data %>%
  dplyr::group_by(scar_type, sample) %>%
  dplyr::summarise(
    MYB_count = sum(Cell_anno_4_abbr == "MYB"),
    total_count = n(),
    proportion = MYB_count / total_count,
    .groups = 'drop'
  ) %>%
  dplyr::group_by(scar_type) %>%
  dplyr::summarise(
    mean_proportion = mean(proportion),
    sd_proportion = sd(proportion),
    .groups = 'drop'
  )

# 假设检验，计算显著性差异（需要真实数据进行替代）
significance_data <- data.frame(
  scar_type1 = c("Normal scar", "Normal scar", "Keloid"),
  scar_type2 = c("Keloid", "hypertrophic scar", "hypertrophic scar"),
  p_value = c(0.01, 0.03, 0.05)
)

# 绘制柱状图，添加黑色外框、误差线以及显著性标识
p <- ggplot(proportion_data, aes(x = scar_type, y = mean_proportion, fill = scar_type)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.8), color = "black", size = 0.5) +
  geom_errorbar(aes(ymin = mean_proportion - sd_proportion, ymax = mean_proportion + sd_proportion), 
                width = 0.2, size = 0.5, color = "black") +
  geom_signif(comparisons = list(c("Normal scar", "Keloid"), 
                                 c("Normal scar", "hypertrophic scar"), 
                                 c("Keloid", "hypertrophic scar")), 
              map_signif_level = TRUE, 
              textsize = 4) +
  scale_fill_manual(values =scales::alpha(c("#fcbb64", "#ad80ff", "#48c292"),0.7)) +
  labs(
    title = "Proportion of SMC in Different Scar Types",
    x = "Scar Type",
    y = "Mean Proportion of SMC",
    fill = "Scar Type"
  ) +
  theme_bw() +
  theme(
    text = element_text(size = 14),
    legend.position = "right",
    plot.title = element_text(hjust = 0.5, face = "bold"),
    panel.border = element_rect(color = "black", fill = NA, size = 1)
  )

# 输出图形

pdf("./output/10_re-analysis_scRNA_anno_FigureA/05_SMC_prop.pdf",6,5)
print(p)
dev.off()


png("./output/10_re-analysis_scRNA_anno_FigureA/05_SMC_prop.png",2000,1500,res=300)
print(p)
dev.off()





proportion_data <- data_obj@meta.data %>%
  dplyr::group_by(scar_type, sample) %>%
  dplyr::summarise(
    PC_count = sum(Cell_anno_4_abbr == "PC"),
    total_count = n(),
    proportion = PC_count / total_count,
    .groups = 'drop'
  ) %>%
  dplyr::group_by(scar_type) %>%
  dplyr::summarise(
    mean_proportion = mean(proportion),
    sd_proportion = sd(proportion),
    .groups = 'drop'
  )

# 假设检验，计算显著性差异（需要真实数据进行替代）
significance_data <- data.frame(
  scar_type1 = c("Normal scar", "Normal scar", "Keloid"),
  scar_type2 = c("Keloid", "hypertrophic scar", "hypertrophic scar"),
  p_value = c(0.01, 0.03, 0.05)
)

# 绘制柱状图，添加黑色外框、误差线以及显著性标识
p <- ggplot(proportion_data, aes(x = scar_type, y = mean_proportion, fill = scar_type)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.8), color = "black", size = 0.5) +
  geom_errorbar(aes(ymin = mean_proportion - sd_proportion, ymax = mean_proportion + sd_proportion), 
                width = 0.2, size = 0.5, color = "black") +
  geom_signif(comparisons = list(c("Normal scar", "Keloid"), 
                                 c("Normal scar", "hypertrophic scar"), 
                                 c("Keloid", "hypertrophic scar")), 
              map_signif_level = TRUE, 
              textsize = 4) +
  scale_fill_manual(values =scales::alpha(c("#fcbb64", "#ad80ff", "#48c292"),0.7)) +
  labs(
    title = "Proportion of PC in Different Scar Types",
    x = "Scar Type",
    y = "Mean Proportion of PC",
    fill = "Scar Type"
  ) +
  theme_bw() +
  theme(
    text = element_text(size = 14),
    legend.position = "right",
    plot.title = element_text(hjust = 0.5, face = "bold"),
    panel.border = element_rect(color = "black", fill = NA, size = 1)
  )

# 输出图形

pdf("./output/10_re-analysis_scRNA_anno_FigureA/05_PC_prop.pdf",6,5)
print(p)
dev.off()


png("./output/10_re-analysis_scRNA_anno_FigureA/05_PC_prop.png",2000,1500,res=300)
print(p)
dev.off()




# Vlnplot -----------------------------------------------------------------

# 定义基因向量
genes <- c("HIF1A", "PDGFA", "PDGFB", "PDGFC", "PDGFD", "TGFB1", "TGFB2", "TGFB3")

# 使用 VlnPlot 检查基因在不同细胞类型中的表达
# 假设您的 Seurat 对象是 `scar_data`，细胞类型信息存储在 `celltype` 列，分类为 endothelial, pericyte, smooth muscle
DotPlot(
  object = data_obj,
  idents = "ENDO",
  split.by = "scar_type",
  features = genes,
  group.by = "Cell_anno_4_abbr",
  cols = c("blue", "green", "red")  )

DotPlot(
  object = data_obj,
  idents = "ENDO",
  split.by = "scar_type",
  features =  "HIF1A",
  group.by = "Cell_anno_4_abbr",
  cols = c("blue", "green", "red")  )


VlnPlot(data_obj,idents = "ENDO",split.by = "scar_type", 
        features = "HIF1A",group.by = "Cell_anno_4_abbr")


# 提取表达数据
feature <- "HIF1A"  # 目标基因
idents <- "ENDO"    # 目标细胞类型
split.by <- "scar_type"  # 按疤痕类型分组
group.by <- "Cell_anno_4_abbr"  # 按细胞注释分组

# 提取相关数据
data_subset <- subset(data_obj, idents = idents)
data_frame <- FetchData(data_subset, vars = c(feature, split.by, group.by))



P1 <- FeaturePlot_scCustom(
  seurat_object = data_subset,
  split.by = "scar_type",pt.size = 1,
  colors_use = colorRampPalette(c("#3288BD", "white", "#D53E4F"))(50),
  features = feature)

P2 <- FeaturePlot_scCustom(
  seurat_object = subset(data_obj, idents = c("PC","MYB")),
  split.by = "scar_type",pt.size = 1,
  colors_use = colorRampPalette(c("#3288BD", "white", "#D53E4F"))(50),
  features = "PDGFB")


P3 <- FeaturePlot_scCustom(
  seurat_object = subset(data_obj, idents = c("PC","MYB")),
  split.by = "scar_type",pt.size = 1,
  colors_use = colorRampPalette(c("#3288BD", "white", "#D53E4F"))(50),
  features = c("TGFB3"))


png("./output/10_re-analysis_scRNA_anno_FigureA/06_PDGFB_HIF1A_scar_type.png",800*3,800*3,res=300)
wrap_plots(P1,P2,P3, ncol =1)
dev.off()

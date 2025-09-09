# 13. FIB, PC, ENDO三个细胞亚群的细分和疤痕类型间差异解析


# 1. FIB 亚群分析 -------------------------------------------------------------


# 提取相关数据FIB
Idents(data_obj) <- data_obj$seurat_clusters
data_subset <- subset(data_obj, idents = c("2","3","16"))

# umap1->1, 1<umap2<-10
DimPlot(data_subset)

# 定义 UMAP 坐标范围
x_min <- 2
x_max <- 14
y_min <- -10
y_max <- 2

# 提取符合条件的子集
data_subset <- subset(data_subset, cells = colnames(data_subset)[
  Embeddings(data_subset, "umap")[, 1] >= x_min &
    Embeddings(data_subset, "umap")[, 1] <= x_max &
    Embeddings(data_subset, "umap")[, 2] >= y_min &
    Embeddings(data_subset, "umap")[, 2] <= y_max
])

# 使用 Seurat 原生方法绘图
png("output/10_re-analysis_scRNA_anno_FigureA/07_FIB_sub_umap.png",1600,1400, res=300)
DimPlot(data_subset, reduction = "umap", 
        group.by = "ident",label = T,label.box = T,
        cols=cluster_colors, alpha = 0.6,
        pt.size = 1.2)+
  theme(
    panel.border = element_rect(color = "grey", fill = NA, linewidth = 1),  # 添加黑色边框
    axis.line = element_line(color = "white", linewidth = 0.1),              # 添加坐标轴线
    axis.text = element_text(size = 14, color = "grey"),               # 设置坐标轴文字大小和颜色
    axis.title = element_text(size = 14,color = "grey"),                # 设置坐标轴标题大小和加粗
    legend.position = "right"  )                                         # 设置图例位置
dev.off()


DimPlot(data_subset, reduction = "umap", 
        group.by = "ident",label = T,label.box = T,
        cols=cluster_colors, alpha = 0.6,split.by = "scar_type",
        pt.size = 1.2)+
  theme(
    panel.border = element_rect(color = "grey", fill = NA, linewidth = 1),  # 添加黑色边框
    axis.line = element_line(color = "white", linewidth = 0.1),              # 添加坐标轴线
    axis.text = element_text(size = 14, color = "grey"),               # 设置坐标轴文字大小和颜色
    axis.title = element_text(size = 14,color = "grey"),                # 设置坐标轴标题大小和加粗
    legend.position = "right"  ) 




# 细胞比例堆叠
data_subset.stat=as.data.frame(table(data_subset$seurat_clusters$scar_type,data_subset))
data_subset.stat.prop=ddply(data_subset.stat,"Var2",transform,Ratio=Freq/sum(Freq))
data_subset.stat.prop <- dplyr::filter(data_subset.stat.prop, Var2 %in% c(2,3,16),
                                       Var1 !="Healthy skin")
head(data_subset.stat.prop)

library(ggplot2)
options(repr.plot.width=5,repr.plot.height=5)
png("./output/10_re-analysis_scRNA_anno_FigureA/08_FIB_scar_type_cell_prop.png", 1300,900,res=300)
ggplot(data_subset.stat.prop,aes(x=Var2,y=Ratio,fill=Var1))+
  geom_bar(stat="identity",width = 0.5)+
  scale_fill_manual(values = c("#fcbb64", "#ad80ff", "#48c292"))+theme_bw()+theme(
    panel.border = element_rect(color = "grey", fill = NA, linewidth = 1),  # 添加黑色边框
    axis.line = element_line(color = "white", linewidth = 0.1),              # 添加坐标轴线
    axis.text = element_text(size = 12, color = "black"),               # 设置坐标轴文字大小和颜色
    axis.title = element_text(size = 14),                # 设置坐标轴标题大小和加粗
    legend.position = "right"  ) 
dev.off()


FIB_top5_markers <- dplyr::filter(top5_markers, cluster %in% c(2,3,16)) 

png("output/10_re-analysis_scRNA_anno_FigureA/08_FIB_sub_top5_marker_dotplot.png",2300,1300, res=300)
DotPlot(data_subset, features=FIB_top5_markers$gene, cols = "RdGy",dot.scale = 10)+RotatedAxis()+theme(
  panel.border = element_rect(color = "grey", fill = NA, linewidth = 1),  # 添加黑色边框
  axis.line = element_line(color = "white", linewidth = 0.1),              # 添加坐标轴线
  axis.text = element_text(size = 12, color = "black"),               # 设置坐标轴文字大小和颜色
  axis.title = element_text(size = 14),                # 设置坐标轴标题大小和加粗
  legend.position = "right"  ) 
dev.off()





# 绘制特征性的FeaturePlot


gene <- FIB_top5_markers$gene
plots=list()
for (i in 1:length(gene)) {
  plots[[i]] <- FeaturePlot_scCustom(
    seurat_object = data_subset,
    colors_use = colorRampPalette(c("#3288BD", "white", "#D53E4F"))(50),
    features = gene[i]
  ) + NoAxes()
}
p <- wrap_plots(plots, ncol = 5)

png("./output/10_re-analysis_scRNA_anno_FigureA/07_featureplot3_Fig2A_15genes.png",1300*5,1000*3,res=300)
print(p)
dev.off()


gene <- c("APOD","COMP","CCL19",
          "PTGDS","COL11A1","TNFSF13B")
plots=list()
for (i in 1:length(gene)) {
  plots[[i]] <- FeaturePlot_scCustom(
    seurat_object = data_subset,pt.size = 0.8,
    colors_use = colorRampPalette(c("#3288BD", "white", "#D53E4F"))(50),
    features = gene[i]
  ) + NoAxes()
}
p <- wrap_plots(plots, ncol = 3)

png("./output/10_re-analysis_scRNA_anno_FigureA/07_featureplot3_Fig2A_6_select_genes.png",800*3,400*3,res=300)
print(p)
dev.off()



## 1.2 活化FIB分析 -------------------------------------------------------------

ecm_genes <- c(
  # ECM 组件
  "COL1A1", "COL3A1", "COL5A1", "COL6A3", "FN1", "LAMA2", "VCAN", "HSPG2",
  # ECM 调控因子
  "TIMP1", "TIMP2", "SERPINE1", "MMP2", "MMP9",
  # 成纤维细胞活化标志物
  "ACTA2", "CTGF", "TAGLN", "MYH11",
  # 信号通路相关基因
  "TGFBR1", "TGFBR2", "SMAD2", "SMAD3", "AXIN2", "LEF1",
  # 炎症因子
  "IL6", "CCL2", "TNF", "ICAM1"
)


# 检查基因是否在数据集中存在
genes_in_data <- intersect(ecm_genes, rownames(data_subset))

# 计算分值
data_subset <- AddModuleScore(
  object = data_subset,
  features = list(genes_in_data),  # 使用存在于数据集中的基因
  name = "ECM_Activation"  # 分值名称
)

featurePlotCols=c("lightgrey","#ffffcc","#ffeda0","#fed976","#feb24c","#fd8d3c","#fc4e2a","#e31a1c","#bd0026","#800026")
featurePlotCols <- c("lightgrey", "lightgrey", "lightgrey", "#ffffcc", "#ffeda0", 
                     "#fed976", "#feb24c", "#fd8d3c", "#fc4e2a", "#e31a1c", 
                     "#bd0026", "#800026", "#800026")
FeaturePlot(data_subset, features = "ECM_Activation1",
            cols = featurePlotCols, split.by = "scar_type")



FeaturePlot_scCustom(
  seurat_object = data_subset,
  colors_use = viridis_magma_dark_high,
  split.by="scar_type",
  features = "ECM_Activation1"
) 




png("./output/10_re-analysis_scRNA_anno_FigureA/09_ECM_Activation_score_FIB.png",1200*3,1000,res=300)
FeaturePlot_scCustom(
  seurat_object = data_subset,
  colors_use = featurePlotCols,
  pt.size = 0.3,
  split.by="scar_type",
  features = "ECM_Activation1"
) 
dev.off()



## 1.3 寻找ECM activate FIB导致病理性变化的基因集 ---------------------------------------
pop3_data_subset <- subset(data_subset,idents=3)
Idents(pop3_data_subset) <- pop3_data_subset$scar_type

diff_genes <- FindAllMarkers(
  pop3_data_subset,
  logfc.threshold = 0.8,
  min.pct = 0.2,
  group.by = "scar_type",   # 按 scar_type 分组
  test.use = "wilcox"       # 使用 Wilcoxon 检验
)

diff_genes <- arrange(diff_genes,-(pct.1-pct.2),-avg_log2FC )

pop3_top5_markers <-  diff_genes %>% 
  group_by(cluster) %>% 
  top_n(5,avg_log2FC) %>% arrange(cluster,-avg_log2FC)

write.table(diff_genes, "./output/10_re-")

gene <- pop3_top5_markers$gene
plots=list()
for (i in 1:length(gene)) {
  plots[[i]] <- VlnPlot(pop3_data_subset,
                        features = gene[i], 
                        cols = c("#fcbb64", "#ad80ff", "#48c292") ,
                        alpha = 0.6)+
    theme(
      panel.border = element_rect(color = "grey", fill = NA, linewidth = 1),  # 添加黑色边框
      axis.line = element_line(color = "white", linewidth = 0.1),              # 添加坐标轴线
      axis.text = element_text(size = 14, color = "grey"),               # 设置坐标轴文字大小和颜色
      axis.title = element_text(size = 14,color = "grey"),                # 设置坐标轴标题大小和加粗
      legend.position = "right"  ) +NoLegend()
}
p <- wrap_plots(plots, ncol = 5)

pdf("./output/10_re-analysis_scRNA_anno_FigureA/09_VlnPlot_pop3_scar_DEGs.pdf",3*5,3*3)
print(p)
dev.off()


png("./output/10_re-analysis_scRNA_anno_FigureA/09_VlnPlot_pop3_scar_DEGs.png",600*5,400*3,res=300)
print(p)
dev.off()

write.table(diff_genes,"./output/10_re-analysis_scRNA_anno_FigureA/10_FIB-pop16_scar_type_degs.txt",
            quote = F,sep =",",col.names = T )


#2. PC sub ------------------------------------------------------------------

##  2.1 亚群细分 ----------------------------------------------------------------


# 提取相关数据FIB
Idents(data_obj) <- data_obj$seurat_clusters
data_subset <- subset(data_obj, idents = c(4,5,12))

# umap1->1, 1<umap2<-10
DimPlot(data_subset)

# 定义 UMAP 坐标范围
x_min <- -5
x_max <- 5
y_min <- -15
y_max <- -4.5

# 提取符合条件的子集
data_subset <- subset(data_subset, cells = colnames(data_subset)[
  Embeddings(data_subset, "umap")[, 1] >= x_min &
    Embeddings(data_subset, "umap")[, 1] <= x_max &
    Embeddings(data_subset, "umap")[, 2] >= y_min &
    Embeddings(data_subset, "umap")[, 2] <= y_max
])

# 使用 Seurat 原生方法绘图
png("output/10_re-analysis_scRNA_anno_FigureA/07_PC_sub_umap.png",1600,1400, res=300)
DimPlot(data_subset, reduction = "umap", 
        group.by = "ident",label = T,label.box = T,
        cols=cluster_colors, alpha = 1,
        pt.size = 1.2)+
  theme(
    panel.border = element_rect(color = "grey", fill = NA, linewidth = 1),  # 添加黑色边框
    axis.line = element_line(color = "white", linewidth = 0.1),              # 添加坐标轴线
    axis.text = element_text(size = 14, color = "grey"),               # 设置坐标轴文字大小和颜色
    axis.title = element_text(size = 14,color = "grey"),                # 设置坐标轴标题大小和加粗
    legend.position = "right"  )                                         # 设置图例位置
dev.off()





# 使用 Seurat 原生方法绘图
png("output/10_re-analysis_scRNA_anno_FigureA/07_PC_sub_umap_split.by_scar.png",1200*3,1400, res=300)
DimPlot(data_subset, reduction = "umap", 
        group.by = "ident",label = T,label.box = T,
        split.by="scar_type",
        cols=cluster_colors, alpha = 1,
        pt.size = 1.2)+
  theme(
    panel.border = element_rect(color = "grey", fill = NA, linewidth = 1),  # 添加黑色边框
    axis.line = element_line(color = "white", linewidth = 0.1),              # 添加坐标轴线
    axis.text = element_text(size = 16, color = "grey"),               # 设置坐标轴文字大小和颜色
    axis.title = element_text(size = 14,color = "grey"),                # 设置坐标轴标题大小和加粗
    legend.position = "right"  )                                         # 设置图例位置
dev.off()


## 2.2 亚群标记基因表现 ------------------------------------------------------------



#DotPlot(data_subset, features = unique(dplyr::filter(marker_filter, cluster %in% c(4,5,12))[["gene"]]))

PC_top5_markers <- dplyr::filter(top5_markers, cluster %in% c(4,5,12)) 

png("output/10_re-analysis_scRNA_anno_FigureA/08_PC_sub_top5_marker_dotplot.png",2300,1300, res=300)
DotPlot(data_subset, features=PC_top5_markers$gene, cols = "RdGy",dot.scale = 10)+RotatedAxis()+theme(
  panel.border = element_rect(color = "grey", fill = NA, linewidth = 1),  # 添加黑色边框
  axis.line = element_line(color = "white", linewidth = 0.1),              # 添加坐标轴线
  axis.text = element_text(size = 12, color = "black"),               # 设置坐标轴文字大小和颜色
  axis.title = element_text(size = 14),                # 设置坐标轴标题大小和加粗
  legend.position = "right"  ) 
dev.off()

DotPlot(data_subset, features=PC_top5_markers$gene, cols = "RdGy",dot.scale = 10)+RotatedAxis()+theme(
  panel.border = element_rect(color = "grey", fill = NA, linewidth = 1),  # 添加黑色边框
  axis.line = element_line(color = "white", linewidth = 0.1),              # 添加坐标轴线
  axis.text = element_text(size = 12, color = "black"),               # 设置坐标轴文字大小和颜色
  axis.title = element_text(size = 14),                # 设置坐标轴标题大小和加粗
  legend.position = "right"  ) 








gene <- PC_top5_markers$gene
plots=list()
for (i in 1:length(gene)) {
  plots[[i]] <- FeaturePlot_scCustom(
    seurat_object = data_subset,pt.size = 0.8,
    colors_use = colorRampPalette(c("#3288BD", "white", "#D53E4F"))(50),
    features = gene[i]
  ) + NoAxes()
}
p <- wrap_plots(plots, ncol = 5)

png("./output/10_re-analysis_scRNA_anno_FigureA/07_featureplot3_Fig2_PC_15_select_genes.png",800*5,400*3,res=300)
print(p)
dev.off()

pdf("./output/10_re-analysis_scRNA_anno_FigureA/07_featureplot3_Fig2_PC_15_select_genes.pdf",4*5,4*3)
print(p)
dev.off()


gene <- c("CLSTN2","RGS5", "MT1A",
          "FMO3","COX4I2", "CCL8"
        )
unique_genes <- setdiff(A_PC_top5_markers$gene, B$gene)


plots=list()
for (i in 1:length(gene)) {
  plots[[i]] <- FeaturePlot_scCustom(
    seurat_object = data_subset,pt.size = 0.8,
    colors_use = colorRampPalette(c("#3288BD", "white", "#D53E4F"))(50),
    features = gene[i]
  ) + NoAxes()
}
p <- wrap_plots(plots, ncol = 3)

png("./output/10_re-analysis_scRNA_anno_FigureA/07_featureplot3_Fig2G_PC_6_select_genes.png",1000*3,800*2,res=300)
print(p)
dev.off()


## 2.3 亚群细胞比例堆叠 ----------------------------------------------------------------


# 细胞比例堆叠
data_subset.stat=as.data.frame(table(data_subset$scar_type,data_subset$seurat_clusters))
data_subset.stat.prop=ddply(data_subset.stat,"Var2",transform,Ratio=Freq/sum(Freq))
data_subset.stat.prop <- dplyr::filter(data_subset.stat.prop, Var2 %in% c(4,5,12),
                                       Var1 !="Healthy skin")
head(data_subset.stat.prop)

library(ggplot2)
options(repr.plot.width=5,repr.plot.height=5)
png("./output/10_re-analysis_scRNA_anno_FigureA/08_PC_scar_type_cell_prop.png", 1300,900,res=300)
ggplot(data_subset.stat.prop,aes(x=Var2,y=Ratio,fill=Var1))+
  geom_bar(stat="identity",width = 0.5)+
  scale_fill_manual(values = c("#fcbb64", "#ad80ff", "#48c292"))+theme_bw()+theme(
    panel.border = element_rect(color = "grey", fill = NA, linewidth = 1),  # 添加黑色边框
    axis.line = element_line(color = "white", linewidth = 0.1),              # 添加坐标轴线
    axis.text = element_text(size = 12, color = "black"),               # 设置坐标轴文字大小和颜色
    axis.title = element_text(size = 14),                # 设置坐标轴标题大小和加粗
    legend.position = "right"  ) 
dev.off


## 2.4 PC _ GO 分析 ----------------------------------------------------------

library(clusterProfiler)
library(ggplot2)
library(dplyr)
library(org.Hs.eg.db)
library(viridis)

## 161个 pop4的细胞标记基因
geneID <- bitr(filter(marker_filter,cluster==4)[["gene"]], fromType = "SYMBOL",
               toType = c("ENTREZID", "SYMBOL"),
               OrgDb = org.Hs.eg.db) 

all.GO <- enrichGO(gene = geneID$ENTREZID,
                   OrgDb = org.Hs.eg.db,
                   keyType = "ENTREZID",
                   ont = "ALL",
                   pAdjustMethod = "BH",
                   pvalueCutoff = 0.01,
                   qvalueCutoff = 0.05,
                   readable = T)

allgg <- as.data.frame(all.GO)
# 按照pvalue取每个ONTOLOGY的前5top5 <- allgg %>%  group_by(ONTOLOGY) %>%  arrange(pvalue) %>%  slice_head(n = 5)
# 我这里设置的只取CC和MFdf_top5 <- rbind(subset(top5, ONTOLOGY=="CC"), subset(top5, ONTOLOGY=="MF"))
df_top5$ONTOLOGY <- factor(df_top5$ONTOLOGY, levels=c('CC', 'MF'))
df_top5$Description <- factor(df_top5$Description, levels = rev(df_top5$Description))



## 2.5 PC_sub DEGs splite by scar ------------------------------------------
## 我们认为本研究中最重要的类群是pop12, 了解炎症调节失效的原因



# 3. ENDO -----------------------------------------------------------------

## 3.1 亚群细分 -------------------------

# 提取相关数据FIB
Idents(data_obj) <- data_obj$seurat_clusters
data_subset <- subset(data_obj, idents = c(0,6,7,9,11,13))

# umap1->1, 1<umap2<-10
DimPlot(data_subset)

# 定义 UMAP 坐标范围
x_min <- -12
x_max <- -2
y_min <- -5
y_max <- 10

# 提取符合条件的子集
data_subset <- subset(data_subset, cells = colnames(data_subset)[
  Embeddings(data_subset, "umap")[, 1] >= x_min &
    Embeddings(data_subset, "umap")[, 1] <= x_max &
    Embeddings(data_subset, "umap")[, 2] >= y_min &
    Embeddings(data_subset, "umap")[, 2] <= y_max
])

# 使用 Seurat 原生方法绘图
png("output/10_re-analysis_scRNA_anno_FigureA/07_vENDO_sub_umap.png",1500,1400, res=300)
DimPlot(data_subset, reduction = "umap", 
        group.by = "ident",label = T,label.box = T,
        cols=cluster_colors, alpha = 1,
        pt.size = 1.2)+
  theme(
    panel.border = element_rect(color = "grey", fill = NA, linewidth = 1),  # 添加黑色边框
    axis.line = element_line(color = "white", linewidth = 0.1),              # 添加坐标轴线
    axis.text = element_text(size = 14, color = "grey"),               # 设置坐标轴文字大小和颜色
    axis.title = element_text(size = 14,color = "grey"),                # 设置坐标轴标题大小和加粗
    legend.position = "right"  )                                         # 设置图例位置
dev.off()


## 3.2 细胞比例 ----------------------------------------------------------------



# 细胞比例堆叠
data_subset.stat=as.data.frame(table(data_subset$scar_type,data_subset$seurat_clusters))
data_subset.stat.prop=ddply(data_subset.stat,"Var2",transform,Ratio=Freq/sum(Freq))
data_subset.stat.prop <- dplyr::filter(data_subset.stat.prop, Var2 %in% c(0,6,7,9,11,13),
                                       Var1 !="Healthy skin")
head(data_subset.stat.prop)

library(ggplot2)
options(repr.plot.width=5,repr.plot.height=5)
png("./output/10_re-analysis_scRNA_anno_FigureA/08_vENDO_scar_type_cell_prop.png", 1500,900,res=300)
ggplot(data_subset.stat.prop,aes(x=Var2,y=Ratio,fill=Var1))+
  geom_bar(stat="identity",width = 0.5)+
  scale_fill_manual(values = c("#fcbb64", "#ad80ff", "#48c292"))+theme_bw()+theme(
    panel.border = element_rect(color = "grey", fill = NA, linewidth = 1),  # 添加黑色边框
    axis.line = element_line(color = "white", linewidth = 0.1),              # 添加坐标轴线
    axis.text = element_text(size = 12, color = "black"),               # 设置坐标轴文字大小和颜色
    axis.title = element_text(size = 14),                # 设置坐标轴标题大小和加粗
    legend.position = "right") 
dev.off()






## 3.3 vENDO差异基因分析 ---------------------------------------------------------


vENDO_top5_markers <- dplyr::filter(top5_markers, cluster %in% c(0,6,7,9,11,13)) %>% unique()

png("output/10_re-analysis_scRNA_anno_FigureA/08_vENDO_sub_top5_marker_dotplot.png",5300,1300, res=300)
DotPlot(data_subset, features=unique(vENDO_top5_markers$gene), cols = "RdGy",dot.scale = 10)+RotatedAxis()+theme(
  panel.border = element_rect(color = "grey", fill = NA, linewidth = 1),  # 添加黑色边框
  axis.line = element_line(color = "white", linewidth = 0.1),              # 添加坐标轴线
  axis.text = element_text(size = 12, color = "black"),               # 设置坐标轴文字大小和颜色
  axis.title = element_text(size = 14),                # 设置坐标轴标题大小和加粗
  legend.position = "right"  ) 
dev.off()



VlnPlot(data_subset, features = unique(vENDO_top5_markers$gene),stack=T)+NoLegend()

Idents(data_obj) <- data_obj$seurat_clusters
genes <- FindMarkers(data_obj, ident.1 = "11",)


## 3.4 表达状态相似性热图 ---------------------------------------------------------------
BuildClusterTree(data_subset)

# 使用 RNA Assay
aggregated_expression_RNA <- AggregateExpression(
  object = data_subset,
  group.by = "seurat_clusters",
  assays = "RNA",
  features = rownames(data_subset[])
)

# 使用 SCT Assay
aggregated_expression_SCT <- AggregateExpression(
  object = data_subset,
  group.by = "seurat_clusters",
  assays = "SCT",
  features = VariableFeatures(data_subset)
)

# 提取RNA聚合矩阵
aggregated_matrix <- aggregated_expression_RNA$RNA

aggregated_matrix <- aggregated_expression_SCT$SCT
# 筛选出目标类群
#aggregated_matrix <- aggregated_matrix[, as.character(target_clusters)]

# 检查结果
head(aggregated_matrix)

aggregated_matrix <- na.omit(aggregated_matrix) %>% as.matrix()

# 计算相关性矩阵
similarity_matrix <- cor(aggregated_matrix, method = "pearson")

# 提取对角线一半的矩阵
upper_triangle <- similarity_matrix
upper_triangle[lower.tri(upper_triangle)] <- NA  # 去掉下三角

# 绘制热图
library(pheatmap)
pheatmap(
  similarity_matrix,
  cluster_rows = T,
  cluster_cols = T,
  display_numbers = F,
  color = colorRampPalette(c("darkblue", "white", "darkred"))(50),
  na_col = "white"
)

library(corrplot)

pdf("./output/10_re-analysis_scRNA_anno_FigureA/10_heatmap_vENDO_corr.pdf",6,6)
corrplot(similarity_matrix, method="square",
         type = c( "lower"),
         col =colorRampPalette(c("darkblue", "white", "darkred"))(50),
         diag = FALSE# ,
         # is.corr = F
         )
dev.off()



## 3.5 GO富集 --------------------------------------------------------------------

## 161个 pop4的细胞标记基因
geneID <- bitr(filter(marker_filter,cluster==0)[["gene"]], fromType = "SYMBOL",
               toType = c("ENTREZID", "SYMBOL"),
               OrgDb = org.Hs.eg.db) 

all.GO <- enrichGO(gene = geneID$ENTREZID,
                   OrgDb = org.Hs.eg.db,
                   keyType = "ENTREZID",
                   ont = "ALL",
                   pAdjustMethod = "BH",
                   pvalueCutoff = 0.01,
                   qvalueCutoff = 0.05,
                   readable = T)

allgg <- as.data.frame(all.GO)
# 按照pvalue取每个ONTOLOGY的前5top5 <- allgg %>%  group_by(ONTOLOGY) %>%  arrange(pvalue) %>%  slice_head(n = 5)
# 我这里设置的只取CC和MFdf_top5 <- rbind(subset(top5, ONTOLOGY=="CC"), subset(top5, ONTOLOGY=="MF"))
df_top5$ONTOLOGY <- factor(df_top5$ONTOLOGY, levels=c('CC', 'MF'))
df_top5$Description <- factor(df_top5$Description, levels = rev(df_top5$Description))


# 3.6 pop7 差异基因分析 ---------------------------------------------------------

pop7_data_subset <- subset(data_subset,idents=7)
Idents(pop7_data_subset) <- pop7_data_subset$scar_type
pop7_data_subset <- subset(pop7_data_subset, scar_type %in% c("Hypertrophic scar", "Normal scar"))

# diff_genes <- FindAllMarkers(
#   pop7_data_subset,
#   logfc.threshold = 0.8,
#   min.pct = 0.2,
#   group.by = "scar_type",   # 按 scar_type 分组
#   test.use = "wilcox"       # 使用 Wilcoxon 检验
# )


diff_genes_Hy_Ns <- FindMarkers(
  pop7_data_subset,
  ident.1 = "Hypertrophic scar",
  ident.2 ="Normal scar",
  logfc.threshold = 0.8,
  min.pct = 0.2,
  only.pos = T,
  group.by = "scar_type",   # 按 scar_type 分组
  test.use = "wilcox"       # 使用 Wilcoxon 检验
)



diff_genes_Hy_Ns <- arrange(diff_genes_Hy_Ns,-(pct.1-pct.2),-avg_log2FC )

pop7_top5_markers <-  diff_genes_Hy_Ns %>% 
  #group_by(cluster) %>% 
  top_n(5,avg_log2FC) %>% arrange(-avg_log2FC)
# 移除未使用的级别
pop7_data_subset$scar_type <- droplevels(pop7_data_subset$scar_type)

# 检查新的级别
levels(pop7_data_subset$scar_type)
levels(pop7_data_subset$scar_type) <- c("Hypertrophic scar", "Normal scar")
pdf("./output/10_re-analysis_scRNA_anno_FigureA/11_VlnPlot_pop7_HyNs_DEGs.pdf",3*8,3)
VlnPlot(pop7_data_subset, split.plot = T,split.by = "scar_type",
        group.by="seurat_clusters",
        cols  = c("#fcbb64", "#48c292"),ncol = 10,
        features=rownames(diff_genes_Hy_Ns)[1:10] )
dev.off()






# 加载必要包
library(ggVennDiagram)


# 将基因集放入列表
gene_sets <- list(
  "Hyper vs Nscar" = rownames(diff_genes_Hy_Ns) ,
  "Keloid vs Nscar" = rownames(diff_genes_Ke_Ns)
)

# 绘制 Venn 图
pdf("./output/10_re-analysis_scRNA_anno_FigureA/11_venn_HyKe_Ns_deg.pdf",5,5)
ggVennDiagram(
  gene_sets, 
  category.names = c("Hyper vs Nscar", "Keloid vs Nscar"),  # 标签名称
  color = "black"  # 圈线颜色
) +
  scale_fill_gradient(low = "#fcbb64", high = "#48c292") +  # 填充颜色梯度和透明度
  theme(legend.position = "top")  # 调整图例位置
dev.off()


# 显示图形
print(venn_plot)


write.table(diff_genes,"./output/10_re-analysis_scRNA_anno_FigureA/10_FIB-pop16_scar_type_degs.txt",
            quote = F,sep =",",col.names = T )



intersect_genes <- intersect( rownames(diff_genes_Hy_Ns),
                              rownames(diff_genes_Ke_Ns))


# 3.7 pop7 Keloid Nscar ---------------------------------------------------
pop7_data_subset <- subset(data_subset,idents=7)
Idents(pop7_data_subset) <- pop7_data_subset$scar_type
pop7_data_subset <- subset(pop7_data_subset, scar_type %in% c("Keloid", "Normal scar"))

diff_genes_Ke_Ns <- FindMarkers(
  pop7_data_subset,
  ident.1 = "Keloid",
  ident.2 ="Normal scar",
  logfc.threshold = 0.8,
  min.pct = 0.2,
  only.pos = T,
  group.by = "scar_type",   # 按 scar_type 分组
  test.use = "wilcox"       # 使用 Wilcoxon 检验
)

# 移除未使用的级别
pop7_data_subset$scar_type <- droplevels(pop7_data_subset$scar_type)

检查新的级别
levels(pop7_data_subset$scar_type)
levels(pop7_data_subset$scar_type) <- c("Hypertrophic scar", "Normal scar")
pdf("./output/10_re-analysis_scRNA_anno_FigureA/11_VlnPlot_pop7_KeNs_DEGs.pdf",3*8,3)
VlnPlot(pop7_data_subset, split.plot = T,split.by = "scar_type",
        group.by="seurat_clusters",
        cols  = c("#ad80ff", "#48c292"),ncol = 10,
        features=rownames(diff_genes_Ke_Ns)[1:10] )
dev.off()



# 找出只存在于第一个集合的基因
exclusive_genes_Hy_Ns <- setdiff(rownames(diff_genes_Hy_Ns), rownames(diff_genes_Ke_Ns))
exclusive_genes_Hy_Ns_string <- paste(exclusive_genes_Hy_Ns, collapse = ",")
write(exclusive_genes_Hy_Ns_string, file = "./output/10_re-analysis_scRNA_anno_FigureA/pop7_exclusive_genes_Hy_Ns.txt")




exclusive_genes_Ke_Ns <- setdiff(rownames(diff_genes_Ke_Ns),rownames(diff_genes_Hy_Ns))
exclusive_genes_Ke_Ns_string <- paste(exclusive_genes_Ke_Ns, collapse = ",")
write(exclusive_genes_Ke_Ns_string, file = "./output/10_re-analysis_scRNA_anno_FigureA/pop7_exclusive_genes_Ke_Ns.txt")

## Ke-Ns 差异基因
geneID <- bitr(exclusive_genes_Hy_Ns, fromType = "SYMBOL",
               toType = c("ENTREZID", "SYMBOL"),
               OrgDb = org.Hs.eg.db) 

all.GO <- enrichGO(gene = geneID$ENTREZID,
                   OrgDb = org.Hs.eg.db,
                   keyType = "ENTREZID",
                   ont = "ALL",
                   pAdjustMethod = "BH",
                   pvalueCutoff = 0.01,
                   qvalueCutoff = 0.05,
                   readable = T)

allgg <- as.data.frame(all.GO)
# 按照pvalue取每个ONTOLOGY的前5top5 <- allgg %>%  group_by(ONTOLOGY) %>%  arrange(pvalue) %>%  slice_head(n = 5)
# 我这里设置的只取CC和MFdf_top5 <- rbind(subset(top5, ONTOLOGY=="CC"), subset(top5, ONTOLOGY=="MF"))
df_top5$ONTOLOGY <- factor(df_top5$ONTOLOGY, levels=c('CC', 'MF'))
df_top5$Description <- factor(df_top5$Description, levels = rev(df_top5$Description)), fromType = "SYMBOL",
               toType = c("ENTREZID", "SYMBOL"),
               OrgDb = org.Hs.eg.db) 

all.GO <- enrichGO(gene = geneID$ENTREZID,
                   OrgDb = org.Hs.eg.db,
                   keyType = "ENTREZID",
                   ont = "ALL",
                   pAdjustMethod = "BH",
                   pvalueCutoff = 0.01,
                   qvalueCutoff = 0.05,
                   readable = T)

allgg <- as.data.frame(all.GO)
# 按照pvalue取每个ONTOLOGY的前5top5 <- allgg %>%  group_by(ONTOLOGY) %>%  arrange(pvalue) %>%  slice_head(n = 5)
# 我这里设置的只取CC和MFdf_top5 <- rbind(subset(top5, ONTOLOGY=="CC"), subset(top5, ONTOLOGY=="MF"))
df_top5$ONTOLOGY <- factor(df_top5$ONTOLOGY, levels=c('CC', 'MF'))
df_top5$Description <- factor(df_top5$Description, levels = rev(df_top5$Description))



# pop 7 Marker ------------------------------------------------------------

gene <- filter(vENDO_top5_markers,cluster== c(7))[["gene"]]
plots=list()
for (i in 1:length(gene)) {
  plots[[i]] <- FeaturePlot_scCustom(
    seurat_object = data_subset,pt.size = 0.8,
    colors_use = colorRampPalette(c("#3288BD", "white", "#D53E4F"))(50),
    features = gene[i]
  ) + NoAxes()
}
p <- wrap_plots(plots, ncol = 5)

png("./output/10_re-analysis_scRNA_anno_FigureA/07_featureplot3_Fig3_pop7_5_select_genes.png",800*5,800,res=300)
print(p)
dev.off()


gene <- filter(vENDO_top5_markers,cluster== c(13))[["gene"]]
plots=list()
for (i in 1:length(gene)) {
  plots[[i]] <- FeaturePlot_scCustom(
    seurat_object = data_subset,pt.size = 0.8,
    colors_use = colorRampPalette(c("#3288BD", "white", "#D53E4F"))(50),
    features = gene[i]
  ) + NoAxes()
}
p <- wrap_plots(plots, ncol = 5)

png("./output/10_re-analysis_scRNA_anno_FigureA/07_featureplot3_Fig3_pop13_5_select_genes.png",800*5,800,res=300)
print(p)
dev.off()


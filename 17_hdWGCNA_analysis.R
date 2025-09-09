
# 1.  load packages-------------------------------------------------------------------------

getwd()

# [1] "/home/rstudio/project/keloid"
rm(list=ls()) #清空所有变量
options(stringsAsFactors = F) #输入数据不自动转换成因子（防止数据格式错误）

## load packages
library(Seurat)
packageVersion("Seurat") #查看软件包的版本, [1] '5.1.0'
library(dplyr) #一个高效处理数据的函数包
library(patchwork) #最强大的拼图包
library(tidyverse)
library(cowplot)
library(ggplot2)
library(WGCNA)
library(hdWGCNA)

selCols=(c("#DCB717","#E2272E","#5EA5C9","#76AB62","#91217F","#fdb462","#EA9014","#5A7FB9","#757C98","#178F3B",
           "#F1A1BF","#33B9C1","#B39BC2","#851B3B","#fb8072","#80b1d3","#b3de69","#fccde5","#d9d9d9","#bc80bd",
           "#9ebcda","#5d65d9","#f0ff80"))

featurePlotCols=c("lightgrey","#ffffcc","#ffeda0","#fed976","#feb24c","#fd8d3c","#fc4e2a","#e31a1c","#bd0026","#800026")




# 2. load data ------------------------------------------------------------

data_obj <- readRDS("./output/10_re-analysis_scRNA_anno_FigureA/20241221_scar_sc_all.rds")

DimPlot(data_obj) # 确认数据是正确的

data_obj
# An object of class Seurat 
# 61109 features across 42607 samples within 3 assays 
# Active assay: SCT (24961 features, 3000 variable features)
# 3 layers present: counts, data, scale.data
# 2 other assays present: RNA, integrated
# 4 dimensional reductions calculated: pca, umap, tsne, harmony


# 3. vENDO 区域细胞的 hdWGCNA 分析 --------------------------------------------------------------

# 提取相关数据vENDO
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



seurat_obj <- data_subset
seurat_obj <- data_obj
#  后续setDatExpr这一步，是设置
seurat_obj <- SetupForWGCNA(
  seurat_obj,
  gene_select = "fraction", # the gene selection approach
  fraction = 0.05, # fraction of cells that a gene needs to be expressed in order to be included
  wgcna_name = "vENDO" # the name of the hdWGCNA experiment
)

seurat_obj@meta.data %>% colnames()

# construct metacells  in each group
seurat_obj <- MetacellsByGroups(
  seurat_obj = seurat_obj,
  group.by = c("seurat_clusters", "sample"), # specify the columns in seurat_obj@meta.data to group by
  reduction = 'harmony', # select the dimensionality reduction to perform KNN on
  k = 25, # nearest-neighbors parameter
  max_shared = 10, # maximum number of shared cells between two metacells
  #slot = 'scale.data',
  #assay = 'SCT',
  ident.group = 'seurat_clusters' # set the Idents of the metacell seurat object
)

 # normalize metacell expression matrix:
seurat_obj <- NormalizeMetacells(seurat_obj)

# 当前只对vENDO相关细胞类型进行hdWGCNA分析
seurat_obj <- SetDatExpr(
  seurat_obj,
  group_name =c("0","6","7","9","11","13") , # the name of the group of interest in the group.by column
  group.by='seurat_clusters', # the metadata column containing the cell type info. This same column should have also been used in MetacellsByGroups
  assay = 'SCT', # using RNA assay
  layer = 'data' # using normalized data
)

# Test different soft powers:
seurat_obj <- TestSoftPowers(
  seurat_obj,
  networkType = 'signed' # you can also use "unsigned" or "signed hybrid"
)

# plot the results:
plot_list <- PlotSoftPowers(seurat_obj)

# assemble with patchwork
png("./output/13_hdWGCNA/01_vENDO_hdWGCNA_plotSoftPower.png",2000,1800,res=300)
wrap_plots(plot_list, ncol=2)
dev.off()

power_table <- GetPowerTable(seurat_obj)
head(power_table)


# construct co-expression network:
seurat_obj <- ConstructNetwork(
  seurat_obj,
  overwrite_tom = "T",
  tom_name = 'vENDO' # name of the topoligical overlap matrix written to disk
)

png("./output/13_hdWGCNA/02_vENDO_hdWGCNA_PlotDendrogram.png", 2000,650,res=300)
PlotDendrogram(seurat_obj, main='vENDO hdWGCNA Dendrogram')
dev.off()


TOM <- GetTOM(seurat_obj)

# need to run ScaleData first or else harmony throws an error:
#seurat_obj <- ScaleData(seurat_obj, features=VariableFeatures(seurat_obj))
seurat_obj <- ScaleData(seurat_obj, features=VariableFeatures(seurat_obj))

# compute all MEs in the full single-cell dataset
seurat_obj <- ModuleEigengenes(
  seurat_obj,
  group.by.vars="sample"
)


# compute eigengene-based connectivity (kME):
seurat_obj <- ModuleConnectivity(
  seurat_obj,
  group.by = 'seurat_clusters', group_name = c("0","6","7","9","11","13")
)


# rename the modules
seurat_obj <- ResetModuleNames(
  seurat_obj,
  new_name = "vENDO-M"
)


# plot genes ranked by kME for each module
p <- PlotKMEs(seurat_obj, ncol=5)
png("./output/13_hdWGCNA/03_vEDNO_hdWGCNA_PlotKMEs.png", 3600,1600,res=300)
p
dev.off()


# get the module assignment table:
modules <- GetModules(seurat_obj) %>% subset(module != 'grey')

# show the first 6 columns:
head(modules[,1:6])

# get hub genes
hub_df <- GetHubGenes(seurat_obj, n_hubs = 10)

head(hub_df)

saveRDS(seurat_obj, file='./output/13_hdWGCNA/vENDO_hdWGCNA_object.rds')


# compute gene scoring for the top 25 hub genes by kME for each module
# with UCell method
library(UCell)
seurat_obj <- ModuleExprScore(
  seurat_obj,
  n_genes = 25,
  method='UCell'
)




# vENDO hdWGCNA可视化 --------------------------------------------------------


# make a featureplot of hMEs for each module
plot_list <- ModuleFeaturePlot(
  seurat_obj,
  features='hMEs', # plot the hMEs
  order=TRUE # order so the points with highest hMEs are on top
)

# stitch together with patchwork
png("./output/13_hdWGCNA/04_vEDNO_hdWGCNA_ModuleFeaturePlot.png", 3600,1600,res=300)
wrap_plots(plot_list, ncol=5)  
dev.off()



#seurat_obj$cluster <- do.call(rbind, strsplit(as.character(seurat_obj$annotation), ' '))[,1]

seurat_obj@meta.data <- seurat_obj@meta.data %>%
  mutate(vENDO_subtype = recode(
    seurat_clusters,
    `0` = "vENDO-Ⅰ",
    `6` = "vENDO-Ⅱ",
    `7` = "vENDO-Ⅲ",
    `9` = "vENDO-Ⅳ",
    `11` = "vENDO-Ⅴ",
    `13` = "vENDO-Ⅵ"
  ))

# 用 remotes 安装 ggradar
remotes::install_github("ricardo-bion/ggradar", force = TRUE)
remove.packages("pkgbuild")
install.packages("pkgbuild")
devtools::install_github("ricardo-bion/ggradar", 
                         dependencies = TRUE)


ModuleRadarPlot(
  seurat_obj,
  group.by = 'vENDO_subtype',
  barcodes = seurat_obj@meta.data %>% subset(seurat_clusters %in% c('0','6','7','9','11','13')) %>% rownames(),
  axis.label.size=4,
  grid.label.size=4
)


# plot module correlagram
png("./output/13_hdWGCNA/04_vEDNO_hdWGCNA_ModuleCorrelogram.png", 2000,2000,res=300)
ModuleCorrelogram(seurat_obj)
dev.off()





## UMAP 和hub基因的可视化

seurat_obj <- RunModuleUMAP(
  seurat_obj,
  n_hubs = 3, # number of hub genes to include for the UMAP embedding
  n_neighbors=15, # neighbors parameter for UMAP
  min_dist=0.1 # min distance between points in UMAP space
)

library(future)
options(future.globals.maxSize = 20 * 1024^3)  # 允许使用最多20GB的内存

pdf("./output/13_hdWGCNA/05_vEDNO_hdWGCNA_ModuleUMAPPlot.pdf", 8,8)
ModuleUMAPPlot(
  seurat_obj,
  edge.alpha=0.25,
  sample_edges=TRUE,
  edge_prop=0.1, # proportion of edges to sample (20% here)
  label_hubs=2 ,# how many hub genes to plot per module?
  keep_grey_edges=FALSE
  
)
dev.off()

## 重点：计算vENDO模块与疤痕类型之间的相关性；
# list of traits to correlate
# convert sex to factor

# 假设 seurat_obj 是你的 Seurat 对象，scar_type 是 meta.data 中的变量
seurat_obj$if_Nscar <- ifelse(seurat_obj$scar_type == "Normal scar", "condition", "control")
seurat_obj$if_Hypertrophic <- ifelse(seurat_obj$scar_type == "Hypertrophic scar", "condition", "control")
seurat_obj$if_Keloid <- ifelse(seurat_obj$scar_type == "Keloid", "condition", "control")

# 查看结果
table(seurat_obj$if_Nscar)
table(seurat_obj$if_Hypertrophic)
table(seurat_obj$if_Keloid)

cur_traits <- c("if_Nscar","if_Hypertrophic","if_Keloid")

seurat_obj$if_Nscar <- factor(seurat_obj$if_Nscar,levels = c("control", "condition"))
seurat_obj$if_Hypertrophic <- factor(seurat_obj$if_Hypertrophic,levels = c("control", "condition"))
seurat_obj$if_Keloid <- factor(seurat_obj$if_Keloid,levels = c("control", "condition"))

seurat_obj <- ModuleTraitCorrelation(
  seurat_obj,
  traits = cur_traits,
  group.by='Cell_anno_4_abbr'
)

pdf("./output/13_hdWGCNA/06_vEDNO_hdWGCNA_PlotModuleTraitCorrelation.pdf", 12,8)
PlotModuleTraitCorrelation(
  seurat_obj,
  label = 'fdr',
  label_symbol = 'stars',
  text_size = 2,
  text_digits = 2,
  text_color = 'white',
  high_color = 'yellow',
  mid_color = 'black',
  low_color = 'purple',
  plot_max = 0.3,
  combine=TRUE
)
dev.off()


# 创建数据框
modules <- data.frame(
  module = c("vENDO-M1", "vENDO-M2", "vENDO-M3", "vENDO-M4", "vENDO-M5", 
             "vENDO-M6", "vENDO-M7", "vENDO-M8", "vENDO-M9", "vENDO-M10", 
             "vENDO-M11", "vENDO-M12", "vENDO-M13"),
  color = c("green", "brown", "turquoise", "red", "yellow", "blue", 
            "greenyellow", "black", "tan", "pink", "magenta", "purple", "salmon")
)

# 创建一个绘制颜色方块和模块名称的图
ggplot(modules, aes(x = module, y = 1, fill = color)) +
  geom_tile(color = "black", width = 0.8, height = 0.8) +  # 绘制方块
  geom_text(aes(label = module), color = "white", size = 5) +  # 添加模块名称
  scale_fill_identity() +  # 使用数据框中的颜色
  theme_minimal() +  # 使用简洁主题
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 12),  # X轴标签旋转
        axis.text.y = element_blank(),  # 移除Y轴标签
        axis.title.x = element_blank(),  # 移除X轴标题
        axis.title.y = element_blank(),  # 移除Y轴标题
        panel.grid = element_blank())  # 移除网格线




# 富集分析 --------------------------------------------------------------------

# gene enrichment packages
library(enrichR)
library(GeneOverlap)

# define the enrichr databases to test
dbs <- c('GO_Biological_Process_2023','GO_Cellular_Component_2023','GO_Molecular_Function_2023')

# perform enrichment tests
seurat_obj <- RunEnrichr(
  seurat_obj,
  dbs=dbs,
  max_genes = 100 # use max_genes = Inf to choose all genes
)

# retrieve the output table
enrich_df <- GetEnrichrTable(seurat_obj)

write.csv(enrich_df, "./output/13_hdWGCNA/vENDO-M1-13_enrich_df.csv",quote = F, sep = ',')
# look at the results
head(enrich_df)

# make GO term plots:
EnrichrBarPlot(
  seurat_obj,
  outdir = "./output/13_hdWGCNA/enrichr_plots", # name of output directory
  n_terms = 10, # number of enriched terms to show (sometimes more are shown if there are ties)
  plot_size = c(5,7), # width, height of the output .pdfs
  logscale=TRUE # do you want to show the enrichment as a log scale?
)


# get hMEs from seurat object
MEs <- GetMEs(seurat_obj, harmonized=TRUE)
modules <- GetModules(seurat_obj)
mods <- levels(modules$module); mods <- mods[mods != 'grey']

# add hMEs to Seurat meta-data:
seurat_obj@meta.data <- cbind(seurat_obj@meta.data, MEs)

# plot with Seurat's DotPlot function
p <- DotPlot(subset(seurat_obj, subset = Cell_anno_4_abbr == "ENDO"), features=mods, group.by = 'seurat_clusters')

# flip the x/y axes, rotate the axis labels, and change color scheme:
p <- p +
  RotatedAxis() +
  scale_color_gradient2(high='red', mid='grey95', low='blue')

# plot output
png("./output/13_hdWGCNA/07_vEDNO_hdWGCNA_DotPlot.png", 2000,1200,res=300)
p
dev.off()

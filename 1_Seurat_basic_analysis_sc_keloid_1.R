##### test scRNA-seq of keloid #####
##### software by Seurat       #####

# 1. Initial set -------------------------------------------------------------

getwd()
# [1] "/home/rstudio/project/keloid"
rm(list=ls()) #清空所有变量
options(stringsAsFactors = F) #输入数据不自动转换成因子（防止数据格式错误）

## load packages
library(Seurat)
packageVersion("Seurat") #查看软件包的版本, [1] '4.0.1'
library(dplyr) #一个高效处理数据的函数包
library(patchwork) #最强大的拼图包
library(ggplot2)
#查看已经加载的R包
(.packages())

# 修改配色
selCols=c("#8dd3c7","#FFA54F","#bebada","#fb8072","#80b1d3","#2E8B57","#b3de69","#fccde5","#696969","#bc80bd")

selCols=(c("#DCB717","#E2272E","#5EA5C9","#76AB62","#91217F","#fdb462","#EA9014","#5A7FB9","#757C98","#178F3B",
           "#F1A1BF","#33B9C1","#B39BC2","#851B3B","#fb8072","#80b1d3","#b3de69","#fccde5","#d9d9d9","#bc80bd",
           "#9ebcda"))

# 2. Loading data ------------------------------------------------------------

keloid <- Read10X("./data/sc_keloid_1/filtered_feature_bc_matrix")
keloid <- CreateSeuratObject(counts = keloid, project = "keloid_1", min.cells = 3, min.features = 200)

keloid
# An object of class Seurat 
# 19116 features across 5592 samples within 1 assay 
# Active assay: RNA (19116 features, 0 variable features)


# 3. 预处理质控 ----------------------------------------------------------------

keloid[["percent.mt"]] <- PercentageFeatureSet(keloid, pattern = "^MT-")

png("./output/1_QC/1_beforeQC_vlnplot.png",2000,1400,res=300 )
VlnPlot(keloid, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)
dev.off()


plot1 <- FeatureScatter(keloid, feature1 = "nCount_RNA", feature2 = "percent.mt")
plot2 <- FeatureScatter(keloid, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
png("./output/1_QC/2_beforeQC_featureScatter.png",4000,2000,res=300)
plot1 + plot2
dev.off()

# 过滤低质量的细胞
keloid <- subset(keloid, subset = nFeature_RNA > 200 & nFeature_RNA < 5000 & percent.mt < 20)


keloid  <- NormalizeData(keloid)
keloid <- FindVariableFeatures(keloid, selection.method = "vst", nfeatures = 2000)
# Identify the 10 most highly variable genes
top10 <- head(VariableFeatures(keloid), 10)

# plot variable features with and without labels
plot1 <- VariableFeaturePlot(keloid)
plot2 <- LabelPoints(plot = plot1, points = top10, repel = TRUE)

png("./output/1_QC/3_VariableFeaturePlot.png",4500,1600,res=300)
plot1 + plot2
dev.off()

#因为线粒体基因可能影响瘢痕疙瘩的发病，因此不排除其影响
all.genes <- rownames(keloid)
keloid <- ScaleData(keloid, features = all.genes)


# 4. 降维 聚类 ----------------------------------------------------------------
keloid <- RunPCA(keloid, features = VariableFeatures(object = keloid),npcs = 50)
#print(keloid[["pca"]], dims = 1:5, nfeatures = 5)

VizDimLoadings(keloid, dims = 1:2, reduction = "pca")
png("./output/1_QC/4_PCA.png",2500,1800,res=300)
DimPlot(keloid, reduction = "pca")
dev.off()

png("./output/1_QC/5_DimHeatmap.png",2000,6000,res=300)
DimHeatmap(keloid, dims = 1:15, cells = 500, balanced = TRUE)
dev.off()

keloid <- JackStraw(keloid, num.replicate = 100,dims = 50)
keloid <- ScoreJackStraw(keloid, dims = 1:50)

png("./output/1_QC/6_JackStrawPlot.png",2400,1800,res=300)
JackStrawPlot(keloid, dims = 1:50)
dev.off()

png("./output/1_QC/7_ElbowPlot.png",2200,1800,res=300)
ElbowPlot(keloid,ndims = 50)
dev.off()

# 决定取PC=30

# test 1 res=0.5
keloid <- FindNeighbors(keloid, dims = 1:30)
keloid <- FindClusters(keloid, resolution = 0.5,algorithm = 1)
# Number of communities: 9
keloid <- RunUMAP(keloid, dims = 1:30)
png("./output/1_QC/8_umap_res0.5.png",2200,1800,res=300)
DimPlot(keloid, reduction = "umap",label = T,pt.size = 0.8,label.size = 5)
dev.off()

# test2 res=0.8
keloid <- FindClusters(keloid, resolution = 0.8,algorithm = 1)
# Number of communities: 9
keloid <- RunUMAP(keloid, dims = 1:30)
png("./output/1_QC/8_umap_res0.8.png",2200,1800,res=300)
DimPlot(keloid, reduction = "umap",label = T,pt.size = 0.8,label.size = 5)
dev.off()

# test3 res=1
keloid <- FindClusters(keloid, resolution = 1,algorithm = 1)
# Number of communities: 9
keloid <- RunUMAP(keloid, dims = 1:30)
png("./output/1_QC/8_umap_res1.png",2200,1800,res=300)
DimPlot(keloid, reduction = "umap",label = T,pt.size = 0.8,label.size = 5,cols = selCols)
dev.off()

saveRDS(keloid, file = "./output/sc_keloid_1_seurat_unanno.rds")

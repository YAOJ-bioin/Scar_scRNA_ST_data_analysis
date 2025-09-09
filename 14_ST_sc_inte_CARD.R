## 单细胞和空间转录组芯片联合分析

# install devtools if necessary
install.packages('devtools')

# install the CARD package
devtools::install_github('YingMa0107/CARD')

# load package
library(CARD)



# 1. load data ------------------------------------------------------------

#  spatial transcriptomics data
ST_keloid <- Seurat::Load10X_Spatial("./data/ST_keloid/ST_keloid_spaceranger_outs/",
                                     filename = "filtered_feature_bc_matrix.h5",
                                     image = "tissue_lowres_image.png"
                                     ) 

ST_keloid@assays$Spatial$counts[1:4,1:4]

positions <- read.csv("./data/ST_keloid/ST_keloid_spaceranger_outs/spatial/tissue_positions_list.csv", header = FALSE)
coordinates <- positions[, c("V1", "V5", "V6")]
colnames(coordinates) <- c("barcode", "x", "y")  # 重命名列

rownames(coordinates) <- coordinates$barcode
coordinates <- coordinates[, -1]
coordinates <-coordinates[rownames(coordinates) %in% colnames(ST_keloid@assays$Spatial$counts), ]
# 4062个spot
coordinates <- coordinates[colnames(ST_keloid@assays$Spatial$counts), ]
# 必须要顺序一致才可以
all(rownames(coordinates) == colnames(ST_keloid@assays$Spatial$counts))
# [1] TRUE

# scRNA-seq
Idents(data_obj) <- data_obj$scar_type
data_subset <- subset(data_obj, idents =c("Keloid"))

data_subset@assays$RNA@counts[1:4,1:4]
data_subset@meta.data[1:4,1:4]

table(data_subset$scar_type)

# 找到不匹配的条形码
setdiff(colnames(ST_keloid@assays$Spatial$counts), rownames(coordinates))
character(0)

### 生成CARD object
## 先按照细胞大类进行测试






CARD_obj = createCARDObject(
  sc_count =data_subset@assays$RNA@counts,
  sc_meta =data_subset@meta.data,
  spatial_count = ST_keloid@assays$Spatial$counts,
  spatial_location = coordinates,
  ct.varname = "seurat_clusters",
  sample.varname = "sample",
  ct.select = c(0,6,7,9,11,13,19,8,2,3,16,14,17,18,4,5,12,15)
  #ct.select = c("ENDO", "PC", "MYB", "FIB", "IMM", "NEU")
)

BiocManager::install("MuSiC")
BiocManager::install("TOAST")
devtools::install_github('xuranw/MuSiC')
library(MuSiC)
# 解卷积
CARD_obj = CARD_deconvolution(CARD_object = CARD_obj)


print(CARD_obj@Proportion_CARD[1:2,])

p1 <- CARD.visualize.pie(
  proportion = CARD_obj@Proportion_CARD,
  spatial_location = CARD_obj@spatial_location, 
  colors = cluster_colors, 
  radius = 3) ### You can choose radius = NULL or your own radius number

pdf("./output/11_ST_sc_inte/02_CARD_visualize.pie.KE.pdf",5,5)
print(p1)
dev.off()

## select the cell type that we are interested
ct.visualize = c("0","6","7","9","11","13","19","8","2","3","16","14","17","18","4","5","12","15")
## visualize the spatial distribution of the cell type proportion
p2 <- CARD.visualize.prop(
  proportion = CARD_obj@Proportion_CARD,        
  spatial_location = CARD_obj@spatial_location, 
  ct.visualize = ct.visualize,                 ### selected cell types to visualize
  colors = c("lightblue","lightyellow","red"), ### if not provide, we will use the default colors
  NumCols = 5,                                 ### number of columns in the figure panel
  pointSize = 0.6)                             ### point size in ggplot2 scatterplot  
pdf("./output/11_ST_sc_inte/02_CARD_visualize.prop.KE.pdf",3*5,3*4)
print(p2)
dev.off()


p3 = CARD.visualize.prop.2CT(
  proportion = CARD_obj@Proportion_CARD,                             ### Cell type proportion estimated by CARD
  spatial_location = CARD_obj@spatial_location,                      ### spatial location information
  ct2.visualize = c("15","2"),              ### two cell types you want to visualize
  colors = list(c("lightblue","lightyellow","red"),c("lightblue","lightyellow","black")))       ### two color scales                             

pdf("./output/11_ST_sc_inte/02_CARD_visualize.prop.2CT.pdf",5,5)
print(p3)
dev.off()

p4 <- CARD.visualize.Cor(CARD_obj@Proportion_CARD,colors = NULL) # if not provide, we will use the default colors

pdf("./output/11_ST_sc_inte/02_CARD_visualize.Cor.pdf",6,6)
print(p4)
dev.off()

saveRDS(CARD_obj, "./output/11_ST_sc_inte/02_Ke_CARD_obj_dev_clusters.rds")

# 根据cell type 重新解卷积 -------------------------------------------------------

CARD_obj = createCARDObject(
  sc_count =data_subset@assays$RNA@counts,
  sc_meta =data_subset@meta.data,
  spatial_count = ST_keloid@assays$Spatial$counts,
  spatial_location = coordinates,
  ct.varname = "Cell_anno_4_abbr",
  sample.varname = "sample",
 # ct.select = c(0,6,7,9,11,13,19,8,2,3,16,14,17,18,4,5,12,15)
  ct.select = c("ENDO", "PC", "MYB", "FIB", "IMM", "NEU","KRT","MELA")
)

# BiocManager::install("MuSiC")
# BiocManager::install("TOAST")
# devtools::install_github('xuranw/MuSiC')
library(MuSiC)
# 解卷积
CARD_obj = CARD_deconvolution(CARD_object = CARD_obj)




# 可视化cell type 解卷积结果 ------------------------------------------------------

p1 <- CARD.visualize.pie(
  proportion = CARD_obj@Proportion_CARD,
  spatial_location = CARD_obj@spatial_location, 
  colors = celltype_colors, 
  radius = 5) ### You can choose radius = NULL or your own radius number

pdf("./output/11_ST_sc_inte/02_CARD_visualize.pie.KE_cellType.pdf",5,5)
print(p1)
dev.off()

## select the cell type that we are interested
ct.visualize = c("ENDO", "PC", "MYB", "FIB", "IMM", "NEU","KRT","MELA")
## visualize the spatial distribution of the cell type proportion
p2 <- CARD.visualize.prop(
  proportion = CARD_obj@Proportion_CARD,        
  spatial_location = CARD_obj@spatial_location, 
  ct.visualize = ct.visualize,                 ### selected cell types to visualize
  colors = c("lightblue","lightyellow","red"), ### if not provide, we will use the default colors
  NumCols = 4,                                 ### number of columns in the figure panel
  pointSize = 0.6)                             ### point size in ggplot2 scatterplot  
pdf("./output/11_ST_sc_inte/03_CARD_visualize.prop.KE_celltype.pdf",3*5,3*4)
print(p2)
dev.off()

png("./output/11_ST_sc_inte/03_CARD_visualize.prop.KE_celltype.png",900*4, 900*2,res=300)
print(p2)
dev.off()


p3 = CARD.visualize.prop.2CT(
  proportion = CARD_obj@Proportion_CARD,                             ### Cell type proportion estimated by CARD
  spatial_location = CARD_obj@spatial_location,                      ### spatial location information
  ct2.visualize = c("FIB","NEU"),              ### two cell types you want to visualize
  colors = list(c("lightblue","lightyellow","red"),c("lightblue","lightyellow","black")))       ### two color scales                             

pdf("./output/11_ST_sc_inte/03_CARD_visualize.prop.2CT_FIB_NEU.pdf",5,5)
print(p3)
dev.off()

png("./output/11_ST_sc_inte/03_CARD_visualize.prop.2CT_FIB_NEU.png",3000, 00,res=300)
print(p3)
dev.off()

p3 = CARD.visualize.prop.2CT(
  proportion = CARD_obj@Proportion_CARD,                             ### Cell type proportion estimated by CARD
  spatial_location = CARD_obj@spatial_location,                      ### spatial location information
  ct2.visualize = c("IMM","NEU"),              ### two cell types you want to visualize
  colors = list(c("lightblue","lightyellow","red"),c("lightblue","lightyellow","black")))       ### two color scales                             

png("./output/11_ST_sc_inte/03_CARD_visualize.prop.2CT_IMM_NEU.png",3000, 2200,res=300)
print(p3)
dev.off()


p3 = CARD.visualize.prop.2CT(
  proportion = CARD_obj@Proportion_CARD,                             ### Cell type proportion estimated by CARD
  spatial_location = CARD_obj@spatial_location,                      ### spatial location information
  ct2.visualize = c("ENDO","KRT"),              ### two cell types you want to visualize
  colors = list(c("lightblue","lightyellow","red"),c("lightblue","lightyellow","black")))       ### two color scales                             

png("./output/11_ST_sc_inte/03_CARD_visualize.prop.2CT_ENDO_KRT.png",3000, 2200,res=300)
print(p3)
dev.off()



p4 <- CARD.visualize.Cor(CARD_obj@Proportion_CARD,colors = NULL) # if not provide, we will use the default colors

pdf("./output/11_ST_sc_inte/03_CARD_visualize.Cor_cellType.pdf",6,6)
print(p4)
dev.off()

png("./output/11_ST_sc_inte/03_CARD_visualize.Cor_cellType.png",2000,2000,res=300)
print(p4)
dev.off()





# 对新网格化空间位置的插补 ------------------------------------------------------------

CARD_obj = CARD.imputation(CARD_obj,NumGrids = 2000,ineibor = 10,exclude = NULL)

location_imputation = cbind.data.frame(x=as.numeric(sapply(strsplit(rownames(CARD_obj@refined_prop),split="x"),"[",1)),
                                       y=as.numeric(sapply(strsplit(rownames(CARD_obj@refined_prop),split="x"),"[",2)))
rownames(location_imputation) = rownames(CARD_obj@refined_prop)
library(ggplot2)
p5 <- ggplot(location_imputation, 
             aes(x = x, y = y)) + geom_point(shape=22,color = "#7dc7f5")+
  theme(plot.margin = margin(0.1, 0.1, 0.1, 0.1, "cm"),
        legend.position="bottom",
        panel.background = element_blank(),
        plot.background = element_blank(),
        panel.border = element_rect(colour = "grey89", fill=NA, size=0.5))

pdf("./output/11_ST_sc_inte/03_CARD_location_imputation_KecellType.pdf",6,4)
print(p5)
dev.off()




p6 <- CARD.visualize.prop(
  proportion = CARD_obj@refined_prop,                         
  spatial_location = location_imputation,            
  ct.visualize = ct.visualize,                    
  colors = c("lightblue","lightyellow","red"), 
  pointSize = 1,
  NumCols = 4) 

pdf("./output/11_ST_sc_inte/03_CARD_location_imputation_KecellType_visualize.prop.pdf",5*4,4*2)
print(p6)
dev.off()

png("./output/11_ST_sc_inte/03_CARD_location_imputation_KecellType_visualize.prop.png",1000*4,800*2,res=300)
print(p6)
dev.off()

gene_Fig1B <- c("LYZ","CD3D",
                "NRXN1","TPSAB1",
                "COL3A1","PECAM1",
                "CCL21","RGS5",
                "MYH11","MKI67",
                "KRTDAP","KRT15"
)
gene_FigS1 <- c("HLA-DRA","GZMA",
                "PTPRC","TYR",
                "CDH19","KRT5",
                "KRT1",
                "KRT14","COL1A1",
                "ACTA2","RGS5",
                
                "DLGAP5")


genes <-c(gene_Fig1B , gene_FigS1)

setdiff(genes,rownames(CARD_obj@refined_expression))

p7 <- CARD.visualize.gene(
  spatial_expression = CARD_obj@refined_expression,
  spatial_location = location_imputation,
  gene.visualize = intersect(genes,rownames(CARD_obj@refined_expression)),
  colors = NULL,
  NumCols = 6)

pdf("./output/11_ST_sc_inte/03_CARD_location_imputation_KecellType_CARD.visualize.gene.pdf",5*6,4*2)
print(p7)
dev.off()



png("./output/11_ST_sc_inte/03_CARD_location_imputation_KecellType_CARD.visualize.gene.png",1000*6,1000*2,res=300)
print(p7)
dev.off()

saveRDS(CARD_obj,"./output/11_ST_sc_inte/CARD.obj_KE_celltype.rds")


# 2. ST cellchat 验证 -------------------------------------------------------

CARD_obj <- readRDS("./output/11_ST_sc_inte/CARD.obj_Hyper_cell_type.rds")

pdf("./output/11_ST_sc_inte/11_ITGA6_Ke_exp.pdf", 4,4)
CARD.visualize.gene(
  spatial_expression = CARD_obj@refined_expression,
  spatial_location = location_imputation,
  gene.visualize = "ITGA6",
  colors = NULL,
  NumCols = 1)
dev.off()


FeaturePlot(data_obj, features = "NLGN2")
DotPlot(data_obj,features ="NLGN2",group.by = "")


FeaturePlot(data_obj, features = "ITGA6")
DotPlot(data_obj,features ="ITGA6",group.by = "Cell_anno_4_abbr")





# 15 ST_sc_inte_Hyper

# load package
library(CARD)

# 1. load data ------------------------------------------------------------

#  spatial transcriptomics data
ST_hyper <- Seurat::Load10X_Spatial("./data/ST_hyper/HT2021-17987-8_QC_report_2022-05-29/HT2021-17987_QC_report_2022-05-29/scar_3_1/outs/",
                                     filename = "filtered_feature_bc_matrix.h5",
                                     image = "tissue_lowres_image.png"
) 

ST_hyper@assays$Spatial$counts[1:4,1:4]
dim(ST_hyper@assays$Spatial$counts)
# [1] 36601  1981


positions <- read.csv("./data/ST_hyper/HT2021-17987-8_QC_report_2022-05-29/HT2021-17987_QC_report_2022-05-29/scar_3_1/outs/spatial/tissue_positions_list.csv", header = FALSE)
coordinates <- positions[, c("V1", "V5", "V6")]
colnames(coordinates) <- c("barcode", "x", "y")  # 重命名列

rownames(coordinates) <- coordinates$barcode
coordinates <- coordinates[, -1]
coordinates <-coordinates[rownames(coordinates) %in% colnames(ST_hyper@assays$Spatial$counts), ]
# 1981 个spot
coordinates <- coordinates[colnames(ST_hyper@assays$Spatial$counts), ]
# 必须要顺序一致才可以
all(rownames(coordinates) == colnames(ST_hyper@assays$Spatial$counts))
# [1] TRUE

# scRNA-seq
Idents(data_obj) <- data_obj$scar_type
data_subset <- subset(data_obj, idents =c("Hypertrophic scar"))

data_subset@assays$RNA@counts[1:4,1:4]
data_subset@meta.data[1:4,1:4]

table(data_subset$scar_type)

# 找到不匹配的条形码
setdiff(colnames(ST_hyper@assays$Spatial$counts), rownames(coordinates))
# character(0)



# 构建CARD对象 ----------------------------------------------------------------


CARD_obj = createCARDObject(
  sc_count =data_subset@assays$RNA@counts,
  sc_meta =data_subset@meta.data,
  spatial_count = ST_hyper@assays$Spatial$counts,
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



# 可视化 ---------------------------------------------------------------------

p1 <- CARD.visualize.pie(
  proportion = CARD_obj@Proportion_CARD,
  spatial_location = CARD_obj@spatial_location, 
  colors = celltype_colors, 
  radius = 5) ### You can choose radius = NULL or your own radius number

pdf("./output/11_ST_sc_inte/04_CARD_visualize.pie.hyper_cellType.pdf",5,5)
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


p2 <- CARD.visualize.prop(
  proportion = CARD_obj@Proportion_CARD,        
  spatial_location = CARD_obj@spatial_location, 
  ct.visualize = ct.visualize,                 ### selected cell types to visualize
  colors = colorRampPalette(c("#3288BD", "orange", "#D53E4F"))(50), ### if not provide, we will use the default colors
  NumCols = 4,                                 ### number of columns in the figure panel
  pointSize = 0.6)                             ### point size in ggplot2 scatterplot  

pdf("./output/11_ST_sc_inte/04_CARD_visualize.prop.hyper_celltype.pdf",3*5,3*4)
print(p2)
dev.off()

png("./output/11_ST_sc_inte/04_CARD_visualize.prop.hyper_celltype.png",900*4, 900*2,res=300)
print(p2)
dev.off()


p4 <- CARD.visualize.Cor(CARD_obj@Proportion_CARD,colors = NULL) # if not provide, we will use the default colors

pdf("./output/11_ST_sc_inte/05_CARD_visualize.Cor_Hyper_cellType.pdf",6,6)
print(p4)
dev.off()

png("./output/11_ST_sc_inte/05_CARD_visualize.Cor_Hyper_cellType.png",2000,2000,res=300)
print(p4)
dev.off()



p3 = CARD.visualize.prop.2CT(
  proportion = CARD_obj@Proportion_CARD,                             ### Cell type proportion estimated by CARD
  spatial_location = CARD_obj@spatial_location,                      ### spatial location information
  ct2.visualize = c("ENDO","IMM"),              ### two cell types you want to visualize
  colors = list(c("lightblue","lightyellow","red"),c("lightblue","lightyellow","black")))       ### two color scales                             

png("./output/11_ST_sc_inte/05_CARD_visualize_hyper.prop.2CT_ENDO_IMM.png",3000, 2200,res=300)
print(p3)
dev.off()



p3 = CARD.visualize.prop.2CT(
  proportion = CARD_obj@Proportion_CARD,                             ### Cell type proportion estimated by CARD
  spatial_location = CARD_obj@spatial_location,                      ### spatial location information
  ct2.visualize = c("NEU","FIB"),              ### two cell types you want to visualize
  colors = list(c("lightblue","lightyellow","red"),c("lightblue","lightyellow","black")))       ### two color scales                             

png("./output/11_ST_sc_inte/05_CARD_visualize_hyper.prop.2CT_FIB_NEU.png",3000, 2200,res=300)
print(p3)
dev.off()




# 对新网格化空间位置的插补 ------------------------------------------------------------

CARD_obj = CARD.imputation(CARD_obj,NumGrids = 4000,ineibor = 20,exclude = NULL)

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

pdf("./output/11_ST_sc_inte/05_CARD_location_imputation_Hyoer_cellType.pdf",6,4)
print(p5)
dev.off()


p6 <- CARD.visualize.prop(
  proportion = CARD_obj@refined_prop,                         
  spatial_location = location_imputation,            
  ct.visualize = ct.visualize,                    
  colors = c("lightblue","orange","red"), 
  pointSize = 1,
  NumCols = 4) 

pdf("./output/11_ST_sc_inte/05_CARD_location_imputation_Hyper_cellType_visualize.prop.pdf",5*4,4*2)
print(p6)
dev.off()

p4 <- CARD.visualize.Cor(CARD_obj@refined_prop,colors = NULL) # if not provide, we will use the default colors

pdf("./output/11_ST_sc_inte/05_CARD_visualize.Cor_Hyper_cellType_refined_prop.pdf",6,6)
print(p4)
dev.off()


p7 <- CARD.visualize.gene(
  spatial_expression = CARD_obj@refined_expression,
  spatial_location = location_imputation,
  gene.visualize = intersect(genes,rownames(CARD_obj@refined_expression)),
  colors = NULL,
  NumCols = 6)

pdf("./output/11_ST_sc_inte/05_CARD_location_imputation_hyper_cellType_CARD.visualize.gene.pdf",5*6,4*2)
print(p7)
dev.off()


saveRDS(CARD_obj,"./output/11_ST_sc_inte/CARD.obj_Hyper_cell_type.rds")


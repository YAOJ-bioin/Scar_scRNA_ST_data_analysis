# 6_SpaTalk_hypertrophic_scar

library(Seurat)
library(SpaTalk)
library(dplyr)
library(patchwork)

rm(list=ls()) #清空所有变量
options(stringsAsFactors = F) #输入数据不自动转换成因子（防止数据格式错误）

getwd()

selCols=(c("#DCB717","#E2272E","#5EA5C9","#76AB62","#91217F","#fdb462","#EA9014","#5A7FB9","#757C98","#178F3B",
           "#F1A1BF","#33B9C1","#B39BC2","#851B3B","#fb8072","#80b1d3","#b3de69","#fccde5","#d9d9d9","#bc80bd",
           "#9ebcda","#5d65d9"))

featurePlotCols=c("lightgrey","lightgrey","lightgrey","#ffffcc","#ffeda0","#fed976","#feb24c","#fd8d3c","#fc4e2a","#e31a1c","#bd0026","#800026","#800026")
data_list=list()


# load data

## load scRNA-seq ref.
data_obj <- readRDS("./data/Integration_0427_seurat_annotated_subset_hyper.rds")
png("./output/7_SpaTalk-scar_cell_communitation/1_integrated_sc_hyper_umap.png",2600,1800,res=300)
DimPlot(data_obj,cols = selCols)
dev.off()

sc_data <- data_obj@assays$RNA@counts
dim(sc_data)
# [1] 31501 17915

sc_meta <- data_obj@meta.data
## load spot ST data (hypertrophic scar)

ST <- Seurat::Load10X_Spatial("./data/ST_hyper/HT2021-17987-8_QC_report_2022-05-29/HT2021-17987_QC_report_2022-05-29/scar_3_1/outs/")

st_data <- ST@assays$Spatial@counts
dim(st_data)
# [1] 36601  1981

st_meta <- ST@images$slice1@coordinates
st_meta[["spot"]] <- rownames(st_meta)
st_meta <- select(st_meta,spot,row,col)
st_meta <- rename(st_meta,x=row,y=col)



# revise gene symbols according to the NCNI gene symbols
st_data_2 <- rev_gene(data = as.matrix(st_data),
                         data_type = "count",
                         species = "Human",
                         geneinfo = geneinfo)
dim(st_data_2)
st_data_2==st_data
sc_data_2 <- rev_gene(data = as.matrix(sc_data),
                    data_type = "count",
                    species = "Human",
                    geneinfo = geneinfo)

dim(sc_data_2)
# [1] 19154 17915
# create SpaTalk data
obj <- createSpaTalk(st_data = as.matrix(st_data_2),
                     st_meta = st_meta[, c(1,2,3)],
                     species = "Human",
                     if_st_is_sc = F,
                     spot_max_cell = 20)


## Step1:细胞解卷积
obj <- dec_celltype(object = obj,
                    sc_data = sc_data_2,
                    sc_celltype = as.character(sc_meta$Compartment))











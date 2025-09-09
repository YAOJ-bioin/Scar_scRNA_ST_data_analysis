## 使用cellchat,对FIB和NEU亚群进行细胞通讯分析

## 初始设置
library(Seurat)
library(dplyr)
library(SeuratData)
library(patchwork) #最强大的拼图包
library(ggplot2)
library(CellChat)
library(ggalluvial)
library(svglite)
rm(list=ls()) #清空所有变量
options(stringsAsFactors = F) #输入数据不自动转换成因子（防止数据格式错误）

selCols=(c("#DCB717","#E2272E","#5EA5C9","#76AB62","#91217F","#fdb462","#EA9014","#5A7FB9","#757C98","#178F3B",
           "#F1A1BF","#33B9C1","#B39BC2","#851B3B","#fb8072","#80b1d3","#b3de69","#fccde5","#d9d9d9","#bc80bd",
           "#9ebcda","#5d65d9"))

featurePlotCols=c("lightgrey","lightgrey","lightgrey","#ffffcc","#ffeda0","#fed976","#feb24c","#fd8d3c","#fc4e2a","#e31a1c","#bd0026","#800026","#800026")

# 1. load data  -----------------------------------------------------------

data_obj <- readRDS("./data/Integration_0427_seurat_annotated.rds")

DimPlot(data_obj,cols = selCols)
# split by scar_type
table(data_obj$scar_type)
table(data_obj$Cell_anno_2)


# 设置你想要提取的子集的条件
subset_condition <- c("4-Fibroblasts","6-Fibroblasts","7-Fibroblasts","13-Fibroblasts","14-Neural cells")

# 使用 Subset 函数来提取子集
subset_data <- subset(data_obj, subset = Cell_anno_2 %in% subset_condition)


data_list <- SplitObject(subset_data,split.by = "scar_type")


## 1.2 创建并处理CellChat_skin 对象------------
cellchat_skin <- createCellChat(object = data_list$`Healthy skin`@assays$SCT@data,meta = data_list$`Healthy skin`@meta.data, group.by = "Cell_anno_2" )
cellchat_skin@idents <- droplevels(cellchat_skin@idents)

cellchat <- cellchat_skin
# 处理一下CellChatDB
cellchat@DB <-CellChatDB.human 

# 预处理
cellchat <- subsetData(cellchat) # subset the expression data of signaling genes for saving computation cost
#future::plan("multiprocess", workers = 4) # do parallel  这里似乎有一些bug，在Linux上居然不行。de了它。
cellchat <- identifyOverExpressedGenes(cellchat) # 相当于suerat中的FindAllMarkers
cellchat <- identifyOverExpressedInteractions(cellchat)
cellchat <- projectData(cellchat, PPI.human)  #储存上一步的结果到cellchat@LR$LRsig

# 推断配体-受体水平细胞通讯网络
cellchat <- computeCommunProb(cellchat) 
# mycomputeCommunProb <-edit(computeCommunProb)  # computeCommunProb内部似乎有一些bug，同一套数据在window10上没事，到了Linux上有报错。发现是computeExpr_antagonist这个函数有问题，(matrix(1, nrow = 1, ncol = length((group))))，中应为(matrix(1, nrow = 1, ncol = length(unique(group))))？ 不然矩阵返回的不对。de了它。
# environment(mycomputeCommunProb) <- environment(computeCommunProb)
#cellchat <- mycomputeCommunProb(cellchat)  # 这儿是我de过的。
cellchat <- filterCommunication(cellchat, min.cells = 3)
df.net <- subsetCommunication(cellchat)
write.csv(df.net, "./output/8_FIB_NEU_cellchat/FIB-NEU_cellchat_outs_skin.csv",quote = F,sep = ',')

#我们可以通过计算链路的数量或汇总通信概率来计算细胞间的聚合通信网络
cellchat <- computeCommunProbPathway(cellchat)
df.netp <- subsetCommunication(cellchat,slot.name = "net.P")
write.csv(df.netp,"./output/8_FIB_NEU_cellchat/FIB-NEU_cellchat_net_pathway_skin.csv",quote = F)

# 统计分析部分已经完成
saveRDS(cellchat, "./output/8_FIB_NEU_cellchat/FIB-NEU_skin_cellchat_result_1204.rds")

cellchat_skin <- cellchat





## 1.3 创建病处理CellChat_Keloid ------------------------------------------------

# 创建CellChat_ke 对象
cellchat_ke <- createCellChat(object = data_list$Keloid@assays$SCT@data,
                              meta = data_list$Keloid@meta.data, 
                              group.by = "Cell_anno_2" )
cellchat_ke@idents <-droplevels(cellchat_ke@idents) 
cellchat_ke
# An object of class CellChat created from a single dataset 
#  27530 genes.
#  2042 cells.

cellchat <- cellchat_ke
# 处理一下CellChatDB
cellchat@DB <-CellChatDB.human 

# 预处理
cellchat <- subsetData(cellchat) # subset the expression data of signaling genes for saving computation cost
#future::plan("multiprocess", workers = 4) # do parallel  这里似乎有一些bug，在Linux上居然不行。de了它。
cellchat <- identifyOverExpressedGenes(cellchat) # 相当于suerat中的FindAllMarkers
cellchat <- identifyOverExpressedInteractions(cellchat)
cellchat <- projectData(cellchat, PPI.human)  #储存上一步的结果到cellchat@LR$LRsig

# 推断配体-受体水平细胞通讯网络
cellchat <- computeCommunProb(cellchat) 


cellchat <- filterCommunication(cellchat, min.cells = 10)
df.net <- subsetCommunication(cellchat)
write.csv(df.net, "./output/8_FIB_NEU_cellchat/FIB-NEU_cellchat_outs_keloid.csv",quote = F,sep = ',')

#我们可以通过计算链路的数量或汇总通信概率来计算细胞间的聚合通信网络
cellchat <- computeCommunProbPathway(cellchat)
df.netp <- subsetCommunication(cellchat,slot.name = "net.P")
write.csv(df.netp,"./output/8_FIB_NEU_cellchat/FIB-NEU_cellchat_net_pathway_keloid.csv",quote = F)

# 统计分析部分已经完成
saveRDS(cellchat, "./output/8_FIB_NEU_cellchat/FIB-NEU_keloid_cellchat_result_1204.rds")

cellchat_ke <- cellchat


# 2. 开始 单个处理样本的 cellchat分析 ------------------------------------------------


# 统计细胞和细胞之间通信的数量（有多少个配体-受体对）和强度（概率）
cellchat_ke <- aggregateNet(cellchat_ke)
cellchat_skin <- aggregateNet(cellchat_skin)


# 计算每种细胞各有多少个


## 2.1单个样本的强度可视化 --------------------------------------------------------------
groupSize <- as.numeric(table(cellchat_ke@idents))

png("./output/8_FIB_NEU_cellchat/ke_cellchat_interaction_all.png",3000, 2000,res=300)
par(mfrow = c(1,2), xpd=TRUE)
netVisual_circle(cellchat_ke@net$count, vertex.weight = groupSize, weight.scale = T, label.edge= F, title.name = "Number of interactions")
netVisual_circle(cellchat_ke@net$weight, vertex.weight = groupSize, weight.scale = T, label.edge= F, title.name = "Interaction weights/strength")
dev.off()


png("./output/8_FIB_NEU_cellchat/ke_cellchat_interaction_number.png",2000, 2000,res=300)
netVisual_circle(cellchat_ke@net$count, vertex.weight = groupSize, weight.scale = T,label.edge = F,
                 title.name = "Number of interactions") # 互作数量
dev.off()

png("./output/8_FIB_NEU_cellchat/ke_cellchat_interaction_strength.png",2000, 2000,res=300)
#par(mfrow =c(1,2),xpd=T)
netVisual_circle(cellchat_ke@net$weight, vertex.weight = groupSize, weight.scale = T,label.edge = F,
                 title.name = "Interaction weights/strength") # 互作强度
dev.off()


mat <- cellchat_ke@net$weight
pdf("./output/8_FIB_NEU_cellchat/ke_cellchat_netVisual_diffInteraction_weight.pdf",width =7,height = 5)
par(mfrow = c(2,3), xpd=TRUE)
for (i in 1:nrow(mat)) {
  mat2 <- matrix(0, nrow = nrow(mat), ncol = ncol(mat), dimnames = dimnames(mat))
  mat2[i, ] <- mat[i, ]
  netVisual_circle(mat2, vertex.weight = groupSize, weight.scale = T, edge.weight.max = max(mat), title.name = rownames(mat)[i])
}
dev.off()


## 查看一下keloid中比较强的都是哪些信号？
cellchat_ke@netP$pathways
# [1] "COLLAGEN"  "MK"        "PTN"       "LAMININ"   "FN1"       "THBS"      "CD99"      "PERIOSTIN" "ANGPTL"   
# [10] "FGF"       "APP"       "CXCL"      "CADM"      "PROS"      "GAS"       "PDGF"      "VISFATIN"  "SELE"     
# [19] "TWEAK"     "CCL"       "HSPG"      "NEGR"      "MPZ"       "EGF"       "TENASCIN"  "L1CAM"     "NOTCH"    
# [28] "NRXN"      "CD46"      "IGF"       "EPHB"      "SEMA4"     "NRG"       "AGRN"      "CDH" 


pathways.show <- "COLLAGEN"
# netVisual_aggregate(cellchat, signaling = pathways.show,  vertex.receiver = vertex.receiver, vertex.size = groupSize)   # 原函数

## 看具体细胞通讯信号
for(pathway.show in cellchat_ke@netP$pathways ){
  pdf(paste0("./output/8_FIB_NEU_cellchat/03_",pathway.show,"_signaling_pathway_ke_FIB_NEU.pdf"),width = 6,height = 6)
  netVisual_aggregate(cellchat_ke, signaling = pathway.show,  vertex.receiver = vertex.receiver, vertex.size = groupSize)
  dev.off()
}


## 针对单条通讯信号
png("./output/8_FIB_NEU_cellchat/LAMININ_etAnalysis_contribution.png",1500,1500,res=300)
netAnalysis_contribution(cellchat, signaling = "LAMININ")
dev.off()

png("./output/8_FIB_NEU_cellchat/LAMININ_gene_expression.png",1300,2400,res=300)
plotGeneExpression(cellchat_ke, signaling = "LAMININ")
dev.off()

pairLR.LAMININ <- extractEnrichedLR(cellchat, signaling = "LAMININ", geneLR.return = FALSE)
netVisual_individual(cellchat, signaling =  "LAMININ", pairLR.use = pairLR.LAMININ[8,], layout = "circle")

png("./output/8_FIB_NEU_cellchat/NRXN_gene_expression.png",1500,1000,res=300)
plotGeneExpression(cellchat_ke, signaling = "NRXN")
dev.off()

pairLR.NRXN<- extractEnrichedLR(cellchat, signaling = "NRXN", geneLR.return = FALSE)

png("./output/8_FIB_NEU_cellchat/NRXN_netVisual_individual.png",1500,1500,res=300)
netVisual_individual(cellchat_ke, signaling =  "NRXN", pairLR.use = pairLR.NRXN[1,], layout = "chord")
dev.off()



## 2.2 识别细胞的信号转导作用（例如，显性发送者、接收者） 组以及主要贡献信号 ---------------------------------
cellchat_ke <- netAnalysis_computeCentrality(cellchat_ke, slot.name = "netP") # the slot 'netP' means the inferred intercellular communication network of signaling pathways

netAnalysis_signalingRole_network(cellchat_ke, 
                                  signaling = pathways.show, 
                                  width = 8, height = 2.5,
                                  font.size = 10)

png("./output/8_FIB_NEU_cellchat/netAnalysis_signalingRole_scatter.png",1000,1000,res=300)
netAnalysis_signalingRole_scatter(cellchat_ke)
dev.off()

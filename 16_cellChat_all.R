## CellChat
devtools::install_github("immunogenomics/presto")
devtools::install_github("jinworks/CellChat")

library(CellChat)



# 构建cellchat 对象 -----------------------------------------------------------
Idents(data_obj) <- data_obj$scar_type
data_subset <- subset(data_obj, idents =c("Normal scar"))
data_subset$samples <- data_subset$sample
cellchat <- createCellChat(object = data_subset, 
                           group.by = "Cell_anno_4_abbr", assay = "RNA")

cellchat
# 设置受配体库 ------------------------------------------------------------------


CellChatDB <- CellChatDB.human # use CellChatDB.mouse if running on mouse data
showDatabaseCategory(CellChatDB)
cellchat@DB <- CellChatDB

## 预处理
# subset the expression data of signaling genes for saving computation cost
library(dplyr)
cellchat <- subsetData(cellchat) # This step is necessary even if using the whole database
future::plan("multisession", workers = 4) # do parallel
cellchat <- identifyOverExpressedGenes(cellchat)
cellchat <- identifyOverExpressedInteractions(cellchat)
#> The number of highly variable ligand-receptor pairs used for signaling inference is 692

execution.time = Sys.time() - ptm
print(as.numeric(execution.time, units = "secs"))
#> [1] 13.20763
# project gene expression data onto PPI (Optional: when running it, USER should set `raw.use = FALSE` in the function `computeCommunProb()` in order to use the projected data)
# cellchat <- projectData(cellchat, PPI.human)





# 2. 细胞通讯网络推理 -------------------------------------------------------------

ptm = Sys.time()
# 设置更大的 maxSize，比如 2GB
options(future.globals.maxSize = 4 * 1024^3)  # 2 GB
cellchat <- computeCommunProb(cellchat, type = "triMean")
#> triMean is used for calculating the average gene expression per cell group.
#> 
cellchat <- filterCommunication(cellchat, min.cells = 10) 

# 细胞通路水平推断细胞通讯
cellchat <- computeCommunProbPathway(cellchat)

# 计算聚合水平的细胞通讯
cellchat <- aggregateNet(cellchat)


# 可视化聚合水平的细胞通讯
groupSize <- as.numeric(table(cellchat@idents))
par(mfrow = c(1,2), xpd=TRUE)
pdf("./output/12_Cellchat2_sc/01_netVisual_circle_NScar.pdf",8,6)
netVisual_circle(cellchat@net$count, vertex.weight = groupSize, weight.scale = T, label.edge= F, title.name = "Number of interactions")
netVisual_circle(cellchat@net$weight, vertex.weight = groupSize, weight.scale = T, label.edge= F, title.name = "Interaction weights/strength")
dev.off()




mat <- cellchat@net$weight
par(mfrow = c(3,4), xpd=TRUE)
for (i in 1:nrow(mat)) {
  mat2 <- matrix(0, nrow = nrow(mat), ncol = ncol(mat), dimnames = dimnames(mat))
  mat2[i, ] <- mat[i, ]
  netVisual_circle(mat2, vertex.weight = groupSize, weight.scale = T, edge.weight.max = max(mat), title.name = rownames(mat)[i])
}


saveRDS(cellchat, file = "./output/12_Cellchat2_sc/cellchat_sc_NScar.rds")



# 准备Hyper和keloid的cellchat对象 -----------------------------------------------

Idents(data_obj) <- data_obj$scar_type
data_subset <- subset(data_obj, idents =c("Hypertrophic scar"))
table(data_subset$scar_type)
data_subset$samples <- data_subset$sample
cellchat <- createCellChat(object = data_subset, 
                           group.by = "Cell_anno_4_abbr", assay = "RNA")

cellchat
# 设置受配体库 ------------------------------------------------------------------


CellChatDB <- CellChatDB.human # use CellChatDB.mouse if running on mouse data
showDatabaseCategory(CellChatDB)
cellchat@DB <- CellChatDB

## 预处理
# subset the expression data of signaling genes for saving computation cost
library(dplyr)
cellchat <- subsetData(cellchat) # This step is necessary even if using the whole database
future::plan("multisession", workers = 4) # do parallel
cellchat <- identifyOverExpressedGenes(cellchat)
cellchat <- identifyOverExpressedInteractions(cellchat)
#> The number of highly variable ligand-receptor pairs used for signaling inference is 692

execution.time = Sys.time() - ptm
print(as.numeric(execution.time, units = "secs"))
#> [1] 13.20763
# project gene expression data onto PPI (Optional: when running it, USER should set `raw.use = FALSE` in the function `computeCommunProb()` in order to use the projected data)
# cellchat <- projectData(cellchat, PPI.human)





# 2. 细胞通讯网络推理 -------------------------------------------------------------

ptm = Sys.time()
# 设置更大的 maxSize，比如 2GB
options(future.globals.maxSize = 4 * 1024^3)  # 2 GB
cellchat <- computeCommunProb(cellchat, type = "triMean")
#> triMean is used for calculating the average gene expression per cell group.
#> 
cellchat <- filterCommunication(cellchat, min.cells = 10) 

# 细胞通路水平推断细胞通讯
cellchat <- computeCommunProbPathway(cellchat)

# 计算聚合水平的细胞通讯
cellchat <- aggregateNet(cellchat)


saveRDS(cellchat, "./output/12_Cellchat2_sc/cellchat_sc_Hyper.rds")




# keloid_sc ---------------------------------------------------------------

Idents(data_obj) <- data_obj$scar_type
data_subset <- subset(data_obj, idents =c("Keloid"))
table(data_subset$scar_type)
data_subset$samples <- data_subset$sample
cellchat <- createCellChat(object = data_subset, 
                           group.by = "Cell_anno_4_abbr", assay = "RNA")

cellchat
# 设置受配体库 ------------------------------------------------------------------


CellChatDB <- CellChatDB.human # use CellChatDB.mouse if running on mouse data
showDatabaseCategory(CellChatDB)
cellchat@DB <- CellChatDB

## 预处理
# subset the expression data of signaling genes for saving computation cost
library(dplyr)
cellchat <- subsetData(cellchat) # This step is necessary even if using the whole database
future::plan("multisession", workers = 4) # do parallel
cellchat <- identifyOverExpressedGenes(cellchat)
cellchat <- identifyOverExpressedInteractions(cellchat)
#> The number of highly variable ligand-receptor pairs used for signaling inference is 692

execution.time = Sys.time() - ptm
print(as.numeric(execution.time, units = "secs"))
#> [1] 13.20763
# project gene expression data onto PPI (Optional: when running it, USER should set `raw.use = FALSE` in the function `computeCommunProb()` in order to use the projected data)
# cellchat <- projectData(cellchat, PPI.human)





# 2. 细胞通讯网络推理 -------------------------------------------------------------

ptm = Sys.time()
# 设置更大的 maxSize，比如 2GB
options(future.globals.maxSize = 4 * 1024^3)  # 2 GB
cellchat <- computeCommunProb(cellchat, type = "triMean")
#> triMean is used for calculating the average gene expression per cell group.
#> 
cellchat <- filterCommunication(cellchat, min.cells = 10) 

# 细胞通路水平推断细胞通讯
cellchat <- computeCommunProbPathway(cellchat)

# 计算聚合水平的细胞通讯
cellchat <- aggregateNet(cellchat)


saveRDS(cellchat, "./output/12_Cellchat2_sc/cellchat_sc_Keloid.rds")



# 3. 整合多个样本进行cellChat综合分析 -------------------------------------------------
cellchat.Hyper <- readRDS("./output/12_Cellchat2_sc/cellchat_sc_Hyper.rds")
cellchat.Ke <- readRDS("./output/12_Cellchat2_sc/cellchat_sc_Keloid.rds")
cellchat.Ns <- readRDS("./output/12_Cellchat2_sc/cellchat_sc_NScar.rds")
object.list <- list(Hyper=cellchat.Hyper, 
                    Ke = cellchat.Ke, 
                    NScar = cellchat.Ns)
cellchat <- mergeCellChat(object.list, add.names = names(object.list))
cellchat


gg1 <- compareInteractions(cellchat, show.legend = F, 
                           group = c(1,2,3),
                           color.use = c("#fcbb64", "#ad80ff", "#48c292"))

gg2 <- compareInteractions(cellchat, show.legend = F, group = c(1,2,3), 
                           color.use = c("#fcbb64", "#ad80ff", "#48c292"),
                           measure = "weight")

pdf("./output/12_Cellchat2_sc/01_Interaction_weight_Ke_Hy_Ns.pdf",7,5)
gg1 + gg2
dev.off()

pdf("./output/12_Cellchat2_sc/02_netVisual_diffInteraction_weight_Hy_Ns.pdf",7,5)
par(mfrow = c(1,2), xpd=TRUE)
netVisual_diffInteraction(cellchat, weight.scale = T,comparison = c(3,1))
netVisual_diffInteraction(cellchat, weight.scale = T, measure = "weight", comparison = c(3,1))
dev.off()


pdf("./output/12_Cellchat2_sc/02_netVisual_diffInteraction_weight_Ke_Ns.pdf",7,5)
par(mfrow = c(1,2), xpd=TRUE)
netVisual_diffInteraction(cellchat, weight.scale = T,comparison = c(3,2))
netVisual_diffInteraction(cellchat, weight.scale = T, measure = "weight", comparison = c(3,2))
dev.off()


pdf("./output/12_Cellchat2_sc/03_netVisual_heatmap_weight_Hy_Ns.pdf",8,3.5)
gg1 <- netVisual_heatmap(cellchat, comparison = c(3,1))
#> Do heatmap based on a merged object
gg2 <- netVisual_heatmap(cellchat, measure = "weight",comparison = c(3,1))
#> Do heatmap based on a merged object
gg1 + gg2
dev.off()


pdf("./output/12_Cellchat2_sc/03_netVisual_heatmap_weight_Ke_Ns.pdf",8,3.5)
gg1 <- netVisual_heatmap(cellchat, comparison = c(3,2))
#> Do heatmap based on a merged object
gg2 <- netVisual_heatmap(cellchat, measure = "weight",comparison = c(3,2))
#> Do heatmap based on a merged object
gg1 + gg2
dev.off()


pdf("./output/12_Cellchat2_sc/04_netVisual_circle_number_Ke_Hy_Ns.pdf",15,5)
weight.max <- getMaxWeight(object.list, attribute = c("idents","count"))
par(mfrow = c(1,3), xpd=TRUE)
for (i in 1:length(object.list)) {
  netVisual_circle(object.list[[i]]@net$count, weight.scale = T, label.edge= F, edge.weight.max = weight.max[2], edge.width.max = 12, title.name = paste0("Number of interactions - ", names(object.list)[i]))
}

dev.off()



pdf("./output/12_Cellchat2_sc/04_netVisual_circle_number_Ke_Hy_Ns.pdf",15,5)
weight.max <- getMaxWeight(object.list, attribute = c("idents","count"))
par(mfrow = c(1,3), xpd=TRUE)
for (i in 1:length(object.list)) {
  netVisual_circle(object.list[[i]]@net$count, weight.scale = T, label.edge= F, 
                   edge.weight.max = weight.max[2], edge.width.max = 12, 
                   
                   title.name = paste0("Number of interactions - ", names(object.list)[i]))
}

dev.off()


pdf("./output/12_Cellchat2_sc/04_netVisual_circle_weight_Ke_Hy_Ns.pdf",15,5)
weight.max <- getMaxWeight(object.list, attribute = c("idents","count"))
par(mfrow = c(1,3), xpd=TRUE)
for (i in 1:length(object.list)) {
  netVisual_circle(object.list[[i]]@net$weight, weight.scale = T, label.edge= F, 
                   edge.weight.max = weight.max[2], edge.width.max = 12, 
                   
                   title.name = paste0("Number of interactions - ", names(object.list)[i]))
}

dev.off()

## 聚合
group.cellType <- c(rep("FIB", 4), rep("DC", 4), rep("TC", 4))
group.cellType <- factor(group.cellType, levels = c("FIB", "DC", "TC"))
object.list <- lapply(object.list, function(x) {mergeInteractions(x, group.cellType)})
cellchat <- mergeCellChat(object.list, add.names = names(object.list))




# 2D发送和接受目标分析
num.link <- sapply(object.list, function(x) {rowSums(x@net$count) + colSums(x@net$count)-diag(x@net$count)})
weight.MinMax <- c(min(num.link), max(num.link)) # control the dot size in the different datasets
gg <- list()
for (i in 1:length(object.list)) {
  object.list[[i]] <- netAnalysis_computeCentrality(object.list[[i]], slot.name = "netP")
  gg[[i]] <- netAnalysis_signalingRole_scatter(object.list[[i]], title = names(object.list)[i], weight.MinMax = weight.MinMax)
}
#> Signaling role analysis on the aggregated cell-cell communication network from all signaling pathways
#> Signaling role analysis on the aggregated cell-cell communication network from all signaling pathways

pdf("./output/12_Cellchat2_sc/05_netAnalysis_signalingRole_scatter_Ke_Hy_Ns.pdf",10,3)
patchwork::wrap_plots(plots = gg)
dev.off()


#检验特定细胞群的信号变化
cellchat <- mergeCellChat(object.list[c(3, 1)], add.names = names(object.list[c(3, 1)]))
gg1 <- netAnalysis_signalingChanges_scatter(cellchat, 
                                            idents.use = "FIB"# , signaling.exclude = "MIF"
                                                               )
#> Visualizing differential outgoing and incoming signaling changes from NL to LS
#> The following `from` values were not present in `x`: 0
#> The following `from` values were not present in `x`: 0, -1
gg2 <- netAnalysis_signalingChanges_scatter(cellchat, idents.use = "NEU",
                                            #, signaling.exclude = c("MIF")
                                            )
#> Visualizing differential outgoing and incoming signaling changes from NL to LS
#> The following `from` values were not present in `x`: 0, 2
#> The following `from` values were not present in `x`: 0, -1

pdf("./output/12_Cellchat2_sc/06_netAnalysis_signalingChanges_scatter_Hy_Ns.pdf",10,3)
patchwork::wrap_plots(plots = list(gg1,gg2))
dev.off()


cellchat <- mergeCellChat(object.list[c(3, 1)], add.names = names(object.list[c(3, 1)]))
gg1 <- netAnalysis_signalingChanges_scatter(cellchat, 
                                            idents.use = "FIB", signaling.exclude = "COLLAGEN")
gg2 <- netAnalysis_signalingChanges_scatter(cellchat, idents.use = "NEU",
                                             signaling.exclude = c("COLLAGEN"))
pdf("./output/12_Cellchat2_sc/06_netAnalysis_signalingChanges_scatter_Hy_Ns_exclu_COLLAGEN.pdf",10,3)
patchwork::wrap_plots(plots = list(gg1,gg2))
dev.off()



#检验特定细胞群的信号变化
cellchat <- mergeCellChat(object.list[c(3, 2)], add.names = names(object.list[c(3, 2)]))
gg1 <- netAnalysis_signalingChanges_scatter(cellchat, 
                                            idents.use = "FIB"# , signaling.exclude = "MIF"
)
#> Visualizing differential outgoing and incoming signaling changes from NL to LS
#> The following `from` values were not present in `x`: 0
#> The following `from` values were not present in `x`: 0, -1
gg2 <- netAnalysis_signalingChanges_scatter(cellchat, idents.use = "NEU",
                                            #, signaling.exclude = c("MIF")
)
#> Visualizing differential outgoing and incoming signaling changes from NL to LS
#> The following `from` values were not present in `x`: 0, 2
#> The following `from` values were not present in `x`: 0, -1

pdf("./output/12_Cellchat2_sc/06_netAnalysis_signalingChanges_scatter_Ke_Ns.pdf",10,3)
patchwork::wrap_plots(plots = list(gg1,gg2))
dev.off()






cellchat <- mergeCellChat(object.list[c(3, 2)], add.names = names(object.list[c(3, 2)]))
gg1 <- netAnalysis_signalingChanges_scatter(cellchat, 
                                            idents.use = "FIB", signaling.exclude = "COLLAGEN")
gg2 <- netAnalysis_signalingChanges_scatter(cellchat, idents.use = "NEU",
                                            signaling.exclude = c("COLLAGEN"))
pdf("./output/12_Cellchat2_sc/06_netAnalysis_signalingChanges_scatter_Ke_Ns_exclu_COLLAGEN.pdf",10,3)
patchwork::wrap_plots(plots = list(gg1,gg2))
dev.off()

save(object.list, file = "./output/12_Cellchat2_sc/cellchat_object.list_celltype_Ns_Sc_Ke.rds")


# 以cell group 为单位进行一次cellchat运行 -------------------------------------------

# 定义 scar_type 和简称对应关系
scar_types <- c("Normal scar" = "NScar", "Hypertrophic scar" = "Hyper", "Keloid" = "Ke")

# 初始化存储结果的列表
object.list <- list()

# 循环处理每种 scar_type
for (type in names(scar_types)) {
  
  # 设置细胞类型为当前 scar_type
  data_subset <- subset(data_obj, idents = type)
  # 更新 sample 信息
  data_subset$samples <- data_subset$sample
  data_subset$clusters <- paste0("c", data_subset$seurat_clusters)
  # 创建 CellChat 对象
  cellchat <- createCellChat(object = data_subset, 
                             group.by = "clusters", 
                             assay = "RNA")
  
  # 设置 CellChat 数据库
  cellchat@DB <- CellChatDB
  # 子集化数据
  cellchat <- subsetData(cellchat)
  # 并行计算
  future::plan("multisession", workers = 4)
  # 识别过表达的基因和相互作用
  cellchat <- identifyOverExpressedGenes(cellchat)
  cellchat <- identifyOverExpressedInteractions(cellchat)
  # 增加内存限制
  options(future.globals.maxSize = 4 * 1024^3)  # 4 GB
  # 计算通信概率
  cellchat <- computeCommunProb(cellchat, type = "triMean")
  # 过滤通信
  cellchat <- filterCommunication(cellchat, min.cells = 10)
  # 推断细胞通讯通路
  cellchat <- computeCommunProbPathway(cellchat)
  # 聚合网络
  cellchat <- aggregateNet(cellchat)
  # 计算中心性
  cellchat <- netAnalysis_computeCentrality(cellchat, slot.name = "netP")
  # 将结果存储到 object.list 中
  object.list[[scar_types[type]]] <- cellchat
}

# 查看结果
print(object.list)


saveRDS(object.list, "./output/12_Cellchat2_sc/cellchat_object.list_clusters_Ns_Hy_Ke.rds")


# 4. 分析group.分类的data,完成FIg4的分析和文章总体内容的梳理 ----------------------------------

cellchat <- mergeCellChat(object.list, add.names = names(object.list))
pdf("./output/12_Cellchat2_sc/12_clusters_netVisual_diffInteraction_weight_Ke_Ns.pdf",7,7)
par(mfrow = c(1,2), xpd=TRUE)
netVisual_diffInteraction(cellchat, weight.scale = T,comparison = c(1,3))
netVisual_diffInteraction(cellchat, weight.scale = T, measure = "weight", comparison = c(1,3))
dev.off()



pdf("./output/12_Cellchat2_sc/12_clusters_netVisual_diffInteraction_weight_Hy_Ns.pdf",7,7)
par(mfrow = c(1,2), xpd=TRUE)
netVisual_diffInteraction(cellchat, weight.scale = T,comparison = c(1,2))
netVisual_diffInteraction(cellchat, weight.scale = T, measure = "weight", comparison = c(1,2))
dev.off()



pdf("./output/12_Cellchat2_sc/12_clusters_netVisual_diffInteraction_weight_Hy_Ns_Fib_Neu.pdf",7,7)
par(mfrow = c(1,2), xpd=TRUE)
netVisual_diffInteraction(cellchat, weight.scale = T,
                          sources.use = c("c2","c3","16","c15"),
                          targets.use =  c("c2","c3","16","c15"),
                          comparison = c(1,2))
netVisual_diffInteraction(cellchat, weight.scale = T, 
                          sources.use = c("c2","c3","16","c15"),
                          targets.use =  c("c2","c3","16","c15"),
                          measure = "weight", comparison = c(1,2))
dev.off()


pdf("./output/12_Cellchat2_sc/13_Cluster_netVisual_heatmap_weight_Hy_Ns.pdf",8,3.5)
gg1 <- netVisual_heatmap(cellchat, comparison = c(1,2))
#> Do heatmap based on a merged object
gg2 <- netVisual_heatmap(cellchat, measure = "weight",comparison = c(1,2))
#> Do heatmap based on a merged object
gg1 + gg2
dev.off()


pdf("./output/12_Cellchat2_sc/13_Cluster_netVisual_heatmap_weight_Ke_Ns.pdf",8,3.5)
gg1 <- netVisual_heatmap(cellchat, comparison = c(1,3))
#> Do heatmap based on a merged object
gg2 <- netVisual_heatmap(cellchat, measure = "weight",comparison = c(1,3))
#> Do heatmap based on a merged object
gg1 + gg2
dev.off()



pdf("./output/12_Cellchat2_sc/14_cluster_netVisual_circle_number_Ke_Hy_Ns.pdf",15,5)
weight.max <- getMaxWeight(object.list, attribute = c("idents","count"))
par(mfrow = c(1,3), xpd=TRUE)
for (i in 1:length(object.list)) {
  netVisual_circle(object.list[[i]]@net$count, weight.scale = T, label.edge= F, edge.weight.max = weight.max[2], edge.width.max = 12, title.name = paste0("Number of interactions - ", names(object.list)[i]))
}
dev.off()




pdf("./output/12_Cellchat2_sc/14_cluster_netVisual_circle_weight_Ke_Hy_Ns.pdf",15,5)
weight.max <- getMaxWeight(object.list, attribute = c("idents","count"))
par(mfrow = c(1,3), xpd=TRUE)
for (i in 1:length(object.list)) {
  netVisual_circle(object.list[[i]]@net$weight, weight.scale = T, label.edge= F, 
                   edge.weight.max = weight.max[2], edge.width.max = 12, 
                   
                   title.name = paste0("Weight of interactions - ", names(object.list)[i]))
}

dev.off()

## 聚合
group.cellType <- c(rep("FIB", 4), rep("DC", 4), rep("TC", 4))
group.cellType <- factor(group.cellType, levels = c("FIB", "DC", "TC"))
object.list <- lapply(object.list, function(x) {mergeInteractions(x, group.cellType)})
cellchat <- mergeCellChat(object.list, add.names = names(object.list))




# 2D发送和接受目标分析
num.link <- sapply(object.list, function(x) {rowSums(x@net$count) + colSums(x@net$count)-diag(x@net$count)})
weight.MinMax <- c(min(num.link), max(num.link)) # control the dot size in the different datasets
gg <- list()
for (i in 1:length(object.list)) {
  object.list[[i]] <- netAnalysis_computeCentrality(object.list[[i]], slot.name = "netP")
  gg[[i]] <- netAnalysis_signalingRole_scatter(object.list[[i]], title = names(object.list)[i], weight.MinMax = weight.MinMax)
}
#> Signaling role analysis on the aggregated cell-cell communication network from all signaling pathways
#> Signaling role analysis on the aggregated cell-cell communication network from all signaling pathways

pdf("./output/12_Cellchat2_sc/05_netAnalysis_signalingRole_scatter_Ke_Hy_Ns.pdf",10,3)
patchwork::wrap_plots(plots = gg)
dev.off()

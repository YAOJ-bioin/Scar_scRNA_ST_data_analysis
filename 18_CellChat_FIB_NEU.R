# 18_cellChat_FIB_NEU

library(CellChat)
library(Seurat)
packageVersion("Seurat") #查看软件包的版本, [1] '5.1.0'
library(dplyr) #一个高效处理数据的函数包
library(patchwork) #最强大的拼图包
library(tidyverse)
library(cowplot)
library(ggplot2)



load("./output/12_Cellchat2_sc/cellchat_object.list_celltype_Ns_Sc_Ke.rds")
# 定义 scar_type 和简称对应关系
scar_types <- c("Normal scar" = "NScar", "Hypertrophic scar" = "Hyper", "Keloid" = "Ke")

names(object.list)
# [1] "Hyper" "Ke"    "NScar"

cellchat <- mergeCellChat(object.list, add.names = names(object.list))
cellchat <- mergeCellChat(object.list[c(3, 1)], add.names = names(object.list[c(3, 1)]))

# 2D发送和接受目标分析, cell type 水平
num.link <- sapply(object.list, function(x) {rowSums(x@net$count) + colSums(x@net$count)-diag(x@net$count)})
weight.MinMax <- c(min(num.link), max(num.link)) # control the dot size in the different datasets
gg <- list()
for (i in 1:length(object.list)) {
  object.list[[i]] <- netAnalysis_computeCentrality(object.list[[i]], slot.name = "netP")
  gg[[i]] <- netAnalysis_signalingRole_scatter(object.list[[i]], title = names(object.list)[i], weight.MinMax = weight.MinMax)
}
#> Signaling role analysis on the aggregated cell-cell communication network from all signaling pathways
#> Signaling role analysis on the aggregated cell-cell communication network from all signaling pathways

#pdf("./output/12_Cellchat2_sc/05_netAnalysis_signalingRole_scatter_Ke_Hy_Ns.pdf",10,3)
patchwork::wrap_plots(plots = gg)
#dev.off()




gg1 <- netAnalysis_signalingChanges_scatter(cellchat, idents.use = "FIB", signaling.exclude = "COLLAGEN")
#> Visualizing differential outgoing and incoming signaling changes from NL to LS
#> The following `from` values were not present in `x`: 0
#> The following `from` values were not present in `x`: 0, -1
gg2 <- netAnalysis_signalingChanges_scatter(cellchat, idents.use = "NEU", signaling.exclude = c("COLLAGEN"))
#> Visualizing differential outgoing and incoming signaling changes from NL to LS
#> The following `from` values were not present in `x`: 0, 2
#> The following `from` values were not present in `x`: 0, -1
#>

pdf("./output/14_cellchat2_NEU_FIB/01_NEU_FIB_netAnalysis_signalingChanges_scatter.pdf",12,6)
patchwork::wrap_plots(plots = list(gg1,gg2))
dev.off()

cellchat2 <- mergeCellChat(object.list[c(3, 2)], add.names = names(object.list[c(3, 2)]))
gg1 <- netAnalysis_signalingChanges_scatter(cellchat2, idents.use = "FIB", signaling.exclude = "COLLAGEN")
gg2 <- netAnalysis_signalingChanges_scatter(cellchat2, idents.use = "NEU", signaling.exclude = c("COLLAGEN"))

pdf("./output/14_cellchat2_NEU_FIB/02_NEU_FIB_netAnalysis_signalingChanges_scatter_KeScar.pdf",12,6)
patchwork::wrap_plots(plots = list(gg1,gg2))
dev.off()


# 针对LAMININ这个信号
pathways.show <- c("LAMININ") 
weight.max <- getMaxWeight(object.list, slot.name = c("netP"), attribute = pathways.show) # control the edge weights across different datasets
pdf("./output/14_cellchat2_NEU_FIB/02_NEU_FIB_HyperNScar_netVisual_aggregate_LAMININ.pdf",12,6)
par(mfrow = c(1,3), xpd=TRUE)
for (i in 1:length(object.list)) {
  netVisual_aggregate(object.list[[i]], 
                      signaling = pathways.show, layout = "circle", 
                      edge.weight.max = weight.max[1], 
                      edge.width.max = 10, 
                      signaling.name = paste(pathways.show, names(object.list)[i]))
}
dev.off()

par(mfrow = c(1,3), xpd=TRUE)
ht <- list()
for (i in 1:length(object.list)) {
  ht[[i]] <- netVisual_heatmap(object.list[[i]], signaling = pathways.show, color.heatmap = "Reds",title.name = paste(pathways.show, "signaling ",names(object.list)[i]))
}
#> Do heatmap based on a single object 
#> 
#> Do heatmap based on a single object
pdf("./output/14_cellchat2_NEU_FIB/02_NEU_FIB_HyperNScar_ComplexHeatmap_LAMININ.pdf",12,6)
ComplexHeatmap::draw(ht[[1]] + ht[[3]], ht_gap = unit(0.5, "cm"))
dev.off()

pdf("./output/14_cellchat2_NEU_FIB/03_Hyper_LAMININ_netAnalysis_contribution.pdf",6,12)
netAnalysis_contribution(object.list$Hyper, signaling = pathways.show,title = "LAMININ pathway contribution of each L-R pair in hypertrophic scar.")
dev.off()






# NRXN信号
pathways.show <- c("NRXN") 
weight.max <- getMaxWeight(object.list, slot.name = c("netP"), attribute = pathways.show) # control the edge weights across different datasets
pdf("./output/14_cellchat2_NEU_FIB/04_NEU_FIB_HyperNScar_netVisual_aggregate_NRXN.pdf",12,6)
par(mfrow = c(1,3), xpd=TRUE)
for (i in 1:length(object.list)) {
  netVisual_aggregate(object.list[[i]], 
                      signaling = pathways.show, layout = "circle", 
                      edge.weight.max = weight.max[1], 
                      edge.width.max = 10, 
                      signaling.name = paste(pathways.show, names(object.list)[i]))
}
dev.off()


ht <- list()
for (i in 1:length(object.list)) {
  ht[[i]] <- netVisual_heatmap(object.list[[i]], signaling = pathways.show, color.heatmap = "Reds",title.name = paste(pathways.show, "signaling ",names(object.list)[i]))
}
#> Do heatmap based on a single object 
#> 
#> Do heatmap based on a single object
pdf("./output/14_cellchat2_NEU_FIB/02_NEU_FIB_HyperNScar_ComplexHeatmap_NRXN.pdf",9,3)
par(mfrow = c(1,3), xpd=TRUE)
ComplexHeatmap::draw(ht[[1]] + ht[[2]]+ ht[[3]], ht_gap = unit(0.5, "cm"))
dev.off()


pdf("./output/14_cellchat2_NEU_FIB/04_Keloid_NRXN_netAnalysis_contribution.pdf",6,4)
netAnalysis_contribution(object.list$Ke, signaling = pathways.show,title = "NRXN pathway contribution of each L-R pair in keloid scar.")
dev.off()

pairLR.NRXN <- extractEnrichedLR(object.list$Ke, signaling = pathways.show, geneLR.return = FALSE)
LR.show <- pairLR.NRXN[1,] # show one ligand-receptor pair
pdf("./output/14_cellchat2_NEU_FIB/05_Keloid_NRXN_netVisual_individual.pdf",4,4)
netVisual_individual(object.list$Ke, signaling = pathways.show, pairLR.use = LR.show, layout = "chord")
dev.off()

#传参数
rdsfile  = "yourSeuratObjectRDS"        #单细胞Seurat结果文件
outpath = "CellChat2OutputDir"          #结果输出路径
celllist = "Cell2ClusterFile"           #输入细胞对分群文件
species = "human"                       #物种 human/mouse
RelationType = "Secreted Signaling,ECM-Receptor,Cell-Cell Contact,Non-protein Signaling"     #LR关系类型
prefix = "CellChat"                     #分析样本名

#CellChat2单细胞分析
library(CellChat)
library(ggplot2)
library(ggalluvial)
library(svglite)
library(Seurat)
library(getopt)
library(Matrix)
library(Cairo)
library(ComplexHeatmap)

RelationType = unlist(strsplit(RelationType, "[,]"))
runsmooth = TRUE
computeMethod = "triMean"
trim = 0.05
mincell = 10
populationsize = FALSE
heatmapColor = "OrRd"

setwd(outpath)
dir.create(prefix)
#加载单细胞信息
seuset <- readRDS(rdsfile)

if("SCT" %in% names(seuset@assays)){
    assay = "SCT"
}else{
    assay = "RNA"
}
#如果额外载入细胞列表或细胞对应分群列表，筛选细胞并添加新的分群
if(!is.null(celllist)){
    celllist = read.table(celllist,sep="\t",header=F,comment.char = "")
    realcluster = celllist[is.finite(match(celllist[,1],colnames(seuset))),]
    seuset = subset(seuset,cells=as.character(realcluster[,1]))
    if(ncol(celllist)>=2){
        seuset = SetIdent(object = seuset, cells= as.character(realcluster[,1]), as.character(realcluster[,2]))
    }
}
data.input = seuset[[assay]]@data
#生成分群df
labels <- Idents(seuset)
clustercolors = NULL

metainfo <- data.frame(labels = labels,samples = seuset$orig.ident, row.names = names(labels)) # create a dataframe of the cell labels
if("0"%in%metainfo$labels){
    metainfo[,1] <- paste0("C",metainfo[,1])
}
metainfo <- metainfo[colnames(data.input),,drop=F]

#创建CellChat对象
cellchat <- createCellChat(object = data.input, meta = metainfo, group.by = "labels")

if(species =="human"){
    CellChatDB <- CellChatDB.human
    PPImatrix = PPI.human
}else if(species =="mouse"){
    CellChatDB <- CellChatDB.mouse
    PPImatrix = PPI.mouse
}
rawuse =TRUE
CellChatDB.use <- subsetDB(CellChatDB, search = RelationType, key = "annotation") # use Secreted Signaling
#添加使用的DB信息到对象中
cellchat@DB <- CellChatDB.use
#如果使用完整数据库进行分析，运行SubsetData以节省计算资源
cellchat <- subsetData(cellchat)
future::plan("multisession", workers = 8)
cellchat <- identifyOverExpressedGenes(cellchat)
cellchat <- identifyOverExpressedInteractions(cellchat, variable.both = F)
#cellchatV1:projectData  CellChatV2:smoothData
if(!is.null(PPImatrix)&&runsmooth){
    cellchat <- smoothData(object = cellchat, adj = PPImatrix)
    rawuse = FALSE
}
#计算细胞通路:
cellchat <- computeCommunProb(cellchat, type = computeMethod , trim = trim,raw.use = rawuse,population.size = populationsize)
cellchat <- filterCommunication(cellchat, min.cells = mincell)
#保存配受体细胞通讯网络
df.net <- subsetCommunication(cellchat)
relation <- paste0(df.net[,1],"->",df.net[,2])
df.net = cbind(relation,df.net)
colnames(df.net)[1]="relation"
write.table(df.net,paste0(prefix,"/",prefix,".","net_lr.txt"),sep="\t",quote=F,row.names=F,col.names=T)
#保存信号通路细胞通讯网络
cellchat <- computeCommunProbPathway(cellchat)
df.netp <- subsetCommunication(cellchat,slot.name="netP")
write.table(df.netp,paste0(prefix,"/",prefix,".","netPathways_lr.txt"),sep="\t",quote=F,row.names=F,col.names=T)
cellchat <- aggregateNet(cellchat)
#将作图的数据写出
matcounts <- cbind(rownames(matcounts),matcounts)
matweight <- cbind(rownames(matweight),matweight)
write.table(matweight,paste0(prefix,"/",prefix,".","ClusterNetWeight.txt"),sep="\t",row.names=F,col.names=T,quote=FALSE)
write.table(matcounts,paste0(prefix,"/",prefix,".","ClusterNetCount.txt"),sep="\t",row.names=F,col.names=T,quote=FALSE)

#查看所有pathways
pathways <- cellchat@netP$pathways
write.table(pathways,paste0(prefix,"/",prefix,".","Pathways.txt"),row.names=FALSE,col.names=FALSE,quote=FALSE)
cellchat <- netAnalysis_computeCentrality(cellchat, slot.name = "netP")
write.table(cellchat@LR$LRsig,paste0(prefix,"_","LRinfo.txt"),
		col.names=TRUE,row.names=FALSE,sep="\t",quote=FALSE)
df.net <- reshape2::melt(cellchat@netP$prob,value.name="prob")
colnames(df.net)[1:3] <- c("source","target","pathway_name")
write.table(df.net,paste0(prefix,"_","net_prob.txt"),
		col.names=TRUE,row.names=FALSE,sep="\t",quote=FALSE)
saveRDS(cellchat,paste0(prefix,".CellChat.rds"))


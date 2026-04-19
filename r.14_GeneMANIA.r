rm(list = ls())
setwd("/data/nas1/zhuxuying/09.CSZK-20209-1/")
if (! dir.exists("./14_GeneMANIA")){
  dir.create("./14_GeneMANIA")
}
setwd("./14_GeneMANIA")
#加载包
library(psych)
library(ggraph)
library(tidygraph)
library(igraph)
library(openxlsx)
data <- read.delim2('/data/nas1/zhuxuying/09.CSZK-20209-1/00_rawdata/01.GSE65682_expr.csv',row.names = 1,check.names = F)
data[,1:802] <- as.data.frame(lapply(data[,1:802],as.numeric))
hub <- read.table("/data/nas1/zhuxuying/09.CSZK-20209-1/05_ROC/03.rocgene.txt", header = T)
hub_gene <- hub$x
data1 <- data[hub_gene,]
data1 <- t(data1)
library(ggcorrplot)
cor_res <- round(cor(data1, method = 'spearman'), 3)
p.mat <- ggcorrplot::cor_pmat(data1)

write.csv(cor_res, '02.cor_res.csv', row.names = F)
write.csv(p.mat, '02.cor_res-p.csv', row.names = F)
library(corrplot)
library(RColorBrewer)
library(ggcorrplot)
library(ggplot2)
library(ggpubr)
library(ggExtra)
col1 = colorRampPalette(colors =c("blue","gray","red"),space="Lab") # space参数选择使用RGB或者CIE Lab颜色空间

pdf(file = "02.cor_heatmap.pdf",width = 6,height = 6,family="Times")
corrplot(corr = cor_res, 
         p.mat = p.mat,
         method = "pie",
         type = "upper", 
         tl.pos = "lt", tl.cex = 1.2, tl.col = "black", tl.srt = 60, tl.offset=0.5,
         insig = "label_sig", sig.level = c(.001, .01, .05), pch.cex = 1, 
         col = col1(20)) # 用*作为显著性标签，sig.level参数表示0.05用*表示。0.01用**。0.001用***。pch.cex = 0.8,用于设置显著性标签的字符大小。
corrplot(corr = cor_res, 
         type="lower", 
         add=TRUE,
         method="number", 
         tl.pos = "n", 
         cl.pos = "n",
         diag=FALSE,
         number.cex = 1.2,
         col = col1(20))
dev.off()

png(file = "02.cor_heatmap.png",width = 6,height = 6,family="Times",units = 'in', res = 600)
corrplot(corr = cor_res, 
         p.mat = p.mat,
         method = "pie",
         type = "upper", 
         tl.pos = "lt", tl.cex = 1.2, tl.col = "black", tl.srt = 60, tl.offset=0.5,
         insig = "label_sig", sig.level = c(.001, .01, .05), pch.cex = 1, 
         col = col1(20)) # 用*作为显著性标签，sig.level参数表示0.05用*表示。0.01用**。0.001用***。pch.cex = 0.8,用于设置显著性标签的字符大小。
corrplot(corr = cor_res, 
         type="lower", 
         add=TRUE,
         method="number", 
         tl.pos = "n", 
         cl.pos = "n",
         diag=FALSE,
         number.cex = 1.2,
         col = col1(20))
dev.off()
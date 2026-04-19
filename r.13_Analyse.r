rm(list = ls())
setwd("/data/nas1/zhuxuying/09.CSZK-20209-1/")
if (! dir.exists("./13_Analyse")){
  dir.create("./13_Analyse")
}
setwd("./13_Analyse")

#Part 02.染色体定位 ----------------------------------------------------
library(RCircos)
library(magrittr)
library(tidyverse)
library("rtracklayer")

###关键基因在染色体上位置
####染色体上标注上下调基因####
library(AnnoProbe)
library(circlize)
library(RCircos)
data(UCSC.HG19.Human.CytoBandIdeogram)
head(UCSC.HG19.Human.CytoBandIdeogram)

#Setup core components先画基因组的骨架也就是24条染色体构成的圆圈)
RCircos.Set.Core.Components(UCSC.HG19.Human.CytoBandIdeogram, # 加载UCSC.HG19.Human.CytoBandIdeogram基因组文件
                            chr.exclude = NULL, # 选择要排除的染色体，=NULL表示不排除染色体
                            tracks.outside = 0, # 指定在外部画几个圆圈
                            tracks.inside = 10 # 这一个参数是指定在染色体圆圈内部一共要画几个圆圈
)
RCircos.Set.Plot.Area() # 建立一个画板
RCircos.Chromosome.Ideogram.Plot() # 在当前的画板上画基因组的圆圈骨架
RCircos_Parameters <- RCircos.Get.Plot.Parameters() # 这个参数可以查看当前图的参数
RCircos_Parameters$text.size <- 0.8
RCircos_Parameters$line.color <- 'red'
  RCircos_Parameters$track.height <- 0.3
  RCircos.Reset.Plot.Parameters(RCircos_Parameters)
  
  data(RCircos.Gene.Label.Data) # 用RCircos包里自带的基因列表来画图
  # 基因在染色体上的定位信息 
  hg19.gencode.gtf <- import.gff(con = 'gencode.v19.annotation.gtf.gz')
  hub <- read.table("/data/nas1/zhuxuying/09.CSZK-20209-1/05_ROC/03.rocgene.txt", header = T)
  hub_gene <- hub$x
  hub_gene <-data.frame(hub_gene)
  colnames(hub_gene) <- 'Gene_Symbol'
  chr <- data.frame(hg19.gencode.gtf)
  chr <- subset(chr, source == 'HAVANA' & type == 'gene')##HAVANA
  chr <- chr[chr$gene_name %in% hub_gene$Gene_Symbol, ] 
  RCircos.Gene.Label <- data.frame(chr$seqnames, chr$start, chr$end, chr$gene_name)
  colnames(RCircos.Gene.Label) <- colnames(RCircos.Gene.Label.Data)
  
  name.col <- 4 # 数据是4列
  side <- "in" # 画在基因组骨架的内侧
  track.num <- 1 # 基因组骨架内侧的第一个track位置上画图
  
  RCircos.Gene.Connector.Plot(RCircos.Gene.Label,
                              track.num,
                              side) # 画connector（连接基因名称和基因组位置）
  track.num <- 2
  RCircos.Gene.Name.Plot(RCircos.Gene.Label,
                         name.col,
                         track.num,
                         side) # 加基因名称
  
  {
    pdf('02.Gene_OmicCircos.pdf',w=8,h=8,family='Times')
    #Setup core components先画基因组的骨架也就是24条染色体构成的圆圈)
    RCircos.Set.Core.Components(UCSC.HG19.Human.CytoBandIdeogram, # 加载UCSC.HG19.Human.CytoBandIdeogram基因组文件
                                chr.exclude = NULL, # 选择要排除的染色体，=NULL表示不排除染色体
                                tracks.outside = 0, # 指定在外部画几个圆圈
                                tracks.inside=10 # 这一个参数是指定在染色体圆圈内部一共要画几个圆圈
    )
    RCircos.Set.Plot.Area() # 建立一个画板
    RCircos.Chromosome.Ideogram.Plot() # 在当前的画板上画基因组的圆圈骨架
    RCircos_Parameters <- RCircos.Get.Plot.Parameters() # 这个参数可以查看当前图的参数
    RCircos_Parameters$text.size <- 1
    RCircos_Parameters$line.color <- 'red'
      RCircos_Parameters$track.height <- 0.3
      RCircos.Reset.Plot.Parameters(RCircos_Parameters)
      track.num <- 1 # 基因组骨架内侧的第一个track位置上画图
      RCircos.Gene.Connector.Plot(RCircos.Gene.Label,
                                  track.num,
                                  side) # 画connector（连接基因名称和基因组位置）
      track.num <- 2
      RCircos.Gene.Name.Plot(RCircos.Gene.Label,
                             name.col,
                             track.num,
                             side) # 加基因名称
      dev.off()
  }
  {
    png('01.Gene_OmicCircos.png',w=6,h=6,family='Times',units = "in", res = 600)
    #Setup core components先画基因组的骨架也就是24条染色体构成的圆圈)
    RCircos.Set.Core.Components(UCSC.HG19.Human.CytoBandIdeogram, # 加载UCSC.HG19.Human.CytoBandIdeogram基因组文件
                                chr.exclude = NULL, # 选择要排除的染色体，=NULL表示不排除染色体
                                tracks.outside = 0, # 指定在外部画几个圆圈
                                tracks.inside=10 # 这一个参数是指定在染色体圆圈内部一共要画几个圆圈
    )
    RCircos.Set.Plot.Area() # 建立一个画板
    RCircos.Chromosome.Ideogram.Plot() # 在当前的画板上画基因组的圆圈骨架
    RCircos_Parameters <- RCircos.Get.Plot.Parameters() # 这个参数可以查看当前图的参数
    RCircos_Parameters$text.size <- 1
    RCircos_Parameters$line.color <- 'red'
      RCircos_Parameters$track.height <- 0.3
      RCircos.Reset.Plot.Parameters(RCircos_Parameters)
      track.num <- 1 # 基因组骨架内侧的第一个track位置上画图
      RCircos.Gene.Connector.Plot(RCircos.Gene.Label,
                                  track.num,
                                  side) # 画connector（连接基因名称和基因组位置）
      track.num <- 2
      RCircos.Gene.Name.Plot(RCircos.Gene.Label,
                             name.col,
                             track.num,
                             side) # 加基因名称
      dev.off()
  }
  
  rm(list = ls())
  setwd("/data/nas1/zhuxuying/09.CSZK-20209-1")
  if (!dir.exists("13_Analyse")) {dir.create("13_Analyse")}
  setwd("13_Analyse")
  
  data <- read.csv("IL4R.csv")
  
  pdf('02.IL4R.pdf',  w=10,h=8,family='Times')
  ggplot(data, aes(x = reorder(Name, -Z.score), y = Z.score, fill = Name)) +
    geom_bar(stat = "identity", color = "black") +  # 条形填充颜色，边框为黑色
    geom_text(aes(label = Z.score), vjust = -0.5, color = "black") +  # 添加文本标签
    scale_fill_manual(values = c("#8778A0","#FF8BA0","#A3D8A3","#FF6F61","#56BCD3",
                                          "#8E9BAE","#D09075","#FFD8B1","#5CB85C","#337AB7")) +
                                            theme_minimal() +  # 使用简洁的主题
    theme(
      plot.background = element_rect(fill = "white", color = "black"),  # 设置背景为白底，加黑框
      panel.grid.major = element_blank(),  # 移除主要网格线
      panel.grid.minor = element_blank(),  # 移除次要网格线
      panel.border = element_rect(color = "black", fill = NA, size = 0.5),  # 添加大边框
      axis.text = element_text(angle = 70, color = "black", size = 12, hjust = 1),  # 设置坐标轴文字颜色和大小
      axis.title = element_text(color = "black", size = 18, face = "bold"),  # 设置坐标轴标题颜色、大小和加粗
      plot.title = element_text(color = "black", size = 20, face = "bold", hjust = 0.5)  # 设置图表标题
    ) +
    labs(title = "IL4R", x = "Subcellular localization", y = "Confidence")
  
  # 关闭PDF设备
  dev.off()
  
  png('02.IL4R.png',  w=1000,h=800,family='Times')
  ggplot(data, aes(x = reorder(Name, -Z.score), y = Z.score, fill = Name)) +
    geom_bar(stat = "identity", color = "black") +  # 条形填充颜色，边框为黑色
    geom_text(aes(label = Z.score), vjust = -0.5, color = "black") +  # 添加文本标签
    scale_fill_manual(values = c("#8778A0","#FF8BA0","#A3D8A3","#FF6F61","#56BCD3",
                                          "#8E9BAE","#D09075","#FFD8B1","#5CB85C","#337AB7")) +
                                            theme_minimal() +  # 使用简洁的主题
    theme(
      plot.background = element_rect(fill = "white", color = "black"),  # 设置背景为白底，加黑框
      panel.grid.major = element_blank(),  # 移除主要网格线
      panel.grid.minor = element_blank(),  # 移除次要网格线
      panel.border = element_rect(color = "black", fill = NA, size = 0.5),  # 添加大边框
      axis.text = element_text(angle = 70, color = "black", size = 12, hjust = 1),  # 设置坐标轴文字颜色和大小
      axis.title = element_text(color = "black", size = 18, face = "bold"),  # 设置坐标轴标题颜色、大小和加粗
      plot.title = element_text(color = "black", size = 20, face = "bold", hjust = 0.5)  # 设置图表标题
    ) +
    labs(title = "IL4R", x = "Subcellular localization", y = "Confidence")
  
  # 关闭PDF设备
  dev.off()
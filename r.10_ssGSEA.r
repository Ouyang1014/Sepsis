rm(list = ls())
setwd("/data/nas1/zhuxuying/09.CSZK-20209-1/")
if (! dir.exists("./10_ssGSEA")){
  dir.create("./10_ssGSEA")
}
setwd("./10_ssGSEA")

library(tidyverse)
library(rstatix)
library(ggplot2)
library(ggpubr)
library(immunedeconv)
library(GSVA)

expr <- read.delim2('/data/nas1/zhuxuying/09.CSZK-20209-1/00_rawdata/01.GSE65682_expr.csv',row.names = 1,check.names = F)
train_group <- read.delim2('/data/nas1/zhuxuying/09.CSZK-20209-1/00_rawdata/01.GSE65682_group.csv',row.names = 1,check.names = F)

#dat <- edgeR::cpm(dat)
#dat<-log2(dat+1)
gene_set <- read.table("/data/nas1/zhuxuying/02.FZ-0208-9/11_ssGSEA/mmc3.txt",header = T,sep ="\t")
expr[,1:802] <- as.data.frame(lapply(expr[,1:802],as.numeric))
dat.final <- as.matrix(expr)
gene_list <- split(as.matrix(gene_set)[,1],
                   gene_set[,2])

ssgsea_score = gsva(dat.final, gene_list, 
                    method = "ssgsea", 
                    ssgsea.norm = TRUE, 
                    verbose = TRUE)
write.csv(ssgsea_score,
          file = "01.ssgsea_result_cell.csv",
          quote = F)
# 热图----
colnames(train_group) <- c('sample', 'group')
train_group<-train_group[order(train_group$group),]

ssgsea_score<-read.csv('./01.ssgsea_result_cell.csv',check.names = F, row.names = 1)
ssgsea_score<-ssgsea_score[,train_group$sample]
annotation_col<-as.data.frame(train_group$group)
colnames(annotation_col)='Group'
rownames(annotation_col)=colnames(ssgsea_score)

library(pheatmap)
color.key<-c("#3300CC", "#3399FF", "white", "#FF3333", "#CC0000")
ann_colors<-list(Group = c('Control'="#45a9b8",'Sepsis'="#f76a56"))
p <- pheatmap(
  ssgsea_score,
  color = colorRampPalette(color.key)(50),
  border_color = 'darkgrey',
  annotation_col = annotation_col,
  annotation_colors = ann_colors,
  labels_row = NULL,
  clustering_method = 'ward.D2',
  show_rownames = T,
  show_colnames = F,
  fontsize_col = 5,
  cluster_cols = F,
  cluster_rows = T)
p
png(filename = "01.heatmap.png", height = 5, width = 8, units = 'in',res = 600,family='Times')
p
dev.off()
pdf(file = "01.heatmap.pdf", height = 5,width = 8,family='Times')
p
dev.off()
# 差异免疫细胞鉴定----
colnames(train_group) <- c('sample', 'group')
group_case<-train_group[train_group$group=='Sepsis',]
group_case<-as.character(group_case$sample)
group_control<-train_group[train_group$group=='Control',]
group_control<-as.character(group_control$sample)

tiics_result <- read.csv('./01.ssgsea_result_cell.csv',check.names = F, row.names = 1) 
tiics_result <- tiics_result[, train_group$sample] %>% as.matrix()
#pvalue = padj = log2FoldChange <- matrix(0, nrow(tiics_result), 1)
pvalue = padj <- matrix(0, nrow(tiics_result), 1)

for (i in 1:nrow(tiics_result)){
  pvalue[i, 1] = p.value = wilcox.test(tiics_result[i, group_case],
                                       tiics_result[i, group_control])$p.value
  # log2FoldChange[i, 1] = mean(tiics_result[i, group_case]) - 
  #   mean(tiics_result[i, group_control])
}
padj <- p.adjust(as.vector(pvalue), "fdr", n = length(pvalue))
rTable <- data.frame(#log2FoldChange, 
  pvalue, 
  padj,
  row.names = rownames(tiics_result))
# control <- signif(apply(tiics_result[rownames(rTable), group_control], #signif 4位小数，mean平均值
#                     1,
#                     mean), 4)
# case <- signif(apply(tiics_result[rownames(rTable), group_case], 
#                      1, 
#                      mean), 4)
# rTable <- data.frame(control, 
#                      case,
#                      rTable[, c("padj", "pvalue", "log2FoldChange")])
rTable$immune_cell <- rownames(rTable)
rTable$sig <- ifelse(rTable$pvalue < 0.05,
                     ifelse(rTable$pvalue < 0.01, 
                            ifelse(rTable$pvalue < 0.001,
                                   ifelse(rTable$pvalue < 0.0001,
                                          paste(rTable$immune_cell, "****",  sep = ""),
                                          paste(rTable$immune_cell, "***", sep = "")),
                                   paste(rTable$immune_cell, "**", sep = "")),
                            paste(rTable$immune_cell, "*",  sep = "")), 
                     rTable$immune_cell)

diff_Table<-rTable[which(rTable$pvalue<0.05),]
dim(diff_Table)
## 24  4
write.csv(rTable,
          file = "02.cell_all_wilcox_test.csv",
          quote = F,
          row.names = F)
write.csv(diff_Table,
          file = "02.cell_diff_wilcox_test.csv",
          quote = F,
          row.names = F)
# 箱线图----
library(tidyr)
library(ggplot2)
library(ggpubr)
library(Ipaper)

cell.data <- data.frame(Immune_Cell=rownames(tiics_result), 
                        tiics_result, 
                        pvalue=rTable$pvalue)
plot.cell <- cell.data[which(cell.data$pvalue<0.05),]
#plot.cell<-cell.data
diff_tiics <- rownames(plot.cell)
violin_dat <- gather(plot.cell, key=Group, value=score, -c("Immune_Cell","pvalue"))

violin_dat$Group <- ifelse(gsub("\\.","-",violin_dat$Group) %in% group_control,
                           "Control", "Sepsis") 
violin_dat$Group <- factor(violin_dat$Group, levels = c("Control", "Sepsis"))
violin_dat <- violin_dat[,-2]
head(violin_dat)
boxplot_diff_TIICs <- ggplot(violin_dat, aes(x=Immune_Cell, 
                                             y=score,
                                             fill=Group)) +
  # geom_violin(trim=T,color=alpha('black',alpha = 0.5)) + #绘制小提琴图, “color=”设置小提琴图的轮廓线的颜色(#不要轮廓可以设为white以下设为背景为白色，其实表示不要轮廓线)#"trim"如果为TRUE(默认值),则将小提琴的尾部修剪到数据范围。如果为FALSE,不修剪尾部。
  # stat_boxplot(geom="errorbar",
  #              width=0.1,
  #              position = position_dodge(0.9)) +
  geom_boxplot(width=0.7,
               position=position_dodge(0.9),
               outlier.shape = 21,
               outlier.fill = "black",
               outlier.size = 0.5,
  )+ #绘制箱线图，此处width=0.1控制小提琴图中箱线图的宽窄
  # geom_point(aes(fill = Group),
  #            size = 0.05,
  #            position = position_dodge(0.9))+
  scale_fill_manual(values= c("#45a9b8","#f76a56"))+ #设置填充的颜色
  labs(title="", x="", y = "Score",size=20) +
  stat_compare_means(data = violin_dat,
                     method = "wilcox.test", #没有直接用差异分析的结果，但检验方法是一样的
                     mapping = aes(group = Group),
                     label ="p.signif",
                     hide.ns = F) +
  theme_bw()+#把背景设置为白底
  theme(plot.title = element_text(hjust =0.5,colour="black",face="bold",size=18), # 将图表标题居中
        axis.text.x=element_text(angle=45,hjust=1,colour="black",face="bold",size=10), #设置x轴刻度标签的字体显示倾斜角度为45度，并向下调整1(hjust = 1)，字体大小为14
        axis.text.y=element_text(hjust=0.5,colour="black",size=12), #设置y轴刻度标签的字体簇，字体大小，字体样式为plain
        axis.title.x=element_text(size=16,face="bold"),#设置x轴标题的字体属性
        axis.title.y=element_text(size=14,face="bold"), #设置y轴标题的字体属性
        legend.text=element_text(face="bold", hjust = 0.5,colour="black", size=11), #设置图例的子标题的字体属性
        legend.title=element_text(face="bold", colour="black", size=11),#设置图例的总标题的字体属性
        text=element_text(family = 'Times'),
        #legend.justification=c(-0.1,1.2), #可调整图例的位置。##(1,1)第一个1是调整图例在图的内外(左右移动)，第二个1是在图中上下移动。
        #legend.position=c(0, 1.04), #legend.position=c(0,1)左上角，(1,1)是在右上角。
        panel.grid.major = element_blank(), #不显示网格线
        panel.grid.minor = element_blank()) #不显示网格线
boxplot_diff_TIICs
ggsave('02.ssgsea_Box.pdf',boxplot_diff_TIICs,w=10,h=6)
ggsave('02.ssgsea_Box.png',boxplot_diff_TIICs,w=10,h=6)

# 细胞相关性----
tiics_result <- read.csv('./01.ssgsea_result_cell.csv',check.names = F, row.names = 1) 
#tiics_result <- tiics_result[, group$sample] %>% as.matrix()
tiics_result <- t(tiics_result) %>% as.data.frame()
#tiics_result <- tiics_result[rownames(expr),]

diff <- read.csv('./02.cell_diff_wilcox_test.csv')
tiics_result <- tiics_result[,diff$immune_cell]
res3 <- tiics_result
# #过滤掉表达为0的
# res3 <- res3[,which(colSums(res3) > 0)]
# res3 <- res3[,order(colnames(res3),decreasing = F)]
library(ggcorrplot)
cor_data <- cor(res3,method="spearman")
corp <- cor_pmat(res3)

write.csv(cor_data,'03.cell_cor_r.csv',quote=F)
write.csv(corp,'03.cell_cor_p.csv',quote=F)
# 相关性热图----
library(ggcorrplot)
library(corrplot)
pdf("03.cell_corHeatmap.pdf",height=14,width=14,family='Times')           
col1 <- colorRampPalette(c("#3300CC", "white", "#CC0000"))
corr_plot<-corrplot(cor_data,
                    tl.cex=1.5,
                    method = "square", #square,circle,method = 'shade'
                    is.corr = T,
                    type = "full", #lower,upper,full
                    p.mat = corp,
                    insig = "blank",
                    outline = "white",
                    addCoef.col ="black",
                    col = col1(200),
                    tl.col = 'black',
                    tl.offset = 0.4,
                    number.font = 2,
                    cl.cex = 1.5,
                    number.cex = 0.7
)
dev.off()

png("03.cell_corHeatmap.png",height=14,width=14,family='Times',units='in',res=600)           
col1 <- colorRampPalette(c("#3300CC", "white", "#CC0000"))
corr_plot<-corrplot(cor_data,
                    tl.cex=1.5,
                    method = "square", #square,circle,method = 'shade'
                    is.corr = T,
                    type = "full", #lower,upper,full
                    p.mat = corp,
                    insig = "blank",
                    outline = "white",
                    addCoef.col ="black",
                    col = col1(200),
                    tl.col = 'black',
                    tl.offset = 0.4,
                    number.font = 2,
                    cl.cex = 1.5,
                    number.cex = 0.7
)
dev.off()
#  生物标志物与关键免疫细胞相关性----
gene <- read.table("/data/nas1/zhuxuying/09.CSZK-20209-1/05_ROC/03.rocgene.txt", header = T)
model_gene <- gene$x
model_gene
expr <- expr[model_gene,] %>% t %>% as.data.frame()
colnames(train_group) <- c('sample', 'group')

tiics_result <- read.csv('./01.ssgsea_result_cell.csv',check.names = F, row.names = 1) 
tiics_result <- tiics_result[, train_group$sample] %>% as.matrix()
tiics_result <- t(tiics_result) %>% as.data.frame()
tiics_result <- tiics_result[rownames(expr),]

diff <- read.csv('./02.cell_diff_wilcox_test.csv')
tiics_result <- tiics_result[,diff$immune_cell]

identical(rownames(expr), rownames(tiics_result))

cor_r <- cor(expr,tiics_result,method = "spearman") 
#cor_p <- WGCNA::corPvalueStudent(cor_r,length(rownames(dat_exp_diff)))
library(psych)
d <- corr.test(expr,tiics_result,use="complete",method = 'spearman')
cor_p <- d$p
cor_r2 <- cor_r %>% as.data.frame %>% tibble::rownames_to_column(var = "gene") %>%
  tidyr::gather(., cell,Correlation,-gene)#转换数据长短 cor
cor_p2 <- cor_p %>% as.data.frame %>% tibble::rownames_to_column(var = "gene") %>% 
  tidyr::gather(., cell, Pvalue, -gene)#转换数据长短 p

cor_dat <- cbind(cor_r2, cor_p2)[,c("gene","cell","Correlation","Pvalue")]
#cor_dat <- cor_dat[cor_dat$Cell %in% stat_res$Cell,]
write.csv(cor_dat,"04.correlation_cor.csv")

#棒棒糖图--------------
cor_dat.p0.05 <- cor_dat[cor_dat$Pvalue<0.05,]
correlation.dat <- cor_dat.p0.05[order(cor_dat.p0.05$Correlation),]

for (i in 4) {
  #i <- 1
  gene.name <- gene$x[i]
  correlation <- correlation.dat[correlation.dat$gene==gene.name,]
  p0<-ggdotchart(correlation, x = "cell", y = "Correlation",
                 dot.size ='Correlation',
                 # filled.contour(p.value,col=Lab.palette(20)),
                 color ='Pvalue',
                 # label='sig',
                 #  font.label = list( size = 9),
                 #ylab="mgp = c(3, 2, 0)",
                 # font.label = list(size=10,face="bold",color='black',position="dodge",
                 #                   vjust=0.5),
                 #  y.label=0.7,
                 # palette = palette,
                 # 按照cyl填充颜色
                 # palette = palette, # 修改颜色
                 sorting = "descending",
                 add = "segments",                             # 添加棒子
                 rotate = TRUE,
                 ggtheme = theme_pubr(),                        # 改变主题
                 ylab="Correlation",
                 xlab='',
                 # dot.size = 6 ,
                 title=gene.name
  )+scale_colour_gradient( high = "#66CDAA",low = "#4682B4")
  p10<-p0+theme(legend.position = "right",
                panel.background = element_blank())+geom_hline(aes(yintercept=0),linetype="dashed",lwd = 0.2)+
    theme(axis.title.x =element_text(size=15,family = "Times", face = "bold"),
          axis.text.x =element_text(size=12,family = "Times", face = "bold"),
          axis.title.y =element_text(size=20,family = "Times", face = "bold"),
          axis.text.y=element_text(size=12,family = "Times", face = "bold"),
          plot.title=element_text(size=20,family = "Times", face = "bold",hjust=0.5),
          legend.text = element_text(size = 16, family = "Times"),
          legend.title = element_text(size = 18, family = "Times",face = "bold"))+
    theme(panel.grid.major=element_blank(),panel.grid.minor=element_blank())
  p10
  ggsave(file=paste0('04.correlation_',gene.name,'.png'), height = 6, width = 8, p10)
  ggsave(file=paste0('04.correlation_',gene.name,'.pdf'), height = 6, width = 8, p10) 
}

# # 相关性热图带显著性----
# data <- read.csv('04.correlation_cor.csv',row.names = 1,check.names = F)
# data <- data %>%
#   mutate(text = case_when( #设置label，并加入判断，当P值符合特定条件就显示"\n"外加特定数量的*号
#     Pvalue <= 0.001 ~ "\n***", #P<0.001就显示回车加三个星号
#     between(Pvalue, 0.001, 0.01) ~ "\n**", #P为0.001-0.01 显示回车加两个*号
#     between(Pvalue, 0.01, 0.05) ~ "\n*",  #P为0.01-0.05 显示回车加一个星号
#     T ~ ""))
# # data <- data %>%
# #   mutate(text = case_when(  # 一定要 get 到 case_when() 函数奥秘
# #     Pvalue > 0 ~ paste(round(Pvalue, 2), "+"), # round() 只保留两位小数
# #     Pvalue < 0 ~ paste(round(Pvalue, 2), "-")))
# p <- 
#   ggplot(data, aes(gene, cell)) + 
#   geom_tile(aes(fill = Pvalue), colour = "grey", size = 1)+
#   scale_fill_gradient2(low = "#5C5DAF",mid = "white",high = "#EA2E2D") + # 这里可以用 windowns 小工具 takecolor 取色，看中哪个文章就吸哪个文章
#   # 比如这篇 https://www.nature.com/articles/nmeth.1902 
#   geom_text(aes(label = text),col ="black",size = 5) +
#   theme_minimal() + # 不要背景
#   theme(axis.title.x=element_blank(), # 去掉 title
#         axis.ticks.x=element_blank(), # 去掉x 轴
#         axis.title.y=element_blank(), # 去掉 y 轴
#         axis.text.x = element_text(hjust = 1, size = 9, face = "bold"), # 调整x轴文字，字体加粗
#         axis.text.y = element_text(size = 10, face = "bold")) + #调整y轴文字
#   labs(fill =paste0(" * p < 0.05","\n\n","** p < 0.01","\n\n","Correlation")) +   # 修改 legend 内容
#   scale_x_discrete(position = "top") #
# p
# ggsave(file=paste0('03.correlation_biomarker_','.png'), height = 4, width = 10, p)
# ggsave(file=paste0('03.correlation_biomarker_','.pdf'), height = 4, width = 10, p)

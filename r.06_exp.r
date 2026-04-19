rm(list = ls())
setwd("/data/nas1/zhuxuying/09.CSZK-20209-1/")
if (!dir.exists("06_exp")) {dir.create("06_exp")}
setwd("06_exp")

library(magrittr)
library(dplyr)

library(tidyr)
library(ggplot2)
library(ggpubr)
library(rstatix)
library(tidyverse)

#训练集GSE65682-------- 
intersect_gene <- read.table("/data/nas1/zhuxuying/09.CSZK-20209-1/05_ROC/03.rocgene.txt", header = T)

train_expr <- read.delim2('/data/nas1/zhuxuying/09.CSZK-20209-1/00_rawdata/01.GSE65682_expr.csv',row.names = 1,check.names = F)
train_group <- read.delim2('/data/nas1/zhuxuying/09.CSZK-20209-1/00_rawdata/01.GSE65682_group.csv',row.names = 1,check.names = F)

colnames(train_expr) == train_group$sample
table(train_group$group)

train.dat_1 <- train_expr
train.dat_1 <- train.dat_1[intersect_gene$x,]%>%t%>%data.frame()
train.dat_1$sample <- rownames(train.dat_1)
train.dat_1$group = train_group[match(train.dat_1$sample,train_group$sample),2]

aa_1 <- gather(data = train.dat_1,key = gene,value = Expression,-c("sample","group"))
aa_1$Expression <- as.numeric(aa_1$Expression)
# 画箱线图
# 添加差异分析p值
# DEGs <- read.table("../01_DEG/02.DEGs_sig.csv",row.names = 1,sep=",",head=T)
# DEGs$GeneSymbol <- rownames(DEGs)
# violin_dat1 <- merge(aa_1, DEGs, by.x = "gene", by.y = "GeneSymbol")
# violin_dat1 <- violin_dat1 %>%
#   add_significance("pvalue")

#画箱线图
pdf("01.intersect_gene_Expression_GSE65682.pdf",w=8,h=6)
ggplot(aa_1, aes(x=gene, y=Expression, fill = group)) +
  scale_fill_manual(values = c("#20B2AA","red")) + #设置颜色
  ylim(2,10)+
  geom_boxplot()+
  stat_compare_means(aes(group = group),method = 'wilcox.test',label = "p.signif",cex=4)+
  # annotate(geom = "text", x = violin_dat1$gene, y = 19, size = 5,#(修改显著问题)
  #          label =as.character(violin_dat1$pvalue.signif)) +
  xlab("Gene Name") +
  ylab("Expression") +
  labs(title = "GSE65682_Expression of intersect_gene")+
  theme(panel.background=element_blank(),panel.border=element_rect(linetype="solid",fill=NA))+#去除背景加上黑色外边框
  theme(axis.text.x=element_text(face = "bold", color="gray50",angle = 70,vjust = 1, hjust = 1 ))#angle = 70表示横轴标题倾斜70度
dev.off()

png("01.intersect_gene_Expression_GSE65682.png",w=600,h=400)
ggplot(aa_1, aes(x=gene, y=Expression, fill = group)) +
  scale_fill_manual(values = c("#20B2AA","red")) + #设置颜色
  ylim(2,10)+
  geom_boxplot()+
  stat_compare_means(aes(group = group),method = 'wilcox.test',label = "p.signif",cex=4)+
  # annotate(geom = "text", x = violin_dat1$gene, y = 19, size = 5,#(修改显著问题)
  #          label =as.character( violin_dat1$pvalue.signif)) +
  xlab("Gene Name") +
  ylab("Expression") +
  labs(title = "GSE65682_Expression of intersect_gene")+
  theme(panel.background=element_blank(),panel.border=element_rect(linetype="solid",fill=NA))+#去除背景加上黑色外边框
  theme(axis.text.x=element_text(face = "bold", color="gray50",angle = 70,vjust = 1, hjust = 1 ))#angle = 70#表示横轴标题倾斜70度
dev.off()


# 验证集 GSE28750-------- 
train_expr <- read.delim2('/data/nas1/zhuxuying/09.CSZK-20209-1/00_rawdata/04.GSE28750_expr.csv',row.names = 1,check.names = F)
train_group <- read.delim2('/data/nas1/zhuxuying/09.CSZK-20209-1/00_rawdata/04.GSE28750_group.csv',row.names = 1,check.names = F)

table(train_group$group)
train.dat_1 <- train_expr
train.dat_1 <- train.dat_1[intersect_gene$x,]%>%t%>%data.frame()
train.dat_1$sample <- rownames(train.dat_1)
train.dat_1$group = train_group[match(train.dat_1$sample,train_group$sample),2]

aa_1 <- gather(data = train.dat_1,key = gene,value = Expression,-c("sample","group"))
aa_1$Expression <- as.numeric(aa_1$Expression)

#Wilcoxon检验
pdf("02.intersect_gene_Expression_GSE28750.pdf",w=8,h=6)
ggplot(aa_1, aes(x=gene, y=Expression, fill = group)) +
  scale_fill_manual(values = c("#20B2AA","red")) + #设置颜色
  ylim(6,11)+
  geom_boxplot()+
  stat_compare_means(aes(group = group),method = 'wilcox.test',label = "p.signif",cex=4)+
  xlab("Gene Name") + 
  ylab("Expression") + 
  labs(title = "GSE28750_Expression of intersect_gene")+ 
  theme(panel.background=element_blank(),panel.border=element_rect(linetype="solid",fill=NA))+#去除背景加上黑色外边框
  theme(axis.text.x=element_text(face = "bold", color="gray50",angle = 70,vjust = 1, hjust = 1 ))#angle = 70表示横轴标题倾斜70度
dev.off()

png("02.intersect_gene_Expression_GSE28750.png",w=600,h=400)
ggplot(aa_1, aes(x=gene, y=Expression, fill = group)) +
  scale_fill_manual(values = c("#20B2AA","red")) + #设置颜色
  ylim(6,11)+
  geom_boxplot()+
  stat_compare_means(aes(group = group),method = 'wilcox.test',label = "p.signif",cex=4)+
  xlab("Gene Name") + 
  ylab("Expression") + 
  labs(title = "GSE28750_Expression of intersect_gene")+ 
  theme(panel.background=element_blank(),panel.border=element_rect(linetype="solid",fill=NA))+#去除背景加上黑色外边框
  theme(axis.text.x=element_text(face = "bold", color="gray50",angle = 70,vjust = 1, hjust = 1 ))#angle = 70表示横轴标题倾斜70度
dev.off()

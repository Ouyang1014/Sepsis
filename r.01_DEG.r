rm(list = ls())
setwd("/data/nas1/zhuxuying/09.CSZK-20209-1/")
if (!dir.exists("01_DEG")) {dir.create("01_DEG")}
setwd("01_DEG")

#GSE65682
train_expr <- read.delim2('/data/nas1/zhuxuying/09.CSZK-20209-1/00_rawdata/01.GSE65682_expr.csv',row.names = 1,check.names = F)
train_group <- read.delim2('/data/nas1/zhuxuying/09.CSZK-20209-1/00_rawdata/01.GSE65682_group.csv',row.names = 1,check.names = F)
colnames(train_expr) == train_group$sample
table(train_group$group)

library(limma)
group_list <- train_group
expr <- as.data.frame(lapply(train_expr, as.numeric))
rownames(expr) <- rownames(train_expr)
group_list$group <- factor(group_list$group)
design <- model.matrix(~0 + group_list$group)
rownames(design) <- group_list$sample
colnames(design) <- levels(group_list$group)
compare <- makeContrasts("Sepsis-Control", levels = design)
compare

fit <- lmFit(expr, design)
fit2 <- contrasts.fit(fit, compare)
fit3 <- eBayes(fit2)
res <- topTable(fit3, coef = 1, number = Inf, sort.by = "logFC", 
                adjust.method = "BH")
dim(res)
logfc <- 0.5
res$change <- as.factor(
  ifelse(res$P.Val < 0.05 & abs(res$logFC) > logfc,
         ifelse(res$logFC > logfc,'Up','Down'),'Not')
)
table(res$change)
# Down  Not   Up 
# 2722 6869 1270 
sig_res <- res[which(res$change %in% c("Up", "Down")),]
table(sig_res$change)

write.table(res, file = "01.DEG_all_res.xls", quote = F, sep = "\t")
write.table(sig_res, file = "02.DEG_sig_res.xls", quote = F, sep = "\t")

# 火山图------
library(ggplot2)
library(ggthemes)
library(RColorBrewer)
library(Ipaper)
library(scales)
library(ggrepel)
dat_rep <- res[rownames(res)%in%
                 rownames(rbind(head(sig_res[order(sig_res$logFC,decreasing = T),],10),
                                head(sig_res[order(sig_res$logFC,decreasing = F),],10))),]
volcano_plot <- ggplot(data = res, 
                       aes(x = logFC,
                           y = -log10(P.Value), 
                           color =change)) +
  scale_color_manual(values = c("#20B2AA", "darkgray","red")) +
  scale_x_continuous(breaks = c(-10,-6,-3,-1.5,0,1.5,3,6,10)) +
  scale_y_continuous(trans = "log1p",
                     breaks = c(0,1,5,10,20,50, 100,200)) +
  geom_point(size = 1.2, alpha = 0.4, na.rm=T) +
  theme_bw(base_size = 12, base_family = "Times") +
  geom_vline(xintercept = c(-0.5,0.5),
             lty = 4,
             col = "darkgray",
             lwd = 0.6)+
  geom_hline(yintercept = -log10(0.05),
             lty = 4,
             col = "darkgray",
             lwd = 0.6)+
  theme(legend.position = "right",
        panel.grid = element_blank(),
        legend.title = element_blank(),
        legend.text = element_text(face="bold",
                                   color="black",
                                   family = "Times",
                                   size=13),
        plot.title = element_text(hjust = 0.5),
        axis.text.x = element_text(face = "bold",
                                   color = "black",
                                   size = 15),
        axis.text.y = element_text(face = "bold",
                                   color = "black",
                                   size = 15),
        axis.title.x = element_text(face = "bold",
                                    color = "black",
                                    size = 15),
        axis.title.y = element_text(face = "bold",
                                    color = "black",
                                    size = 15)) +
  geom_label_repel(
    data = dat_rep,
    aes(label = rownames(dat_rep)),
    max.overlaps = 20,
    size = 4,
    box.padding = unit(0.5, "lines"),
    min.segment.length = 0,
    point.padding = unit(0.8, "lines"), segment.color = "black", show.legend = FALSE )+
  labs(x = "log2 (Fold Change)",
       y = "-log10 (P.Value)")
volcano_plot
ggsave('03.volcano.png', volcano_plot,width = 8, height = 6)
ggsave('03.volcano.pdf', volcano_plot,width = 8, height = 6)
dev.off()

# 密度热图------
library(ComplexHeatmap)

rt <- train_expr
rt <- rt[rownames(sig_res),]
heat<-rt[rownames(dat_rep),]
heat[,1:802] <- as.data.frame(lapply(heat[,1:802],as.numeric))
x<-log2(heat+1)
mat <- t(scale(t(x)))#归一化
df1 <- as.data.frame(mat)
mat[mat < (-2)] <- (-2)

pdf('04.heatmap.pdf',  w=6,h=6,family='Times')
densityHeatmap(mat ,title = "Distribution as heatmap", ylab = " ",height = unit(6, "cm")) %v%
  HeatmapAnnotation(Group = train_group$group, col = list(Group = c("Sepsis" = "#B72230", "Control" = "#104680"))) %v%
  Heatmap(mat, 
          row_names_gp = gpar(fontsize = 9),
          show_column_names = F,
          show_row_names = T,
          ###show_colnames = FALSE,
          name = "expression", 
          ###cluster_cols = F,
          cluster_rows = T,
          height = unit(6, "cm"),
          #cluster_columns = FALSE,
          ###cluster_rows = FALSE,
          col = colorRampPalette(c("#20B2AA", "white","red"))(100))
dev.off()

png('04.heatmap.png',w=6,h=6,units='in',res=600,family='Times')
densityHeatmap(mat ,title = "Distribution as heatmap", ylab = " ",height = unit(6, "cm")) %v%
  HeatmapAnnotation(Group = train_group$group, col = list(Group = c("Sepsis" = "#B72230", "Control" = "#104680"))) %v%
  Heatmap(mat, 
          row_names_gp = gpar(fontsize = 9),
          show_column_names = F,
          show_row_names = T,
          ###show_colnames = FALSE,
          name = "expression", 
          ###cluster_cols = F,
          cluster_rows = T,
          height = unit(6, "cm"),
          #cluster_columns = FALSE,
          ###cluster_rows = FALSE,
          col = colorRampPalette(c("#20B2AA", "white","red"))(100))
dev.off()

#山脊图
lapply(c('clusterProfiler','enrichplot','patchwork'), 
       function(x) {library(x, character.only = T)})
lapply(c('org.Hs.eg.db','stringr','dplyr'), 
       function(x) {library(x, character.only = T)})
deg <-res
head(deg)
logFC_t=0.5
deg$g=ifelse(deg$P.Value>0.05,'stable',
             ifelse( deg$logFC > logFC_t,'UP',
                     ifelse( deg$logFC < -logFC_t,'DOWN','stable') )
)
table(deg$g)

deg$symbol=rownames(deg)
df <- bitr(unique(deg$symbol), fromType = "SYMBOL",
           toType = c( "ENTREZID"),
           OrgDb = org.Hs.eg.db)
DEG=deg
DEG=merge(DEG,df,by.y='SYMBOL',by.x='symbol')
data_all_sort <- DEG %>% 
  arrange(desc(logFC))

geneList = data_all_sort$logFC #把foldchange按照从大到小提取出来
names(geneList) <- data_all_sort$ENTREZID #给上面提取的foldchange加上对应上ENTREZID
head(geneList)
# 57126      383     4317     3240   338339   199675 
# 6.156145 5.463228 5.116849 4.690181 4.442460 4.426815 
class(geneList)
kk2 <- gseKEGG(geneList     = geneList,
               organism     = 'hsa',
               nPerm        = 10000,
               minGSSize    = 10,
               maxGSSize    = 200,
               pvalueCutoff = 0.05,
               pAdjustMethod = "none" )

class(kk2)
colnames(kk2@result)
kegg_result <- as.data.frame(kk2)
# [1] "hsa00430" "hsa00360" "hsa00350" "hsa04710" "hsa00982" "hsa00650"
png(filename = "05.ridgeplot.png",width=10,height = 8,units = "in",bg="white",res=600,family='Times')
ridgeplot(kk2, 10)
dev.off()
pdf("05.ridgeplot.pdf",width=10,height = 8,family='Times',onefile=FALSE)
ridgeplot(kk2, 10)
dev.off()



















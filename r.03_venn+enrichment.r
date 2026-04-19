rm(list = ls())
setwd("/data/nas1/zhuxuying/09.CSZK-20209-1/")
if (!dir.exists("03_venn+enrichment")) {dir.create("03_venn+enrichment")}
setwd("03_venn+enrichment")

library(magrittr)
library(org.Hs.eg.db)
DEG<- read.table("/data/nas1/zhuxuying/09.CSZK-20209-1/01_DEG/02.DEG_sig_res.xls",sep = "\t",header=T)
DEGs<- rownames(DEG)

WGCNA <- read.csv("/data/nas1/zhuxuying/09.CSZK-20209-1/02_WGCNA/11.module.txt",sep = "\t",header=F)
WGCNA <- WGCNA$V1

IRGs <- read.csv("/data/nas1/zhuxuying/09.CSZK-20209-1/00_rawdata/03.IRGs.csv",sep = "\t",header=T)
IRGs <- IRGs$Symbol

datalist <- list("DEGs"=DEGs,
                 "PRGs_WGCNA"=WGCNA,
                 "IRGs"=IRGs)
# symbol交集
library(grid)
library(ggvenn)
pdf('01.venn.pdf',w=6,h=6)
ggvenn(datalist,
       c('DEGs',"PRGs_WGCNA","IRGs"),
       fill_color = c("#FF6D00FF","#7570B3","#b2e7cb"),
       show_percentage = T,
       fill_alpha = 0.5,
       stroke_alpha = 1,
       stroke_size = 0.4,
       text_size = 5,
       stroke_color=NA,
       stroke_linetype="solid",
       set_name_color=c("#FF6D00FF","#7570B3","#b2e7cb"),
       set_name_size = 8,
       text_color = 'black'
)
dev.off()

veengene<-Reduce(intersect,list(DEGs,WGCNA,IRGs))
write.table(veengene,"02.venn_gene.txt", sep = "\t", col.names = T, row.names = T, quote = F)

#富集分析
library(magrittr)
library(clusterProfiler)
library(org.Hs.eg.db)
diff_gene <-veengene
gene_transform <- bitr(diff_gene,
                       fromType = "SYMBOL",
                       toType = c("ENTREZID"),#ENTREZID ENSEMBL
                       OrgDb = "org.Hs.eg.db")
dim(gene_transform)
# [1] 30    2
#GO---------------------------------------------------------------
go <- enrichGO(gene = gene_transform$ENTREZID, 
               OrgDb = org.Hs.eg.db,
               keyType = "ENTREZID", 
               ont = "ALL",
               pAdjustMethod = "BH",
               pvalueCutoff = 0.05,
               qvalueCutoff = 2,
               readable = TRUE)
go_result_origin <- go@result 
methord <- "p.adjust"
# methord <- "pvalue"
go_result <- go_result_origin[go_result_origin[,methord]<0.05,]
go_result <- go_result[order(go_result[,methord]),]
write.csv(go_result,"03.GO_Sigdiff.csv")
table(go_result$ONTOLOGY)
# BP  CC  MF 
# 128  11  16 
library(GOplot)
go_circl <- data.frame(Category = go_result$ONTOLOGY,
                       ID = go_result$ID,
                       Term = go_result$Description, 
                       Genes = gsub("/", ", ", go_result$geneID), 
                       adj_pval = go_result$p.adjust)
# DEG <- read.table("/data/nas1/zhuxuying/08.YQSJZ-10405-1/02_DEG/01_AML/02.DEG_sig_res.xls",row.names = 1)
DEG <- cbind(row.names(DEG),DEG)
genelist <- data.frame(ID = DEG$"row.names(DEG)",
                       logFC = DEG$logFC)
row.names(genelist) <- genelist[,1]
circ <- circle_dat(go_circl, genelist)
circ <- circ[order(circ$adj_pval,-abs(circ$logFC)),]#排序 校正p从小到大，logfc绝对值从大到小
go_plot <- function(){
  GOCircle(circ,rad1=3.5,
           rad2=5,
           label.size=4,#条目字体大小
           lfc.col=c('#FF6347'),#如果只是上调或者下调调单色
           nsub=10)}

pdf("03.GO_circ.pdf",width = 12,height =6,family = "Times")
go_plot()
dev.off()
png("03.GO_circ.png",width = 12,height =6,family="Times",units = "in",res = 300)
go_plot()
dev.off()

# KEGG --------------------------------------------------------------------
kegg <- enrichKEGG(gene = gene_transform$ENTREZID,
                   keyType = "kegg",
                   organism = "hsa",
                   pAdjustMethod = "BH",
                   pvalueCutoff = 0.05)
kegg <- setReadable(kegg, OrgDb = org.Hs.eg.db, keyType="ENTREZID")
kegg_result_origin <- kegg@result
kegg_result <- kegg_result_origin[kegg_result_origin[,methord]<0.05,]
kegg_result <- kegg_result[order(kegg_result[,methord]),]

dim(kegg_result)
#7 9
write.csv(kegg_result,"04.KEGG_Sigdiff.csv")
kegg_circl <- data.frame(Category = rep("kegg",nrow(kegg_result)),
                         ID = kegg_result$ID,
                         Term = kegg_result$Description,
                         Genes = gsub("/", ", ", kegg_result$geneID),
                         adj_pval = kegg_result[,methord])
circ_keggplot <- circle_dat(kegg_circl,genelist)
circ_keggplot <- circ_keggplot[order(circ_keggplot$adj_pval,-abs(circ_keggplot$logFC)),]
# circ_keggplot$term[circ_keggplot$term=="AGE-RAGE signaling pathway in diabetic complications"] <- paste0("AGE-RAGE signaling pathway \n in diabetic complications")
kegg_plot <- function(){GOCircle(circ_keggplot,rad1=3.5,rad2=5,label.size=3,lfc.col=c('#FF6347'),nsub=7)}
width <- 11
height <- 6
pdf("04.KEGG_circ.pdf",width = width,height = height,family = "Times")
kegg_plot()
dev.off()
png("04.KEGG_circ.png",width = width,height = height,family="Times",units = "in",res = 300)
kegg_plot()
dev.off()



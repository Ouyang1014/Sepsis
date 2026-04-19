rm(list = ls())
setwd("/data/nas1/zhuxuying/09.CSZK-20209-1/")
if (! dir.exists("./09_GSEA")){
  dir.create("./09_GSEA")
}
setwd("./09_GSEA")

library(magrittr)
library(stringr)
library(dplyr)
library(org.Hs.eg.db)
library(AnnotationDbi)

hub <- read.table("/data/nas1/zhuxuying/09.CSZK-20209-1/05_ROC/03.rocgene.txt", header = T)
hub_gene <- hub$x
length(hub_gene)

train_expr <- read.delim2('/data/nas1/zhuxuying/09.CSZK-20209-1/00_rawdata/01.GSE65682_expr.csv',row.names = 1,check.names = F)

expr <- as.data.frame(lapply(train_expr, as.numeric))
rownames(expr) <- rownames(train_expr)
# log2 transformation
ex <- expr
qx <- as.numeric(quantile(ex, c(0., 0.25, 0.5, 0.75, 0.99, 1.0), na.rm=T))
LogC <- (qx[5] > 100) || (qx[6]-qx[1] > 50 && qx[2] > 0)
if (LogC) { ex[which(ex <= 0)] <- NaN 
expr <- log2(ex) }
dim(expr)
exprSet <- expr

all.gene <- AnnotationDbi::select(org.Hs.eg.db, rownames(exprSet), "ENTREZID", "SYMBOL")
exprSet <- merge(exprSet, all.gene, by.x = "row.names", by.y  = "SYMBOL") %>% 
  dplyr::distinct(ENTREZID, .keep_all = T) %>% na.omit()
rownames(exprSet) <- NULL
exprSet <- exprSet %>% tibble::column_to_rownames(var = "ENTREZID") %>% dplyr::select(-Row.names)

hub.gene = AnnotationDbi::select(org.Hs.eg.db, hub_gene, "ENTREZID", "SYMBOL")
hub_gene <- hub.gene$ENTREZID
hub_dat <- exprSet[hub_gene, ] %>% as.data.frame()
hub_dat2 <- cbind(GeneID = rownames(hub_dat), hub_dat)
write.table(hub_dat2, file = "01.Hub_gene.xls", sep = "\t", quote = F, col.names = T, row.names = F)


library(org.Hs.eg.db)
library(clusterProfiler)
library(msigdbr)
library(ggrepel)
library(enrichplot)
library(aplot)

gsea.plot = function(res.kegg, top.hall, gene){
  gsdata <- do.call(rbind, lapply(top.hall, enrichplot:::gsInfo, object = res.kegg))
  gsdata$Description = factor(gsdata$Description, levels = top.hall)
  p1 = ggplot(gsdata, aes_(x = ~x)) + xlab(NULL) + theme_classic(14) + 
    theme(panel.grid.major = element_line(colour = "grey92"), 
          panel.grid.minor = element_line(colour = "grey92"), 
          panel.grid.major.y = element_blank(), panel.grid.minor.y = element_blank()) + 
    scale_x_continuous(expand = c(0, 0)) +
    scale_color_brewer(palette = "Set1") +
    ggtitle(gene) +
    geom_hline(yintercept = 0, color = "black", size = 0.8) +
    geom_line(aes_(y = ~runningScore, color = ~Description), size = 1) +
    theme(legend.position = "right", legend.title = element_blank(), legend.background = element_rect(fill = "transparent")) +
    ylab("Running Enrichment Score") + 
    theme(axis.text.x = element_blank(), 
          axis.ticks.x = element_blank(), 
          axis.line.x = element_blank(),
          text = element_text(face = "bold", family = "Times"))
  i = 0
  for (term in unique(gsdata$Description)) {
    idx <- which(gsdata$ymin != 0 & gsdata$Description == term)
    gsdata[idx, "ymin"] <- i
    gsdata[idx, "ymax"] <- i + 1
    i <- i + 1 }
  p2 = ggplot(gsdata, aes_(x = ~x)) + geom_linerange(aes_(ymin = ~ymin, ymax = ~ymax, color = ~Description)) + xlab(NULL) + ylab(NULL) + 
    theme_classic(14) + theme(legend.position = "none", 
                              axis.ticks = element_blank(), 
                              axis.text = element_blank(), 
                              axis.line.x = element_blank(),
                              text = element_text(face = "bold", family = "Times")) + 
    scale_x_continuous(expand = c(0,0)) + 
    scale_y_continuous(expand = c(0,0)) + 
    scale_color_brewer(palette = "Set1")
  p = aplot::insert_bottom(p1, p2, height = 0.15)
  return(p)
}

df.m = msigdbr()
df.kegg = subset(df.m, gs_subcat == "CP:KEGG")[c(3,5)]
df.exp <- exprSet %>% t %>% as.data.frame() 

if (!dir.exists("02.GSEA")) {dir.create("02.GSEA")}
if (!dir.exists("03.GSEA_Res")) {dir.create("03.GSEA_Res")}
set.seed(8)
lapply(1:length(hub_gene), function(i){
  hub = hub_dat2$GeneID[i] %>% as.character()
  hub.exp = df.exp[[hub]]
  hub.cor = cor(df.exp, hub.exp, method = "spearman") %>% as.data.frame %>% na.omit
  hub.coreff = hub.cor[[1]]
  names(hub.coreff) = rownames(hub.cor)
  hub.coreff = hub.coreff[order(hub.coreff, decreasing = T)]
  res.kegg = GSEA(hub.coreff, TERM2GENE = df.kegg, pvalueCutoff = 0.05, seed = 1, pAdjustMethod = "BH", eps = 0)
  write.table(res.kegg, file = paste0("03.GSEA_Res/0", i, ".", hub.gene$SYMBOL[which(hub.gene$ENTREZID==hub)], ".res.xls"),
              sep = "\t", row.names = T, col.names = T, quote = F)
  top.kegg = res.kegg@result
  top.kegg = top.kegg[order(top.kegg$p.adjust, decreasing = F),]$Description[1:5]
  p = gsea.plot(res.kegg, top.kegg, hub.gene$SYMBOL[which(hub.gene$ENTREZID==hub)])
  fn1 = paste0("02.GSEA/", sprintf("%02d",i), ".", hub.gene$SYMBOL[which(hub.gene$ENTREZID==hub)], ".png")
  fn2 = paste0("02.GSEA/", sprintf("%02d",i), ".", hub.gene$SYMBOL[which(hub.gene$ENTREZID==hub)], ".pdf")
  ggsave(fn1, p, width = 12, height = 6, units = "in", limitsize = 300)
  ggsave(fn2, p, width = 12, height = 6, units = "in", limitsize = 300)
  return(0)
})


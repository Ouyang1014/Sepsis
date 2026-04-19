rm(list = ls())
setwd("/data/nas1/zhuxuying/09.CSZK-20209-1/05_ROC")
if (!dir.exists("01_train")) {dir.create("01_train")}
setwd("01_train")


#训练集GSE65682
library(magrittr)
hub_gene <- read.table("/data/nas1/zhuxuying/09.CSZK-20209-1/04_ML/12.hubgene.txt", header = T)

train_expr <- read.delim2('/data/nas1/zhuxuying/09.CSZK-20209-1/00_rawdata/01.GSE65682_expr.csv',row.names = 1,check.names = F)
train_group <- read.delim2('/data/nas1/zhuxuying/09.CSZK-20209-1/00_rawdata/01.GSE65682_group.csv',row.names = 1,check.names = F)
expr <- train_expr[hub_gene$x, train_group$sample]

# ROC
library(geomROC)
library(ROCit)
expr[,1:802] <- as.data.frame(lapply(expr[,1:802],as.numeric))
dat5 <- expr %>% t %>% as.data.frame() %>% tibble::rownames_to_column(var = "sample")
dat5 <- merge(dat5, train_group, by.x="sample")
roc_all_formula <-  ""
n <- 1
for (i in hub_gene$x){
  prefix <- sprintf("%02d", n)
  roc_gene <- paste("roc_",i,sep="")
  assign(roc_gene, rocit(score=dat5[,i],class=dat5$group, method = "binormal", negref = "Control"))
  roc_gene_plot <- paste("roc_", i, "_plot", sep="")
  assign(roc_gene_plot, ggplot()+geom_roc(get(roc_gene),color='red')+
           roc_diagonal()+
           theme_bw() +
           annotate('text',x=0.75,y=0.25,label=paste('AUC = ', round(get(roc_gene)[["AUC"]],3),sep=""),alpha=1,size=6,family = "Times")+
           labs(title = i) +
           theme(panel.grid = element_blank(),
                 plot.title = element_text(size = 20, face = "bold", family = "Times", hjust = 0.5),
                 panel.border = element_rect(fill=NA,color="black", size=1, linetype="solid"),
                 axis.title = element_text(size = 18, family = "Times", face = "bold"),
                 axis.text = element_text(face = "bold", size = 12),
                 legend.position = "none",
                 strip.text = element_text(colour = 'black', family = "Times", face = 'bold', size = rel(1)),
                 strip.background = element_rect(fill = "white"))
  )
  ggsave(filename = paste0(prefix,".",i,"_roc.png"), width = 5, height = 5, get(roc_gene_plot))
  ggsave(filename = paste0(prefix,".",i,"_roc.pdf"), width = 5, height = 5, get(roc_gene_plot))
  roc_all_formula <- paste(roc_all_formula, roc_gene_plot, sep="+")
  n <- n + 1
}

library(patchwork)
roc_all <- roc_ORM2_plot+roc_IL4R_plot+roc_LTB4R_plot+roc_KCNH2_plot+roc_IL10RB_plot+roc_ISG20L2_plot+roc_DCK_plot+plot_layout(ncol =4) 
roc_all
ggsave(filename = "08.all_gene_roc.pdf", height = 10, width = 25, roc_all)
ggsave(filename = "08.all_gene_roc.png", height = 10, width = 25, roc_all)


#验证集GSE54514
rm(list = ls())
setwd("/data/nas1/zhuxuying/09.CSZK-20209-1/05_ROC")
if (! dir.exists("./02_verify")){
  dir.create("./02_verify")
}
setwd("./02_verify")

library(magrittr)
hub_gene <- read.table("/data/nas1/zhuxuying/09.CSZK-20209-1/04_ML/12.hubgene.txt", header = T)
train_expr <- read.delim2('/data/nas1/zhuxuying/09.CSZK-20209-1/00_rawdata/04.GSE28750_expr.csv',row.names = 1,check.names = F)
train_group <- read.delim2('/data/nas1/zhuxuying/09.CSZK-20209-1/00_rawdata/04.GSE28750_group.csv',row.names = 1,check.names = F)
expr <- train_expr[hub_gene$x, train_group$sample]

# ROC
library(geomROC)
library(ROCit)
expr[,1:30] <- as.data.frame(lapply(expr[,1:30],as.numeric))
expr<-expr[-1,]
# expr<-log2(expr+1)
dat5 <- expr %>% t %>% as.data.frame() %>% tibble::rownames_to_column(var = "sample")
dat5 <- merge(dat5, train_group, by.x="sample")
roc_all_formula <-  ""
n <- 1
for (i in rownames(expr)){
  prefix <- sprintf("%02d", n)
  roc_gene <- paste("roc_",i,sep="")
  assign(roc_gene, rocit(score=dat5[,i],class=dat5$group, method = "binormal", negref = "Control"))
  roc_gene_plot <- paste("roc_", i, "_plot", sep="")
  assign(roc_gene_plot, ggplot()+geom_roc(get(roc_gene),color='red')+
           roc_diagonal()+
           theme_bw() +
           annotate('text',x=0.75,y=0.25,label=paste('AUC = ', round(get(roc_gene)[["AUC"]],3),sep=""),alpha=1,size=6,family = "Times")+
           labs(title = i) +
           theme(panel.grid = element_blank(),
                 plot.title = element_text(size = 20, face = "bold", family = "Times", hjust = 0.5),
                 panel.border = element_rect(fill=NA,color="black", size=1, linetype="solid"),
                 axis.title = element_text(size = 18, family = "Times", face = "bold"),
                 axis.text = element_text(face = "bold", size = 12),
                 legend.position = "none",
                 strip.text = element_text(colour = 'black', family = "Times", face = 'bold', size = rel(1)),
                 strip.background = element_rect(fill = "white"))
  )
  ggsave(filename = paste0(prefix,".",i,"_roc.png"), width = 5, height = 5, get(roc_gene_plot))
  ggsave(filename = paste0(prefix,".",i,"_roc.pdf"), width = 5, height = 5, get(roc_gene_plot))
  roc_all_formula <- paste(roc_all_formula, roc_gene_plot, sep="+")
  n <- n + 1
}

library(patchwork)
roc_all <- roc_IL4R_plot+roc_LTB4R_plot+roc_KCNH2_plot+roc_IL10RB_plot+roc_ISG20L2_plot+roc_DCK_plot+plot_layout(ncol =4) 
roc_all
ggsave(filename = "07.all_gene_roc.pdf", height = 10, width = 25, roc_all)
ggsave(filename = "07.all_gene_roc.png", height = 10, width = 25, roc_all)


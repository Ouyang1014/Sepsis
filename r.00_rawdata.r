rm(list = ls())
setwd("/data/nas1/zhuxuying/09.CSZK-20209-1/")
if (! dir.exists("./00_rawdata")){
  dir.create("./00_rawdata")
}
setwd("./00_rawdata")

#训练集
library(magrittr)
library(dplyr)
geo_num <- "GSE65682"

library(GEOquery)
if (grepl("_series_matrix.txt.gz", geo_num)){
  geom_file <- strsplit(geo_num, split=",")[[1]][1]
  anno_file <- strsplit(geo_num, split=",")[[1]][2]
  geo_num <- stringr::str_extract(string = geo_num, pattern = "GSE\\d*")
  query <- getGEO(filename = geom_file, destdir='./', AnnotGPL=TRUE)
  expr_raw <- query@assayData[["exprs"]]
  phenotype_raw <- query@phenoData@data
  gpl <- getGEO(filename = anno_file, destdir = ".")   
} else {
  if (file.exists(paste0(geo_num,"_series_matrix.txt.gz"))){unlink(paste0(geo_num,"_series_matrix.txt.gz"))}
  query <- getGEO(geo_num, getGPL = F, destdir = "./")
  gpl_num <- query[[1]]@annotation
  expr_raw <- exprs(query[[1]])
  phenotype_raw <- pData(query[[1]])
  gpl <- getGEO(gpl_num)
}

tryCatch(
  {
    if (file.exists(paste0(gpl_num,"_bioc.rda"))){unlink(paste0(gpl_num,"_bioc.rda"))}
    library(AnnoProbe)
    probe2gene <- idmap(gpl_num)
    expr_use <- filterEM(expr_raw, probe2gene)
    write.table(expr_use, file = paste0(geo_num, "_expr.xls"), sep = "\t", row.names = T, col.names = T, quote = F)
  }, warning = function(w){
    write.table(expr_raw, file = paste0(geo_num, "_expr_raw.xls"), sep = "\t", row.names = T, col.names = T, quote = F)
    anno_raw <- Table(gpl)
    write.table(anno_raw, file = paste0(geo_num, "_anno_raw.xls"), sep = "\t", row.names = F, col.names = T, quote = F)
  }, error = function(e){
    write.table(expr_raw, file = paste0(geo_num, "_expr_raw.xls"), sep = "\t", row.names = T, col.names = T, quote = F)
    anno_raw <- Table(gpl)
    write.table(anno_raw, file = paste0(geo_num, "_anno_raw.xls"), sep = "\t", row.names = F, col.names = T, quote = F)
  }, finally = {
    write.table(phenotype_raw, file = paste0(geo_num, "_phenotype.xls"), sep = "\t", row.names = T, col.names = T, quote = F)
  }
)

if (!exists("expr_use")){
  anno_raw <- read.delim2(paste0(geo_num, "_anno_raw.xls"))
  anno_raw[anno_raw == ""] <- NA
  # colname need reassign
  anno_raw <- anno_raw %>% 
    tidyr::separate(col="GENE.SYMBOL", into=c("GeneSymbol", "symbol2"), extra = "merge", fill = "right", sep=" ") %>% 
    subset(select=c("ID","GeneSymbol")) %>% na.omit()
  
  expr_raw <- read.table(paste0(geo_num, "_expr_raw.xls"), header = T, sep = "\t", check.names = F) %>% tibble::rownames_to_column(var = "ID")
  expr_use <- merge(anno_raw, expr_raw, by = "ID") %>% 
    dplyr::distinct(GeneSymbol, .keep_all = TRUE) %>% 
    tibble::column_to_rownames(var="GeneSymbol") %>% subset(select=-ID)
  dim(expr_use)
  write.table(expr_use, file = paste0(geo_num, "_expr_use.xls"), sep = "\t", row.names = T, col.names = T, quote = F)
}

#提取目标分组
train_expr <- expr_use
phe_dat <- phenotype_raw
train_group <- data.frame(sample = phe_dat$geo_accession, 
                          group = ifelse(grepl("healthy subject*", phe_dat$title), "Control", "Sepsis"))
train_group <- train_group[order(train_group$group),]
train_expr <- train_expr[, train_group$sample]
write.table(train_group, file = "01.GSE65682_group.csv", sep = "\t", quote = F, row.names=T,col.names=T)
write.table(train_expr, file = "01.GSE65682_expr.csv", sep = "\t", quote = F, row.names=T,col.names=T)
#提取生存数据
survival_dat<-phe_dat[,c(51,54)]
survival_dat <- survival_dat[which(survival_dat$`mortality_event_28days:ch1` %in% c("0", "1")),]
survival_dat$id <-rownames(survival_dat)
colnames(survival_dat) <- c("OS","OS.time","id")
write.table(survival_dat, file = "01.survival_dat.csv", sep = "\t", quote = F, row.names=T,col.names=T)

#验证集
library(magrittr)
library(dplyr)
geo_num <- "GSE28750"

library(GEOquery)
if (grepl("_series_matrix.txt.gz", geo_num)){
  geom_file <- strsplit(geo_num, split=",")[[1]][1]
  anno_file <- strsplit(geo_num, split=",")[[1]][2]
  geo_num <- stringr::str_extract(string = geo_num, pattern = "GSE\\d*")
  query <- getGEO(filename = geom_file, destdir='./', AnnotGPL=TRUE)
  expr_raw <- query@assayData[["exprs"]]
  phenotype_raw <- query@phenoData@data
  gpl <- getGEO(filename = anno_file, destdir = ".")   
} else {
  if (file.exists(paste0(geo_num,"_series_matrix.txt.gz"))){unlink(paste0(geo_num,"_series_matrix.txt.gz"))}
  query <- getGEO(geo_num, getGPL = F, destdir = "./")
  gpl_num <- query[[1]]@annotation
  expr_raw <- exprs(query[[1]])
  phenotype_raw <- pData(query[[1]])
  gpl <- getGEO(gpl_num)
}

tryCatch(
  {
    if (file.exists(paste0(gpl_num,"_bioc.rda"))){unlink(paste0(gpl_num,"_bioc.rda"))}
    library(AnnoProbe)
    probe2gene <- idmap(gpl_num)
    expr_use <- filterEM(expr_raw, probe2gene)
    write.table(expr_use, file = paste0(geo_num, "_expr.xls"), sep = "\t", row.names = T, col.names = T, quote = F)
  }, warning = function(w){
    write.table(expr_raw, file = paste0(geo_num, "_expr_raw.xls"), sep = "\t", row.names = T, col.names = T, quote = F)
    anno_raw <- Table(gpl)
    write.table(anno_raw, file = paste0(geo_num, "_anno_raw.xls"), sep = "\t", row.names = F, col.names = T, quote = F)
  }, error = function(e){
    write.table(expr_raw, file = paste0(geo_num, "_expr_raw.xls"), sep = "\t", row.names = T, col.names = T, quote = F)
    anno_raw <- Table(gpl)
    write.table(anno_raw, file = paste0(geo_num, "_anno_raw.xls"), sep = "\t", row.names = F, col.names = T, quote = F)
  }, finally = {
    write.table(phenotype_raw, file = paste0(geo_num, "_phenotype.xls"), sep = "\t", row.names = T, col.names = T, quote = F)
  }
)

if (!exists("expr_use")){
  anno_raw <- read.delim2(paste0(geo_num, "_anno_raw.xls"))
  anno_raw[anno_raw == ""] <- NA
  # colname need reassign
  anno_raw <- anno_raw %>% 
    tidyr::separate(col="GENE.SYMBOL", into=c("GeneSymbol", "symbol2"), extra = "merge", fill = "right", sep=" ") %>% 
    subset(select=c("ID","GeneSymbol")) %>% na.omit()
  
  expr_raw <- read.table(paste0(geo_num, "_expr_raw.xls"), header = T, sep = "\t", check.names = F) %>% tibble::rownames_to_column(var = "ID")
  expr_use <- merge(anno_raw, expr_raw, by = "ID") %>% 
    dplyr::distinct(GeneSymbol, .keep_all = TRUE) %>% 
    tibble::column_to_rownames(var="GeneSymbol") %>% subset(select=-ID)
  dim(expr_use)
  write.table(expr_use, file = paste0(geo_num, "_expr_use.xls"), sep = "\t", row.names = T, col.names = T, quote = F)
}

#提取目标分组
train_expr <- expr_use
phe_dat <- phenotype_raw
phe_dat <- phe_dat[which(phe_dat$"health status:ch1" %in% c("HEALTHY", "SEPSIS")),]
train_group <- data.frame(sample = phe_dat$geo_accession, 
                          group = ifelse(grepl("HEALTHY", phe_dat$"health status:ch1"), "Control", "Sepsis"))
train_group <- train_group[order(train_group$group),]
train_expr <- train_expr[, train_group$sample]
write.table(train_group, file = "04.GSE28750_group.csv", sep = "\t", quote = F, row.names=T,col.names=T)
write.table(train_expr, file = "04.GSE28750_expr.csv", sep = "\t", quote = F, row.names=T,col.names=T)

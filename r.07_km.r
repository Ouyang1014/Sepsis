rm(list = ls())
setwd("/data/nas1/zhuxuying/09.CSZK-20209-1/")
if(!dir.exists("07_KM")){dir.create("07_KM")}
setwd("07_KM")

survival_dat <- read.delim2('/data/nas1/zhuxuying/09.CSZK-20209-1/00_rawdata/01.survival_dat.csv',row.names = 1,check.names = F)
train_expr <- read.delim2('/data/nas1/zhuxuying/09.CSZK-20209-1/00_rawdata/01.GSE65682_expr.csv',row.names = 1,check.names = F)
train_group <- read.delim2('/data/nas1/zhuxuying/09.CSZK-20209-1/00_rawdata/01.GSE65682_group.csv',row.names = 1,check.names = F)
train_group <- train_group[which(train_group$group %in%  "Sepsis"),]
train_expr <- train_expr[, train_group$sample]
hub <- read.table("/data/nas1/zhuxuying/09.CSZK-20209-1/05_ROC/03.rocgene.txt", header = T)
hub_gene <- hub$x

#KM曲线
fpkm_1 <- train_expr [hub_gene,] %>%t %>% as.data.frame() %>% rownames_to_column(var = "id")
fpkm_tem <- merge(fpkm_1,survival_dat,by = "id")
rownames(fpkm_tem) <- fpkm_tem$id
fpkm_tem <- fpkm_tem[,-1]
df_merge <- fpkm_tem
df_merge[,1:4] <- as.data.frame(lapply(df_merge[,1:4],as.numeric))
library(survival)
library(survminer)
head(hub_gene)
# #中位数分组
# df_merge$EVA1B_risk <- ifelse(df_merge$EVA1B>median(df_merge$EVA1B), "High", "Low")
# df_merge$INPP5B_risk <- ifelse(df_merge$INPP5B>median(df_merge$INPP5B), "High", "Low")
#最佳截断值分组(以下代码改基因即可)
LTB4R_risk <- survminer::surv_cutpoint(df_merge, #数据集
                                       time = "OS.time", #生存时间
                                       event = "OS", #生存状态
                                       variables = "LTB4R"  #需要计算的数据列名
)
res<-data.frame(summary(LTB4R_risk)) #查看数据最佳截断点及统计量
res
df_merge$LTB4R_risk <- ifelse(df_merge[,"LTB4R"] > res["LTB4R",1],'High','Low' )
# cutpoint statistic
# IL4R 7.793867  2.769728
# cutpoint statistic
# LTB4R 6.271788  2.683399
# cutpoint statistic
# IL10RB 8.414123  2.509304
kmfit_out <- survfit(Surv(OS.time, OS) ~ LTB4R_risk, data = df_merge)
verify_km <-  ggsurvplot(kmfit_out,
                         pval = TRUE, 
                         pval.method = T,
                         conf.int = F,
                         legend.labs=c("High", "Low"),
                         legend.title="LTB4R_risk",
                         xlab = "Overall Survival (days)",
                         title="Train KM",
                         font.main = c(15,"bold"),
                         # risk.table = TRUE, 
                         risk.table.col = "strata", 
                         linetype = "strata", 
                         # surv.median.line = "hv",
                         font.family = "Times",
                         risk.table.y.text.col = T,
                         risk.table.y.text = T,
                         risk.table.height = 0.35,
                         ggtheme = theme_bw(), 
                         palette = c("#A73030FF", "#0073C2FF"))
verify_km
verify_km$plot <- verify_km$plot + labs(
  title    = "Survival Curves",
  subtitle = "Based on Kaplan-Meier Estimates"
)

pvalue <- stringr::str_extract(verify_km[["plot"]][["layers"]][[4]][["aes_params"]][["label"]],
                               "\\d.*")
verify_km[["plot"]][["layers"]][[4]][["aes_params"]][["label"]] <- as.expression(bquote(italic('p')==.(pvalue)))
verify_km
pdf(file = "02.LTB4R_risk_km.pdf", family = "Times", height = 6, width = 6, onefile = F)
print(verify_km)
dev.off()
png(filename = "02.LTB4R_risk_km.png", family = "Times", height = 6, width = 6, units = "in", res = 600)
print(verify_km)
dev.off()



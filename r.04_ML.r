rm(list = ls())
setwd("/data/nas1/zhuxuying/09.CSZK-20209-1/")
if (!dir.exists("04_ML")) {dir.create("04_ML")}
setwd("04_ML")

hub_gene <- read.table("/data/nas1/zhuxuying/09.CSZK-20209-1/03_venn+enrichment/02.venn_gene.txt", header = T)
train_expr <- read.delim2('/data/nas1/zhuxuying/09.CSZK-20209-1/00_rawdata/01.GSE65682_expr.csv',row.names = 1,check.names = F)
train_group <- read.delim2('/data/nas1/zhuxuying/09.CSZK-20209-1/00_rawdata/01.GSE65682_group.csv',row.names = 1,check.names = F)

data <- train_expr
group <- train_group
identical(colnames(data),group$sample)
data <- as.data.frame(t(data))
data <- data[, hub_gene$x]
data$sample<-rownames(data)
dat <- merge(data,group,by = "sample")
dat <- dat[order(dat[,32],decreasing = F),]
dat<-dat[,c(32,1:31)]
rownames(dat)<-dat$sample
dat<-dat[,-2]
dat$group <- gsub("Control","0",dat$group)   #（这里用1表示实验组，0表示对照组）
dat$group <- gsub("Sepsis","1",dat$group)
dat[,2:31] <- as.data.frame(lapply(dat[,2:31],as.numeric))
dat$group <- as.factor(dat$group)
#单因素Logistic 回归分析
Uni_glm_model=function(x){ #写循环函数
  FML=as.formula(paste0("group==1~",x)) #构筑分析，注意这里的Group为你准备数据中第二列的列名，不然运行不成功的。
  glm1<- glm(FML,family = binomial,data = dat) #单因素分析
  glm2=summary(glm1) #处理分析结果
  OR=round(exp(coef(glm1)),2) #提取风险率
  SE=glm2$coefficients[,2]
  CI5=round(exp(coef(glm1)-1.96*SE),2) #计算风险率范围
  CI95=round(exp(coef(glm1)+1.96*SE),2)
  CI=paste0(CI5,"-",CI95)
  P=signif(glm2$coefficients[,4],4) #提取P值，保留4位小数
  Uni_glm_model <- data.frame("characteristics"=x,
                              "OR"=OR,
                              "CI"=CI,
                              "p"=P)[-1,]
  return(Uni_glm_model)
}

variable.names=colnames(dat)[c(2:31)]
Uni_glm=lapply(variable.names,Uni_glm_model)
library(plyr) #启动程序包
Uni_glm=ldply(Uni_glm,data.frame) #整理成数据框
write.csv(Uni_glm,"01.log_result.csv") #保存结果
#画森林图
# Uni_glm<-read.delim2('/data/nas1/zhuxuying/09.CSZK-20209-1/04_ML/01.log_result.csv',sep = ",",head=F)
# Uni_glm <-Uni_glm[,-1]
# Uni_glm$"(95%CI)" <- Uni_glm$V4
# Uni_glm$V4<- paste(Uni_glm$V4, ")",sep= "")
# Uni_glm$"OR(95%CI)" <- paste(Uni_glm$V3, Uni_glm$V4, sep= "(")
# Uni_glm <-Uni_glm %>% separate("(95%CI)", c("OR_1","OR_2"), "-")
# Uni_glm <-Uni_glm[,-3]
# Uni_glm <-Uni_glm [,c(1,6,3,4,5,2)]
# colnames(c) <- c("Var","OR","Pvalue","OR_1","OR_2","OR_mean")
# Uni_glm$OR <- gsub("OR(CI)","OR(95%CI)",Uni_glm$OR)  
# Uni_glm$Pvalue <- gsub("p","Pvalue",Uni_glm$Pvalue)
# Uni_glm$OR_mean <- gsub("OR","",Uni_glm$OR_mean)
###绘制森林图###
library(forestplot)
fp<-read.delim2('/data/nas1/zhuxuying/09.CSZK-20209-1/04_ML/sengling.csv',sep = ",",head=T)
fp[,4:6] <- as.data.frame(lapply(fp[,4:6],as.numeric))
fp<-fp[-c(7,17,27),]
png(filename = "02.forestplot.png",width=10,height = 8,units = "in",bg="white",res=600,family='Times')
forestplot(labeltext=as.matrix(fp[,1:3]),
           mean=fp$OR_mean,
           lower=fp$OR_1,
           upper=fp$OR_2,
           zero=0,
           boxsize=0.1,
           lineheight = unit(7,'mm'),
           colgap=unit(2,'mm'),
           lwd.zero=1.5,
           lwd.ci=2,
           col=fpColors(box='#458B00',
                        summary='#8B008B',
                        lines = 'black',
                        zero = '#7AC5CD'),
           xlab="OR",
           lwd.xaxis =1,
           txt_gp = fpTxtGp(ticks = gpar(cex = 0.85),
                            xlab = gpar(cex = 0.8),
                            cex = 0.9),
           lty.ci = "solid",
           title = " ",
           line.margin = 0.08,
           graph.pos=2)
dev.off()
pdf("02.forestplot.pdf",width=10,height = 8,family='Times',onefile=FALSE)
forestplot(labeltext=as.matrix(fp[,1:3]),
           mean=fp$OR_mean,
           lower=fp$OR_1,
           upper=fp$OR_2,
           zero=0,
           boxsize=0.1,
           lineheight = unit(7,'mm'),
           colgap=unit(2,'mm'),
           lwd.zero=1.5,
           lwd.ci=2,
           col=fpColors(box='#458B00',
                        summary='#8B008B',
                        lines = 'black',
                        zero = '#7AC5CD'),
           xlab="OR",
           lwd.xaxis =1,
           txt_gp = fpTxtGp(ticks = gpar(cex = 0.85),
                            xlab = gpar(cex = 0.8),
                            cex = 0.9),
           lty.ci = "solid",
           title = " ",
           line.margin = 0.08,
           graph.pos=2)
dev.off()

fp_0.5 <-data_frame(fp$Var)
fp_0.5 <-fp_0.5[-1,]
write.csv(fp_0.5,"03.log_gene.csv") #保存结果

#机器学习
library(magrittr)
library(tibble)
library(mlbench)
library(caret)

hub_gene <- read.delim2('/data/nas1/zhuxuying/09.CSZK-20209-1/04_ML/03.log_gene.csv',sep=",")
train_expr <- read.delim2('/data/nas1/zhuxuying/09.CSZK-20209-1/00_rawdata/01.GSE65682_expr.csv',row.names = 1,check.names = F)
train_group <- read.delim2('/data/nas1/zhuxuying/09.CSZK-20209-1/00_rawdata/01.GSE65682_group.csv',row.names = 1,check.names = F)

data <- train_expr
group <- train_group

names(group)[1] <- "gene"
identical(colnames(data),group$gene)

data <- as.data.frame(t(data))
data <- data[, hub_gene$fp.Var]
data$gene <- rownames(data)

dat <- merge(data,group,by = "gene")
dat <- dat[order(dat[,29],decreasing = F),]
names(dat)[1] <- "sample"
names(dat)[29] <- "group"
dat1 <- dat[-1]  

dat <- merge(data,group,by = "gene")
table(group$group)
dat$group<-factor(dat$group,levels = c('Sepsis','Control'))

#SVM
# set.seed(855000)
# library(mlbench)
# library(caret)
# #data(PimaIndiansDiabetes)
# #class(PimaIndiansDiabetes[,9])
# class(dat1[,1:27])
# 
# control <- rfeControl(functions = caretFuncs,method = "repeatedcv", number = 8, repeats = 1, verbose = FALSE)
# control1 <- trainControl(method = "repeatedcv",
#                          # 交叉验证方法,这里选择重复的k折交叉验证
#                          number = 10,
#                          # k值,将数据分成5份,可以根据样本量选择5-10
#                          repeats = 5,
#                          # 重复次数,可选2-5次,这里选择1次
#                          search = "random"
#                          # 选择重复交叉验证时,每轮选择 folds 的方式,可选"systematic"连续选择与"random"随机选择,这里选择随机
# )
# # 执行SVM-RFE算法
# results <- rfe(dat1[,1:27],            #数据框格式
#                as.factor(dat1[,28]),   #因子格式
#                sizes = c(1:27),
#                rfeControl = control,
#                #               method = "svmRadial"
#                method = "svmLinear",
#                #使用SVM分类器
#                trControl = control1,
#                #trainControl设置
#                preProc = c("center", "scale")
#                #特征预处理,标准化
# )
# 
# # 结果分析
# print(results)
# # 列出选择的变量集
# gene <- data.frame(id = predictors(results))
# write.table(gene,"11.SVM_RFE_gene.txt",sep = "\t",row.names = F,col.names = T,quote = F)

# saveRDS(results,"SVM_RFE.rds")
# results <- readRDS("SVM_RFE.rds")
# # 绘制结果
# pdf("09.SVM_RFE.pdf",w = 5, h = 5)
# plot(results, type="o",cex.lab = 3,cex.axis = 4)
# dev.off()
# 
# png("09.SVM_RFE.png",w = 5, h = 5,units = "in",res = 600)
# plot(results, type="o",cex.lab = 3,cex.axis = 4)
# dev.off()

#LASSO

library(glmnet)
library(dplyr)
library(ggplot2)
library(tidyverse)

# 整理数据------

library(glmnet)
set.seed(28500) #设置种子
res.lasso <- cv.glmnet(as.matrix(dat[-ncol(dat)]), dat$group, family = "binomial", 
                       type.measure = "mse",nfolds = 5)
plot(res.lasso)
plot(res.lasso$glmnet.fit, xvar = 'lambda')
ggsave("04.lasso.CV.png", plot(res.lasso), width = 6, height = 5, dpi = 300, units = "in", bg = "white")
ggsave("04.lasso.CV.pdf", plot(res.lasso), width = 6, height = 5, dpi = 300, units = "in", bg = "white")
ggsave("05.lasso.Coef.png", plot(res.lasso$glmnet.fit, xvar = 'lambda'), width = 6, height = 5, dpi = 300, units = "in", bg = "white")
ggsave("05.lasso.Coef.pdf", plot(res.lasso$glmnet.fit, xvar = 'lambda'), width = 6, height = 5, dpi = 300, units = "in", bg = "white")
dev.off()
l.coef<-coef(res.lasso$glmnet.fit,s=res.lasso$lambda.1se,exact= F)
l.coef
coef.min = coef(res.lasso, s = "lambda.1se")  ## lambda.min & lambda.1se 取一个
res.lasso$lambda.1se
# 0.005003258
# 找出那些回归系数没有被惩罚为0的
active.min = which(coef.min@i != 0)
# 提取基因名称
lasso_geneids <- coef.min@Dimnames[[1]][coef.min@i+1]
# coefficient <- coef(res.lasso , s=res.lasso $lambda.min)
# coefficient
# Active.Index <- which(as.numeric(coefficient)!=0)
# astive.coefficients <- as.numeric(coefficient)[Active.Index]
# lasso_geneids <- rownames(coefficient)[Active.Index]

lasso_geneids <- lasso_geneids[-1]
lasso_geneids
# [1] "ORM1"     "ORM2"     "IL4R"     "LTB4R"    "KCNH2"    "APOBEC3C" "IL10RB"   "TYMP"     "TLR1"     "HCK"      "ISG20L2"  "DCK" 
lasso_geneids <- data.frame(lasso_geneids)
colnames(lasso_geneids) <- 'symbol'
write.csv(lasso_geneids,file = '06.lasso.gene.csv',row.names = T)

# rf ####
dat <-dat[,-1]
library(randomForest)
set.seed(62522)
res.rf = randomForest(group~ ., data = dat, ntree =500)
png("07.RF_ntree.png", width = 7, height = 7, bg = "white", units = "in", res = 600,family='Times')
par(pin = c(4,4), mar = c(6,6,6,1))
plot(res.rf, main = NULL,
     cex.axis=1.8,  ##坐标轴刻度文字的缩放倍数。类似cex。
     cex.lab=2.0,   ##坐标轴刻度文字的缩放倍数。类似cex。
     cex.main=2.0,   ##标题的缩放倍数。
     #font.axis = 2,
     font.lab = 2,
     font.main = 2,
     font.sub =2)
dev.off()

pdf("07.RF_ntree.pdf", width = 7, height = 7,family = 'Times')
par(pin = c(4,4), mar = c(6,6,6,1))
plot(res.rf, main = NULL,
     cex.axis=1.8,  ##坐标轴刻度文字的缩放倍数。类似cex。
     cex.lab=2.0,   ##坐标轴刻度文字的缩放倍数。类似cex。
     cex.main=2.0,   ##标题的缩放倍数。
     #font.axis = 2,
     font.lab = 2,
     font.main = 2,
     font.sub =2)
dev.off()

ntree = which.min(res.rf$err.rate[,1])  #22
res.rf = randomForest(group ~ ., data = dat, ntree = ntree)

rf_importance<-data.frame(res.rf$importance)     ##“mean decrease gini”计算每个变量对分类树每个节点上观测值的异质性的影响，从而比较变量的重要性。该值越大表示该变量的重要性越大。
write.csv(rf_importance,'08.RF_importance.csv',quote=F)
rf_importance$gene<-rownames(rf_importance)
colnames(rf_importance)
ggplot(rf_importance, aes(x= reorder(gene,MeanDecreaseGini), y=MeanDecreaseGini,fill='blue')) +
  geom_bar(stat="identity") +
  theme_classic() +
  guides(fill=FALSE)+
  #theme(legend.position = )+
  # geom_hline(yintercept = median(rf_importance$MeanDecreaseGini),lty = 4,col = "darkred",lwd = 0.8) +
  coord_flip()+
  theme_bw()+
  ggtitle('Random Forest')+
  theme(plot.title = element_text(size=24,color='black', face = "bold",family='Times'),
        axis.title.x =element_text(size=18,color='black', face = "bold",family='Times'),
        axis.text.x =element_text(size=16, color='black', face = "bold",family='Times'),
        axis.title.y =element_blank(),
        axis.text.y=element_text(size=16,   color='black',face = "bold",family='Times'),
        legend.title=element_text(size=20, color='black', face = "bold",family='Times'),
        legend.text=element_text(size=18, color='black', face = "bold",family='Times'),
        title=element_text(size=20, color='black', face = "bold",family='Times'),
        strip.text = element_text(size = 14,family = "Times", face = "bold"))+
  theme(panel.grid.major=element_blank(),panel.grid.minor=element_blank())+
  labs(x="gene",y="MeanDecreaseGini",fill="")
ggsave('09.RF_importance.pdf',w=10,h=10)
ggsave('09.RF_importance.png',w=10,h=10)
rf_gene<-rf_importance[rf_importance$MeanDecreaseGini>median(rf_importance$MeanDecreaseGini),]
write.table(rownames(rf_gene),'10.RF_genes.txt',row.names = FALSE,col.names=FALSE, sep = '\t', quote = FALSE)

# Boruta ------------------------------------------------------------------
# library("Boruta")
# set.seed(85555)
# res.Boruta<-Boruta(x=dat[,1: ncol(dat)-1], y=as.factor(dat[,ncol(dat)]), pValue=0.01, mcAdj=T,
#                    maxRuns=300)
# Boruta<-attStats(res.Boruta) #给出Boruta算法的结果
# table(res.Boruta$finalDecision)
# boruta_geneids<-Boruta[Boruta$decision=='Confirmed',]%>%rownames(.)
# boruta_geneids
##Tentative Confirmed  Rejected
##1        23        23

##定义一个函数提取每个变量对应的重要性值。

# library(dplyr)
# boruta.imp <- function(x){
#   imp <- reshape2::melt(x$ImpHistory, na.rm=T)[,-1]
#   colnames(imp) <- c("Variable","Importance")
#   imp <- imp[is.finite(imp$Importance),]
# 
#   variableGrp <- data.frame(Variable=names(x$finalDecision),
#                             finalDecision=x$finalDecision)
# 
#   showGrp <- data.frame(Variable=c("shadowMax", "shadowMean", "shadowMin"),
#                         finalDecision=c("shadowMax", "shadowMean", "shadowMin"))
# 
#   variableGrp <- rbind(variableGrp, showGrp)
# 
#   boruta.variable.imp <- merge(imp, variableGrp, all.x=T)
# 
#   sortedVariable <- boruta.variable.imp %>% group_by(Variable) %>%
#     summarise(median=median(Importance)) %>% arrange(median)
#   sortedVariable <- as.vector(sortedVariable$Variable)
# 
# 
#   boruta.variable.imp$Variable <- factor(boruta.variable.imp$Variable, levels=sortedVariable)
# 
#   invisible(boruta.variable.imp)
# }
# 
# boruta.variable.imp <- boruta.imp(res.Boruta)
# 
# head(boruta.variable.imp)
# #devtools::install_github("Tong-Chen/YSX")
# library(YSX)
# library(ImageGP)
# 
# sp_boxplot(boruta.variable.imp, melted=T, xvariable = "Variable", yvariable = "Importance",
#            legend_variable = "finalDecision", legend_variable_order = c("Tentative", "Confirmed", "Rejected", "shadowMax", "shadowMean", "shadowMin"),
#            xtics_angle = 90)
# 
# pdf("11.Boruta.pdf",w = 7, h = 6,family='Times')
# sp_boxplot(boruta.variable.imp, melted=T, xvariable = "Variable", yvariable = "Importance",
#            legend_variable = "finalDecision", legend_variable_order = c("Tentative", "Confirmed", "Rejected", "shadowMax", "shadowMean", "shadowMin"),
#            xtics_angle = 90)
# dev.off()
# 
# png("11.Boruta.png",w = 7, h = 6,family='Times',units='in',res=600)
# sp_boxplot(boruta.variable.imp, melted=T, xvariable = "Variable", yvariable = "Importance",
#            legend_variable = "finalDecision", legend_variable_order = c("Tentative", "Confirmed", "Rejected", "shadowMax", "shadowMean", "shadowMin"),
#            xtics_angle = 90)
# dev.off()
# write.table(boruta_geneids,"12.boruta_geneids.txt",sep = "\t",row.names = F,col.names = T,quote = F)

# xgboost -----------------------------------------------------------------
# library('xgboost')
# library("Matrix")
# library('PRROC')
# library('ggplot2')
# set.seed(8666)
# ### XGB模型
# train_matrix <- sparse.model.matrix(group ~.-1, data = dat)
# # 训练集的数据预处理
# # 将trainset的1-8列（自变量）转换为矩阵
# traindata1<- data.matrix(dat[,-ncol(dat)])
# # 利用Matrix函数，将sparse参数设置为TRUE，转化为稀疏矩阵
# traindata2 <- Matrix(traindata1,sparse = T)
# # 将因变量转换为numeric类型，-1是为了从0开始计数
# train_y <- as.numeric(dat[,ncol(dat)])-1
# # 将自变量和因变量拼接为list
# traindata <- list(data=traindata2,label=train_y)
# dtrain <- xgb.DMatrix(data = traindata$data, label = traindata$label)
# set.seed(1111111)
# res.xgb <- xgboost(data = dtrain,max_depth=2, eta=0.3,
#                    objective='binary:logistic', nround=25)
# # eta：range: [0,1]，参数值越大，越可能无法收敛。把学习率 eta 设置的小一些，小学习率可以使得后面的学习更加仔细。
# # max_depth：每颗树的最大深度，树高越深，越容易过拟合
# # nround：迭代次数
# # objective：定义最小化损失函数类型，常用参数binary:logistic,multi:softmax,multi:softprob
# 
# xgb_importance <- xgb.importance(train_matrix@Dimnames[[2]], model = res.xgb)    ##特征重要度
# xgb_importance $Feature<-gsub('.','-',xgb_importance $Feature,fixed = T )
# 
# ggplot(xgb_importance, aes(x= reorder( Feature,Gain), y=Gain,fill='blue')) +
#   geom_bar(stat="identity") +
#   theme_classic() +
#   guides(fill=FALSE)+
#   #theme(legend.position = )+
#   #geom_hline(yintercept = mean(xgb_importance$Gain),lty = 4,col = "darkred",lwd = 0.8) +
#   coord_flip()+
#   theme_bw()+
#   ggtitle('XGBoost')+
#   theme(plot.title = element_text(size=24,color='black', face = "bold",family='Times'),
#         axis.title.x =element_text(size=18,color='black', face = "bold",family='Times'),
#         axis.text.x =element_text(size=16, color='black', face = "bold",family='Times'),
#         axis.title.y =element_blank(),
#         axis.text.y=element_text(size=16,   color='black',face = "bold",family='Times'),
#         legend.title=element_text(size=20, color='black', face = "bold",family='Times'),
#         legend.text=element_text(size=18, color='black', face = "bold",family='Times'),
#         title=element_text(size=20, color='black', face = "bold",family='Times'),
#         strip.text = element_text(size = 14,family = "Times", face = "bold"))+
#   theme(panel.grid.major=element_blank(),panel.grid.minor=element_blank())+
#   labs(x="gene",y="Gain",fill="")
# ggsave('11.XGBoost_importance.pdf',w=8,h=8)
# ggsave('11.XGBoost_importance.png',w=8,h=8)
# #write.csv(xgb_importance,'05.XGBoost_importance.csv',quote=F,row.names=F)
# write.table(xgb_importance$Feature,"12.xgb_geneids.txt",sep = "\t",row.names = F,col.names = F,quote = F)


#交集
LASSO<-lasso_geneids$symbol
RF<-rownames(rf_gene)

library(ggVennDiagram)
library(VennDiagram)
datalist <- list("LASSO"=LASSO,
                 "RF"=RF)
# symbol交集
library(grid)
library(ggvenn)
pdf('11.hubgene_venn.pdf',w=6,h=6)
ggvenn(datalist,
       c("LASSO","RF"),
       fill_color = c('pink', 'skyblue'),
       show_percentage = T,
       fill_alpha = 0.5,
       stroke_alpha = 1,
       stroke_size = 0.4,
       text_size = 5,
       stroke_color=NA,
       stroke_linetype="solid",
       set_name_color=c('pink', 'skyblue'),
       set_name_size = 8,
       text_color = 'black'
)
dev.off()

veengene<-Reduce(intersect,list(LASSO,RF))
write.table(veengene,"12.hubgene.txt", sep = "\t", col.names = T, row.names = T, quote = F)






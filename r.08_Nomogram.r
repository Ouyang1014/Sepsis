rm(list = ls())
setwd("/data/nas1/zhuxuying/09.CSZK-20209-1/")
if (! dir.exists("./08_Nomogram")){
  dir.create("./08_Nomogram")
}
setwd("./08_Nomogram")

hub <- read.table("/data/nas1/zhuxuying/09.CSZK-20209-1/05_ROC/03.rocgene.txt", header = T)
hub_gene <- hub$x

train_expr <- read.delim2('/data/nas1/zhuxuying/09.CSZK-20209-1/00_rawdata/01.GSE65682_expr.csv',row.names = 1,check.names = F)
train_group <- read.delim2('/data/nas1/zhuxuying/09.CSZK-20209-1/00_rawdata/01.GSE65682_group.csv',row.names = 1,check.names = F)

expr <- as.data.frame(lapply(train_expr, as.numeric))
rownames(expr) <- rownames(train_expr)
# log2 transformation
ex <- expr
qx <- as.numeric(quantile(ex, c(0., 0.25, 0.5, 0.75, 0.99, 1.0), na.rm=T))
LogC <- (qx[5] > 100) || (qx[6]-qx[1] > 50 && qx[2] > 0)
if (LogC) { ex[which(ex <= 0)] <- NaN 
expr <- log2(ex) }
dim(expr)

# 01 列线图 ------------------------------------------------------------------

dat <- expr[hub_gene,] %>% t %>% as.data.frame()
# https://rpubs.com/clayford/nomogram
library(rms)
d <- merge(dat, train_group, by.x = "row.names", by.y = "sample")
d$group <- ifelse(d$group == "Control", 0, 1)
ddist <- datadist(d)
options(datadist='ddist')
f <- lrm(group ~ IL4R + LTB4R+IL10RB+ISG20L2,
         data = d, x = TRUE, y = TRUE)
f
write.csv(f$coefficients, file = "01.lrm_coefficients.csv")

nom.cox <- nomogram(f, fun=plogis, funlabel="Risk of Sepsis")
plot(nom.cox, cex.axis  = 1.2, cex.var = 1.7)

png(filename = "02.nomogram_line_points.png", height = 650, width = 1500)
par(family = "Times")
plot(nom.cox, cex.axis  = 1.5, cex.var = 1.5)
dev.off()
pdf(file = "02.nomogram_line_points.pdf", height = 9, width = 16)
par(family = "Times")
plot(nom.cox, cex.axis  =1.5, cex.var = 1.5)
dev.off()

# 02 校准曲线 -----------------------------------------------------------------

# https://blog.csdn.net/sinat_35779431/article/details/105663759
# 不能直接用lrm函数结果
# m <- glm(f$y ~ f$x, family = binomial)
# hl <- ResourceSelection::hoslem.test(m$y, fitted(m), g=10)
# hl

# https://zhuanlan.zhihu.com/p/417677244
hl1 <- ResourceSelection::hoslem.test(d$group,predict(f,d),g=10)
hl1

hl2 <- stats::resid(f,"gof")
hl2
pval <- signif(hl2[5], 3)
pval

set.seed(3)
cal1 <- calibrate(f, cmethod='KM', method='boot', B=10)

pdf("03.calibrate.pdf",width=10,height=6, family = "Times")
par(mar = c(6,5,2,2))
plot(cal1, lwd=2, lty=1, 
     cex.lab=1.5, cex.axis=1.2, cex.main=1.5, cex.sub=1.2, 
     xlim=c(0, 1), ylim= c(0, 1), 
     xlab="Nomogram-Predicted Probability of Sepsis risk", 
     ylab="Actual Sepsis (proportion)", 
     col=c("#00468BFF", "#ED0000FF", "#42B540FF"),
     legend=FALSE)
lines(cal1[, c(1:3)], type ="l", lwd=2, pch=16, col=c("#00468BFF"))
abline(0, 1, lty=3, lwd=2) 
legend(x=.6, y=.4, legend=c("Apparent", "Bias-corrected", "Ideal"), 
       lty=c(1, 1, 2), lwd = 2, col=c("#00468BFF", "black", "black"), bty="n", cex = 2)
text(x = 0.2, y = 0.8, paste0("Hosmer-Lemeshow "), cex = 2)
text(x = 0.48, y = 0.8, as.expression(bquote(italic('p')==.(pval))), cex = 2)
dev.off()
png("03.calibrate.png", width=10,height=6, units = "in", res = 600, family = "Times")
par(mar = c(6,5,2,2))
plot(cal1, lwd=2, lty=1, 
     cex.lab=1.5, cex.axis=1.2, cex.main=1.5, cex.sub=1.2, 
     xlim=c(0, 1), ylim= c(0, 1), 
     xlab="Nomogram-Predicted Probability of Sepsis risk", 
     ylab="Actual Sepsis (proportion)", 
     col=c("#00468BFF", "#ED0000FF", "#42B540FF"),
     legend=FALSE)
lines(cal1[, c(1:3)], type ="l", lwd=2, pch=16, col=c("#00468BFF"))
abline(0, 1, lty=3, lwd=2) 
legend(x=.6, y=.4, legend=c("Apparent", "Bias-corrected", "Ideal"), 
       lty=c(1, 1, 2), lwd = 2, col=c("#00468BFF", "black", "black"), bty="n", cex = 2)
text(x = 0.2, y = 0.8, paste0("Hosmer-Lemeshow "), cex = 2)
text(x = 0.48, y = 0.8, as.expression(bquote(italic('p')==.(pval))), cex = 2)
dev.off()


# 03 模型ROC ----------------------------------------------------------------
# train
Model <- predict(f, d)
df.pred = cbind(d, Model)
df.pred$group = train_group$group[match(df.pred$Row.names, train_group$sample)]
df.pred$group <- factor(df.pred$group)
library(pROC)
model_roc <- roc(df.pred$group, df.pred$Model,
                 aur=TRUE,
                 ci=TRUE, # 显示95%CI
                 # percent=TRUE, ##是否需要以百分比显示
                 levels=c('Sepsis','Control'),direction=">"#设置分组方向
)
ggroc(model_roc,color = "red",
      linetype = 1,
      size = 1,
      alpha = 1,
      legacy.axes = T)+
  geom_abline(intercept = 0,
              slope = 1,
              color = "grey",
              size = 1,
              linetype = 1)+
  labs(x = "False Postive Rate(1 - Specificity)",
       y = "True Positive Rate(Sensivity or Recall)",
       title = paste0("ROC curve "))+
  annotate("text",x = 0.70,y = 0.30,
           label = paste("AUC =",signif(auc(model_roc),3)),
           size = 5,family = "Times")+
  theme_bw()+
  theme(panel.background = element_rect(fill = "transparent"),
        panel.grid = element_blank(),
        axis.ticks.length = unit(0.4,"lines"),
        axis.ticks = element_line(color = "black"),
        axis.line = element_line(size = 0.5,colour = "black"),
        axis.title = element_text(colour = "black",size = 15),
        axis.text = element_text(colour = "black",size = 10),
        plot.title = element_text(size = 20, face = "bold", hjust = 0.5),
        text = element_text(size = 8,color = "black",family = "Times"))
ggsave(filename = "04.model_ROC.png", width = 5, height = 5)
ggsave(filename = "04.model_ROC.pdf", width = 5, height = 5)
df.pred.train <- df.pred

# 04 模型DCA ----------------------------------------------------------------
library(rmda)
df.pred.train$group <- ifelse(df.pred.train$group == "Control", 0, 1)
model.dca <- decision_curve(group~Model,
                            data= df.pred.train,
                            family = binomial(link ='logit'),
                            thresholds= seq(0,1, by = 0.01),
                            confidence.intervals = 0.95)
IL4R.dca <- decision_curve(group~IL4R,
                             data= df.pred.train,
                             family = binomial(link ='logit'),
                             thresholds= seq(0,1, by = 0.01),
                             confidence.intervals = 0.95)
LTB4R.dca <- decision_curve(group~LTB4R,
                            data= df.pred.train,
                            family = binomial(link ='logit'),
                            thresholds= seq(0,1, by = 0.01),
                            confidence.intervals = 0.95)
IL10RB.dca <- decision_curve(group~IL10RB,
                             data= df.pred.train,
                             family = binomial(link ='logit'),
                             thresholds= seq(0,1, by = 0.01),
                             confidence.intervals = 0.95)
ISG20L2.dca <- decision_curve(group~ISG20L2,
                             data= df.pred.train,
                             family = binomial(link ='logit'),
                             thresholds= seq(0,1, by = 0.01),
                             confidence.intervals = 0.95)
dca.list <- list(model.dca, IL4R.dca, LTB4R.dca, IL10RB.dca,ISG20L2.dca)

pdf(file = "05.Model_DCA.pdf", family = "Times", height = 5, width = 6)
plot_decision_curve(dca.list,
                    curve.names=c("Model","IL4R",  "LTB4R", "IL10RB","ISG20L2"),
                    cost.benefit.axis =FALSE,
                    col= c("#00468b", "#ed0000", "#631c63", "#ffa500","green"),
                    confidence.intervals=FALSE,
                    standardize = FALSE,
                    legend.position = "bottomleft",
                    xlab = paste0("High Risk Threshold")
)
dev.off()
png(file = "05.Model_DCA.png", family = "Times", height = 5, width = 6, units = "in", res = 600)
plot_decision_curve(dca.list,
                    curve.names=c("Model","IL4R", "LTB4R", "IL10RB","ISG20L2"),
                    cost.benefit.axis =FALSE,
                    col= c("#00468b", "#ed0000", "#631c63", "#ffa500","green"),
                    confidence.intervals=FALSE,
                    standardize = FALSE,
                    legend.position = "bottomleft",
                    xlab = paste0("High Risk Threshold")
)
dev.off()


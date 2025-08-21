# 这个脚本是手稿 尚未跑通
setwd("/Users/yangpeida/Rprojects/CHAIYunjie_GIT")

# Score Calculation
# required packages
library(dplyr)
library(readr)
library(ARTP2)
library(ggplot2)
library(ggridges)
library(ggplot2)
library(ggridges)

# import data and search D.S
CombinedBreast <- read.csv("/Users/yangpeida/Data/GTXsCommande/ResultGTEx/CombinedBreast.csv", header = TRUE)
# 用 is.na() 检查 NA 或空值并删除空行
empty_rows <- which(is.na(CombinedBreast$variant_id_b37) | CombinedBreast$variant_id_b37 == "")
CombinedBreast <- CombinedBreast[-empty_rows, ]
# 读写进包含多位点评分(PGS)指标的文件
PGS <- read.csv("/Users/yangpeida/Data/GTXsCommande/PRSindex/GTEx_v7.csv", header = TRUE)

### 为GTEx V7文件计算分数
# import PRS index from g.g.cloud GIT
# this step include the changes of name
# 这三个文件是三位一体的，类似于scRNA数据分析流程中的三合一创建矩阵
# 表型数据的整合
bed<-"/Users/yangpeida/Data/GTXsCommande/PRSindex/GTEx_Analysis_2017-06-05_v8_WholeGenomeSeq_866Indiv.bed"
bim<-"/Users/yangpeida/Data/GTXsCommande/PRSindex/GTEx_Analysis_2017-06-05_v8_WholeGenomeSeq_866Indiv.bim"
fam<-"/Users/yangpeida/Data/GTXsCommande/PRSindex/GTEx_Analysis_2017-06-05_v8_WholeGenomeSeq_866Indiv.fam"
b <- read.table(bim, header = FALSE, as.is = TRUE)
f <- read.table(fam, header = FALSE, as.is = TRUE)
# bim文件的第二列指定命名
# 这是因为需要使用这个列名进行进一步的比对研究
colnames(b)[2]<-"variant_id"
# dplyr包执行数据合并
# 把b的和PGS的variant_id一样的行进行合并
b2<-left_join(PGS,b,by="variant_id") #get the PRS matched SNPs
# 提取需要用的列
b3<-data.frame(b2[,16],b2[,8],b2[,17:20])
# 重命名列名，使呈现一个类bed数据格式
colnames(b3)<-c("V1","V2","V3","V4","V5","V6") #make the match SNPs looks like original bed
# 这一步我们推测应该是对PRS进行一个简单的比对
# 这里的read.bed出自ARTP2包 是整个代码中的核心函数
geno <- read.bed(bed, bim, fam, sel.snps = b3[, 2], sel.subs = f[, 2])
b4<-filter(b2,!is.na(V1)) # PRS SNPs matched (bed before QC, should be same as b2)
I<-b4$effect_value
e_w<-as.matrix(b4$AnnoPred_beta)
Im<-matrix(rep(I,dim(geno)[1]),nrow=dim(geno)[1],byrow=TRUE)
A<-as.matrix(Im * geno + (1 - Im) * (2 - geno))
Sc<-A%*%e_w # 314 of 866 subjects are getting NA values
geno_na<-select(geno, which(colSums(is.na(geno))!=0))# get the list of SNPs with NAs
#Select the SNPs with NAs and recalculate the score
geno_narm<-select(geno, which(colSums(is.na(geno))==0))
b5<-filter(b4,b4$variant_id%in%colnames(geno_narm))
I<-b5$effect_value
e_w<-as.matrix(b5$AnnoPred_beta)
Im<-matrix(rep(I,dim(geno_narm)[1]),nrow=dim(geno_narm)[1],byrow=TRUE)
A<-as.matrix(Im * geno_narm + (1 - Im) * (2 - geno_narm))
Sc<-A%*%e_w
Sc<-as.data.frame(Sc)
# Sc得到的是计算得分
write.csv(Sc,"/Users/yangpeida/Data/GTXsCommande/ResultPRS/score_v7_narm.csv")
# geno_na得到的是一个类似评分矩阵的东西 会给出什么基因在那个个体的大致情况
write.csv(geno_na,"/Users/yangpeida/Data/GTXsCommande/ResultPRS/v7_na_geno.csv") # the 867 SNPs with NAs in genotype
##potential: observing the NA times happened in each SNPs

### 为GTEx_alm文件计算分数
# 这个文件跟V7文件的差异是V7文件多一点v7列，同时要少很多数据
PGS<-read.csv("/Users/yangpeida/Data/GTXsCommande/PRSindex/GTEx_alm.csv",header = TRUE)
colnames(b)[2]<-"variant_id"
b2<-left_join(PGS,b,by="variant_id") #get the PRS matched SNPs
b3<-data.frame(b2[,16],b2[,8],b2[,17:20])
colnames(b3)<-c("V1","V2","V3","V4","V5","V6") #make the match SNPs looks like original bed
############################# generate ERROR ######################################
# geno <- read.bed(bed, bim, fam, sel.snps = b3[, 2], sel.subs = f[, 2]) 
# 为解决这个问题 我们决定将这个大的PGS分成多个小文件进行分布处理
PGS1<-PGS[1:500000, ]
PGS2<-PGS[500001:1000000,]
PGS3<-PGS[1000001:1500000,]
PGS4<-PGS[1500001:2000000,]
PGS5<-PGS[2000001:2500000,]
PGS6<-PGS[2500001:3000000,]
PGS7<-PGS[3000001:3500000,]
PGS8<-PGS[3500001:4000000,]
PGS9<-PGS[4000001:4500000,]
PGS10<-PGS[4500001:5000000,]
PGS11<-PGS[5000001:5582989,]
colnames(b)[2]<-"variant_id"
# 注意！这里使用了PGS9 只用9号会不会有问题还不清楚
# 这一步以后有观察到还是50w行 认为没有缺省
b2<-left_join(PGS9,b,by="variant_id") #get the PRS matched SNPs
# 基于第一行进行筛选 全部合格
b2<-filter(b2,!is.na(V1)) # PRS SNPs matched bed before QC
# 抽走b2矩阵的需求列
b3<-data.frame(b2[,16],b2[,8],b2[,17:20])
# 重新命名为V1～V6
colnames(b3)<-c("V1","V2","V3","V4","V5","V6") #make the match SNPs looks like original bed
# 这一步差不多要半个小时 这还只是一部分数据的计算时间
geno <- read.bed(bed, bim, fam, sel.snps = b3[, 2], sel.subs = f[, 2]) 
# 从b2数据框中提取effect_value列的值，将其存储在向量I中
I<-b2$effect_value
# 从b2数据框中提取AnnoPred_beta列的值，并将其转换为矩阵e_w
e_w<-as.matrix(b2$AnnoPred_beta)
# 创建一个矩阵Im，该矩阵的每一行都是向量I的复制。矩阵的维度与基因型数据框geno的行数相同
Im<-matrix(rep(I,dim(geno)[1]),nrow=dim(geno)[1],byrow=TRUE)
# 执行基因集插补工作
# 基于Im和基因型数据geno，计算一个新的矩阵A，其中处理了缺失值
A<-as.matrix(Im * geno + (1 - Im) * (2 - geno))
# 使用矩阵乘法计算得分Sc，即将矩阵A与矩阵e_w相乘
Sc<-A%*%e_w # 314 of 866 subjects are getting NA values
# 选择具有缺失值的SNPs，并将其存储在geno_na中
geno_na<-select(geno, which(colSums(is.na(geno))!=0))# get the list of SNPs with NAs
# 检查geno_na维度以观察到底有多少缺失值
dim(geno_na)
# 检查计算得到的Sc有没有无效值
Sc[!is.na(Sc)]
#Select the SNPs with NAs and recalculate the score
# 选择没有缺失值的SNPs，并将其存储在geno_narm中，然后重新计算
geno_narm<-select(geno, which(colSums(is.na(geno))==0))
# 从b2中筛选出在geno_narm中存在的SNPs，并将结果存储在b5中
b5<-filter(b2,b2$variant_id%in%colnames(geno_narm))
# 接下来重新走一遍流程 然后把结果保存
I<-b5$effect_value
e_w<-as.matrix(b5$AnnoPred_beta)
Im<-matrix(rep(I,dim(geno_narm)[1]),nrow=dim(geno_narm)[1],byrow=TRUE)
A<-as.matrix(Im * geno_narm + (1 - Im) * (2 - geno_narm))
Sc<-A%*%e_w
Sc<-as.data.frame(Sc)
write.csv(Sc,"/Users/yangpeida/Data/GTXsCommande/ResultPRS/v8_narm9.csv")
write.csv(geno_na,"/Users/yangpeida/Data/GTXsCommande/ResultPRS/v8_na_geno_9.csv") # the SNPs with NAs in genotype

# 源代码中有使用Biomart和Biomart synonym进行多次计算以校验
# 这种多次计算的过程很长 按下不表

### 因为数据不足 所以只做了一部分 源代码不用 用下面的新代码
# 合并所有得分并绘制图片
#score1<-read.csv("/projects/compbio/users/yli2635/PGS/AD_Score/v8_narm1.csv")
#score2<-read.csv("/projects/compbio/users/yli2635/PGS/AD_Score/v8_narm2.csv")
#score3<-read.csv("/projects/compbio/users/yli2635/PGS/AD_Score/v8_narm3.csv")
#score4<-read.csv("/projects/compbio/users/yli2635/PGS/AD_Score/v8_narm4.csv")
#score5<-read.csv("/projects/compbio/users/yli2635/PGS/AD_Score/v8_narm5.csv")
#score6<-read.csv("/projects/compbio/users/yli2635/PGS/AD_Score/v8_narm6.csv")
#score7<-read.csv("/projects/compbio/users/yli2635/PGS/AD_Score/v8_narm7.csv")
#score8<-read.csv("/projects/compbio/users/yli2635/PGS/AD_Score/v8_narm8.csv")
score9<-read.csv("/Users/yangpeida/Data/GTXsCommande/ResultPRS/v8_narm9.csv")
#score10<-read.csv("/projects/compbio/users/yli2635/PGS/AD_Score/v8_narm10.csv")
#score11<-read.csv("/projects/compbio/users/yli2635/PGS/AD_Score/v8_narm11.csv")
score12<-read.csv("/Users/yangpeida/Data/GTXsCommande/ResultPRS/score_v7_narm.csv")
#score13<-read.csv("/projects/compbio/users/yli2635/PGS/AD_Score/score_Bio_narm.csv")
#score14<-read.csv("/projects/compbio/users/yli2635/PGS/AD_Score/score_Bio_syn_narm.csv")
Score<- score1%>%left_join(score2, by = "X")%>%left_join(score3, by = "X")%>%left_join(score4, by = "X")%>%left_join(score5, by = "X")%>%left_join(score6, by = "X")%>%left_join(score7, by = "X")%>%left_join(score8, by = "X")%>%left_join(score9, by = "X")%>%left_join(score10, by = "X")%>%left_join(score11, by = "X")%>%left_join(score12, by = "X")%>%left_join(score13, by = "X")%>%left_join(score14, by = "X")
colnames(Score)<-c("Subject", "v8_1", "v8_2", "v8_3", "v8_4", "v8_5", "v8_6", "v8_7", "v8_8", "v8_9", "v8_10", "v8_11", "v7", "Bio", "Bio_syn")
rownames(Score)<-Score$Subject
Score<-Score[,-1]
# Get the final Score value for each subject
Sc<-rowSums(Score)
mean(Sc)
sd(Sc)
# Distribution plot
Scores<-data.frame("Scores"=Sc,"class"=rep(1,length(Sc)))
p1 <- ggplot (Scores, aes (x = Scores, y = class, fill = factor (after_stat(quantile))))+
  stat_density_ridges(geom = "density_ridges_gradient", calc_ecdf = TRUE, quantiles = c(0.025, 0.975))+
  scale_fill_manual(
    name = "Probability",
    values = c("#0000FFA0", "#A0A0A0A0","#FF0000A0" ),
    labels = c("(0, 0.025]", "(0.025, 0.975]", "(0.975, 1]")
  ) +
  theme_bw()+
  theme(legend.position = "none", panel.grid = element_blank())+
  labs(x = "Scores", y = "Density")
ggsave(filename = "/projects/compbio/users/yli2635/PGS/AD_Score/Sc_AD.png")

# save the score
Sc<-as.data.frame(Sc)
write.csv(Sc, "/projects/compbio/users/yli2635/PGS/AD_Score/Total_Score_AD.csv")

# ——————————————————————————————————————————————————————————————————————————————新代码 跳过上面的冗杂部分
# 只有一部分数据
score9 <- read.csv("/Users/yangpeida/Data/GTXsCommande/ResultPRS/v8_narm9.csv")
score12 <- read.csv("/Users/yangpeida/Data/GTXsCommande/ResultPRS/score_v7_narm.csv")
# 数据合并以便矩阵运算
Score <- score9 %>%
  left_join(score12, by = "X")
# 各列基于名称进行赋名
colnames(Score) <- c("Subject", "v8_9", "v7")
rownames(Score) <- Score$Subject
Score <- Score[, -1]
# 计算最终分数
Sc <- rowSums(Score)
# 统计指标鉴定
mean_score <- mean(Sc)
sd_score <- sd(Sc)

# 绘图部分
# 数据准备
Scores <- data.frame("Scores" = Sc, "class" = rep(1, length(Sc)))
# 绘图
p1 <- ggplot(Scores, aes(x = Scores, y = class, fill = factor(after_stat(quantile)))) +
  stat_density_ridges(
    geom = "density_ridges_gradient",
    calc_ecdf = TRUE,
    quantiles = c(0.025, 0.975)
  ) +
  scale_fill_manual(
    name = "Probability",
    values = c("#0000FFA0", "#A0A0A0A0", "#FF0000A0"),
    labels = c("(0, 0.025]", "(0.025, 0.975]", "(0.975, 1]")
  ) +
  theme_bw() +
  theme(legend.position = "none", panel.grid = element_blank()) +
  labs(x = "Scores", y = "Density")

# 图片和结论保存
ggsave(filename = "/Users/yangpeida/Data/GTXsCommande/ResultPRS/photo/Sc_AD.png", plot = p1)
Sc_df <- as.data.frame(Sc)
write.csv(Sc_df, "/Users/yangpeida/Data/GTXsCommande/ResultPRS/TotalScore/Total_Score_AD.csv")

# 打印统计结果
cat("Mean Score:", mean_score, "\n")
cat("Standard Deviation:", sd_score, "\n")









# Jan 21th
# DESeq
library(dplyr)
library(stringr)
# Read in Score
Sc<-read.csv("/Users/yangpeida/Data/GTXsCommande/ResultPRS/TotalScore/Total_Score_AD.csv",row.names = 1)
# get the upper & lower 10%
LSc<-filter(Sc, Sc<=quantile(Sc,0.1,na.rm = TRUE))
USc<-filter(Sc, Sc>=quantile(Sc,0.9,na.rm = TRUE))
LSc_p<-rownames(LSc) ##get the number of participants with lower 10% PRS
USc_p<-rownames(USc) ##get the number of participants with higher 10% PRS
coldata <- data.frame(
  sample = c(LSc_p,USc_p ),
  condition = c( rep("Lower 10%",length(LSc_p)),rep("Upper 10%",length(USc_p))),
  row.names = "sample" )
coldata$condition <- as.factor(coldata$condition)
# Read in Age & Sex
Pheno<-read.table("/projects/compbio/users/yli2635/PGS/GTEx/GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt", header = T, fill = T)
Pheno$Age<-ifelse(Pheno$AGE=="20-29" , 25,
              ifelse(Pheno$AGE=="30-39" , 35,
                  ifelse(Pheno$AGE=="40-49" , 45,
                     ifelse(Pheno$AGE=="50-59" , 55,
                         ifelse(Pheno$AGE=="60-69" , 65,
                            ifelse(Pheno$AGE=="70-79" , 75,NA))))))
Pheno$Age<-factor(Pheno$Age)
Pheno$Sex<-ifelse(Pheno$SEX==1 , "Male","Female")
Pheno<-Pheno[,c(1,5,6)]
# Read in PCA of genotype (Whole Blood)
Geno<-read.table("/projects/compbio/users/yli2635/PGS/GTEx/GTEx_Analysis_v8_eQTL_covariates/Whole_Blood.v8.covariates.txt",header = T)
Geno<-Geno[c(1:3,6:10,66,67),-1] # get the first three PCs
Geno<-as.data.frame(t(Geno))
colnames(Geno)<-c("PC1","PC2","PC3","IC1","IC2","IC3","IC4","IC5","PCR","platform")
Geno$PCR<-factor(Geno$PCR)
Geno$platform<-factor(Geno$platform)
SUBJID<-rownames(Geno)
SUBJID<-str_replace(SUBJID, c("\\."), c("-")) ## edit subject ID
Geno$SUBJID<-SUBJID
rownames(Geno)<-SUBJID
# Combine Datasets
coldata$SUBJID<-rownames(coldata)
colData<-coldata%>%left_join(Pheno, by = "SUBJID")%>%left_join(Geno, by = "SUBJID")
rownames(colData)<-colData$SUBJID
colData<-colData[,-2]

##DESeq
library(DESeq2)
tissue<-"whole_blood"
exprdt<-"/projects/compbio/users/yli2635/Thesis/supporting_data"
expr <- gzfile(paste(exprdt,"/gene_reads_2017-06-05_v8_", tissue ,".gct.gz",sep = ""),"rt")
expr <-read.table(expr,skip = 2,header = T)
expr_mtx<-expr[,-c(1,3)]
# get the subjects with the tissue info
subjectID<-strsplit(colnames(expr_mtx)[-1],".",fixed = T)
subj_ID<-c()
for (i in 1:length(subjectID)){
    subj_ID[i]<-paste(subjectID[[i]][1],"-",subjectID[[i]][2],sep = "")
}
# get the colData & count_matrix(expression)
colData<-filter(colData,rownames(colData)%in%subj_ID)
count_matrix<-expr_mtx[,-1]
colnames(count_matrix)<-subj_ID
count_matrix<-select(count_matrix,one_of(rownames(colData)))
rownames(count_matrix)<-expr_mtx[,1]
count_matrix<-as.matrix(count_matrix)
table(colData$condition)
write.csv(colData,file=paste("/projects/compbio/users/yli2635/PGS/AD_Score/colData_",tissue,".csv",sep = ""))

dds <- DESeqDataSetFromMatrix(countData = count_matrix, colData = colData, design = ~ Sex+Age+PC1+PC2+PC3+IC1+IC2+IC3+IC4+IC5+PCR+platform+condition)
dds <- dds[rowSums(counts(dds)) >= 10,]
dds <- DESeq(dds)
res <- results(dds)
summary(results(dds, alpha=0.05))
res[order(res$padj),]
write.csv(as.data.frame(res[order(res$padj),] ), file=paste("/projects/compbio/users/yli2635/PGS/AD_Score/DESeq_",tissue,"_IC5.csv",sep = ""))

# volcano plot
library(ggplot2)
res1 <- data.frame(res, stringsAsFactors = FALSE, check.names = FALSE)
res1 <- res1[order(res1$pvalue, res1$log2FoldChange, decreasing = c(FALSE, TRUE)), ]
res1_up<- res1[which(res1$log2FoldChange >= 1 & res1$pvalue < 0.05),]
res1_down<- res1[which(res1$log2FoldChange <= -1 & res1$pvalue < 0.05),]
res1_total <- rbind(res1_up,res1_down)

##volcano plot
genes<- res1
genes$group <- ifelse(genes$padj<0.05 & abs(genes$log2FoldChange)>= 1,ifelse(genes$log2FoldChange > 1,'up','down'),'none')
#color <- c(up = "red",gray = "gray",blue = "blue")
p <- ggplot(
  genes, aes(log2FoldChange, -log10(padj), col = group)) +
  geom_point() +
  theme_bw() +
  scale_color_manual(values = c("#FF0000A0", "#A0A0A0A0", "#0000FFA0"), limits = c('up', 'none', 'down')) +
  labs(x="log2 Fold Change",y="-log10 adjust p-value", title = tissue) +
  geom_hline(yintercept = -log10(0.05), lty=4,col="grey",lwd=0.6) +
  geom_vline(xintercept = c(-1, 1), lty=4,col="grey",lwd=0.6) +
  ylim(0,5)+
  theme(legend.position = "none",
        panel.grid=element_blank(),
        axis.title = element_text(size = 16),
        axis.text = element_text(size = 14)
  )

ggsave(filename = paste("/projects/compbio/users/yli2635/PGS/AD_Score/Volcano_",tissue,"_IC5.png",sep = ""))
```

# DESeq file processing (local)
```{r}
DE<-read.csv("/Users/yutong/Downloads/DESeq_whole_blood_IC5.csv")
DE$Ensembl<-substring(DE$X,1,15)
match<-read.csv("/Users/yutong/Documents/Projects/ALS:TDP-43/mart_export.txt")
colnames(match)[1]<-"Ensembl"
DE_ID<-left_join(DE,match, by = "Ensembl")
write.csv(DE_ID, "/Users/yutong/Downloads/DESeq_whole_blood_ID_IC5.csv")
```

#Jan 30th Brain Front Cortex
```{r}
library(dplyr)
library(stringr)
# Read in Score
Sc<-read.csv("/projects/compbio/users/yli2635/PGS/AD_Score/Total_Score_AD.csv",row.names = 1)
# get the upper & lower 10%
LSc<-filter(Sc, Sc<=quantile(Sc,0.1,na.rm = TRUE))
USc<-filter(Sc, Sc>=quantile(Sc,0.9,na.rm = TRUE))
LSc_p<-rownames(LSc) ##get the number of participants with lower 10% PRS
USc_p<-rownames(USc) ##get the number of participants with higher 10% PRS
coldata <- data.frame(
  sample = c(LSc_p,USc_p ),
  condition = c( rep("Lower 10%",length(LSc_p)),rep("Upper 10%",length(USc_p))),
  row.names = "sample" )
coldata$condition <- as.factor(coldata$condition)
# Read in Age & Sex
Pheno<-read.table("/projects/compbio/users/yli2635/PGS/GTEx/GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt", header = T, fill = T)
Pheno$Age<-ifelse(Pheno$AGE=="20-29" , 25,
              ifelse(Pheno$AGE=="30-39" , 35,
                  ifelse(Pheno$AGE=="40-49" , 45,
                     ifelse(Pheno$AGE=="50-59" , 55,
                         ifelse(Pheno$AGE=="60-69" , 65,
                            ifelse(Pheno$AGE=="70-79" , 75,NA))))))
Pheno$Age<-factor(Pheno$Age)
Pheno$Sex<-ifelse(Pheno$SEX==1 , "Male","Female")
Pheno<-Pheno[,c(1,5,6)]
# Read in PCA of genotype (Whole Blood)
Geno<-read.table("/projects/compbio/users/yli2635/PGS/GTEx/GTEx_Analysis_v8_eQTL_covariates/Brain_Frontal_Cortex_BA9.v8.covariates.txt",header = T)
Geno<-Geno[c(1:3,1:3,36,37),-1] # get the first three PCs ###only 30
Geno<-as.data.frame(t(Geno))
colnames(Geno)<-c("PC1","PC2","PC3","IC1","IC2","IC3","PCR","platform")
Geno$PCR<-factor(Geno$PCR)
Geno$platform<-factor(Geno$platform)
SUBJID<-rownames(Geno)
SUBJID<-str_replace(SUBJID, c("\\."), c("-")) ## edit subject ID
Geno$SUBJID<-SUBJID
rownames(Geno)<-SUBJID
# Combine Datasets
coldata$SUBJID<-rownames(coldata)
colData<-coldata%>%left_join(Pheno, by = "SUBJID")%>%left_join(Geno, by = "SUBJID")
rownames(colData)<-colData$SUBJID
colData<-colData[,-2]

##DESeq
library(DESeq2)
tissue<-"brain_frontal_cortex_ba9"
exprdt<-"/projects/compbio/users/yli2635/Thesis/supporting_data"
expr <- gzfile(paste(exprdt,"/gene_reads_2017-06-05_v8_", tissue ,".gct.gz",sep = ""),"rt")
expr <-read.table(expr,skip = 2,header = T)
expr_mtx<-expr[,-c(1,3)]
# get the subjects with the tissue info
subjectID<-strsplit(colnames(expr_mtx)[-1],".",fixed = T)
subj_ID<-c()
for (i in 1:length(subjectID)){
    subj_ID[i]<-paste(subjectID[[i]][1],"-",subjectID[[i]][2],sep = "")
}
# get the colData & count_matrix(expression)
colData<-filter(colData,rownames(colData)%in%subj_ID)
count_matrix<-expr_mtx[,-1]
colnames(count_matrix)<-subj_ID
count_matrix<-select(count_matrix,one_of(rownames(colData)))
rownames(count_matrix)<-expr_mtx[,1]
count_matrix<-as.matrix(count_matrix)
table(colData$condition)
write.csv(colData,file=paste("/projects/compbio/users/yli2635/PGS/AD_Score/colData_",tissue,".csv",sep = ""))

colData<-colData[,-c(7,8,9,10,11)]
dds <- DESeqDataSetFromMatrix(countData = count_matrix, colData = colData, design = ~ Sex+Age+PC1+PC2+PC3+condition)
dds <- dds[rowSums(counts(dds)) >= 10,]
dds <- DESeq(dds)
res <- results(dds)
summary(results(dds, alpha=0.05))
res[order(res$padj),]
write.csv(as.data.frame(res[order(res$padj),] ), file=paste("/projects/compbio/users/yli2635/PGS/AD_Score/DESeq_",tissue,".csv",sep = ""))

# volcano plot
library(ggplot2)
res1 <- data.frame(res, stringsAsFactors = FALSE, check.names = FALSE)
res1 <- res1[order(res1$pvalue, res1$log2FoldChange, decreasing = c(FALSE, TRUE)), ]
res1_up<- res1[which(res1$log2FoldChange >= 1 & res1$pvalue < 0.05),]
res1_down<- res1[which(res1$log2FoldChange <= -1 & res1$pvalue < 0.05),]
res1_total <- rbind(res1_up,res1_down)

##volcano plot
genes<- res1
genes$group <- ifelse(genes$padj<0.05 & abs(genes$log2FoldChange)>= 1,ifelse(genes$log2FoldChange > 1,'up','down'),'none')
#color <- c(up = "red",gray = "gray",blue = "blue")
p <- ggplot(
  genes, aes(log2FoldChange, -log10(padj), col = group)) +
  geom_point() +
  theme_bw() +
  scale_color_manual(values = c("#FF0000A0", "#A0A0A0A0", "#0000FFA0"), limits = c('up', 'none', 'down')) +
  labs(x="log2 Fold Change",y="-log10 adjust p-value", title = tissue) +
  geom_hline(yintercept = -log10(0.05), lty=4,col="grey",lwd=0.6) +
  geom_vline(xintercept = c(-1, 1), lty=4,col="grey",lwd=0.6) +
  ylim(0,5)+
  theme(legend.position = "none",
        panel.grid=element_blank(),
        axis.title = element_text(size = 16),
        axis.text = element_text(size = 14)
  )

ggsave(filename = paste("/projects/compbio/users/yli2635/PGS/AD_Score/Volcano_",tissue,"_IC5.png",sep = ""))

```

# DESeq file processing (local)
```{r}
DE<-read.csv("/Users/yutong/Downloads/DESeq_brain_frontal_cortex_ba9.csv")
DE$Ensembl<-substring(DE$X,1,15)
match<-read.csv("/Users/yutong/Documents/Projects/ALS:TDP-43/mart_export.txt")
colnames(match)[1]<-"Ensembl"
DE_ID<-left_join(DE,match, by = "Ensembl")
write.csv(DE_ID, "/Users/yutong/Downloads/DESeq_brain_frontal_cortex_ba9.csv")
```

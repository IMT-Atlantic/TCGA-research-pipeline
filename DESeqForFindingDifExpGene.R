# 使用本地地址运行下游数据
library(dplyr)
library(stringr)
# Read in Score
Sc<-read.csv("/projects/compbio/users/lyan328/PGS/AD_Score/Total_Score_AD.csv",row.names = 1)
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
write.csv(colData,file=paste("/projects/compbio/users/lyan328/PGS/AD_Score/colData_",tissue,".csv",sep = ""))

dds <- DESeqDataSetFromMatrix(countData = count_matrix, colData = colData, design = ~ Sex+Age+PC1+PC2+PC3+IC1+IC2+IC3+IC4+IC5+PCR+platform+condition)
dds <- dds[rowSums(counts(dds)) >= 10,]
dds <- DESeq(dds)
res <- results(dds)
summary(results(dds, alpha=0.05))
res[order(res$padj),] 
write.csv(as.data.frame(res[order(res$padj),] ), file=paste("/projects/compbio/users/lyan328/PGS/AD_Score/DESeq_",tissue,"_IC5.csv",sep = ""))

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

ggsave(filename = paste("/projects/compbio/users/lyan328/PGS/AD_Score/Volcano_",tissue,"_IC5.png",sep = ""))

# DESeq file processing (local)
DE<-read.csv("/Users/yutong/Downloads/DESeq_whole_blood_IC5.csv")
DE$Ensembl<-substring(DE$X,1,15)
match<-read.csv("/Users/yutong/Documents/Projects/ALS:TDP-43/mart_export.txt")
colnames(match)[1]<-"Ensembl"
DE_ID<-left_join(DE,match, by = "Ensembl")
write.csv(DE_ID, "/Users/yutong/Downloads/DESeq_whole_blood_ID_IC5.csv")

#Jan 30th Brain Front Cortex
library(dplyr)
library(stringr)
# Read in Score
Sc<-read.csv("/projects/compbio/users/lyan328/PGS/AD_Score/Total_Score_AD.csv",row.names = 1)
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
write.csv(colData,file=paste("/projects/compbio/users/lyan328/PGS/AD_Score/colData_",tissue,".csv",sep = ""))

colData<-colData[,-c(7,8,9,10,11)]
dds <- DESeqDataSetFromMatrix(countData = count_matrix, colData = colData, design = ~ Sex+Age+PC1+PC2+PC3+condition)
dds <- dds[rowSums(counts(dds)) >= 10,]
dds <- DESeq(dds)
res <- results(dds)
summary(results(dds, alpha=0.05))
res[order(res$padj),] 
write.csv(as.data.frame(res[order(res$padj),] ), file=paste("/projects/compbio/users/lyan328/PGS/AD_Score/DESeq_",tissue,".csv",sep = ""))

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

ggsave(filename = paste("/projects/compbio/users/lyan328/PGS/AD_Score/Volcano_",tissue,"_IC5.png",sep = ""))


# DESeq file processing (local)
DE<-read.csv("/Users/yutong/Downloads/DESeq_brain_frontal_cortex_ba9.csv")
DE$Ensembl<-substring(DE$X,1,15)
match<-read.csv("/Users/yutong/Documents/Projects/ALS:TDP-43/mart_export.txt")
colnames(match)[1]<-"Ensembl"
DE_ID<-left_join(DE,match, by = "Ensembl")
write.csv(DE_ID, "/Users/yutong/Downloads/DESeq_brain_frontal_cortex_ba9.csv")
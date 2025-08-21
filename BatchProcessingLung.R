# 这个脚本处理好了lung、kidney和pancreas三个数据集的内容
setwd('/Users/yangpeida/Rprojects/CHAIYunjie_GIT')

library(ARTP2)
library(dplyr)
library(limma)
library(data.table)
library(parallel)
library(Formula)
library(stats)
library(graphics)
library(grDevices)
library(utils)
library(datasets)
library(methods)
library(base)
library(Matrix)

bed<-"/Users/yangpeida/Data/GTXsCommande/PRSindex/GTEx_Analysis_2017-06-05_v8_WholeGenomeSeq_866Indiv.bed"
bim<-"/Users/yangpeida/Data/GTXsCommande/PRSindex/GTEx_Analysis_2017-06-05_v8_WholeGenomeSeq_866Indiv.bim"
fam<-"/Users/yangpeida/Data/GTXsCommande/PRSindex/GTEx_Analysis_2017-06-05_v8_WholeGenomeSeq_866Indiv.fam"

b <- read.table(bim, header = FALSE, as.is = TRUE)
f <- read.table(fam, header = FALSE, as.is = TRUE)

# 自此到320行所有环节都是为GTEx服务，因为这个数据集显著更大
PGS<-read.csv("/Users/yangpeida/Data/GTXsCommande/pancreas/pancreasGTEx_alm.csv",header = TRUE)

PGS1<-PGS[1:600000, ]
PGS2<-PGS[600001:1200000,]
PGS3<-PGS[1200001:1800000,]
PGS4<-PGS[1800001:2400000,]
PGS5<-PGS[2400001:3000000,]
PGS6<-PGS[3000001:3600000,]
PGS7<-PGS[3600001:4200000,]
PGS8<-PGS[4200001:4800000,]
PGS9<-PGS[4800001:5400000,]
PGS10<-PGS[5400001:6000000,]
PGS11<-PGS[6000001:6420792,]

colnames(b)[2]<-"variant_id"
b2<-left_join(PGS9,b,by="variant_id") 
b2<-filter(b2,!is.na(V1)) 
b3<-data.frame(b2[,14],b2[,6],b2[,15:18])
colnames(b3)<-c("V1","V2","V3","V4","V5","V6") 
geno <- read.bed(bed, bim, fam, sel.snps = b3[, 2], sel.subs = f[, 2]) 
I<-b2$effect_value
e_w<-as.matrix(b2$BETA)
Im<-matrix(rep(I,dim(geno)[1]),nrow=dim(geno)[1],byrow=TRUE)
A<-as.matrix(Im * geno + (1 - Im) * (2 - geno))
Sc<-A%*%e_w 
geno_na<-dplyr::select(geno, which(colSums(is.na(geno))!=0))
dim(geno_na)
Sc[!is.na(Sc)]
geno_narm<-dplyr::select(geno, which(colSums(is.na(geno))==0))
b5<-filter(b2,b2$variant_id%in%colnames(geno_narm))
I<-b5$effect_value
e_w<-as.matrix(b5$BETA)
Im<-matrix(rep(I,dim(geno_narm)[1]),nrow=dim(geno_narm)[1],byrow=TRUE)
A<-as.matrix(Im * geno_narm + (1 - Im) * (2 - geno_narm))
Sc<-A%*%e_w
Sc<-as.data.frame(Sc)
write.csv(Sc,"/Users/yangpeida/Data/GTXsCommande/ResultPRS/pancreas/v8_narm9.csv")
write.csv(geno_na,"/Users/yangpeida/Data/GTXsCommande/ResultPRS/pancreas/v8_na_geno_9.csv") 

b2<-left_join(PGS1,b,by="variant_id") 
b2<-filter(b2,!is.na(V1)) 
b3<-data.frame(b2[,14],b2[,6],b2[,15:18])
colnames(b3)<-c("V1","V2","V3","V4","V5","V6") 
geno <- read.bed(bed, bim, fam, sel.snps = b3[, 2], sel.subs = f[, 2]) 
I<-b2$effect_value
e_w<-as.matrix(b2$BETA)
Im<-matrix(rep(I,dim(geno)[1]),nrow=dim(geno)[1],byrow=TRUE)
A<-as.matrix(Im * geno + (1 - Im) * (2 - geno))
Sc<-A%*%e_w 
geno_na<-dplyr::select(geno, which(colSums(is.na(geno))!=0))
dim(geno_na)
Sc[!is.na(Sc)]
geno_narm<-dplyr::select(geno, which(colSums(is.na(geno))==0))
b5<-filter(b2,b2$variant_id%in%colnames(geno_narm))
I<-b5$effect_value
e_w<-as.matrix(b5$BETA)
Im<-matrix(rep(I,dim(geno_narm)[1]),nrow=dim(geno_narm)[1],byrow=TRUE)
A<-as.matrix(Im * geno_narm + (1 - Im) * (2 - geno_narm))
Sc<-A%*%e_w
Sc<-as.data.frame(Sc)
write.csv(Sc,"/Users/yangpeida/Data/GTXsCommande/ResultPRS/pancreas/v8_narm1.csv")
write.csv(geno_na,"/Users/yangpeida/Data/GTXsCommande/ResultPRS/pancreas/v8_na_geno_1.csv") 

b2<-left_join(PGS2,b,by="variant_id") 
b2<-filter(b2,!is.na(V1)) 
b3<-data.frame(b2[,14],b2[,6],b2[,15:18])
colnames(b3)<-c("V1","V2","V3","V4","V5","V6") 
geno <- read.bed(bed, bim, fam, sel.snps = b3[, 2], sel.subs = f[, 2]) 
I<-b2$effect_value
e_w<-as.matrix(b2$BETA)
Im<-matrix(rep(I,dim(geno)[1]),nrow=dim(geno)[1],byrow=TRUE)
A<-as.matrix(Im * geno + (1 - Im) * (2 - geno))
Sc<-A%*%e_w 
geno_na<-dplyr::select(geno, which(colSums(is.na(geno))!=0))
dim(geno_na)
Sc[!is.na(Sc)]
geno_narm<-dplyr::select(geno, which(colSums(is.na(geno))==0))
b5<-filter(b2,b2$variant_id%in%colnames(geno_narm))
I<-b5$effect_value
e_w<-as.matrix(b5$BETA)
Im<-matrix(rep(I,dim(geno_narm)[1]),nrow=dim(geno_narm)[1],byrow=TRUE)
A<-as.matrix(Im * geno_narm + (1 - Im) * (2 - geno_narm))
Sc<-A%*%e_w
Sc<-as.data.frame(Sc)
write.csv(Sc,"/Users/yangpeida/Data/GTXsCommande/ResultPRS/pancreas/v8_narm2.csv")
write.csv(geno_na,"/Users/yangpeida/Data/GTXsCommande/ResultPRS/pancreas/v8_na_geno_2.csv") 

b2<-left_join(PGS3,b,by="variant_id") 
b2<-filter(b2,!is.na(V1)) 
b3<-data.frame(b2[,14],b2[,6],b2[,15:18])
colnames(b3)<-c("V1","V2","V3","V4","V5","V6") 
geno <- read.bed(bed, bim, fam, sel.snps = b3[, 2], sel.subs = f[, 2]) 
I<-b2$effect_value
e_w<-as.matrix(b2$BETA)
Im<-matrix(rep(I,dim(geno)[1]),nrow=dim(geno)[1],byrow=TRUE)
A<-as.matrix(Im * geno + (1 - Im) * (2 - geno))
Sc<-A%*%e_w 
geno_na<-dplyr::select(geno, which(colSums(is.na(geno))!=0))
dim(geno_na)
Sc[!is.na(Sc)]
geno_narm<-dplyr::select(geno, which(colSums(is.na(geno))==0))
b5<-filter(b2,b2$variant_id%in%colnames(geno_narm))
I<-b5$effect_value
e_w<-as.matrix(b5$BETA)
Im<-matrix(rep(I,dim(geno_narm)[1]),nrow=dim(geno_narm)[1],byrow=TRUE)
A<-as.matrix(Im * geno_narm + (1 - Im) * (2 - geno_narm))
Sc<-A%*%e_w
Sc<-as.data.frame(Sc)
write.csv(Sc,"/Users/yangpeida/Data/GTXsCommande/ResultPRS/pancreas/v8_narm3.csv")
write.csv(geno_na,"/Users/yangpeida/Data/GTXsCommande/ResultPRS/pancreas/v8_na_geno_3.csv") 

b2<-left_join(PGS4,b,by="variant_id") 
b2<-filter(b2,!is.na(V1)) 
b3<-data.frame(b2[,14],b2[,6],b2[,15:18])
colnames(b3)<-c("V1","V2","V3","V4","V5","V6") 
geno <- read.bed(bed, bim, fam, sel.snps = b3[, 2], sel.subs = f[, 2]) 
I<-b2$effect_value
e_w<-as.matrix(b2$BETA)
Im<-matrix(rep(I,dim(geno)[1]),nrow=dim(geno)[1],byrow=TRUE)
A<-as.matrix(Im * geno + (1 - Im) * (2 - geno))
Sc<-A%*%e_w 
geno_na<-dplyr::select(geno, which(colSums(is.na(geno))!=0))
dim(geno_na)
Sc[!is.na(Sc)]
geno_narm<-dplyr::select(geno, which(colSums(is.na(geno))==0))
b5<-filter(b2,b2$variant_id%in%colnames(geno_narm))
I<-b5$effect_value
e_w<-as.matrix(b5$BETA)
Im<-matrix(rep(I,dim(geno_narm)[1]),nrow=dim(geno_narm)[1],byrow=TRUE)
A<-as.matrix(Im * geno_narm + (1 - Im) * (2 - geno_narm))
Sc<-A%*%e_w
Sc<-as.data.frame(Sc)
write.csv(Sc,"/Users/yangpeida/Data/GTXsCommande/ResultPRS/pancreas/v8_narm4.csv")
write.csv(geno_na,"/Users/yangpeida/Data/GTXsCommande/ResultPRS/pancreas/v8_na_geno_4.csv") 

b2<-left_join(PGS5,b,by="variant_id") 
b2<-filter(b2,!is.na(V1)) 
b3<-data.frame(b2[,14],b2[,6],b2[,15:18])
colnames(b3)<-c("V1","V2","V3","V4","V5","V6") 
geno <- read.bed(bed, bim, fam, sel.snps = b3[, 2], sel.subs = f[, 2]) 
I<-b2$effect_value
e_w<-as.matrix(b2$BETA)
Im<-matrix(rep(I,dim(geno)[1]),nrow=dim(geno)[1],byrow=TRUE)
A<-as.matrix(Im * geno + (1 - Im) * (2 - geno))
Sc<-A%*%e_w 
geno_na<-dplyr::select(geno, which(colSums(is.na(geno))!=0))
dim(geno_na)
Sc[!is.na(Sc)]
geno_narm<-dplyr::select(geno, which(colSums(is.na(geno))==0))
b5<-filter(b2,b2$variant_id%in%colnames(geno_narm))
I<-b5$effect_value
e_w<-as.matrix(b5$BETA)
Im<-matrix(rep(I,dim(geno_narm)[1]),nrow=dim(geno_narm)[1],byrow=TRUE)
A<-as.matrix(Im * geno_narm + (1 - Im) * (2 - geno_narm))
Sc<-A%*%e_w
Sc<-as.data.frame(Sc)
write.csv(Sc,"/Users/yangpeida/Data/GTXsCommande/ResultPRS/pancreas/v8_narm5.csv")
write.csv(geno_na,"/Users/yangpeida/Data/GTXsCommande/ResultPRS/pancreas/v8_na_geno_5.csv") 

b2<-left_join(PGS6,b,by="variant_id") 
b2<-filter(b2,!is.na(V1)) 
b3<-data.frame(b2[,14],b2[,6],b2[,15:18])
colnames(b3)<-c("V1","V2","V3","V4","V5","V6") 
geno <- read.bed(bed, bim, fam, sel.snps = b3[, 2], sel.subs = f[, 2]) 
I<-b2$effect_value
e_w<-as.matrix(b2$BETA)
Im<-matrix(rep(I,dim(geno)[1]),nrow=dim(geno)[1],byrow=TRUE)
A<-as.matrix(Im * geno + (1 - Im) * (2 - geno))
Sc<-A%*%e_w 
geno_na<-dplyr::select(geno, which(colSums(is.na(geno))!=0))
dim(geno_na)
Sc[!is.na(Sc)]
geno_narm<-dplyr::select(geno, which(colSums(is.na(geno))==0))
b5<-filter(b2,b2$variant_id%in%colnames(geno_narm))
I<-b5$effect_value
e_w<-as.matrix(b5$BETA)
Im<-matrix(rep(I,dim(geno_narm)[1]),nrow=dim(geno_narm)[1],byrow=TRUE)
A<-as.matrix(Im * geno_narm + (1 - Im) * (2 - geno_narm))
Sc<-A%*%e_w
Sc<-as.data.frame(Sc)
write.csv(Sc,"/Users/yangpeida/Data/GTXsCommande/ResultPRS/pancreas/v8_narm6.csv")
write.csv(geno_na,"/Users/yangpeida/Data/GTXsCommande/ResultPRS/pancreas/v8_na_geno_6.csv") 

b2<-left_join(PGS7,b,by="variant_id") 
b2<-filter(b2,!is.na(V1)) 
b3<-data.frame(b2[,14],b2[,6],b2[,15:18])
colnames(b3)<-c("V1","V2","V3","V4","V5","V6") 
geno <- read.bed(bed, bim, fam, sel.snps = b3[, 2], sel.subs = f[, 2]) 
I<-b2$effect_value
e_w<-as.matrix(b2$BETA)
Im<-matrix(rep(I,dim(geno)[1]),nrow=dim(geno)[1],byrow=TRUE)
A<-as.matrix(Im * geno + (1 - Im) * (2 - geno))
Sc<-A%*%e_w 
geno_na<-dplyr::select(geno, which(colSums(is.na(geno))!=0))
dim(geno_na)
Sc[!is.na(Sc)]
geno_narm<-dplyr::select(geno, which(colSums(is.na(geno))==0))
b5<-filter(b2,b2$variant_id%in%colnames(geno_narm))
I<-b5$effect_value
e_w<-as.matrix(b5$BETA)
Im<-matrix(rep(I,dim(geno_narm)[1]),nrow=dim(geno_narm)[1],byrow=TRUE)
A<-as.matrix(Im * geno_narm + (1 - Im) * (2 - geno_narm))
Sc<-A%*%e_w
Sc<-as.data.frame(Sc)
write.csv(Sc,"/Users/yangpeida/Data/GTXsCommande/ResultPRS/pancreas/v8_narm7.csv")
write.csv(geno_na,"/Users/yangpeida/Data/GTXsCommande/ResultPRS/pancreas/v8_na_geno_7.csv") 

b2<-left_join(PGS8,b,by="variant_id") 
b2<-filter(b2,!is.na(V1)) 
b3<-data.frame(b2[,14],b2[,6],b2[,15:18])
colnames(b3)<-c("V1","V2","V3","V4","V5","V6") 
geno <- read.bed(bed, bim, fam, sel.snps = b3[, 2], sel.subs = f[, 2]) 
I<-b2$effect_value
e_w<-as.matrix(b2$BETA)
Im<-matrix(rep(I,dim(geno)[1]),nrow=dim(geno)[1],byrow=TRUE)
A<-as.matrix(Im * geno + (1 - Im) * (2 - geno))
Sc<-A%*%e_w 
geno_na<-dplyr::select(geno, which(colSums(is.na(geno))!=0))
dim(geno_na)
Sc[!is.na(Sc)]
geno_narm<-dplyr::select(geno, which(colSums(is.na(geno))==0))
b5<-filter(b2,b2$variant_id%in%colnames(geno_narm))
I<-b5$effect_value
e_w<-as.matrix(b5$BETA)
Im<-matrix(rep(I,dim(geno_narm)[1]),nrow=dim(geno_narm)[1],byrow=TRUE)
A<-as.matrix(Im * geno_narm + (1 - Im) * (2 - geno_narm))
Sc<-A%*%e_w
Sc<-as.data.frame(Sc)
write.csv(Sc,"/Users/yangpeida/Data/GTXsCommande/ResultPRS/pancreas/v8_narm8.csv")
write.csv(geno_na,"/Users/yangpeida/Data/GTXsCommande/ResultPRS/pancreas/v8_na_geno_8.csv") 

b2<-left_join(PGS10,b,by="variant_id") 
b2<-filter(b2,!is.na(V1)) 
b3<-data.frame(b2[,14],b2[,6],b2[,15:18])
colnames(b3)<-c("V1","V2","V3","V4","V5","V6") 
geno <- read.bed(bed, bim, fam, sel.snps = b3[, 2], sel.subs = f[, 2]) 
I<-b2$effect_value
e_w<-as.matrix(b2$BETA)
Im<-matrix(rep(I,dim(geno)[1]),nrow=dim(geno)[1],byrow=TRUE)
A<-as.matrix(Im * geno + (1 - Im) * (2 - geno))
Sc<-A%*%e_w 
geno_na<-dplyr::select(geno, which(colSums(is.na(geno))!=0))
dim(geno_na)
Sc[!is.na(Sc)]
geno_narm<-dplyr::select(geno, which(colSums(is.na(geno))==0))
b5<-filter(b2,b2$variant_id%in%colnames(geno_narm))
I<-b5$effect_value
e_w<-as.matrix(b5$BETA)
Im<-matrix(rep(I,dim(geno_narm)[1]),nrow=dim(geno_narm)[1],byrow=TRUE)
A<-as.matrix(Im * geno_narm + (1 - Im) * (2 - geno_narm))
Sc<-A%*%e_w
Sc<-as.data.frame(Sc)
write.csv(Sc,"/Users/yangpeida/Data/GTXsCommande/ResultPRS/pancreas/v8_narm10.csv")
write.csv(geno_na,"/Users/yangpeida/Data/GTXsCommande/ResultPRS/pancreas/v8_na_geno_10.csv") 

b2<-left_join(PGS11,b,by="variant_id") 
b2<-filter(b2,!is.na(V1)) 
b3<-data.frame(b2[,14],b2[,6],b2[,15:18])
colnames(b3)<-c("V1","V2","V3","V4","V5","V6") 
geno <- read.bed(bed, bim, fam, sel.snps = b3[, 2], sel.subs = f[, 2]) 
I<-b2$effect_value
e_w<-as.matrix(b2$BETA)
Im<-matrix(rep(I,dim(geno)[1]),nrow=dim(geno)[1],byrow=TRUE)
A<-as.matrix(Im * geno + (1 - Im) * (2 - geno))
Sc<-A%*%e_w 
geno_na<-dplyr::select(geno, which(colSums(is.na(geno))!=0))
dim(geno_na)
Sc[!is.na(Sc)]
geno_narm<-dplyr::select(geno, which(colSums(is.na(geno))==0))
b5<-filter(b2,b2$variant_id%in%colnames(geno_narm))
I<-b5$effect_value
e_w<-as.matrix(b5$BETA)
Im<-matrix(rep(I,dim(geno_narm)[1]),nrow=dim(geno_narm)[1],byrow=TRUE)
A<-as.matrix(Im * geno_narm + (1 - Im) * (2 - geno_narm))
Sc<-A%*%e_w
Sc<-as.data.frame(Sc)
write.csv(Sc,"/Users/yangpeida/Data/GTXsCommande/ResultPRS/pancreas/v8_narm11.csv")
write.csv(geno_na,"/Users/yangpeida/Data/GTXsCommande/ResultPRS/pancreas/v8_na_geno_11.csv") 











# Dec 16th - Score Calculation for Biomart
# 这一段运行的结果是空集
PGS<-read.csv("/Users/yangpeida/Data/GTXsCommande/pancreas/pancreasinfo_alm_na.csv",header = TRUE)
colnames(b)[2]<-"variant_id"
b2<-left_join(PGS,b,by="variant_id") #get the PRS matched SNPs
b2<-filter(b2,!is.na(V1)) # PRS SNPs matched (bed before QC, should be same as b2)
b3<-data.frame(b2[,6],b2[,19],b2[,20:23])
colnames(b3)<-c("V1","V2","V3","V4","V5","V6") #make the match SNPs looks like original bed
geno <- read.bed(bed, bim, fam, sel.snps = b3[, 1], sel.subs = f[, 2])
I<-b2$effect_value
e_w<-as.matrix(b2$BETA)
Im<-matrix(rep(I,dim(geno)[1]),nrow=dim(geno)[1],byrow=TRUE)
A<-as.matrix(Im * geno + (1 - Im) * (2 - geno))
Sc<-A%*%e_w # 314 of 866 subjects are getting NA values
geno_na<-select(geno, which(colSums(is.na(geno))!=0))# get the list of SNPs with NAs
dim(geno_na)
Sc[!is.na(Sc)]
#Select the SNPs with NAs and recalculate the score
geno_narm<-select(geno, which(colSums(is.na(geno))==0))
b5<-filter(b2,b2$variant_id%in%colnames(geno_narm))
I<-b5$effect_value
e_w<-as.matrix(b5$BETA)
Im<-matrix(rep(I,dim(geno_narm)[1]),nrow=dim(geno_narm)[1],byrow=TRUE)
A<-as.matrix(Im * geno_narm + (1 - Im) * (2 - geno_narm))
Sc<-A%*%e_w
Sc<-as.data.frame(Sc)
write.csv(Sc,"/Users/yangpeida/Data/GTXsCommande/ResultPRS/pancreas/score_Bio_narm.csv")
write.csv(geno_na,"/Users/yangpeida/Data/GTXsCommande/ResultPRS/pancreas/Bio_na_geno.csv") # the 336 SNPs with NAs in genotype
##potential: observing the NA times happened in each SNPs

# Score Calculation for Biomart synonym
# 没有比对到结果
PGS<-read.csv("/Users/yangpeida/Data/GTXsCommande/pancreas/pancreassyn_alm_na.csv",header = TRUE)
colnames(b)[2]<-"variant_id"
b2<-left_join(PGS,b,by="variant_id") #get the PRS matched SNPs
b2<-filter(b2,!is.na(V1)) # PRS SNPs matched (bed before QC, should be same as b2)
b3<-data.frame(b2[,6],b2[,19],b2[,20:23])
colnames(b3)<-c("V1","V2","V3","V4","V5","V6") #make the match SNPs looks like original bed
geno <- read.bed(bed, bim, fam, sel.snps = b3[, 1], sel.subs = f[, 2])
I<-b2$effect_value
e_w<-as.matrix(b2$BETA)
Im<-matrix(rep(I,dim(geno)[1]),nrow=dim(geno)[1],byrow=TRUE)
A<-as.matrix(Im * geno + (1 - Im) * (2 - geno))
Sc<-A%*%e_w # 314 of 866 subjects are getting NA values
geno_na<-select(geno, which(colSums(is.na(geno))!=0))# get the list of SNPs with NAs
dim(geno_na)
Sc[!is.na(Sc)]
#Select the SNPs with NAs and recalculate the score
geno_narm<-select(geno, which(colSums(is.na(geno))==0))
b5<-filter(b2,b2$variant_id%in%colnames(geno_narm))
I<-b5$effect_value
e_w<-as.matrix(b5$BETA)
Im<-matrix(rep(I,dim(geno_narm)[1]),nrow=dim(geno_narm)[1],byrow=TRUE)
A<-as.matrix(Im * geno_narm + (1 - Im) * (2 - geno_narm))
Sc<-A%*%e_w
Sc<-as.data.frame(Sc)
write.csv(Sc,"/Users/yangpeida/Data/GTXsCommande/ResultPRS/pancreas/score_Bio_syn_narm.csv")
write.csv(geno_na,"/Users/yangpeida/Data/GTXsCommande/ResultPRS/pancreas/Bio_syn_na_geno.csv") # the 336 SNPs with NAs in genotype
##potential: observing the NA times happened in each SNPs

# Sum of all the score files
library(ggplot2)
library(ggridges)
score1<-read.csv("/Users/yangpeida/Data/GTXsCommande/ResultPRS/pancreas/v8_narm1.csv")
score2<-read.csv("/Users/yangpeida/Data/GTXsCommande/ResultPRS/pancreas/v8_narm2.csv")
score3<-read.csv("/Users/yangpeida/Data/GTXsCommande/ResultPRS/pancreas/v8_narm3.csv")
score4<-read.csv("/Users/yangpeida/Data/GTXsCommande/ResultPRS/pancreas/v8_narm4.csv")
score5<-read.csv("/Users/yangpeida/Data/GTXsCommande/ResultPRS/pancreas/v8_narm5.csv")
score6<-read.csv("/Users/yangpeida/Data/GTXsCommande/ResultPRS/pancreas/v8_narm6.csv")
score7<-read.csv("/Users/yangpeida/Data/GTXsCommande/ResultPRS/pancreas/v8_narm7.csv")
score8<-read.csv("/Users/yangpeida/Data/GTXsCommande/ResultPRS/pancreas/v8_narm8.csv")
score9<-read.csv("/Users/yangpeida/Data/GTXsCommande/ResultPRS/pancreas/v8_narm9.csv")
score10<-read.csv("/Users/yangpeida/Data/GTXsCommande/ResultPRS/pancreas/v8_narm10.csv")
score11<-read.csv("/Users/yangpeida/Data/GTXsCommande/ResultPRS/pancreas/v8_narm11.csv")
score13<-read.csv("/Users/yangpeida/Data/GTXsCommande/ResultPRS/pancreas/score_Bio_narm.csv")
score14<-read.csv("/Users/yangpeida/Data/GTXsCommande/ResultPRS/pancreas/score_Bio_syn_narm.csv")
Score<- score1%>%left_join(score2, by = "X")%>%left_join(score3, by = "X")%>%left_join(score4, by = "X")%>%left_join(score5, by = "X")%>%left_join(score6, by = "X")%>%left_join(score7, by = "X")%>%left_join(score8, by = "X")%>%left_join(score9, by = "X")%>%left_join(score10, by = "X")%>%left_join(score11, by = "X")%>%left_join(score13, by = "X")%>%left_join(score14, by = "X")
colnames(Score)<-c("Subject", "v8_1", "v8_2", "v8_3", "v8_4", "v8_5", "v8_6", "v8_7", "v8_8", "v8_9", "v8_10", "v8_11", "Bio", "Bio_syn")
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
ggsave(filename = "/Users/yangpeida/Data/GTXsCommande/ResultPRS/pancreas/Sc_AD.png")

# save the score
Sc<-as.data.frame(Sc)
write.csv(Sc, "/Users/yangpeida/Data/GTXsCommande/ResultPRS/pancreas/Total_Score_AD.csv")
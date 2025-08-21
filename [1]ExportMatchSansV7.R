# 脚本注释：本脚本具备循环 同时能够在服务器上执行比对计算
###Nov 1st -Score Calculation for GTEx v7
# required packages
.libPaths("/projects/compbio/users/lyan328/R_libs")

library(ARTP2)
library(dplyr)


bed<-"/projects/compbio/users/yli2635/PGS/GTEx/GTEx_Analysis_2017-06-05_v8_WholeGenomeSeq_866Indiv.bed"
bim<-"/projects/compbio/users/yli2635/PGS/GTEx/GTEx_Analysis_2017-06-05_v8_WholeGenomeSeq_866Indiv.bim"
fam<-"/projects/compbio/users/yli2635/PGS/GTEx/GTEx_Analysis_2017-06-05_v8_WholeGenomeSeq_866Indiv.fam"
b <- read.table(bim, header = FALSE, as.is = TRUE)
f <- read.table(fam, header = FALSE, as.is = TRUE)

PGS<-read.csv("/Users/yangpeida/Data/GTXsCommande/PRSindex/GTEx_alm.csv",header = TRUE)
colnames(b)[2]<-"variant_id"
b2<-left_join(PGS,b,by="variant_id") #get the PRS matched SNPs
b3<-data.frame(b2[,16],b2[,8],b2[,17:20])
colnames(b3)<-c("V1","V2","V3","V4","V5","V6") 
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

b2<-left_join(PGS9,b,by="variant_id") 
b2<-filter(b2,!is.na(V1)) 
b3<-data.frame(b2[,16],b2[,8],b2[,17:20])
colnames(b3)<-c("V1","V2","V3","V4","V5","V6") 
geno <- read.bed(bed, bim, fam, sel.snps = b3[, 2], sel.subs = f[, 2]) 
I<-b2$effect_value
e_w<-as.matrix(b2$AnnoPred_beta)
Im<-matrix(rep(I,dim(geno)[1]),nrow=dim(geno)[1],byrow=TRUE)
A<-as.matrix(Im * geno + (1 - Im) * (2 - geno))
Sc<-A%*%e_w 
geno_na<-select(geno, which(colSums(is.na(geno))!=0))
dim(geno_na)
Sc[!is.na(Sc)]
geno_narm<-select(geno, which(colSums(is.na(geno))==0))
b5<-filter(b2,b2$variant_id%in%colnames(geno_narm))
I<-b5$effect_value
e_w<-as.matrix(b5$AnnoPred_beta)
Im<-matrix(rep(I,dim(geno_narm)[1]),nrow=dim(geno_narm)[1],byrow=TRUE)
A<-as.matrix(Im * geno_narm + (1 - Im) * (2 - geno_narm))
Sc<-A%*%e_w
Sc<-as.data.frame(Sc)
write.csv(Sc,"/Users/yangpeida/Data/GTXsCommande/ResultPRS/v8_narm9.csv")
write.csv(geno_na,"/Users/yangpeida/Data/GTXsCommande/ResultPRS/v8_na_geno_9.csv") 

b2<-left_join(PGS1,b,by="variant_id") 
b2<-filter(b2,!is.na(V1)) 
b3<-data.frame(b2[,16],b2[,8],b2[,17:20])
colnames(b3)<-c("V1","V2","V3","V4","V5","V6") 
geno <- read.bed(bed, bim, fam, sel.snps = b3[, 2], sel.subs = f[, 2]) 
I<-b2$effect_value
e_w<-as.matrix(b2$AnnoPred_beta)
Im<-matrix(rep(I,dim(geno)[1]),nrow=dim(geno)[1],byrow=TRUE)
A<-as.matrix(Im * geno + (1 - Im) * (2 - geno))
Sc<-A%*%e_w 
geno_na<-select(geno, which(colSums(is.na(geno))!=0))
dim(geno_na)
Sc[!is.na(Sc)]
geno_narm<-select(geno, which(colSums(is.na(geno))==0))
b5<-filter(b2,b2$variant_id%in%colnames(geno_narm))
I<-b5$effect_value
e_w<-as.matrix(b5$AnnoPred_beta)
Im<-matrix(rep(I,dim(geno_narm)[1]),nrow=dim(geno_narm)[1],byrow=TRUE)
A<-as.matrix(Im * geno_narm + (1 - Im) * (2 - geno_narm))
Sc<-A%*%e_w
Sc<-as.data.frame(Sc)
write.csv(Sc,"/Users/yangpeida/Data/GTXsCommande/ResultPRS/v8_narm1.csv")
write.csv(geno_na,"/Users/yangpeida/Data/GTXsCommande/ResultPRS/v8_na_geno_1.csv") 

b2<-left_join(PGS2,b,by="variant_id") 
b2<-filter(b2,!is.na(V1)) 
b3<-data.frame(b2[,16],b2[,8],b2[,17:20])
colnames(b3)<-c("V1","V2","V3","V4","V5","V6") 
geno <- read.bed(bed, bim, fam, sel.snps = b3[, 2], sel.subs = f[, 2]) 
I<-b2$effect_value
e_w<-as.matrix(b2$AnnoPred_beta)
Im<-matrix(rep(I,dim(geno)[1]),nrow=dim(geno)[1],byrow=TRUE)
A<-as.matrix(Im * geno + (1 - Im) * (2 - geno))
Sc<-A%*%e_w 
geno_na<-select(geno, which(colSums(is.na(geno))!=0))
dim(geno_na)
Sc[!is.na(Sc)]
geno_narm<-select(geno, which(colSums(is.na(geno))==0))
b5<-filter(b2,b2$variant_id%in%colnames(geno_narm))
I<-b5$effect_value
e_w<-as.matrix(b5$AnnoPred_beta)
Im<-matrix(rep(I,dim(geno_narm)[1]),nrow=dim(geno_narm)[1],byrow=TRUE)
A<-as.matrix(Im * geno_narm + (1 - Im) * (2 - geno_narm))
Sc<-A%*%e_w
Sc<-as.data.frame(Sc)
write.csv(Sc,"/Users/yangpeida/Data/GTXsCommande/ResultPRS/v8_narm2.csv")
write.csv(geno_na,"/Users/yangpeida/Data/GTXsCommande/ResultPRS/v8_na_geno_2.csv") 

b2<-left_join(PGS3,b,by="variant_id") 
b2<-filter(b2,!is.na(V1)) 
b3<-data.frame(b2[,16],b2[,8],b2[,17:20])
colnames(b3)<-c("V1","V2","V3","V4","V5","V6") 
geno <- read.bed(bed, bim, fam, sel.snps = b3[, 2], sel.subs = f[, 2]) 
I<-b2$effect_value
e_w<-as.matrix(b2$AnnoPred_beta)
Im<-matrix(rep(I,dim(geno)[1]),nrow=dim(geno)[1],byrow=TRUE)
A<-as.matrix(Im * geno + (1 - Im) * (2 - geno))
Sc<-A%*%e_w 
geno_na<-select(geno, which(colSums(is.na(geno))!=0))
dim(geno_na)
Sc[!is.na(Sc)]
geno_narm<-select(geno, which(colSums(is.na(geno))==0))
b5<-filter(b2,b2$variant_id%in%colnames(geno_narm))
I<-b5$effect_value
e_w<-as.matrix(b5$AnnoPred_beta)
Im<-matrix(rep(I,dim(geno_narm)[1]),nrow=dim(geno_narm)[1],byrow=TRUE)
A<-as.matrix(Im * geno_narm + (1 - Im) * (2 - geno_narm))
Sc<-A%*%e_w
Sc<-as.data.frame(Sc)
write.csv(Sc,"/Users/yangpeida/Data/GTXsCommande/ResultPRS/v8_narm3.csv")
write.csv(geno_na,"/Users/yangpeida/Data/GTXsCommande/ResultPRS/v8_na_geno_3.csv") 

b2<-left_join(PGS4,b,by="variant_id") 
b2<-filter(b2,!is.na(V1)) 
b3<-data.frame(b2[,16],b2[,8],b2[,17:20])
colnames(b3)<-c("V1","V2","V3","V4","V5","V6") 
geno <- read.bed(bed, bim, fam, sel.snps = b3[, 2], sel.subs = f[, 2]) 
I<-b2$effect_value
e_w<-as.matrix(b2$AnnoPred_beta)
Im<-matrix(rep(I,dim(geno)[1]),nrow=dim(geno)[1],byrow=TRUE)
A<-as.matrix(Im * geno + (1 - Im) * (2 - geno))
Sc<-A%*%e_w 
geno_na<-select(geno, which(colSums(is.na(geno))!=0))
dim(geno_na)
Sc[!is.na(Sc)]
geno_narm<-select(geno, which(colSums(is.na(geno))==0))
b5<-filter(b2,b2$variant_id%in%colnames(geno_narm))
I<-b5$effect_value
e_w<-as.matrix(b5$AnnoPred_beta)
Im<-matrix(rep(I,dim(geno_narm)[1]),nrow=dim(geno_narm)[1],byrow=TRUE)
A<-as.matrix(Im * geno_narm + (1 - Im) * (2 - geno_narm))
Sc<-A%*%e_w
Sc<-as.data.frame(Sc)
write.csv(Sc,"/Users/yangpeida/Data/GTXsCommande/ResultPRS/v8_narm4.csv")
write.csv(geno_na,"/Users/yangpeida/Data/GTXsCommande/ResultPRS/v8_na_geno_4.csv") 

b2<-left_join(PGS5,b,by="variant_id") 
b2<-filter(b2,!is.na(V1)) 
b3<-data.frame(b2[,16],b2[,8],b2[,17:20])
colnames(b3)<-c("V1","V2","V3","V4","V5","V6") 
geno <- read.bed(bed, bim, fam, sel.snps = b3[, 2], sel.subs = f[, 2]) 
I<-b2$effect_value
e_w<-as.matrix(b2$AnnoPred_beta)
Im<-matrix(rep(I,dim(geno)[1]),nrow=dim(geno)[1],byrow=TRUE)
A<-as.matrix(Im * geno + (1 - Im) * (2 - geno))
Sc<-A%*%e_w 
geno_na<-select(geno, which(colSums(is.na(geno))!=0))
dim(geno_na)
Sc[!is.na(Sc)]
geno_narm<-select(geno, which(colSums(is.na(geno))==0))
b5<-filter(b2,b2$variant_id%in%colnames(geno_narm))
I<-b5$effect_value
e_w<-as.matrix(b5$AnnoPred_beta)
Im<-matrix(rep(I,dim(geno_narm)[1]),nrow=dim(geno_narm)[1],byrow=TRUE)
A<-as.matrix(Im * geno_narm + (1 - Im) * (2 - geno_narm))
Sc<-A%*%e_w
Sc<-as.data.frame(Sc)
write.csv(Sc,"/Users/yangpeida/Data/GTXsCommande/ResultPRS/v8_narm5.csv")
write.csv(geno_na,"/Users/yangpeida/Data/GTXsCommande/ResultPRS/v8_na_geno_5.csv") 

b2<-left_join(PGS6,b,by="variant_id") 
b2<-filter(b2,!is.na(V1)) 
b3<-data.frame(b2[,16],b2[,8],b2[,17:20])
colnames(b3)<-c("V1","V2","V3","V4","V5","V6") 
geno <- read.bed(bed, bim, fam, sel.snps = b3[, 2], sel.subs = f[, 2]) 
I<-b2$effect_value
e_w<-as.matrix(b2$AnnoPred_beta)
Im<-matrix(rep(I,dim(geno)[1]),nrow=dim(geno)[1],byrow=TRUE)
A<-as.matrix(Im * geno + (1 - Im) * (2 - geno))
Sc<-A%*%e_w 
geno_na<-select(geno, which(colSums(is.na(geno))!=0))
dim(geno_na)
Sc[!is.na(Sc)]
geno_narm<-select(geno, which(colSums(is.na(geno))==0))
b5<-filter(b2,b2$variant_id%in%colnames(geno_narm))
I<-b5$effect_value
e_w<-as.matrix(b5$AnnoPred_beta)
Im<-matrix(rep(I,dim(geno_narm)[1]),nrow=dim(geno_narm)[1],byrow=TRUE)
A<-as.matrix(Im * geno_narm + (1 - Im) * (2 - geno_narm))
Sc<-A%*%e_w
Sc<-as.data.frame(Sc)
write.csv(Sc,"/Users/yangpeida/Data/GTXsCommande/ResultPRS/v8_narm6.csv")
write.csv(geno_na,"/Users/yangpeida/Data/GTXsCommande/ResultPRS/v8_na_geno_6.csv") 

b2<-left_join(PGS7,b,by="variant_id") 
b2<-filter(b2,!is.na(V1)) 
b3<-data.frame(b2[,16],b2[,8],b2[,17:20])
colnames(b3)<-c("V1","V2","V3","V4","V5","V6") 
geno <- read.bed(bed, bim, fam, sel.snps = b3[, 2], sel.subs = f[, 2]) 
I<-b2$effect_value
e_w<-as.matrix(b2$AnnoPred_beta)
Im<-matrix(rep(I,dim(geno)[1]),nrow=dim(geno)[1],byrow=TRUE)
A<-as.matrix(Im * geno + (1 - Im) * (2 - geno))
Sc<-A%*%e_w 
geno_na<-select(geno, which(colSums(is.na(geno))!=0))
dim(geno_na)
Sc[!is.na(Sc)]
geno_narm<-select(geno, which(colSums(is.na(geno))==0))
b5<-filter(b2,b2$variant_id%in%colnames(geno_narm))
I<-b5$effect_value
e_w<-as.matrix(b5$AnnoPred_beta)
Im<-matrix(rep(I,dim(geno_narm)[1]),nrow=dim(geno_narm)[1],byrow=TRUE)
A<-as.matrix(Im * geno_narm + (1 - Im) * (2 - geno_narm))
Sc<-A%*%e_w
Sc<-as.data.frame(Sc)
write.csv(Sc,"/Users/yangpeida/Data/GTXsCommande/ResultPRS/v8_narm7.csv")
write.csv(geno_na,"/Users/yangpeida/Data/GTXsCommande/ResultPRS/v8_na_geno_7.csv") 

b2<-left_join(PGS8,b,by="variant_id") 
b2<-filter(b2,!is.na(V1)) 
b3<-data.frame(b2[,16],b2[,8],b2[,17:20])
colnames(b3)<-c("V1","V2","V3","V4","V5","V6") 
geno <- read.bed(bed, bim, fam, sel.snps = b3[, 2], sel.subs = f[, 2]) 
I<-b2$effect_value
e_w<-as.matrix(b2$AnnoPred_beta)
Im<-matrix(rep(I,dim(geno)[1]),nrow=dim(geno)[1],byrow=TRUE)
A<-as.matrix(Im * geno + (1 - Im) * (2 - geno))
Sc<-A%*%e_w 
geno_na<-select(geno, which(colSums(is.na(geno))!=0))
dim(geno_na)
Sc[!is.na(Sc)]
geno_narm<-select(geno, which(colSums(is.na(geno))==0))
b5<-filter(b2,b2$variant_id%in%colnames(geno_narm))
I<-b5$effect_value
e_w<-as.matrix(b5$AnnoPred_beta)
Im<-matrix(rep(I,dim(geno_narm)[1]),nrow=dim(geno_narm)[1],byrow=TRUE)
A<-as.matrix(Im * geno_narm + (1 - Im) * (2 - geno_narm))
Sc<-A%*%e_w
Sc<-as.data.frame(Sc)
write.csv(Sc,"/Users/yangpeida/Data/GTXsCommande/ResultPRS/v8_narm8.csv")
write.csv(geno_na,"/Users/yangpeida/Data/GTXsCommande/ResultPRS/v8_na_geno_8.csv") 

b2<-left_join(PGS10,b,by="variant_id") 
b2<-filter(b2,!is.na(V1)) 
b3<-data.frame(b2[,16],b2[,8],b2[,17:20])
colnames(b3)<-c("V1","V2","V3","V4","V5","V6") 
geno <- read.bed(bed, bim, fam, sel.snps = b3[, 2], sel.subs = f[, 2]) 
I<-b2$effect_value
e_w<-as.matrix(b2$AnnoPred_beta)
Im<-matrix(rep(I,dim(geno)[1]),nrow=dim(geno)[1],byrow=TRUE)
A<-as.matrix(Im * geno + (1 - Im) * (2 - geno))
Sc<-A%*%e_w 
geno_na<-select(geno, which(colSums(is.na(geno))!=0))
dim(geno_na)
Sc[!is.na(Sc)]
geno_narm<-select(geno, which(colSums(is.na(geno))==0))
b5<-filter(b2,b2$variant_id%in%colnames(geno_narm))
I<-b5$effect_value
e_w<-as.matrix(b5$AnnoPred_beta)
Im<-matrix(rep(I,dim(geno_narm)[1]),nrow=dim(geno_narm)[1],byrow=TRUE)
A<-as.matrix(Im * geno_narm + (1 - Im) * (2 - geno_narm))
Sc<-A%*%e_w
Sc<-as.data.frame(Sc)
write.csv(Sc,"/Users/yangpeida/Data/GTXsCommande/ResultPRS/v8_narm10.csv")
write.csv(geno_na,"/Users/yangpeida/Data/GTXsCommande/ResultPRS/v8_na_geno_10.csv") 

b2<-left_join(PGS11,b,by="variant_id") 
b2<-filter(b2,!is.na(V1)) 
b3<-data.frame(b2[,16],b2[,8],b2[,17:20])
colnames(b3)<-c("V1","V2","V3","V4","V5","V6") 
geno <- read.bed(bed, bim, fam, sel.snps = b3[, 2], sel.subs = f[, 2]) 
I<-b2$effect_value
e_w<-as.matrix(b2$AnnoPred_beta)
Im<-matrix(rep(I,dim(geno)[1]),nrow=dim(geno)[1],byrow=TRUE)
A<-as.matrix(Im * geno + (1 - Im) * (2 - geno))
Sc<-A%*%e_w 
geno_na<-select(geno, which(colSums(is.na(geno))!=0))
dim(geno_na)
Sc[!is.na(Sc)]
geno_narm<-select(geno, which(colSums(is.na(geno))==0))
b5<-filter(b2,b2$variant_id%in%colnames(geno_narm))
I<-b5$effect_value
e_w<-as.matrix(b5$AnnoPred_beta)
Im<-matrix(rep(I,dim(geno_narm)[1]),nrow=dim(geno_narm)[1],byrow=TRUE)
A<-as.matrix(Im * geno_narm + (1 - Im) * (2 - geno_narm))
Sc<-A%*%e_w
Sc<-as.data.frame(Sc)
write.csv(Sc,"/Users/yangpeida/Data/GTXsCommande/ResultPRS/v8_narm11.csv")
write.csv(geno_na,"/Users/yangpeida/Data/GTXsCommande/ResultPRS/v8_na_geno_11.csv") 











# Dec 16th - Score Calculation for Biomart
PGS<-read.csv("/projects/compbio/users/lyan328/PGS/info_alm_na.csv",header = TRUE)
colnames(b)[2]<-"variant_id"
b2<-left_join(PGS,b,by="variant_id") #get the PRS matched SNPs
b2<-filter(b2,!is.na(V1)) # PRS SNPs matched (bed before QC, should be same as b2)
b3<-data.frame(b2[,17],b2[,16],b2[,18:21])
colnames(b3)<-c("V1","V2","V3","V4","V5","V6") #make the match SNPs looks like original bed
geno <- read.bed(bed, bim, fam, sel.snps = b3[, 2], sel.subs = f[, 2])
I<-b2$effect_value
e_w<-as.matrix(b2$AnnoPred_beta)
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
e_w<-as.matrix(b5$AnnoPred_beta)
Im<-matrix(rep(I,dim(geno_narm)[1]),nrow=dim(geno_narm)[1],byrow=TRUE)
A<-as.matrix(Im * geno_narm + (1 - Im) * (2 - geno_narm))
Sc<-A%*%e_w
Sc<-as.data.frame(Sc)
write.csv(Sc,"/projects/compbio/users/lyan328/PGS/score_Bio_narm.csv")
write.csv(geno_na,"/projects/compbio/users/lyan328/PGS/Bio_na_geno.csv") # the 336 SNPs with NAs in genotype
##potential: observing the NA times happened in each SNPs

# Score Calculation for Biomart synonym
PGS<-read.csv("/projects/compbio/users/lyan328/PGS/syn_alm_na.csv",header = TRUE)
colnames(b)[2]<-"variant_id"
b2<-left_join(PGS,b,by="variant_id") #get the PRS matched SNPs
b2<-filter(b2,!is.na(V1)) # PRS SNPs matched (bed before QC, should be same as b2)
b3<-data.frame(b2[,18],b2[,17],b2[,19:22])
colnames(b3)<-c("V1","V2","V3","V4","V5","V6") #make the match SNPs looks like original bed
geno <- read.bed(bed, bim, fam, sel.snps = b3[, 2], sel.subs = f[, 2])
I<-b2$effect_value
e_w<-as.matrix(b2$AnnoPred_beta)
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
e_w<-as.matrix(b5$AnnoPred_beta)
Im<-matrix(rep(I,dim(geno_narm)[1]),nrow=dim(geno_narm)[1],byrow=TRUE)
A<-as.matrix(Im * geno_narm + (1 - Im) * (2 - geno_narm))
Sc<-A%*%e_w
Sc<-as.data.frame(Sc)
write.csv(Sc,"/projects/compbio/users/lyan328/PGS/score_Bio_syn_narm.csv")
write.csv(geno_na,"/projects/compbio/users/lyan328/PGS/Bio_syn_na_geno.csv") # the 336 SNPs with NAs in genotype
##potential: observing the NA times happened in each SNPs

# Sum of all the score files
library(ggplot2)
library(ggridges)
score1<-read.csv("/projects/compbio/users/lyan328/PGS/v8_narm1.csv")
score2<-read.csv("/projects/compbio/users/lyan328/PGS/v8_narm2.csv")
score3<-read.csv("/projects/compbio/users/lyan328/PGS/v8_narm3.csv")
score4<-read.csv("/projects/compbio/users/lyan328/PGS/v8_narm4.csv")
score5<-read.csv("/projects/compbio/users/lyan328/PGS/v8_narm5.csv")
score6<-read.csv("/projects/compbio/users/lyan328/PGS/v8_narm6.csv")
score7<-read.csv("/projects/compbio/users/lyan328/PGS/v8_narm7.csv")
score8<-read.csv("/projects/compbio/users/lyan328/PGS/v8_narm8.csv")
score9<-read.csv("/projects/compbio/users/lyan328/PGS/v8_narm9.csv")
score10<-read.csv("/projects/compbio/users/lyan328/PGS/v8_narm10.csv")
score11<-read.csv("/projects/compbio/users/lyan328/PGS/v8_narm11.csv")
score13<-read.csv("/projects/compbio/users/lyan328/PGS/score_Bio_narm.csv")
score14<-read.csv("/projects/compbio/users/lyan328/PGS/score_Bio_syn_narm.csv")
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
ggsave(filename = "/projects/compbio/users/lyan328/PGS/Sc_AD.png")

# save the score
Sc<-as.data.frame(Sc)
write.csv(Sc, "/projects/compbio/users/lyan328/PGS/Total_Score_AD.csv")
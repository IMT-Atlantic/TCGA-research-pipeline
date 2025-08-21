.libPaths("/projects/compbio/users/lyan328/R_libs")

##Sept 1st-------------------------------
library("biomaRt")
PRS<-read.table("/projects/compbio/users/lyan328/PGS/breast_SDPR11.txt", header=TRUE)
#listMarts()
#listAttributes(mart = dbsnp)
snp_mart = useMart("ENSEMBL_MART_SNP", dataset="hsapiens_snp")

snps<-PRS[1:10,1]#全部数据snps<-PRS[,1]
results <- getBM(attributes = c("chr_name","allele","chrom_start",'chrom_strand',"chrom_end","refsnp_id"),
                 filters = "snp_filter",
                 values = snps,
                 mart = snp_mart)

##Sept 23th--------------------------------
#Matching with GTEx(GRCh38p7)
library(dplyr)
PRS<-read.table("/projects/compbio/users/lyan328/PGS/breast_SDPR11.txt", header=TRUE)
ref_ID_v7<-read.table("/projects/compbio/users/yli2635/PGS/GTEx_Analysis_2016-01-15_v7_WholeGenomeSeq_635Ind_PASS_AB02_GQ20_HETX_MISS15_PLINKQC.lookup_table.txt", header = TRUE)
ref_ID_v8<-read.table("/projects/compbio/users/yli2635/PGS/GTEx_Analysis_2017-06-05_v8_WholeGenomeSeq_838Indiv_Analysis_Freeze.lookup_table.txt", header = TRUE)

colnames(ref_ID_v8)[7]<-"sid"
PRS_ID<-left_join(PRS, ref_ID_v8, by = "sid")##########相同的sid列

# remove the replicated SNP
# repPRS_ID <- PRS_ID %>%
#   group_by(sid) %>%
#   filter(duplicated(sid)|n()!=1) %>% 
#   ungroup()
nrepPRS_ID <- PRS_ID %>%
  group_by(sid) %>%
  filter(!duplicated(sid)&n()==1) %>% 
  ungroup()

#上面几行好离谱，必须得有重复的才不报错，如果实在没有重复，就手动加上重复

#repPRS_ID<-as.data.frame(repPRS_ID) #get the SNPs with replication
nrepPRS_ID<-as.data.frame(nrepPRS_ID) #get the SNPs without replication

#repPRS_ID 数据框中有名为 nt1、nt2、ref 和 alt 的列才能运行，breast_SDPR.txt没有，所以repPRS_ID里面也没有，so不运行这一步啦
# trepPRS_ID <- filter(repPRS_ID, (nt1 == ref & nt2 == alt) | (nt2 == ref & nt1 == alt))
#mnrepPRS_ID<-nrepPRS_ID[!is.na(nrepPRS_ID$variant_id),]# SNPs match 1 time
# tnrepPRS_ID<-mnrepPRS_ID%>%filter((nt1==ref&nt2==alt)|(nt2==ref&nt1==alt))# 1time SNP with alleles matched
# tPRS_ID<-as.data.frame(rbind(trepPRS_ID,tnrepPRS_ID)) # get all the well-matched SNP
tPRS_ID<-as.data.frame(nrepPRS_ID)#不运行这一步啦，直接踢走重复项
#解释：rownames(PRS)<-PRS$sid#报错提示重复，只有三个，删掉即可，所以，全文关于重复项的处理没必要运行

# #找到NAs
`%!in%` <- Negate(`%in%`)# get a command of C-
NAs<-nrepPRS_ID[is.na(nrepPRS_ID$variant_id),]# SNPs no match
# #frepPRS_ID<-repPRS_ID[(repPRS_ID$sid %!in% trepPRS_ID$sid),]# get the unmatched alleles SNPs for rep 不运行这一步啦，直接上面已经踢走重复项啦
# fnrepPRS_ID<-mnrepPRS_ID[(mnrepPRS_ID$sid %!in% tnrepPRS_ID$sid),]# get the unmatched alleles SNPs for rep

# #Dealing with alleles unmatched SNPs
# #replicated unmatch
# Alleles_v7<-strsplit(frepPRS_ID$variant_id_b37, "_")
# frepPRS_ID$ref_v7<-sapply(Alleles_v7,"[",3)# get the ref allele in v7
# frepPRS_ID$alt_v7<-sapply(Alleles_v7,"[",4)# get the alt allele in v7
# krepPRS_ID<-frepPRS_ID%>%filter((nt1==ref_v7&nt2==alt_v7)|(nt2==ref_v7&nt1==alt_v7))

nrepPRS_ID <- na.omit(nrepPRS_ID)########一步到位
fnrepPRS_ID  <- nrepPRS_ID
#unreplicated unmatch
nAlleles_v7<-strsplit(fnrepPRS_ID$variant_id_b37, "_")
fnrepPRS_ID$ref_v7<-sapply(nAlleles_v7,"[",3)
fnrepPRS_ID$alt_v7<-sapply(nAlleles_v7,"[",4)
#替换下面两行
tPRS_ID_mv7<-fnrepPRS_ID
# knrepPRS_ID<-fnrepPRS_ID%>%filter((nt1==ref_v7&nt2==alt_v7)|(nt2==ref_v7&nt1==alt_v7))
# tPRS_ID_mv7<-as.data.frame(rbind(krepPRS_ID,knrepPRS_ID))# combined the v7 matched SNPs from rep and nrep

saveRDS(tPRS_ID_mv7,'tPRS_ID_mv7.rds') #tPRS_ID_mv7<- readRDS('tPRS_ID_mv7.rds')#下次读的方法

####整理上面没用ref_ID_v8匹配上的，用其他方法尝试。我看了下，没必要
#解释：rownames(PRS)<-PRS$sid#报错提示重复，只有三个，删掉即可，所以，全文关于重复项的处理没必要运行
#umnrepPRS_ID<-fnrepPRS_ID[(fnrepPRS_ID$sid %!in% knrepPRS_ID$sid),]#no such alleles in GTEx
# umrepPRS_ID<-frepPRS_ID[frepPRS_ID$sid == "rs62443840",]#no such alleles (A>G) in GTEx
#umnrepPRS_ID<-umnrepPRS_ID[,1:7]
# umrepPRS_ID<-umrepPRS_ID[1,1:7]
#umPRS_ID<-as.data.frame(umnrepPRS_ID)#as.data.frame(rbind(umrepPRS_ID,umnrepPRS_ID))
NAs<-NAs[1:3]#NAs[1:7]
#umPRS_ID<-as.data.frame(rbind(umPRS_ID,NAs)) #get all the SNPs need bioMart
umPRS_ID<-as.data.frame(NAs)
write.csv(umPRS_ID,"/projects/compbio/users/lyan328/PGS/umPRS_ID.csv")


##Sept 25th------------------

#Matching with bioMart(SNPs unmatched with GTEx)
#snp_info.csv (without other rsid)
snp1<-read.csv("/projects/compbio/users/yli2635/PGS/snp_info.csv") # 5964542 without other rsid
umSNP<-read.csv("/projects/compbio/users/lyan328/PGS/umPRS_ID.csv") # 229372 unmatched SNPs in PGS
library(dplyr)
#use snp1
colnames(snp1)[1]<-"sid"
PRS_2m<-left_join(umSNP, snp1, by = "sid")
# repPRS_2m <- PRS_2m %>%
#   group_by(sid) %>%
#   filter(duplicated(sid)|n()!=1) %>% 
#   ungroup()
nrepPRS_2m <- PRS_2m %>%
  group_by(sid) %>%
  filter(!duplicated(sid)&n()==1) %>% 
  ungroup()
# repPRS_2m<-as.data.frame(repPRS_2m)#>=2 SNPs matched
nrepPRS_2m<-as.data.frame(nrepPRS_2m)#0/1 SNPs matched 

`%!in%` <- Negate(`%in%`) # include the C- command 
# #rep
# chrepPRS_2m<-repPRS_2m[nchar(repPRS_2m$chr_name)<=2,] #get SNPs with chrom 1,2,3...
# fchrepPRS_2m<-repPRS_2m[(repPRS_2m$sid %!in% chrepPRS_2m$sid),]
#nrep
chnrepPRS_2m<-nrepPRS_2m[(nchar(nrepPRS_2m$chr_name)<=2)&(!is.na(nrepPRS_2m$chr_name)),]# 111 chrom problem
fchnrepPRS_2m<-nrepPRS_2m[(nrepPRS_2m$sid %!in% chnrepPRS_2m$sid)&(!is.na(nrepPRS_2m$chr_name)),]# 136168 matched
NAs<-nrepPRS_2m[is.na(nrepPRS_2m$chr_name),] # 85142 unmatched

# SNP_2m<-as.data.frame(rbind(chrepPRS_2m,chnrepPRS_2m))
SNP_2m<-as.data.frame(chnrepPRS_2m)
write.csv(SNP_2m,"projects/compbio/users/lyan328/PGS/mPRS_ID_info.csv") #PGS matched by snp_info.csv

# a<-fchrepPRS_2m[!duplicated(fchrepPRS_2m$sid),]
# chrom<-as.data.frame(rbind(a,fchnrepPRS_2m))
# write.csv(chrom, "projects/compbio/users/lyan328/PGS/chrom_2m.csv") #PRS_ID with problems in chromosome 
NAs<-NAs[,1:4]#NAs[,1:7]
write.csv(NAs, "projects/compbio/users/lyan328/PGS/NAs_2m.csv") # PRS_ID still unmatched

#snp_synonym_info.csv (with other rsid)
snp2<-read.csv("/projects/compbio/users/yli2635/PGS/snp_synonym_info.csv")# 251694 with other rsid
PRS_na<-read.csv("projects/compbio/users/lyan328/PGS/NAs_2m.csv")

colnames(snp2)[7]<-"sid"
PRS_3m<-left_join(PRS_na, snp2, by = "sid")
# repPRS_3m <- PRS_3m %>%
#   group_by(sid) %>%
#   filter(duplicated(sid)|n()!=1) %>% 
#   ungroup()
nrepPRS_3m <- PRS_3m %>%
  group_by(sid) %>%
  filter(!duplicated(sid)&n()==1) %>% 
  ungroup()
# repPRS_3m<-as.data.frame(repPRS_3m)#>=2 SNPs matched
nrepPRS_3m<-as.data.frame(nrepPRS_3m)#0/1 SNPs matched 

# #rep
# b<-repPRS_3m[!duplicated(repPRS_3m$refsnp_id),]
# c<-b[nchar(b$chr_name)>2,]
# dpref_repPRS_3m<-c %>%
#   group_by(sid) %>%
#   filter(duplicated(sid)|n()!=1) %>% 
#   ungroup() # 58 SNPs with 2 different refsnp_id and they are all the snps with chromosome problems
# chrepPRS_3m<-repPRS_3m[nchar(repPRS_3m$chr_name)<=2,]# 32403 snp with chromosome 1,...X
#nrep
chnrepPRS_3m<-nrepPRS_3m[(nchar(nrepPRS_3m$chr_name)<=2)&(!is.na(nrepPRS_3m$chr_name)),]# 136168 matched
fchnrepPRS_3m<-nrepPRS_3m[(nrepPRS_3m$sid %!in% chnrepPRS_3m$sid)&(!is.na(nrepPRS_3m$chr_name)),]# 111 chromosome name problem 
NAs<-nrepPRS_3m[is.na(nrepPRS_3m$chr_name),] # 85142 unmatched

#SNP_3m<-as.data.frame(rbind(chrepPRS_3m,chnrepPRS_3m))
SNP_3m<-as.data.frame(chnrepPRS_3m)
write.csv(SNP_3m,"/projects/compbio/users/lyan328/PGS/mPRS_ID_synonym.csv")# SNPs matched by snp_synonym_info.csv
# write.csv(dpref_repPRS_3m,"/home/xiyou_lyla/task/SNP/dpref_repPRS_3m.csv")
# write.csv(fchnrepPRS_3m,"/home/xiyou_lyla/task/SNP/chrom_3m.csv")
NAs<-NAs[,1:5]
write.csv(NAs, "/projects/compbio/users/lyan328/PGS/NAs_3m.csv")




##Oct 20th - Matching, remove the multiallel---------------------------

PRS<-read.table("/projects/compbio/users/lyan328/PGS/breast_SDPR11.txt", header=TRUE)
ref_ID_v7<-read.table("/projects/compbio/users/yli2635/PGS/GTEx_Analysis_2016-01-15_v7_WholeGenomeSeq_635Ind_PASS_AB02_GQ20_HETX_MISS15_PLINKQC.lookup_table.txt", header = TRUE)
ref_ID_v8<-read.table("/projects/compbio/users/yli2635/PGS/GTEx_Analysis_2017-06-05_v8_WholeGenomeSeq_838Indiv_Analysis_Freeze.lookup_table.txt", header = TRUE)


colnames(ref_ID_v8)[7]<-"sid"
PRS_ID<-left_join(PRS, ref_ID_v8, by = "sid")##########相同的sid列

# remove the replicated SNP
# repPRS_ID <- PRS_ID %>%
#   group_by(sid) %>%
#   filter(duplicated(sid)|n()!=1) %>% 
#   ungroup()
nrepPRS_ID <- PRS_ID %>%
  group_by(sid) %>%
  filter(!duplicated(sid)&n()==1) %>% 
  ungroup()

#repPRS_ID<-as.data.frame(repPRS_ID) #get the SNPs with replication
nrepPRS_ID<-as.data.frame(nrepPRS_ID) #get the SNPs without replication
mnrepPRS_ID<-nrepPRS_ID[!is.na(nrepPRS_ID$variant_id),]# SNPs match 1 time
#tnrepPRS_ID<-mnrepPRS_ID%>%filter((nt1==ref&nt2==alt)|(nt2==ref&nt1==alt))# 1time SNP with alleles matched
tnrepPRS_ID<-mnrepPRS_ID
write.csv(tnrepPRS_ID,"/projects/compbio/users/lyan328/PGS/GTEx_alm.csv")

`%!in%` <- Negate(`%in%`)# get a command of C-
NAs<-nrepPRS_ID[is.na(nrepPRS_ID$variant_id),]# SNPs no match
write.csv(NAs,"/projects/compbio/users/lyan328/PGS/GTEx_NAs.csv")

#fnrepPRS_ID<-mnrepPRS_ID[(mnrepPRS_ID$sid %!in% tnrepPRS_ID$sid),]# get the unmatched alleles SNPs for rep
nrepPRS_ID <- na.omit(nrepPRS_ID)########一步到位
fnrepPRS_ID  <- nrepPRS_ID
# alleles in v7 version
nAlleles_v7<-strsplit(fnrepPRS_ID$variant_id_b37, "_")
fnrepPRS_ID$ref_v7<-sapply(nAlleles_v7,"[",3)
fnrepPRS_ID$alt_v7<-sapply(nAlleles_v7,"[",4)
#替换下面两行
umnrepPRS_ID<-fnrepPRS_ID
#knrepPRS_ID<-fnrepPRS_ID%>%filter((nt1==ref_v7&nt2==alt_v7)|(nt2==ref_v7&nt1==alt_v7))
#umnrepPRS_ID<-fnrepPRS_ID[(fnrepPRS_ID$sid %!in% knrepPRS_ID$sid),]#no such alleles in GTEx
write.csv(umnrepPRS_ID,"/projects/compbio/users/lyan328/PGS/GTEx_alum.csv")



# Matching with Biomart
snp1<-read.csv("/projects/compbio/users/yli2635/PGS/snp_info.csv") # 5964542 without other rsid
#umSNP<-read.csv("/home/xiyou_lyla/task/SNP/AD_Score/GTEx_alum.csv") # 229372 unmatched SNPs in PGS
NAs<-read.csv("/projects/compbio/users/lyan328/PGS/GTEx_NAs.csv")
#umSNP<-read.table("/home/xiyou_lyla/task/SNP/PGS_Scores/breast_SDPR.txt", header=TRUE)
colnames(snp1)[1]<-"sid"
PRS_2m<-left_join(NAs, snp1, by = "sid")
# repPRS_2m <- PRS_2m %>%
#   group_by(sid) %>%
#   filter(duplicated(sid)|n()!=1) %>% 
#   ungroup()
nrepPRS_2m <- PRS_2m %>%
  group_by(sid) %>%
  filter(!duplicated(sid)&n()==1) %>% 
  ungroup()
#repPRS_2m<-as.data.frame(repPRS_2m)#>=2 SNPs matched
nrepPRS_2m<-as.data.frame(nrepPRS_2m)#0/1 SNPs matched 

`%!in%` <- Negate(`%in%`) # include the C- command 
#rep
#chrepPRS_2m<-repPRS_2m[nchar(repPRS_2m$chr_name)<=2,] #get SNPs with chrom 1,2,3...
chnrepPRS_2m<-nrepPRS_2m[(nchar(nrepPRS_2m$chr_name)<=2)&(!is.na(nrepPRS_2m$chr_name)),]
single_allele_1<-chnrepPRS_2m[nchar(chnrepPRS_2m$allele)<=4,]# dim 0...#从数据框chnrepPRS_2m中选取allele列长度小于等于4的行
#single_allele_2<-chrepPRS_2m[nchar(chrepPRS_2m$allele)<=4,]# dim 0...
single_allele<-as.data.frame(single_allele_1)
#single_allele<-as.data.frame(rbind(single_allele_1,single_allele_2))

Alleles<-strsplit(single_allele$allele, "/")
single_allele$ref<-sapply(Alleles,"[",1)
single_allele$alt<-sapply(Alleles,"[",2)
allele_match<-single_allele
#allele_match<-single_allele%>%filter((nt1==ref&nt2==alt)|(nt2==ref&nt1==alt))
allele_um<-single_allele[(single_allele$sid %!in% allele_match$sid),]
write.csv(allele_match,"/projects/compbio/users/lyan328/PGS/info_alm_na.csv")
#write.csv(allele_um,"/home/xiyou_lyla/task/SNP/info_alum_na.csv")
NAs_2m<-nrepPRS_2m[is.na(nrepPRS_2m$chr_name),]
NAs<-NAs_2m[,2:4]#NAs_2m[,2:8]
write.csv(NAs,"/projects/compbio/users/lyan328/PGS/info_NAs_na.csv")




# Matching with Biomart v7
snp2<-read.csv("/projects/compbio/users/yli2635/PGS/snp_synonym_info.csv")# 251694 with other rsid
PRS_na<-read.csv("/projects/compbio/users/lyan328/PGS/info_NAs_na.csv")

colnames(snp2)[7]<-"sid"
PRS_3m<-left_join(PRS_na, snp2, by = "sid")
# repPRS_3m <- PRS_3m %>%
#   group_by(sid) %>%
#   filter(duplicated(sid)|n()!=1) %>% 
#   ungroup()
nrepPRS_3m <- PRS_3m %>%
  group_by(sid) %>%
  filter(!duplicated(sid)&n()==1) %>% 
  ungroup()
# repPRS_3m<-as.data.frame(repPRS_3m)#>=2 SNPs matched
nrepPRS_3m<-as.data.frame(nrepPRS_3m)#0/1 SNPs matched 

`%!in%` <- Negate(`%in%`) # include the C- command 

# chrepPRS_3m<-repPRS_3m[nchar(repPRS_3m$chr_name)<=2,]# 32403 snp with chromosome 1,...X
chnrepPRS_3m<-nrepPRS_3m[(nchar(nrepPRS_3m$chr_name)<=2)&(!is.na(nrepPRS_3m$chr_name)),]# 136168 matched
NAs<-nrepPRS_3m[is.na(nrepPRS_3m$chr_name),] # 85142 unmatched
single_allele_1<-chnrepPRS_3m[nchar(chnrepPRS_3m$allele)<=4,]# dim 0...
# single_allele_2<-chrepPRS_3m[nchar(chrepPRS_3m$allele)<=4,]# dim 0...
single_allele<-as.data.frame(single_allele_1)
# single_allele<-as.data.frame(rbind(single_allele_1,single_allele_2))

Alleles<-strsplit(single_allele$allele, "/")
single_allele$ref<-sapply(Alleles,"[",1)
single_allele$alt<-sapply(Alleles,"[",2)
#allele_match<-single_allele%>%filter((nt1==ref&nt2==alt)|(nt2==ref&nt1==alt))
allele_um<-single_allele[(single_allele$sid %!in% allele_match$sid),]
write.csv(allele_match,"/projects/compbio/users/lyan328/PGS/syn_alm_na.csv")
#write.csv(allele_um,"/home/xiyou_lyla/task/SNP/syn_alum_na.csv")

NAs<-NAs[,2:4]
write.csv(NAs, "/projects/compbio/users/lyan328/PGS/syn_NAs_na.csv")






##Oct 27th - Processing the matched data (effect_value & Variant ID)----------------

# Adding effect_value for the matched SNPs (could be added in the former code)
# alm<-fnrepPRS_ID#替换下面两行
alm<-read.csv("/projects/compbio/users/lyan328/PGS/GTEx_alm.csv")#
alm<-alm[,-1]

alm$effect_value = ifelse(alm$A1 == alm$ref, 1,0)#ifelse(alm$nt1 == alm$ref, 1,0)
write.csv(alm,"/projects/compbio/users/lyan328/PGS/GTEx_alm.csv", row.names = F)

v7<-read.csv("/projects/compbio/users/yli2635/PGS/AD_Score/GTEx_v7.csv")
v7<-v7[,-1]
v7$effect_value = ifelse(v7$nt1 ==v7$ref_v7, 1,0)
write.csv(v7,"/projects/compbio/users/lyan328/GTEx_v7.csv", row.names = F)


# Adding effect_value & variant id for the matched SNPs by Biomart
info_alm<-read.csv("/projects/compbio/users/lyan328/PGS/info_alm_na.csv")
info_alm<-info_alm[,-c(1,2)]
info_alm$effect_value = ifelse(info_alm$A1 ==info_alm$ref, 1,0)
info_alm$variant_id<-paste("chr",info_alm$chr_name,"_",info_alm$chrom_start,"_",info_alm$ref,"_",info_alm$alt,"_","b38",sep = "")
write.csv(info_alm,"/projects/compbio/users/lyan328/PGS/info_alm_na.csv", row.names = F)

syn_alm<-read.csv("/projects/compbio/users/lyan328/PGS/syn_alm_na.csv")
syn_alm<-syn_alm[,-c(1,2)]
syn_alm$effect_value = ifelse(syn_alm$A1 == syn_alm$ref, 1,0)
syn_alm$variant_id<-paste("chr",syn_alm$chr_name,"_",syn_alm$chrom_start,"_",syn_alm$ref,"_",syn_alm$alt,"_","b38",sep = "")
write.csv(syn_alm,"/projects/compbio/users/lyan328/PGS/syn_alm_na.csv", row.names = F)



##Nov 1st -Score Calculation for GTEx v7---------------------

# required packages
library(ARTP2)
library(dplyr)
bed<-"/projects/compbio/users/yli2635/PGS/GTEx/GTEx_Analysis_2017-06-05_v8_WholeGenomeSeq_866Indiv.bed"
bim<-"/projects/compbio/users/yli2635/PGS/GTEx/GTEx_Analysis_2017-06-05_v8_WholeGenomeSeq_866Indiv.bim"
fam<-"/projects/compbio/users/yli2635/PGS/GTEx/GTEx_Analysis_2017-06-05_v8_WholeGenomeSeq_866Indiv.fam"
b <- read.table(bim, header = FALSE, as.is = TRUE)
f <- read.table(fam, header = FALSE, as.is = TRUE)
PGS<-read.csv("/projects/compbio/users/lyan328/PGS/GTEx_v7.csv",header = TRUE)
colnames(b)[2]<-"variant_id"
b2<-left_join(PGS,b,by="variant_id") #get the PRS matched SNPs
b3<-data.frame(b2[,19],b2[,9],b2[,20:23])###运行过程可能调整
colnames(b3)<-c("V1","V2","V3","V4","V5","V6") #make the match SNPs looks like original bed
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
write.csv(Sc,"/projects/compbio/users/lyan328/PGS/score_v7_narm.csv")
write.csv(geno_na,"/projects/compbio/users/lyan328/PGS/v7_na_geno.csv") # the 336 SNPs with NAs in genotype
##potential: observing the NA times happened in each SNPs


#Nov 2nd--------------------

# required packages
library(ARTP2)
library(dplyr)
bed<-"/projects/compbio/users/yli2635/PGS/GTEx/GTEx_Analysis_2017-06-05_v8_WholeGenomeSeq_866Indiv.bed"
bim<-"/projects/compbio/users/yli2635/PGS/GTEx/GTEx_Analysis_2017-06-05_v8_WholeGenomeSeq_866Indiv.bim"
fam<-"/projects/compbio/users/yli2635/PGS/GTEx/GTEx_Analysis_2017-06-05_v8_WholeGenomeSeq_866Indiv.fam"
b <- read.table(bim, header = FALSE, as.is = TRUE)
f <- read.table(fam, header = FALSE, as.is = TRUE)
PGS<-read.csv("/projects/compbio/users/lyan328/PGS/GTEx_alm.csv",header = TRUE)
colnames(b)[2]<-"variant_id"
b2<-left_join(PGS,b,by="variant_id") #get the PRS matched SNPs
b3<-data.frame(b2[,16],b2[,8],b2[,17:20])###运行过程可能调整
colnames(b3)<-c("V1","V2","V3","V4","V5","V6") #make the match SNPs looks like original bed
############################# generate ERROR 
geno <- read.bed(bed, bim, fam, sel.snps = b3[, 2], sel.subs = f[, 2])



#Dec 13th - Score Calculation for GTEx v8------------------------


# required packages
library(ARTP2)
library(dplyr)
bed<-"/projects/compbio/users/yli2635/PGS/GTEx/GTEx_Analysis_2017-06-05_v8_WholeGenomeSeq_866Indiv.bed"
bim<-"/projects/compbio/users/yli2635/PGS/GTEx/GTEx_Analysis_2017-06-05_v8_WholeGenomeSeq_866Indiv.bim"
fam<-"/projects/compbio/users/yli2635/PGS/GTEx/GTEx_Analysis_2017-06-05_v8_WholeGenomeSeq_866Indiv.fam"
b <- read.table(bim, header = FALSE, as.is = TRUE)
f <- read.table(fam, header = FALSE, as.is = TRUE)
PGS<-read.csv("/projects/compbio/users/lyan328/PGS/GTEx_alm.csv",header = TRUE)#GTEx_alm.csv来自alm
#PGS1<-PGS[1:500000, ];PGS2<-PGS[500001:1000000,];PGS3<-PGS[1000001:1053570,]#分开算

colnames(b)[2]<-"variant_id"
b2<-left_join(PGS,b,by="variant_id") #get the PRS matched SNPs
b2<-filter(b2,!is.na(V1)) # PRS SNPs matched bed before QC
b3<-data.frame(b2[,16],b2[,8],b2[,17:20])###运行过程可能调整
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
write.csv(Sc,"/projects/compbio/users/lyan328/PGS/v8_narm9.csv")
write.csv(geno_na,"/projects/compbio/users/lyan328/PGS/v8_na_geno_9.csv") # the SNPs with NAs in genotype

# Dec 16th - Score Calculation for Biomart------------------


# required packages
library(ARTP2)
library(dplyr)
bed<-"/projects/compbio/users/yli2635/PGS/GTEx/GTEx_Analysis_2017-06-05_v8_WholeGenomeSeq_866Indiv.bed"
bim<-"/projects/compbio/users/yli2635/PGS/GTEx/GTEx_Analysis_2017-06-05_v8_WholeGenomeSeq_866Indiv.bim"
fam<-"/projects/compbio/users/yli2635/PGS/GTEx/GTEx_Analysis_2017-06-05_v8_WholeGenomeSeq_866Indiv.fam"
b <- read.table(bim, header = FALSE, as.is = TRUE)
f <- read.table(fam, header = FALSE, as.is = TRUE)
PGS<-read.csv("/projects/compbio/users/lyan328/PGS/info_alm_na.csv",header = TRUE)
colnames(b)[2]<-"variant_id"
b2<-left_join(PGS,b,by="variant_id") #get the PRS matched SNPs
b2<-filter(b2,!is.na(V1)) # PRS SNPs matched (bed before QC, should be same as b2)
b3<-data.frame(b2[,17],b2[,16],b2[,18:21])####运行过程可能调整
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
```
# Score Calculation for Biomart synonym-----------------
```{r}
# required packages
library(ARTP2)
library(dplyr)
bed<-"/projects/compbio/users/yli2635/PGS/GTEx/GTEx_Analysis_2017-06-05_v8_WholeGenomeSeq_866Indiv.bed"
bim<-"/projects/compbio/users/yli2635/PGS/GTEx/GTEx_Analysis_2017-06-05_v8_WholeGenomeSeq_866Indiv.bim"
fam<-"/projects/compbio/users/yli2635/PGS/GTEx/GTEx_Analysis_2017-06-05_v8_WholeGenomeSeq_866Indiv.fam"
b <- read.table(bim, header = FALSE, as.is = TRUE)
f <- read.table(fam, header = FALSE, as.is = TRUE)
PGS<-read.csv("/projects/compbio/users/lyan328/PGS/syn_alm_na.csv",header = TRUE)
colnames(b)[2]<-"variant_id"
b2<-left_join(PGS,b,by="variant_id") #get the PRS matched SNPs
b2<-filter(b2,!is.na(V1)) # PRS SNPs matched (bed before QC, should be same as b2)
b3<-data.frame(b2[,18],b2[,17],b2[,19:22])####运行过程可能调整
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
```


# Sum of all the score files------------------------------

library(ggplot2)
library(ggridges)
# score1<-read.csv("/home/xiyou_lyla/task/SNP/v8_narm1.csv")
# score2<-read.csv("/home/xiyou_lyla/task/SNP/v8_narm2.csv")
# score3<-read.csv("/home/xiyou_lyla/task/SNP/v8_narm3.csv")
# score4<-read.csv("/home/xiyou_lyla/task/SNP/v8_narm4.csv")
# score5<-read.csv("/home/xiyou_lyla/task/SNP/v8_narm5.csv")
# score6<-read.csv("/home/xiyou_lyla/task/SNP/v8_narm6.csv")
# score7<-read.csv("/home/xiyou_lyla/task/SNP/v8_narm7.csv")
# score8<-read.csv("/home/xiyou_lyla/task/SNP/v8_narm8.csv")
score9<-read.csv("/projects/compbio/users/lyan328/PGS/v8_narm9.csv")
# score10<-read.csv("/home/xiyou_lyla/task/SNP/v8_narm10.csv")
# score11<-read.csv("/home/xiyou_lyla/task/SNP/v8_narm11.csv")
score12<-read.csv("/projects/compbio/users/lyan328/PGS/score_v7_narm.csv")
score13<-read.csv("/projects/compbio/users/lyan328/PGS/score_Bio_narm.csv")
score14<-read.csv("/projects/compbio/users/lyan328/PGS/score_Bio_syn_narm.csv")
# Score<- score1%>%left_join(score2, by = "X")%>%left_join(score3, by = "X")%>%left_join(score4, by = "X")%>%left_join(score5, by = "X")%>%left_join(score6, by = "X")%>%left_join(score7, by = "X")%>%left_join(score8, by = "X")%>%left_join(score9, by = "X")%>%left_join(score10, by = "X")%>%left_join(score11, by = "X")%>%left_join(score12, by = "X")%>%left_join(score13, by = "X")%>%left_join(score14, by = "X")
# colnames(Score)<-c("Subject", "v8_1", "v8_2", "v8_3", "v8_4", "v8_5", "v8_6", "v8_7", "v8_8", "v8_9", "v8_10", "v8_11", "v7", "Bio", "Bio_syn")
Score<- score9%>%left_join(score12, by = "X")%>%left_join(score13, by = "X")%>%left_join(score14, by = "X")
colnames(Score)<-c("Subject", "v8_9", "v7", "Bio", "Bio_syn")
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


#######差异分析-------------------

# Jan 21th
# DESeq
```{r}
library(dplyr)
library(stringr)
# Read in Score
Sc<-read.csv("/projects/compbio/users/lyan328/PGS/Total_Score_AD.csv",row.names = 1)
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
# Read in Age & Sex  （表型文件没找到，看着）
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
library(stringr)
# Read in PCA of genotype 在GTEx_Analysis_v8_eQTL_covariates文件夹有个Breast_Mammary_Tissue.v8.covariates.txt
Geno<-read.table("/projects/compbio/users/yli2635/PGS/GTEx/GTEx_Analysis_v8_eQTL_covariates/Breast_Mammary_Tissue.v8.covariates.txt",header = T)
Geno<-Geno[c(1:3,7:9,66,67),-1] 
Geno<-as.data.frame(t(Geno))
colnames(Geno)<-c("PC1","PC2","PC3","IC1","IC2","IC3","PCR","platform")# 这里还要调整！！！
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




#######差异分析可视化-------------------
library(DESeq2)
# tissue<-"whole_blood"
# exprdt<-"/projects/compbio/users/lyan328/Thesis/supporting_data"
# expr <- gzfile(paste(exprdt,"/gene_reads_2017-06-05_v8_", tissue ,".gct.gz",sep = ""),"rt")
# expr <-read.table(expr,skip = 2,header = T)
tissue <- "breast_mammary_tissue"
exprdt <- "/projects/compbio/users/yli2635/PGS/GTEx/GTEx_Analysis_v8_eQTL_covariates"
expr <- gzfile(paste(exprdt, "/gene_reads_2017-06-05_v8_", tissue, ".gct.gz.filepart", sep = ""), "rt")
expr <- read.table(expr, skip = 2, header = TRUE)


expr_mtx<-expr[,-1]#expr[,-c(1,3)]#第三列可以留着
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
write.csv(colData,file=paste("/projects/compbio/users/lyan328/PGS/colData_",tissue,".csv",sep = ""))

dds <- DESeqDataSetFromMatrix(countData = count_matrix, colData = colData, 
                              design = ~ Sex+Age+PC1+PC2+PC3+IC1+IC2+IC3+IC4+IC5+PCR+platform+condition)####PC1+PC2+PC3+IC1+IC2+IC3+IC4+IC5+PCR这一串要调整
dds <- dds[rowSums(counts(dds)) >= 10,]#过滤低表达：每个基因的读数计数之和是否大于或等于10
dds <- DESeq(dds)
res <- results(dds)#提取差异分析结果
summary(results(dds, alpha=0.05))#看看就行
res[order(res$padj),] 
write.csv(as.data.frame(res[order(res$padj),] ), file=paste("/projects/compbio/users/lyan328/PGS/DESeq_",tissue,"_IC5.csv",sep = ""))

# volcano plot
library(ggplot2)
res1 <- data.frame(res, stringsAsFactors = FALSE, check.names = FALSE)
res1 <- res1[order(res1$pvalue, res1$log2FoldChange, decreasing = c(FALSE, TRUE)), ]
res1_up<- res1[which(res1$log2FoldChange >= 1 & res1$pvalue < 0.05),]#如果差异基因太少，可以放款条件，例如res1$log2FoldChange >= 0.8
res1_down<- res1[which(res1$log2FoldChange <= -1 & res1$pvalue < 0.05),]#
res1_total <- rbind(res1_up,res1_down)

# ##volcano plot
# genes<- res1
# genes$group <- ifelse(genes$padj<0.05 & abs(genes$log2FoldChange)>= 1,ifelse(genes$log2FoldChange > 1,'up','down'),'none')
# #color <- c(up = "red",gray = "gray",blue = "blue")
# p <- ggplot(
#   genes, aes(log2FoldChange, -log10(padj), col = group)) +
#   geom_point() +
#   theme_bw() +
#   scale_color_manual(values = c("#FF0000A0", "#A0A0A0A0", "#0000FFA0"), limits = c('up', 'none', 'down')) +
#   labs(x="log2 Fold Change",y="-log10 adjust p-value", title = tissue) +
#   geom_hline(yintercept = -log10(0.05), lty=4,col="grey",lwd=0.6) +
#   geom_vline(xintercept = c(-1, 1), lty=4,col="grey",lwd=0.6) +
#   ylim(0,5)+
#   theme(legend.position = "none",
#         panel.grid=element_blank(),
#         axis.title = element_text(size = 16),
#         axis.text = element_text(size = 14)
#   )
# 
# ggsave(filename = paste("/home/xiyou_lyla/task/SNP/Volcano_",tissue,"_IC5.png",sep = ""))

###火山图换个配色

library(ggrepel)
genes<- res1
# 根据上调、下调、不变为基因添加颜色信息
genes$color <- ifelse(genes$padj<0.05 & abs(genes$log2FoldChange)>= 1,ifelse(genes$log2FoldChange > 1,'red','blue'),'gray')
color <- c(red = "#fa8231",gray = "gray",blue = "#8854d0")

p <- ggplot(
  # 指定数据、映射、颜色
  genes, aes(log2FoldChange, -log10(pvalue), col = color)) +  
  geom_point(size=1) +
  theme_bw() +
  scale_color_manual(values = color) +
  # 辅助线
  labs(x="log2 (Fold Change)",y="-log10 (pvalue)") +
  ggtitle("P5 vs P0")+
  geom_hline(yintercept = -log10(0.05), lty=4,col="grey",lwd=0.6) +
  geom_vline(xintercept = c(-1, 1), lty=4,col="grey",lwd=0.6) +
  # 坐标轴和图例
  theme(legend.position = "none",
        panel.grid=element_blank(),
        plot.title = element_text(hjust = 0.5,size = 14),
        axis.title = element_text(size = 10)+
          # 注释
          geom_text_repel(
            data = subset(genes, pvalue < 0.05 & (genes$log2FoldChange<= -1.5  | genes$log2FoldChange >= 1.5) ),#调整参数可以标记出几个显眼的基因
            aes(label = rownames(genes)),
            size = 5,
            box.padding = unit(0.35, "lines"),
            point.padding = unit(0.3, "lines"))
  )
pdf("火山图.pdf",width=1.75,height=2)
p
dev.off()



#mart_export.txt 文件是一个包含基因 Ensembl ID 和其他注释信息的文件
#这一步没有必要，因为前面一步骤可以选择保留基因symbol::::::expr_mtx<-expr[,-1]#expr[,-c(1,3)]#第三列可以留着
# # DESeq file processing (local)
# ```{r}
# DE<-read.csv("/home/xiyou_lyla/task/SNP/DESeq_whole_blood_IC5.csv")
# DE$Ensembl<-substring(DE$X,1,15)
# match<-read.csv("/Users/yutong/Documents/Projects/ALS:TDP-43/mart_export.txt")
# colnames(match)[1]<-"Ensembl"
# DE_ID<-left_join(DE,match, by = "Ensembl")
# write.csv(DE_ID, "/home/xiyou_lyla/task/SNP/DESeq_whole_blood_ID_IC5.csv")



##########指定基因热图
library(pheatmap)
#全部基因表达矩阵count_matrix中，选出想画的那些基因
###选基因
DEG<-res1_total
DEG<-DEG$Description#提取基因名字###可以调整，指定几个基因（例如 DEG<-c("GAPDH","SOX6","等等")）
###准备表达矩阵
datExp <- expr_mtx
datExp <- as.matrix(datExp)#转换成矩阵行名就可以重复了
rownames(datExp)=datExp[,1]
datExp=datExp[,2:ncol(datExp)]
dim(datExp)#3729   15
#重复基因取平均值
dimnames=list(rownames(datExp),colnames(datExp));datExp=matrix(as.numeric(as.matrix(datExp)),nrow=nrow(datExp),dimnames=dimnames)
datExp=avereps(datExp);dim(datExp)
dat <- log2(datExp+1)
###选出的基因的表达矩阵
pheatDATA<-dat[DEG,]
#####热图
pdf("热图.pdf",width=5,height=6)
pheatmap::pheatmap(pheatDATA,
                   show_rownames = F,show_colnames = T,
                   cluster_cols = F,cluster_rows=T,
                   scale = "row",#PPT里面没有做标准化处理
                   color =colorRampPalette(c("#8854d0", "#ffffff","#fa8231"))(100),
                   fontsize = 9,angle_col=45#调整横坐标倾斜
)
dev.off()




########箱型图
###手动这里出想画图的哪个基因的 upper 和 lower的表达矩阵  命名select_gene_datExp.csv
#例如

group	gene1	gene2
upper	1	      1
upper	2	      2 
upper	1	       1
upper	2	      2
upper	1	      1
lower	4	      4
lower	4	       4
lower	4	      4
lower	4	       4



##################指定基因表达------------
datExp <- read.csv("select_gene_datExp.csv",header = TRUE,sep = ",")
datExp$group<-as.factor(datExp$group)

#######生成图形gene1  gene1需要自己指定
p1<-ggplot(datExp, aes(x=group, y=log2(gene1+1), fill=group)) + #
  geom_boxplot(
    alpha=0.8, #图形透明度
    color="black", #边框颜色
    notch=F, #是否显示凹槽 需要显示，但报错#如果NOTCH不重合，则说明在统计学上，几组数据的中位数存在显著性差异
    notchwidth=0.8, #凹槽宽度
    outlier.colour = "#FF6600", #离群点边界颜色
    outlier.fill = "black", #离群点填充颜色
    outlier.size = 3 #离群点大小 橙色的
  ) +
  geom_jitter(color="black", size=1) #散点颜色及大小
axis.text.x = element_text(angle = 45,vjust = 0.5,hjust = 0.5)
###修饰图形
p2<-p1+
  scale_fill_manual(values = c("#8DD3C7", "#BEBADA"))+#指定设置颜色两组,"#CFAA9E","#FDB462","#FB8072"
  #scale_fill_brewer(palette="Dark2")+ #调色板设置颜色，可选调色板包括："Set1", "Set2", "Set3", "Accent", "Blues", "Paired", "Pastel1", "Pastel2", "BuGn", "BuPu", "Dark2", "GnBu", "Greens", "Greys", "Oranges", "OrRd", "PuBu", "PuBuGn", "PuRd", "Purples", "RdPu", "Reds","YlGn", "YlGnBu", "YlOrBr", "YlOrRd", "BrBG", "PiYG", "PRGn", "PuOr", "RdBu", "RdGy", "RdYlBu", "RdYlGn", "Spectral"
  ggtitle("gene1")+ #图片标题
  xlab("Day")+ #X轴标签
  ylab("log2(datExp+1)")+ #Y轴标签
  #guides(fill=guide_legend(title = "批次"))+ #图例标题
  theme(
    axis.title=element_text(size=15,face="bold",color="black"), #坐标轴标签大小、颜色
    axis.text = element_text(size=15,face="bold",color="black"), #坐标刻度大小、颜色
    axis.text.x = element_text(angle = 0,vjust = 0.5,hjust = 0.5),
    plot.title = element_text(size=20,hjust = 0.5,face="bold",color = "black"), #标题大小、颜色
    panel.grid.major = element_blank(),
    #panel.grid.major = element_line(colour = "#E8DADA",size=0.5,linetype=1,alpha=0), #网格线颜色、粗细、类型
    axis.line = element_line(colour = "black"), #坐标轴颜色
    panel.background = element_rect(fill="white"), #背景填充颜色
    legend.title = element_text(size=15,face="bold",color="black"), #图例标题大小、颜色
    legend.text = element_text(size=10,color="black"), #图例大小、颜色
    legend.position = "right" #图例位置，可选项为："none", "right","left","top","bottom"
  )
pdf("1.pdf",height=3.5,width=5)  
p2
dev.off()


## construct the model for gene expression and genomic events
## generate the weights for each gene and each event
##
rm(list=ls())
myinf1 = "/mount/ictr1/chenglab/cc59/PubDat/Dataset/Firehose/RNAseqv2_Hiseq/processed/LUAD_RNAseqv2_Tumor_Symbol.rda"
myinf2 = "/mount/ictr1/chenglab/cc59/PubDat/Dataset/Firehose/Clinical/processed2/LUAD_Clincial_info.txt"
myinf3 = "/mount/ictr1/chenglab/cc59/WorSpa/m1_cancer/Lung/IntGen/data/TCGA_LUAD_Freq_GenomicEvents_Gene.txt"

myoutf1 = "/mount/ictr1/chenglab/zijianz/luad_signature/gasps_github/data/TCGA_LUNG_GenomicEvent_Profile.txt"

## loading somatic mutation
soma = read.table(myinf3, sep="\t", header=T, row.names=1, quote="")
for(k in 1:ncol(soma))
{
	soma[,k] = ifelse(soma[,k]>0, 1, 0)
}

## loading RNA-seq
load(file= myinf1)
data = mydata	
xx = apply(data>0, 1, sum)
se = which(xx>=10)## >0 in at least 10 samples
data = data[se,]
dim(data)
data = log10(data+1)

## loading clinical variables
info = read.table(myinf2, sep="\t", header=T, row.names=1, quote="")
se = c("age_at_initial_pathologic_diagnosis", "gender", "stage_event.pathologic_stage", "number_pack_years_smoked")
info = info[,se]
colnames(info) = c("age", "gender", "stage", "smoker")
info$gender = as.character(info$gender)
info$age = as.numeric(info$age)
info$smoker = as.numeric(as.character(info$smoker))
xx = as.character(info$stage)
xx = gsub("stage ", "", xx)
se = grep("^iv", xx)
xx[se] = "IV"
se = grep("^iii", xx)
xx[se] = "III"
se = grep("^ii", xx)
xx[se] = "II"
se = grep("^i", xx)
xx[se] = "I"
info$stage = xx

## preprocess
comSam = intersect(colnames(data), row.names(info))
data = data[, comSam]
info = info[comSam,]
raw.info = info
raw.data = data
#~~~~~~~~~~~~~~~~~~~~
se = which(row.names(soma)%in%colnames(data))
soma = soma[se,]
xx = apply(soma, 2, sum, na.rm=T)
xx

tmp = matrix(0, nrow(data), ncol(soma))
row.names(tmp) = row.names(data)
colnames(tmp) = colnames(soma)
p4  =  tmp

## model gene expression with genomic events and clinical variables
raw.soma = soma
comxx = intersect(row.names(raw.soma), colnames(raw.data))
soma = raw.soma[comxx,]
data = raw.data[, comxx]
info = raw.info[comxx,]

nn = ncol(soma)
for(k in 1:nrow(data))
{
	cat("\r",  k)
  mytf = as.numeric(data[k,])
	xx = cbind(mytf, soma, info)
	mylog <- lm(mytf ~ ., data = xx)
	mylog = summary(mylog)
	pval =  mylog[["coefficients"]][2:(nn+1), 4]
	beta =  mylog[["coefficients"]][2:(nn+1), 1]
	xx = -log10(pval)
	xx = ifelse(beta>0, xx, -xx)
	p4[k,] = xx
}

#--------------------------

res = p4
res1 = res2 = res
for(k in 1:ncol(res))
{
	tmp = res[,k]
	tmp1 = ifelse(tmp>0, tmp, 0)
	tmp1[tmp1>10] = 10
	res1[,k] = tmp1
	tmp2 = ifelse(tmp<0, -tmp, 0)
	tmp2[tmp2>10] = 10
	res2[,k] = tmp2
}
colnames(res1)= paste(colnames(res1), ".up", sep="")
colnames(res2)= paste(colnames(res2), ".dn", sep="")
myres = cbind(res1, res2)
row.names(myres) = row.names(res)
colnames(myres) = paste("mul.adj", colnames(myres), sep="__")
minv = min(myres)
maxv = max(myres)
myres = (myres-minv)/(maxv-minv)
prof4 = myres

#------------------------------------------------------------
profile = prof4
se1 = grep("\\.up", colnames(profile))
se2 = grep("\\.dn", colnames(profile))
profile = profile[, c(se1, se2)]
dim(profile)	## 20500

write.table(profile, myoutf1, sep="\t", quote=F)

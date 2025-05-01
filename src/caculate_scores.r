rm(list=ls())

# loading base5 function
base5 <- function(data, reg, perm=100, myoutf, quantile.norm=T, median.norm=T)
{
	## quantile normalization
	if(quantile.norm)
	{
		myrk = matrix(0, nrow(data), ncol(data))
		xx = myrk
		for(k in 1:ncol(data))
		{
			myrk[,k] = rank(data[,k])
			xx[,k] = sort(data[,k])
		}
		mymed = apply(xx, 1, median, na.rm=T)
		for(k in 1:ncol(data))
		{
			data[,k] = mymed[myrk[,k]]
		}	
	}
	
	comGene = intersect(row.names(data), row.names(reg))
	data = data[comGene, ]
	reg = reg[comGene, ]

	## median normalization across samples
	if(median.norm)
	{
		mymed = apply(data, 1, median)
		data = data-mymed
	}
	
	cnum = ncol(data)
	rnum = nrow(data)
	es = matrix(0, cnum, ncol(reg))
	cat("\ncalculate ES\n")
	for(k in 1:cnum)
	{
		cat("\r",k)
		myorder = order(data[,k], decreasing=T)
		cur.exp = data[myorder,k]
		cur.reg = reg[myorder,]
		fg1 = as.matrix(abs(cur.reg*cur.exp))
		bg1 = as.matrix(abs((1-cur.reg)*cur.exp))
		for(i in 2:nrow(fg1))
		{
			fg1[i,] = fg1[i,]+fg1[i-1,]
			bg1[i,] = bg1[i,]+bg1[i-1,]
		}
		for(i in 1:ncol(fg1))
		{
			fg1[,i] = fg1[,i]/fg1[rnum,i]
			bg1[,i] = bg1[,i]/bg1[rnum,i]
		}
		xx = fg1-bg1
		tmp = apply(xx, 2, max)
		pos.es = ifelse(tmp>0, tmp, 0) 
		tmp = apply(xx, 2, min)
		neg.es = ifelse(tmp<0, tmp, 0) 
		es[k,] = ifelse(pos.es>abs(neg.es), pos.es, neg.es)			
	}

	## perm
	cat("\n Permutation \n")
	cur.reg = reg

	pos.es = neg.es = matrix(0, ncol(reg), perm)
	for(k in 1:perm)
	{
		cat("\r", k)
		se = sample(1:cnum, 1)
		cur.exp = sample(data[,se])
		fg1 = as.matrix(abs(cur.reg*cur.exp))
		bg1 = as.matrix(abs((1-cur.reg)*cur.exp))
		for(i in 2:nrow(fg1))
		{
			fg1[i,] = fg1[i,]+fg1[i-1,]
			bg1[i,] = bg1[i,]+bg1[i-1,]
		}
		for(i in 1:ncol(fg1))
		{
			fg1[,i] = fg1[,i]/fg1[rnum,i]
			bg1[,i] = bg1[,i]/bg1[rnum,i]
		}
		xx = fg1-bg1
		tmp = apply(xx, 2, max)
		pos.es[,k] = ifelse(tmp>0, tmp, 0) 
		tmp = apply(xx, 2, min)
		neg.es[,k] = ifelse(tmp<0, tmp, 0) 
	}

	## normalize
	pavg = apply(pos.es, 1, mean)
	navg = abs(apply(neg.es, 1, mean))
	pos.npes = pos.es/pavg
	neg.npes = neg.es/navg
	for(k in 1:nrow(es))
	{
		tmp = es[k,]
		es[k,] = ifelse(tmp>0, tmp/pavg, tmp/navg)
	}
	## calcualte p-value and FDR
	pval = matrix(0, cnum, ncol(reg))
	{
		xx = es[k,]
		tmp1 = apply(pos.npes>=xx, 1, sum)
		tmp2 = apply(neg.npes<=xx, 1, sum)
		pval[k,] = ifelse(xx>0, tmp1, tmp2)
	}
	pval = pval/perm
	res = cbind(es, pval)
	colnames(res) = c(paste(colnames(reg), ".ES", sep=""), paste(colnames(reg), ".pval", sep=""))
	row.names(res) = colnames(data)
	write.table(res, myoutf, sep="\t", row.names=T, quote=F)

	myList= NULL
	myList[[1]] = es
	myList[[2]] = pval
	names(myList) = c("nes", "pval")
	return(myList)
}

## loading RNAseq file and weight file
load("/mount/ictr1/chenglab/cc59/PubDat/Dataset/Firehose/RNAseqv2_Hiseq/processed/LUAD_RNAseqv2_Tumor_Symbol.rda") # RNA-seq file
myinf2 = "/mount/ictr1/chenglab/zijianz/luad_signature/gasps_github/data/TCGA-LUNG-GenomicEvent-Profile_4base_Gene.txt" # weight file
myoutf = "/mount/ictr1/chenglab/zijianz/luad_signature/gasps_github/data/TCGA_LUAD_GenomicSig_Score.txt"

## data preparation
data = mydata
xx = apply(data>0,1,sum)
se = which(xx>=20)
data = data[se,]
data = log2(data+1)

mywt = read.table(myinf2, sep="\t", header=T, row.names=1, quote="")

## caculate the ES score
reg = mywt
xx = base5(data, reg, perm=1000, myoutf, median.norm=T)

## caculate the signature score
signature =  xx[[1]]
row.names(signature) = colnames(data)
colnames(signature) = colnames(reg) 
cnum = ncol(signature)/2
signature = signature[, 1:cnum] - signature[, (1+cnum):(cnum*2)]
tmp = colnames(signature)
tmp = gsub("\\.up", "", tmp)
tmp = gsub("mul.adj__", "", tmp)
colnames(signature) = tmp
dim(signature) 

## normalization
tmp = apply(abs(signature), 2, sd)
for(k in 1:ncol(signature))
{
  signature[,k] = signature[,k]/tmp[k]
}
dim(signature)
signature = as.data.frame(signature)
## save
write.table(signature, myoutf, sep="\t", row.names=T, quote=F)


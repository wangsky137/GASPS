base5 <- function(data, reg, perm=100, myoutf, quantile.norm=T, median.norm=T,thread=12)
{
	library(foreach)
  library(doParallel)
  registerDoParallel(thread)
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
	data = data[comGene,]
	reg = reg[comGene,]

	## median normalization across samples
	if(median.norm)
	{
		mymed = apply(data, 1, median)
		data = data-mymed
	}
	
	cnum = ncol(data)
	rnum = nrow(data)
	#es = matrix(0, cnum, ncol(reg))
	cat("\ncalculate ES\n")
	es <- foreach(k = 1:cnum)%dopar%{#k<-1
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
		return(ifelse(pos.es>abs(neg.es), pos.es, neg.es))			
	}
	es<-as.matrix(do.call(rbind,es))

	## perm
	cat("\n Permutation \n")
	cur.reg = reg

	#pos.es = neg.es = matrix(0, ncol(reg), perm)
	posneg<-foreach(k = 1:perm)%dopar%{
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
		pos.es.tmp=ifelse(tmp>0, tmp, 0) 
		tmp = apply(xx, 2, min)
		neg.es.tmp=ifelse(tmp<0, tmp, 0) 
		return(list(pos=pos.es.tmp,neg=neg.es.tmp))
	}
	pos.es=do.call(cbind,lapply(posneg, function(aa)aa$pos))
	neg.es=do.call(cbind,lapply(posneg, function(aa)aa$neg))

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

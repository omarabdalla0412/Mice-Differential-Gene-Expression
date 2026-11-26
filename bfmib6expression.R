#Assessing differential gene expression between BFMI and B6 mice strains among the Hypothalamus samples
#Omar Hassan, Medical Intern at Cairo University, MBBCh Candidate 

arraydata = read.table(file ="arraydata.txt", header=TRUE)
arrays = read.table(file ="arrays.txt", header=TRUE)
exprdata = arraydata[,-1]
library(preprocessCore)
exprdata.norm = normalize.quantiles(as.matrix(exprdata))  #Normalize the array data

colnames(exprdata.norm) = colnames(exprdata) #Make sure the normalized matrix carry the same column names as the original
rownames(exprdata.norm) = rownames(exprdata) #Make sure the normalized matrix carry the same row names as the original

rownames(arrays) = colnames(exprdata.norm)
#Use the mice names as identifiers to communicate between the array index and the array data

bfmib6.samples = rownames(arrays)[which((arrays[,"Strain"]=="BFMI" | 
(arrays[,"Strain"] == "B6N")) & arrays[,"Tissue"]=="HT")]  
#Extract row names that belong to BFMI and B6 strains and is a hypothalamus sample

pvals=c()

for(x in 1:nrow(exprdata.norm)){
  expr = exprdata.norm [x,bfmib6.samples] #Extract the expression levels for probe x across the mice of interest
  strain = arrays[bfmib6.samples,"Strain"]
  pvalue= anova(lm(expr~strain))["strain","Pr(>F)"]
  pvals=c(pvals,pvalue)
} #Construct a linear model that compares gene expression with respect to strain for each probe

padjusted = p.adjust(pvals, "bonferroni", n=length(pvals))

bfmib6.n= length(which(p.adjust(pvals,"fdr", n = length(pvals)) <0.05)) 
#Determine the number of significant P-values after correction for the number of tests 


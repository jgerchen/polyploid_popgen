#!/usr/bin/env Rscript

#By default this script uses the argparse package to pass options via the command line using the Rscript command.
#The whole argparse implementation is in the following part. If you want to run this script in Rstudio you can ignore this or comment it out and set the relevant variable yourself below.
library(argparse)

parser <- ArgumentParser()
parser$add_argument("--vcf_input", help = "Input VCF file")
parser$add_argument("--pop_map", help = "Population map. Tab-separated with three columns: sample, population and ploidy")
parser$add_argument("--pca_PCs_out", help = "Output table containing the results of the PCA")
parser$add_argument("--pca_plot", help = "Plot of the PCA in pdf format")
args <- parser$parse_args()

#below are the input variables, which are set by argparse, but you can edit them by hand if you don't want to use argparse
#input VCF file
vcf_input<-args$vcf_input
#population map
pop_map<-args$pop_map
#output table containing the results of your PCA
pca_PCs_out<-args$pca_PCs_out
#Plot of your PCA in PDF format
pca_plot<-args$pca_plot

#Load R libraries
library(adegenet)
library(vcfR)

#Adegenet functions taken from https://github.com/mbohutinska/PolyplChapter and extended to work with triploids, pentaploids and hexaploids
vcfR2genlight.tetra <- function (x, n.cores = 1) 
{
  bi <- is.biallelic(x)
  if (sum(!bi) > 0) {
    #msg <- paste("Found", sum(!bi), "loci with more than two alleles.")
    #msg <- c(msg, "\n", paste("Objects of class genlight only support loci with two alleles."))
    #msg <- c(msg, "\n", paste(sum(!bi), "loci will be omitted from the genlight object."))
    #warning(msg)
    x <- x[bi, ]
  }
  x <- addID(x)
  CHROM <- x@fix[, "CHROM"]
  POS <- x@fix[, "POS"]
  ID <- x@fix[, "ID"]
  x <- extract.gt(x)
  x[x == "0|0"] <- 0
  x[x == "0|1"] <- 1
  x[x == "1|0"] <- 1
  x[x == "1|1"] <- 2
  x[x == "0/0"] <- 0
  x[x == "0/1"] <- 1
  x[x == "1/0"] <- 1
  x[x == "1/1"] <- 2
  x[x == "1/1/1"] <- 3
  x[x == "0/1/1"] <- 2
  x[x == "0/0/1"] <- 1
  x[x == "0/0/0"] <- 0
  x[x == "1/1/1/1"] <- 4
  x[x == "0/1/1/1"] <- 3
  x[x == "0/0/1/1"] <- 2
  x[x == "0/0/0/1"] <- 1
  x[x == "0/0/0/0"] <- 0
  x[x == "1/1/1/1/1"] <- 5
  x[x == "0/1/1/1/1"] <- 4
  x[x == "0/0/1/1/1"] <- 3
  x[x == "0/0/0/1/1"] <- 2
  x[x == "0/0/0/0/1"] <- 1
  x[x == "0/0/0/0/0"] <- 0
  x[x == "1/1/1/1/1/1"] <- 6
  x[x == "0/1/1/1/1/1"] <- 5
  x[x == "0/0/1/1/1/1"] <- 4
  x[x == "0/0/0/1/1/1"] <- 3
  x[x == "0/0/0/0/1/1"] <- 2
  x[x == "0/0/0/0/0/1"] <- 1
  x[x == "0/0/0/0/0/0"] <- 0
#This could be extended for higher ploidies by following the scheme above  
  if (requireNamespace("adegenet")) {
    x <- new("genlight", t(x), n.cores = n.cores)
  }
  else {
    warning("adegenet not installed")
  }
  adegenet::chromosome(x) <- CHROM
  adegenet::position(x) <- POS
  adegenet::locNames(x) <- ID
  return(x)
}



#Function for making PCAs
## -------------------------------------------------------
### a patch for MUCH MUCH faster PCA calculation on genlight objects
# see https://github.com/thibautjombart/adegenet/pull/150
glPcaFast <- function(x,
                      center=TRUE,
                      scale=FALSE,
                      nf=NULL,
                      loadings=TRUE,
                      alleleAsUnit=FALSE,
                      returnDotProd=FALSE){
  
  if(!inherits(x, "genlight")) stop("x is not a genlight object")
  # keep the original mean / var code, as it's used further down
  # and has some NA checks..
  if(center) {
    vecMeans <- glMean(x, alleleAsUnit=alleleAsUnit)
    if(any(is.na(vecMeans))) stop("NAs detected in the vector of means")
  }
  if(scale){
    vecVar <- glVar(x, alleleAsUnit=alleleAsUnit)
    if(any(is.na(vecVar))) stop("NAs detected in the vector of variances")
  }
  # convert to full data, try to keep the NA handling as similar
  # to the original as possible
  # - dividing by ploidy keeps the NAs
  mx <- t(sapply(x$gen, as.integer)) / ploidy(x)
  # handle NAs
  NAidx <- which(is.na(mx), arr.ind = T)
  if (center) {
    mx[NAidx] <- vecMeans[NAidx[,2]]
  } else {
    mx[NAidx] <- 0
  }
  # center and scale
  mx <- scale(mx,
              center = if (center) vecMeans else F,
              scale = if (scale) vecVar else F)
  # all dot products at once using underlying BLAS
  # to support thousands of samples, this could be
  # replaced by 'Truncated SVD', but it would require more changes
  # in the code around
  allProd <- tcrossprod(mx) / nInd(x) # assume uniform weights
  ## PERFORM THE ANALYSIS ##
  ## eigenanalysis
  eigRes <- eigen(allProd, symmetric=TRUE, only.values=FALSE)
  rank <- sum(eigRes$values > 1e-12)
  eigRes$values <- eigRes$values[1:rank]
  eigRes$vectors <- eigRes$vectors[, 1:rank, drop=FALSE]
  ## scan nb of axes retained
  if(is.null(nf)){
    barplot(eigRes$values, main="Eigenvalues", col=heat.colors(rank))
    cat("Select the number of axes: ")
    nf <- as.integer(readLines(n = 1))
  }
  ## rescale PCs
  res <- list()
  res$eig <- eigRes$values
  nf <- min(nf, sum(res$eig>1e-10))
  ##res$matprod <- allProd # for debugging
  ## use: li = XQU = V\Lambda^(1/2)
  eigRes$vectors <- eigRes$vectors * sqrt(nInd(x)) # D-normalize vectors
  res$scores <- sweep(eigRes$vectors[, 1:nf, drop=FALSE],2, sqrt(eigRes$values[1:nf]), FUN="*")
  ## GET LOADINGS ##
  ## need to decompose X^TDV into a sum of n matrices of dim p*r
  ## but only two such matrices are represented at a time
  if(loadings){
    if(scale) {
      vecSd <- sqrt(vecVar)
    }
    res$loadings <- matrix(0, nrow=nLoc(x), ncol=nf) # create empty matrix
    ## use: c1 = X^TDV
    ## and X^TV = A_1 + ... + A_n
    ## with A_k = X_[k-]^T v[k-]
    myPloidy <- ploidy(x)
    for(k in 1:nInd(x)){
      temp <- as.integer(x@gen[[k]]) / myPloidy[k]
      if(center) {
        temp[is.na(temp)] <- vecMeans[is.na(temp)]
        temp <- temp - vecMeans
      } else {
        temp[is.na(temp)] <- 0
      }
      if(scale){
        temp <- temp/vecSd
      }
      res$loadings <- res$loadings + matrix(temp) %*% eigRes$vectors[k, 1:nf, drop=FALSE]
    }
    res$loadings <- res$loadings / nInd(x) # don't forget the /n of X_tDV
    res$loadings <- sweep(res$loadings, 2, sqrt(eigRes$values[1:nf]), FUN="/")
  }
  ## FORMAT OUTPUT ##
  colnames(res$scores) <- paste("PC", 1:nf, sep="")
  if(!is.null(indNames(x))){
    rownames(res$scores) <- indNames(x)
  } else {
    rownames(res$scores) <- 1:nInd(x)
  }
  if(!is.null(res$loadings)){
    colnames(res$loadings) <- paste("Axis", 1:nf, sep="")
    if(!is.null(locNames(x)) & !is.null(alleles(x))){
      rownames(res$loadings) <- paste(locNames(x),alleles(x), sep=".")
    } else {
      rownames(res$loadings) <- 1:nLoc(x)
    }
  }
  if(returnDotProd){
    res$dotProd <- allProd
    rownames(res$dotProd) <- colnames(res$dotProd) <- indNames(x)
  }
  res$call <- match.call()
  class(res) <- "glPca"
  return(res)
}

#This is our "official" color scheme for different ploidies, which we use in all our papers
ploidy_colors<-data.frame(ploidy=c(2,3,4,5,6), color=c("#1e90ff","#DB3192","#ffa500","#bcdb31","#7cfc00"))

#read VCF using the vcfR package 
vcf <- read.vcfR(vcf_input)

#read table with population information. The first column is the name of the individual (must correspond exactly to the name in the VCF file), the second column is the population name and the third column is the sample ploidy  
#Your population table can contain more samples than are in your VCF file, but all samples from the VCF file should be in the population table
#So if you want to subset your dataset you should subset your VCF, but you can reuse your population table
pops<-read.table(pop_map, sep="\t", header=FALSE, col.names=c("ind", "pop", "ploidy"))

#this turns our VCF file into a genlight object
vcf.genlight <- vcfR2genlight.tetra(vcf)

#here we add names for each locus in the genlight object
locNames(vcf.genlight) <- paste(vcf@fix[,1],vcf@fix[,2],sep="_")

#here we extract names of individuals from the genlight object
indnames<-indNames(vcf.genlight)

#Now we match the names from the genlight object to the individual names from the population table. This allows us to correctly assign populations to individuals even if the order of individuals is different than in the VCF file.
pop_order<-match(indnames,pops$ind)

#Then we assign the populations in correct order to the pop information in the genlight object
pop(vcf.genlight)<-pops$pop[pop_order]

#Now we make the PCA by calling the function from the top of the script
pca.1 <- glPcaFast(vcf.genlight, nf=15)

#write PCA results to tables
write.table(pca.1$scores,file=pca_PCs_out ,quote=FALSE)

#For plotting we first take the ordered vector of sample ploidies
ploidy_vector<-pops$ploidy[pop_order]

#then we match each ploidy to the colors from the ploidy_colors table
col_vector<-ploidy_colors$color[match(ploidy_vector, ploidy_colors$ploidy)]

#Now we can plot our PCA as a pdf file
pdf (pca_plot, width=12, height=8)
par(mar=c(5.1, 4.1, 0.5, 8.1), xpd=TRUE)
#This plots the first two axis of the PCA. The labels for the X and Y axes are the proportion of variance explained by each PCA
plot(pca.1$scores, xlab=paste("PC1:",round((pca.1$eig[1]/sum(pca.1$eig)*100),1)," %"), ylab=paste("PC2:",round((pca.1$eig[2]/sum(pca.1$eig)*100),1)," %"), col=col_vector, pch=as.numeric(pop(vcf.genlight)))
#This legend shows the assignment of symbols to each population
legend("topright",legend=unique(pop(vcf.genlight)), pch=unique(as.numeric(pop(vcf.genlight))), inset=c(-0.15,0), title="Pop")
#This legend shows the assignment of colors to ploidies
legend("bottomright",legend=unique(pops$ploidy), col=unique(col_vector) , pch=19, inset=c(-0.1,0), title="Ploidy")
dev.off()




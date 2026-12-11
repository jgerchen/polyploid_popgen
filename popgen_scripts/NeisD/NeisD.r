#!/usr/bin/env Rscript

#By default this script uses the argparse package to pass options via the command line using the Rscript command.
#The whole argparse implementation is in the following part. If you want to run this script in Rstudio you can ignore this or comment it out and set the relevant variable yourself below.
library(argparse)

parser <- ArgumentParser()
parser$add_argument("--vcf_input", help = "Input VCF file")
parser$add_argument("--pop_map", help = "Population map. Tab-separated with three columns: sample, population and ploidy")
parser$add_argument("--script_level", help = "Should the script be run on the level of populations (pop) or individuals (ind)?")
parser$add_argument("--plot_heatmap", help = "Heatmap plot of Nei's d in pdf format")
parser$add_argument("--plot_nj", help = "Plot of Neighbor-joining tree in pdf format")
parser$add_argument("--plot_neighnet", help = "Plot of NeighborNet in pdf format")
parser$add_argument("--distance_phylip", help = "Distance matrix in Phylip format")
args <- parser$parse_args()

#input files
vcf_input<-args$vcf_input
pop_map<-args$pop_map
#Should the script run on a population or individual level?
#for population level set script_level to "pop"
#for individual level set script_level to "ind"
script_level<-args$script_level
#output files
#heatmap
plot_heatmap<-args$plot_heatmap
#nj tree
plot_nj<-args$plot_nj
#neighbornet
plot_neighnet<-args$plot_neighnet
#individual distances in Phylip format
distance_phylip<-args$distance_phylip

#load other libraries
library(StAMPP)
library(vcfR)
library(adegenet)
library(phangorn)
library(viridisLite)

#define function for making genlight objects with ploidies>2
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

#This is our "official" color scheme for different ploidies, which we use in all our papers
ploidy_colors<-data.frame(ploidy=c(2,3,4,5,6), color=c("#1e90ff","#DB3192","#ffa500","#bcdb31","#7cfc00"))

#read table with population information. The first column is the name of the individual (must correspond exactly to the name in the VCF file), the second column is the population name and the third column is the sample ploidy  
#Your population table can contain more samples than are in your VCF file, but all samples from the VCF file should be in the population table
#So if you want to subset your dataset you should subset your VCF, but you can reuse your population table
pops<-read.table(pop_map, sep="\t", header=FALSE, col.names=c("ind", "pop", "ploidy"))

#read VCF using the vcfR package 
vcf <- read.vcfR(vcf_input)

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

if(script_level=="pop"){
  # Nei's 1972 genetic distance between pops
  vcf.D.pop <- stamppNeisD(vcf.genlight, pop = TRUE)
  
  #also add population names to columns
  colnames(vcf.D.pop)<-rownames(vcf.D.pop)
  
  #Plot heatmap of distance between populations
  pdf(plot_heatmap)
  heatmap.bp(vcf.D.pop)
  dev.off()
  
  #Make nj tree based on Nei's D for populations
  pop_nj<-nj(vcf.D.pop)
  pdf(plot_nj)
  plot(pop_nj, "u", cex=0.7)
  dev.off()
  
  #Here we build and plot a population level Neighbornet
  vcf.splits<-neighborNet(dist(vcf.D.pop))
  pdf(plot_neighnet)
  plot(as.networx(vcf.splits), edge.width=1, cex=0.7)
  dev.off()
} else if(script_level=="ind"){
  # Nei's 1972 genetic distance between individuals (this could take a while)
  vcf.D.ind <- stamppNeisD(vcf.genlight, pop = FALSE)   
  
  #this exports the pairwise distance matrix in Phylip format and open it with a different software package, like SplitsTree as follows:
  stamppPhylip(vcf.D.ind, distance_phylip)
  
  #also add individual names to columns
  colnames(vcf.D.ind)<-rownames(vcf.D.ind)
  
  #Plot heatmap of distance between individuals
  pdf(plot_heatmap, width=15, height=15)
  heatmap.bp(vcf.D.ind)
  dev.off()
  
  #Make nj tree based on Nei's D for individuals
  ind_nj<-nj(vcf.D.ind)
  
  #Annoyingly, the order of tip labels in the nj tree object may be different than the order of samples in the genlight object, so we have to use match again to get the proper order for assigning colors
  ind_nj_tips<-ind_nj$tip.label
  ind_nj_order<-match(ind_nj_tips, pops$ind)
  ploidy_vector<-pops$ploidy
  
  #we match each ploidy to the colors from the ploidy_colors table
  col_vector<-ploidy_colors$color[match(ploidy_vector, ploidy_colors$ploidy)]
  
  #Here we plot the Nj tree for individuals
  pdf(plot_nj, width=15, height=15)
  plot(ind_nj, "u", cex=0.7, tip.color=col_vector[ind_nj_order])
  dev.off()
  
  #Here we build an individual level Neighbornet (this can take quite a while)
  vcf.ind.splits<-neighborNet(dist(vcf.D.ind))
  
  #Again, the order of tips in the Neighbornet may be different than in the genlight object so we have to match it
  ind_networx<-as.networx(vcf.ind.splits)
  ind_networx_tips<-ind_networx$tip.label
  ind_networx_order<-match(ind_networx_tips, pops$ind)
  
  #Finally, we plot the individual level Neighbornet with tips colored according to ploidy
  pdf(plot_neighnet, width=20, height=12)
  plot(ind_networx, tip.color=col_vector[ind_networx_order], edge.width=0.7, cex=0.5)
  dev.off()
} else{
  print("script_level must be either pop or ind")
}














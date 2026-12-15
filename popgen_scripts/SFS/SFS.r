#!/usr/bin/env Rscript

#By default this script uses the argparse package to pass options via the command line using the Rscript command.
#The whole argparse implementation is in the following part. If you want to run this script in Rstudio you can ignore this or comment it out and set the relevant variable yourself below.
library(argparse)
parser <- ArgumentParser()
parser$add_argument("--vcf_input", help = "Input VCF file")
parser$add_argument("--pop_map", help = "Population map. Tab-separated with three columns: sample, population and ploidy")
parser$add_argument("--read_vcf", default="vcfR", help = "How to read in the VCF file. Either vcfR or bcftools")
parser$add_argument("--chunk_size", default=500000,help = "Size of chunks of the VCF file that should be read into memory at a time. Number of sites for vcfR and bp for bcftools reader")
parser$add_argument("--prop_subsample", default=0.8, help="This is the proportion of haplotypes to which each population should be subsampled to. This should be a number between 0 and 1. Alternatively, you can also set this by hand by entering the name of a tab-separated file, where the first column is the population name and the second column is the total number of haplotypes and the third is the number of haplotypes to subsample to.")
parser$add_argument("--folded", default="folded" ,help="Should your SFS be folded (minor alleles are counted) or unfolded (alt alleles are counted)?")
parser$add_argument("--plot_1D", default=NULL, help="Output file of 1D plot for all populations in pdf format.")
parser$add_argument("--plot_2D", default=NULL, help="Output file of 2D plots for all combinations of populations in pdf format.")
#I will add the option to generate input files for fastsimcoal in a later version of this script
#parser$add_argument("--fastsimcoal_2D", default=NULL, help="Output file prefix of 2D SFS files in fastsimcoal format. Will result in one files per combination of populations.")
#parser$add_argument("--fastsimcoal_bootstrap_reps", default=NULL, help="Number of bootstrap replicates for 2D SFS files in fastsimcoal format. Every replicate will generate one set of files, ending with _rN (where N is the replicate)")

args <- parser$parse_args()

#below are the input variables, which are set by argparse, but you can edit them by hand if you don't want to use argparse
#VCF input file
vcf_input<-args$vcf_input
#population map
pop_map<-args$pop_map
#How to read in the VCF file. Either "vcfR" or "bcftools"
read_vcf<-args$read_vcf
#VCF file chunk size
chunk_size<-as.numeric(args$chunk_size)
#proportion of haplotypes to which each population should be subsampled to
prop_subsample<-args$prop_subsample
#Should your SFS be "folded" (minor alleles are counted) or "unfolded" (alt alleles are counted)?
if(args$folded=="folded"){
  folded<-T
}else{
  folded<-F
}

#Output file of 1D plot for all populations in pdf format
plot_1D<-args$plot_1D
#Output of 2D plots for all combinations of populations in pdf format.
plot_2D<-args$plot_2D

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

#This reads a chunk of a VCF file using vcfR and returns a matrix of alt allele counts
read_chunk_vcfR<-function(vcf_file, chunk_size, chunk_start){
    vcf <- read.vcfR(vcf_file, nrows = chunk_size, skip=chunk_start)
    vcf.genlight<-vcfR2genlight.tetra(vcf)
    #turns genlight into matrix of genotype counts
    vcf_matrix<-t(as.matrix(vcf.genlight))
    return(vcf_matrix)
}

#This makes a list of chunks over which the bcftools reader should iterate
contig_make_chunks<-function(contig_length, chunk_size){
  #if contig length is smaller than chunk size just return single chunk
  if(contig_length<=chunk_size){
    return(list(1,contig_length))
  #else make list of chunks
  }else{
    chunks_start<-seq(from=1, to=contig_length, by=chunk_size)
    chunks_end<-seq(from=chunk_size, to=contig_length, by=chunk_size)
    if(length(chunks_end)<length(chunks_start)){
      chunks_end<-c(chunks_end, contig_length)
    }
    return(list(chunks_start,chunks_end))  
  }
  
}

#missing genotypes for the bcftools reader. Could be extended for ploidies>6
missing_gts<-c(".","./.","././.","./././.","././././.","./././././.")

#This reads a chunk of a VCF file using the bcftools and returns a matrix of alt allele counts
read_chunk_bcftools<-function(vcf_file, chromosome, chunk_start, chunk_end){
  #get column names
  vcf_samples<-fread(cmd = paste("bcftools query -l ",vcf_file,sep=""), data.table = F, header = F)[,1]
  #read in genotypes using the query command of bcftools
  vcf_gts<-fread(cmd = paste("bcftools query -f '[\t%GT]\n'"," -r ",chromosome,":",chunk_start,"-",chunk_end," ",vcf_file,sep=""), data.table = T, header = F,na.strings=missing_gts)
  print(paste(nrow(vcf_gts),"sites read in chunk."))
  if(nrow(vcf_gts)>0){
    #We count the number of alt alleles (1) in all genotype strings using the str_count function
    gt_counts<-t(apply(vcf_gts[,2:ncol(vcf_gts)],MARGIN = 1, stri_count, regex="1"))
    gt_counts[is.na(vcf_gts[,2:ncol(vcf_gts)])]<-NA
    colnames(gt_counts)<-vcf_samples
    return(gt_counts)
  }
  else{
    NA_matrix<-matrix(NA,nrow=1, ncol=length(vcf_samples))
    colnames(NA_matrix)<-vcf_samples
    return(NA_matrix)
  }
}


#This function subsamples and counts alt alleles for a single population.
#s vector: vector of genotypes
#p vector: vector of ploidies
#n_haps: haplotypes to subsample to
subsample_and_count_hap<-function(s_vector, p_vector,n_haps, folded){
  #count haplotypes by summing up ploidies while ignoring samples with missing data in genotypes
  total_haplotypes<-sum(p_vector[!is.na(s_vector)], na.rm = T)
  #print(total_haplotypes)
  #check if we have enough haplotypes
  if(total_haplotypes>=n_haps){
    #count ref and alt alleles
    alt_alleles<-sum(s_vector, na.rm = T)
    ref_alleles<-total_haplotypes-alt_alleles
    #if we want the folded SFS we have to return the count of the minor allele
    if(folded){
     s_sample_counts<-sum(sample(c(rep(0, ref_alleles),rep(1, alt_alleles)),n_haps,replace=F))
     #is the number of alt alleles greater than n_haps/2? Than we return the number of ref alleles
     if(s_sample_counts>(n_haps/2)){
       return(n_haps-s_sample_counts)
     }
     else{
       return(s_sample_counts)
     }
    }
    #for the unfolded SFS we always return the count of alt alleles
    else{
      return(sum(sample(c(rep(0, ref_alleles),rep(1, alt_alleles)),n_haps,replace=F)))  
    }
  }
  #if we have too few haplotypes we return missing data
  else{
    return(NA)
  }
}


estimate_SFS_1D<-function(genotypes, pops, subsample_table, folded){
  #rows-> sites, columns -> inds
  #split by population
  #iterate over all populations
  #make results matrix of counts, rows = counts, columns = pops
  if(folded){
    SFS_1D_results<-matrix(nrow=(max(subsample_table$n_subsample)/2)+1, ncol=nrow(subsample_table))
    rownames(SFS_1D_results)<-0:(max(subsample_table$n_subsample)/2)
  }
  else{
    SFS_1D_results<-matrix(nrow=max(subsample_table$n_subsample)+1, ncol=nrow(subsample_table))
    rownames(SFS_1D_results)<-0:max(subsample_table$n_subsample)
  }
  colnames(SFS_1D_results)<-subsample_table$pop
  #loop over populations
  for(SFS_pop_i in 1:nrow(subsample_table)){
    SFS_pop_id<-subsample_table$pop[SFS_pop_i]
    SFS_subsample<-subsample_table$n_subsample[SFS_pop_i]
    #get a list of individuals and ploidies for a specific population
    SFS_pop_individuals<-pops$ind[pops$pop==SFS_pop_id]
    SFS_pop_ploidies<-pops$ploidy[pops$pop==SFS_pop_id]
    #match individual names with column names of the genotype data
    SFS_pop_individual_indexes<-match(SFS_pop_individuals,colnames(genotypes))
    #subset array per population
    SFS_pop_array<-genotypes[,SFS_pop_individual_indexes, drop=F]
    #get ploidies of subset array
    SFS_pop_array_ploidies<-SFS_pop_ploidies[match(SFS_pop_individuals,colnames(SFS_pop_array))]
    #print(SFS_pop_array_ploidies)
    #subset and count alt alleles for all rows of the array
    #print(SFS_pop_array)
    alt_counts<-apply(SFS_pop_array, 1, subsample_and_count_hap,SFS_pop_array_ploidies, SFS_subsample, folded)
    #tabulate over all potential alt counts
    if(folded){
      alt_count_table<-table(factor(alt_counts,levels = 0:(SFS_subsample/2)))
      SFS_1D_results[1:((SFS_subsample/2)+1),SFS_pop_i]<-alt_count_table
    }
    else{
      alt_count_table<-table(factor(alt_counts,levels = 0:SFS_subsample))
      SFS_1D_results[1:(SFS_subsample+1),SFS_pop_i]<-alt_count_table
    }
  }
  return(SFS_1D_results)
}

#this function makes barplots for 1D SFS
plot_SFS_1D<-function(SFS_1D_result, SFS_output_pdf, plot_zero=F){
  pdf(SFS_output_pdf)
  for(SFS_pop in colnames(SFS_1D_result)){
    #We don't want to plot counts for zero by default
    if(plot_zero){
      bar_heights_all<-SFS_1D_result[,SFS_pop]
      bar_heights<-bar_heights_all[!is.na(bar_heights_all)]
      names(bar_heights)<-0:(length(bar_heights)-1)
    }
    else{
      bar_heights_all<-SFS_1D_result[2:nrow(SFS_1D_result),SFS_pop]
      bar_heights<-bar_heights_all[!is.na(bar_heights_all)]
      names(bar_heights)<-1:length(bar_heights)
    }
    barplot(height=bar_heights, xlab="N alleles")
    title(main=SFS_pop)
  }
  dev.off()
}

#this function subsamples and counts alt alleles for a pair of populations
subsample_and_count_hap_2D<-function(gt_vector, indexes_1, indexes_2, p_vector_1, p_vector_2, n_haps_1, n_haps_2, folded){
  #here we do the subsetting of populations within the function
  s_vector_1<-gt_vector[indexes_1]
  s_vector_2<-gt_vector[indexes_2]
  #count haplotypes by summing up ploidies while ignoring samples with missing data in genotypes
  total_haplotypes_1<-sum(p_vector_1[!is.na(s_vector_1)])
  total_haplotypes_2<-sum(p_vector_2[!is.na(s_vector_2)])
  #check if we have enough haplotypes for both populations
  if(total_haplotypes_1>=n_haps_1 & total_haplotypes_2>=n_haps_2){
    #count ref and alt alleles
    alt_alleles_1<-sum(s_vector_1, na.rm = T)
    ref_alleles_1<-total_haplotypes_1-alt_alleles_1
    alt_alleles_2<-sum(s_vector_2, na.rm = T)
    ref_alleles_2<-total_haplotypes_2-alt_alleles_2
    #subsample and count alleles
    if(folded){
      #here we check which is the minor allele based on the frequency in both populations in the pair
      if(alt_alleles_1+alt_alleles_2>(total_haplotypes_1+total_haplotypes_2)/2){
        alt_count_1<-sum(sample(c(rep(0, alt_alleles_1),rep(1, ref_alleles_1)),n_haps_1,replace=F))
        alt_count_2<-sum(sample(c(rep(0, alt_alleles_2),rep(1, ref_alleles_2)),n_haps_2,replace=F))  
      }
      else{
        alt_count_1<-sum(sample(c(rep(0, ref_alleles_1),rep(1, alt_alleles_1)),n_haps_1,replace=F))
        alt_count_2<-sum(sample(c(rep(0, ref_alleles_2),rep(1, alt_alleles_2)),n_haps_2,replace=F))  
      }
      
    }
    else{
      alt_count_1<-sum(sample(c(rep(0, ref_alleles_1),rep(1, alt_alleles_1)),n_haps_1,replace=F))
      alt_count_2<-sum(sample(c(rep(0, ref_alleles_2),rep(1, alt_alleles_2)),n_haps_2,replace=F))  
    }
    return(c(alt_count_1, alt_count_2))
  }
  else{
    return(c(NA,NA))
  }
}

estimate_SFS_2D<-function(genotypes, pops, pop_combs ,subsample_table, folded){
  #generate names for each combination of populations
  comb_names<-apply(pop_combs, 2, paste, collapse="_")
  #here we make a list of matrices for each combination
  SFS_2D_results<-list()
  #get all pairwise combinations of populations
  #loop over all combinations
  for(pop_comb_i in 1:ncol(pop_combs)){
    #get both populations and their subsamples
    pop_1<-pop_combs[1,pop_comb_i]
    pop_2<-pop_combs[2,pop_comb_i]
    pop_1_n_sample<-subsample_table$n_subsample[subsample_table$pop==pop_1]
    pop_2_n_sample<-subsample_table$n_subsample[subsample_table$pop==pop_2]
    SFS_2D_results[[comb_names[pop_comb_i]]]<-matrix(0,nrow=pop_1_n_sample+1, ncol=pop_2_n_sample+1)  
    SFS_pop_1_individuals<-pops$ind[pops$pop==pop_1]
    SFS_pop_1_ploidies<-pops$ploidy[pops$pop==pop_1]
    SFS_pop_2_individuals<-pops$ind[pops$pop==pop_2]
    SFS_pop_2_ploidies<-pops$ploidy[pops$pop==pop_2]
    SFS_pop_1_individual_indexes<-match(SFS_pop_1_individuals,colnames(genotypes))
    SFS_pop_2_individual_indexes<-match(SFS_pop_2_individuals,colnames(genotypes))
    #for each site: we have two vectors (one for each population), each will be subsampled and we then count alt alleles in both and return a 2d count 
    alt_counts<-apply(genotypes, 1, subsample_and_count_hap_2D, SFS_pop_1_individual_indexes, SFS_pop_2_individual_indexes, SFS_pop_1_ploidies, SFS_pop_2_ploidies, pop_1_n_sample, pop_2_n_sample, folded)
    #I could not come up with a more efficient way of doing this than looping over every site individually
    for(alt_count_i in 1:ncol(alt_counts)){
      if(!is.na(alt_counts[1,alt_count_i])){
        #when we turn alt counts into 2D-indexes we have to add 1 to keep zero counts
        SFS_2D_results[[comb_names[pop_comb_i]]][alt_counts[1,alt_count_i]+1,alt_counts[2,alt_count_i]+1]<-SFS_2D_results[[comb_names[pop_comb_i]]][alt_counts[1,alt_count_i]+1,alt_counts[2,alt_count_i]+1]+1
      }
    }
    
  }
  return(SFS_2D_results)
}


#this make 2D SFS plots for all pairwise combinations of populations. 
plot_SFS_2D<-function(SFS_2D_result, SFS_2D_output_pdf){
  pdf(SFS_2D_output_pdf)
  for(SFS_2D_comb_i in 1:length(SFS_2D_result)){
    layout_mat <- matrix(c(1, 1, 2, 0), nrow = 2)
    my_lay <- layout(mat = layout_mat, 
                     heights = c(3, 2),
                     widths = c(4, 1), respect =TRUE)
    SFS_2D_matrix<-SFS_2D_result[[SFS_2D_comb_i]]
    comp_name<-names(SFS_2D_result)[SFS_2D_comb_i]
    comp_1<-strsplit(comp_name, "_")[[1]][1]
    comp_2<-strsplit(comp_name, "_")[[1]][2]
    q_arr<-c(quantile(c(0,SFS_2D_matrix[SFS_2D_matrix>0]), 0:254/255), max(SFS_2D_matrix))
    #print(q_arr)
    image(SFS_2D_matrix, col=viridis(255), breaks=q_arr, xaxt="n", yaxt="n", xlab=comp_1, ylab=comp_2)
    axis(1, at=0:(dim(SFS_2D_matrix)[1]-1)/(dim(SFS_2D_matrix)[1]-1), labels=0:(dim(SFS_2D_matrix)[1]-1), cex=0.5)
    axis(2, at=0:(dim(SFS_2D_matrix)[2]-1)/(dim(SFS_2D_matrix)[2]-1), labels=0:(dim(SFS_2D_matrix)[2]-1), cex=0.5)
    title(main=comp_name)
    image(matrix(q_arr, nrow=1), col=viridis(255), breaks=q_arr, xaxt="n", yaxt="n")
    axis(2, at=c(0, (0:255/255)[seq(0, 255, 32)],1), labels=c(0, round(q_arr[seq(0, 255, 32)]), max(SFS_2D_matrix)), cex.axis=0.7, las = 2)
  }
  dev.off()
}

#read pop_map
pops<-read.table(pop_map, sep="\t", header=FALSE, col.names=c("ind", "pop", "ploidy"))
#check if we can turn prop_subsample into a number, otherwise try to read it as a table
if(!is.na(as.numeric(prop_subsample))){
  pops_hap_counts<-aggregate(pops$ploidy, list(pops$pop), FUN=sum)
  colnames(pops_hap_counts)<-c("pop", "n_haps")
  #then we estimate the number of alleles to subsample
  pops_hap_counts$n_subsample<-round(pops_hap_counts$n_haps*as.numeric(prop_subsample), digits = 0)
} else{
  #otherwise try to read a table
  pops_hap_counts<-read.table(prop_subsample, sep="\t", header=FALSE, col.names=c("pop", "n_haps", "n_subsample"))
  #make sure the subsample table contains all populations that are also in the population table 
  if(length(unique(pops$pop %in% pops_hap_counts$pop))>1){
    stop("Error: the subsample table must contain all populations from the population table!")
  }
}


print(pops_hap_counts)

if(is.null(plot_1D) & is.null(plot_2D)){
  stop("Error: You must choose at least one type of output file!")
}
#make arrays for whole genome results
#1D SFS
if(!is.null(plot_1D)){
  #make a matrix of zero counts for everything
  if(folded){
    SFS_1D_results_genome_wide<-matrix(0, nrow=(max(pops_hap_counts$n_subsample)/2)+1, ncol=nrow(pops_hap_counts))  
    rownames(SFS_1D_results_genome_wide)<-0:(max(pops_hap_counts$n_subsample)/2)+1
  }else{
    SFS_1D_results_genome_wide<-matrix(0, nrow=max(pops_hap_counts$n_subsample)+1, ncol=nrow(pops_hap_counts))
    rownames(SFS_1D_results_genome_wide)<-0:max(pops_hap_counts$n_subsample)
  }
  colnames(SFS_1D_results_genome_wide)<-pops_hap_counts$pop
}
#2D SFS
if(!is.null(plot_2D)){
  #make combinations between pairs of populations
  pop_combs_2D<-combn(pops_hap_counts$pop,2)
  #leave it as an empty list to start with
  SFS_2D_genome_wide<-list()
}

#decide how we read in our vcf file
if(read_vcf=="vcfR"){
  library(vcfR)
  #define some variables for the loop that reads in chunks using vcfR
  vcfR_chunk_skip<-0
  vcfR_read_chunk<-T
  vcfR_chunk_count<-1
  #here we keep reading chunks until we run out of chunks
  while(vcfR_read_chunk){
    print(paste("Reading chunk",vcfR_chunk_count,"using vcfR" ))
    #read chunk
    vcfR_chunk<-read_chunk_vcfR(vcf_input, chunk_size, vcfR_chunk_skip)
    #check if we reached the end of the VCF file, if yes end the loop.
    if((nrow(vcfR_chunk)/chunk_size)<1){
        vcfR_read_chunk<-F
    }
    #do things with the chunk
    if(!is.null(plot_1D)){
      chunk_SFS_1D_results<-estimate_SFS_1D(vcfR_chunk, pops, pops_hap_counts,folded)
      #we can just add the count matrix of the chunk to the genome-wide count matrix
      SFS_1D_results_genome_wide<-SFS_1D_results_genome_wide+chunk_SFS_1D_results
    }
    if(!is.null(plot_2D)){
      chunk_SFS_2D_results<-estimate_SFS_2D(vcfR_chunk, pops, pop_combs_2D, pops_hap_counts,folded)
        #if our genome-wide results list is empty, we just take the one from the chunk, otherwise we add up the matrices for each combination
      if(length(SFS_2D_genome_wide)==0){
        SFS_2D_genome_wide<-chunk_SFS_2D_results
      }else{
        for(SFS_2D_comb_i in 1:length(SFS_2D_genome_wide)){
          SFS_2D_genome_wide[[SFS_2D_comb_i]]<-SFS_2D_genome_wide[[SFS_2D_comb_i]]+chunk_SFS_2D_results[[SFS_2D_comb_i]]
        }
      }
    }
    #increase the number of lines to skip with each step
    vcfR_chunk_skip<-vcfR_chunk_skip+chunk_size
    vcfR_chunk_count<-vcfR_chunk_count+1
    }
  }else if(read_vcf=="bcftools"){
  library(data.table)
  library(stringi)
  #we first have to read some information from the VCF header
  VCF_header_pipe<-pipe(paste("bcftools view -h", vcf_input, sep=" "))
  VCF_header<-readLines(VCF_header_pipe)
  #we use grep to get the names and lengths of contigs
  VCF_header_contigs<-VCF_header[grepl('##contig=', VCF_header, fixed=T)]
  #We do some regular expression magic to extract the proper contig names from the VCF header...
  contigs<-gsub(".*ID=(.+),.*", "\\1", VCF_header_contigs)
  #...and also the contig sizes
  contigs_length<-as.numeric(gsub(".*length=(.+)>.*", "\\1", VCF_header_contigs))
  #iterate over contigs
  for(contig_i in 1:length(contigs)){
    contig_chunks<-contig_make_chunks(contigs_length[contig_i],chunk_size)
    #iterate over chunks
    for(contig_chunk_i in 1:length(contig_chunks[[1]])){
      print(paste("Reading chunk using bcftools:",contigs[contig_i],contig_chunks[[1]][contig_chunk_i],contig_chunks[[2]][contig_chunk_i]))
      bcftools_chunk<-read_chunk_bcftools(vcf_input, chromosome = contigs[contig_i], chunk_start = contig_chunks[[1]][contig_chunk_i], chunk_end = contig_chunks[[2]][contig_chunk_i])
      if(!is.null(plot_1D)){
        chunk_SFS_1D_results<-estimate_SFS_1D(bcftools_chunk, pops, pops_hap_counts,folded)
        #we can just add the count matrix of the chunk to the genome-wide count matrix
        SFS_1D_results_genome_wide<-SFS_1D_results_genome_wide+chunk_SFS_1D_results
      }
      if(!is.null(plot_2D)){
        chunk_SFS_2D_results<-estimate_SFS_2D(bcftools_chunk, pops, pop_combs_2D, pops_hap_counts,folded)
        #if our genome-wide results list is empty, we just take the one from the chunk, otherwise we add up the matrices for each combination
        if(length(SFS_2D_genome_wide)==0){
          SFS_2D_genome_wide<-chunk_SFS_2D_results
        }else{
          for(SFS_2D_comb_i in 1:length(SFS_2D_genome_wide)){
            SFS_2D_genome_wide[[SFS_2D_comb_i]]<-SFS_2D_genome_wide[[SFS_2D_comb_i]]+chunk_SFS_2D_results[[SFS_2D_comb_i]]
          }
        }
      }
    }
  }
}else{
  stop("Error: VCF reader must be either vcfR or bcftools")
}

#plot final results here
if(!is.null(plot_1D)){
  plot_SFS_1D(SFS_1D_results_genome_wide, plot_1D)
}
if(!is.null(plot_2D)){
  library(viridisLite)
  plot_SFS_2D(SFS_2D_genome_wide, plot_2D)
}


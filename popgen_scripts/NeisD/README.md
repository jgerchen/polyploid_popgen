# Script for estimating Nei's genetic distances from mixed-ploidy VCF files

## Introduction

This R script uses StAMPP to estimate Nei's genetic distances between populations and individuals with variable ploidies. It then uses the resulting distance matrices to build Neighborjoining trees, Neighbornets and plot distance matrices. It can be run on the level of populations and individuals.

## Requirements

R with [StAMPP](https://cran.r-project.org/web/packages/StAMPP/index.html), [adegenet](https://cran.r-project.org/web/packages/adegenet/index.html), [vcfR](https://cran.r-project.org/web/packages/vcfR/index.html), [phangorn](https://cran.r-project.org/web/packages/phangorn/index.html), [viridisLite](https://cran.r-project.org/web/packages/viridisLite/index.html) and [argparse](https://cran.r-project.org/web/packages/argparse/vignettes/argparse.html).


## Usage

```
Rscript NeisD.r --vcf_input input.vcf.gz --pop_map pop_map.tsv --script_level ind --plot_heatmap heatmap.pdf --plot_nj nj.pdf --plot_neighnet neighnet.pdf --distance_phylip distance.dst
```

The --script_level option can be set to either ind (individuals) or pop (populations) to run the script based on either individual samples or on the populations defined in the pop map. 

### Input files:

- input.vcf(.gz) is your vcf input file

- pop_map.tsv is a tab separated file that assigns individuals to populations and sets their ploidy. The file should look as follows, assuming population1 has three diploid individuals and population2 has three tetraploid individuals:

individual1&lt;TAB&gt;population1&lt;TAB&gt;2

individual2&lt;TAB&gt;population1&lt;TAB&gt;2

individual3&lt;TAB&gt;population1&lt;TAB&gt;2

individual4&lt;TAB&gt;population2&lt;TAB&gt;4

individual5&lt;TAB&gt;population2&lt;TAB&gt;4

individual6&lt;TAB&gt;population2&lt;TAB&gt;4

### Output files:

- heatmap.pdf is a heatmap of Neis D

- nj.pdf is a neighbor-joining tree based on Neis D

- neighnet.pdf is a neighbornet based on Neis D

- distance_phylip.dst is a pairwise distance matrix based on Neis D in phylip format, which can be loaded into secondary programs, for example [SplitsTree](https://uni-tuebingen.de/fakultaeten/mathematisch-naturwissenschaftliche-fakultaet/fachbereiche/informatik/lehrstuehle/algorithms-in-bioinformatics/software/splitstree/)


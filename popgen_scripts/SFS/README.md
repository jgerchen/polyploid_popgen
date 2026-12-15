# Make and plot 1D and 2D SFS

This R script generates simple and 2d site frequency spectra (SFS) from VCF files, allowing for variation in ploidy using biallelic and invariant sites. It deals with the presence of missing data by subsampling alleles per population to a number defined by the user. It generates regular and folded SFSs and has solutions for fast and memory-efficient reading of even large VCF files.

## Requirements

Depending on how VCF will be read into R (read_vcf option) this script has different requirements. It can either use the vcfR package or call bcftools from R (default), which is faster.
For the vcfR option it requires the following R packages. Both approaches require the following R packages:
[argparse](https://cran.r-project.org/web/packages/argparse/vignettes/argparse.html), [viridisLite](https://cran.r-project.org/web/packages/viridisLite/index.html)
The vcfR approach requires also [vcfR](https://cran.r-project.org/web/packages/vcfR/index.html).
The bcftools approach requires [bcftools](https://samtools.github.io/bcftools/bcftools.html#view) to be installed and runable as external command by R. In addition, it requires the R packages [data.table](https://cran.r-project.org/web/packages/data.table/index.html) and [stringi](https://cran.r-project.org/web/packages/stringi/index.html).

## Usage

```
Rscript SFS --vcf_input input.vcf.gz --pop_map pop_map.tsv --read_vcf vcfR --chunk_size 500000 --prop_subsample 0.8 --folded folded --plot_1D SFS_1D.pdf --plot_2D SFS_2D.pdf
```

This includes several options that can be set by the user.

- --read_vcf sets the way how the input VCF file is read into r and it has two possible options "vcfR" (default) uses the vcfR R package, while "bcftools" will call bcftools from R and parse its output as a data.table object.

- --chunk_size sets the number of lines (for vcfR) or the size of genomic fragments (bcftools) that should be read at one time into memory. Reducing this will reduce memory requirements, but it will also add some computational overhead for reading in more fragments in total.

- --prop_subsample sets the proportion of haplotypes to which each population should be subsampled to. This should be a number between 0 and 1. Alternatively, you can also set this by hand by entering the name of a tab-separated file, where the first column is the population name and the second column is the total number of haplotypes and the third is the number of haplotypes to subsample to.

- --folded should the SFS be "folded" (minor alleles are counted ,default) or "unfolded" (alt alleles from the VCF file are counted)?

### Input files

- input.vcf(.gz) is your vcf input file

- pop_map.tsv is a tab separated file that assigns individuals to populations and sets their ploidy. The file should look as follows, assuming population1 has three diploid individuals and population2 has three tetraploid individuals:

individual1&lt;TAB&gt;population1&lt;TAB&gt;2

individual2&lt;TAB&gt;population1&lt;TAB&gt;2

individual3&lt;TAB&gt;population1&lt;TAB&gt;2

individual4&lt;TAB&gt;population2&lt;TAB&gt;4

individual5&lt;TAB&gt;population2&lt;TAB&gt;4

individual6&lt;TAB&gt;population2&lt;TAB&gt;4

### Output files:

-- SFS_1D.pdf 1D SFS as barplots, one per population as defined in the pop_map 

-- SFS_2D.pdf 2D SFS as heatmaps, one per population as defined in the pop_map. There can be some issues with the color gradient when the number of sites is small.


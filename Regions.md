---
title: "Positive and negative regions"
author: "Pascal Wetzel"
date: "02 September, 2019"
output: 
  html_document: 
    keep_md: yes
    code_folding: hide
    toc: true
    highlight: haddock
---



## Load packages

Load all the packes which are necessary to run the code.


```r
library(BSgenome)
library(GenomicRanges)
library(genomation)
library(rtracklayer)
library(GenomicAlignments)
library(BSgenome.Hsapiens.UCSC.hg19)
```

## Load data

Load the genome, annotation, blacklist and P300 peak data.


```r
# The genome
genome <- BSgenome.Hsapiens.UCSC.hg19

# The annotation data
annotations <- readTranscriptFeatures("files/annotation.bed")

# The blacklist regions
blacklist <- readBed("files/blacklist.bed.gz")

# The IDR P300 peaks
narrowpeaks_hesc <- sort(readNarrowPeak("files/hesc/p300_narrowpeak_hesc.bed"))
narrowpeaks_gm12878 <- sort(readNarrowPeak("files/gm12878/p300_narrowpeak_gm12878.bed"))

# All unfiltered p300 peaks (just for testing)
allpeaks_hesc <- readNarrowPeak("files/hesc/all_peaks_hesc.regionPeak")
allpeaks_gm12878 <- readNarrowPeak("files/gm12878/all_peaks_gm12878.regionPeak")

# Set the region size
regionsize <- 500
```

## Positive regions {.tabset .tabset-fade .tabset-pills}

The function to build the set of putative enhancer regions.

1. Get the overlaps between the P300 peaks and the PCHiC/HiC data
2. Resize the overlaps to regionsize (500) and center them around the peak (details see function)
3. Filter out the regions that overlap a promoter


```r
enhancer_regions <- function(narrowpeaks, allpeaks, interactions, regionsize){
  # Get the overlaps of the p300 peaks and the interaction data
  overlap <- subsetByOverlaps(narrowpeaks, interactions)
  reduced_overlap <- reduce(overlap) # Just for testing
  all_overlap <- subsetByOverlaps(allpeaks, interactions) # Just for testing
  
  # Resize the overlaps to <regionsize> centered around the peak
  # 1. shift the regions so that the peak is at the start of a region
  # 2. resize the regions to <regionsize>
  # 3. shift the regions back by half of <regionsize> to center the regions around the peak
  resized_overlap <- shift(resize(shift(overlap, overlap$peak), regionsize, fix = "start"), (-regionsize/2))
  
  # Filter out the regions which overlap a promoter
  resized_overlap <- subsetByOverlaps(resized_overlap, annotations$promoters, invert = TRUE)
  
  return(resized_overlap)
}
```

### HiC data

Load the results of the HiC data (https://www.cs.huji.ac.il/~tommy/PSYCHIC/) and Call the function to get the putative enhancer regions based on the HiC data (just for testing).


```r
# Load the data
HiC_interactions_hesc <- import.bed("files/hesc/HiC_enhancer_hesc.bed")
HiC_interactions_gm12878 <- import.bed("files/gm12878/HiC_enhancer_GM12878.bed")
# Use the function
HiC_results_hesc <- enhancer_regions(narrowpeaks_hesc, allpeaks_hesc, HiC_interactions_hesc, regionsize)
HiC_results_gm12878 <- enhancer_regions(narrowpeaks_gm12878, allpeaks_gm12878, HiC_interactions_gm12878, regionsize)
```

### PCHiC data

Use the data from the promoter cature HiC (PCHiC): HumanESC (https://www.ncbi.nlm.nih.gov/pmc/articles/PMC5407860/) and GM12878 (http://promoter.bx.psu.edu/hi-c/chic.php).


```r
# Load hESC PCHiC data
PCHiC_hesc <- read.csv("files/hesc/PCHiC_hesc.txt", sep = "\t", header = TRUE)
PCHiC_hesc <- subset(PCHiC_hesc, NEConly == FALSE, c(PIR_chr, PIR_start, PIR_end))
PCHiC_interactions_hesc <- GRanges(seqnames = PCHiC_hesc$PIR_chr,
                                   ranges = IRanges(start = PCHiC_hesc$PIR_start, end = PCHiC_hesc$PIR_end))
# Load GM12878 PCHiC data
PCHiC_gm12878 <- read.csv("files/gm12878/PCHiC_gm12878.txt", header = TRUE, sep = "\t")
PCHiC_interactions_gm12878 <- GRanges(seqnames = PCHiC_gm12878$chr,
                                      ranges = IRanges(start = PCHiC_gm12878$start, end = PCHiC_gm12878$end))

# Call the function to get the putative enhancer regions based on the PCHiC data
PCHiC_results_hesc <- enhancer_regions(narrowpeaks_hesc, allpeaks_hesc, PCHiC_interactions_hesc, regionsize)
PCHiC_results_gm12878 <- enhancer_regions(narrowpeaks_gm12878, allpeaks_gm12878, PCHiC_interactions_gm12878, regionsize)
```

### Combined data

Combine the promoter capture Hi-C data witht the other HiC data and call the function to get the putative enhancer regions based on the HiC data and the PCHiC data (just for testing).


```r
# Combine the data
union_interactions_hesc <- union(HiC_interactions_hesc, PCHiC_interactions_hesc)
union_interactions_gm12878 <- union(HiC_interactions_gm12878, PCHiC_interactions_gm12878)
# Use the function
union_results_hesc <- enhancer_regions(narrowpeaks_hesc, allpeaks_hesc, union_interactions_hesc, regionsize)
union_results_gm12878 <- enhancer_regions(narrowpeaks_gm12878, allpeaks_gm12878, union_interactions_gm12878, regionsize)
```

## Negative regions

The function to build the set of negative regions.

1. Get the flanking regions of the positive set (details see function)
2. Check wether some regions are out of range
3. Filter out flanking regions that overlap with the P300 peaks or blacklist regions
4. Resize the set of regions  to regions of length regionsize (500)
5. Filter out regions that overlap with the positive set


```r
negative_regions <- function(p300_peaks, positive_set, regionsize, blacklist, genome){
  # Get the flanking regions of the filtered p300 peaks
  # Start flanks: Shift the regions -500bp and take the flanking region of length <regionsize> at the start
  # End flanks: Shift the regions 500bp and take the flanking region of length <regionsize> at the end
  start_flanks <- flank(shift(p300_peaks, -500), regionsize, start = TRUE)
  end_flanks <- flank(shift(p300_peaks, 500), regionsize, start = FALSE)
  
  # check wether some regions are out of range (1 - length of the sequences)
  start_flanks <- restrict(start_flanks, start = 1)
  end_flanks <- restrict(end_flanks, end = seqlengths(genome)[seqlevels(end_flanks)])
  
  # filter out flanking regions that overlap with the filtered p300 peaks or blacklist regions
  # and combine the start flanks and the end flanks
  negative_regions <- union(subsetByOverlaps(start_flanks, union(p300_peaks, blacklist), invert = TRUE),
                            subsetByOverlaps(end_flanks, union(p300_peaks, blacklist), invert = TRUE))
  
  # Resize the set of regions to regions of length <regionsize>
  negative_regions <- resize(negative_regions, regionsize, fix = "center")
  
  # Filter out the regions that overlap the positive set
  negative_regions <- subsetByOverlaps(negative_regions, positive_set, invert = TRUE)
  return(negative_regions)
}
```

Build a union of manually filtered P300 peaks from all replicates and blacklist regions (just for testing on GM12878).


```r
# Load all unfiltered p300 peaks for both replicates of GM12878
peaks_replicate1 <- readNarrowPeak("files/gm12878/raw_p300_peaks_replicate1.bed.gz")
peaks_replicate2 <- readNarrowPeak("files/gm12878/raw_p300_peaks_replicate2.bed.gz")
peaks_replicate12 <- readNarrowPeak("files/gm12878/raw_p300_peaks_replicate12.bed.gz")

# Filter all peaks for -log10(qvaule) > 1.30103 (qvalue > 0.05)
filtered_peaks_replicate1 <- peaks_replicate1[elementMetadata(peaks_replicate1)[,5] > 1.30103]
filtered_peaks_replicate2 <- peaks_replicate2[elementMetadata(peaks_replicate2)[,5] > 1.30103]
filtered_peaks_replicate12 <- peaks_replicate12[elementMetadata(peaks_replicate12)[,5] > 1.30103]

# Build a union of all the filtered peaks
filtered_peaks_union <- union(filtered_peaks_replicate1, filtered_peaks_replicate2)
filtered_peaks_union <- union(filtered_peaks_union, filtered_peaks_replicate12)

# Concatenate the blacklist regions with the list of filtered peaks
filtered_peaks_union <- union(filtered_peaks_union, blacklist)
```

Call the function to bulid the negative sets. The negative regions sets based on the idr peaks don't include flanking regions of blacklist regions and only uses flanking regions of p300 peaks but they use the blacklist regions as a filter in the end. This avoids getting regions on chrY or chrM in the negative set.


```r
# The negative regions based on the manually filtered peaks of both replicates (just for testing on GM12878)
filtered_peaks_negative_regions_gm12878 <- negative_regions(filtered_peaks_union, PCHiC_results_gm12878, regionsize, blacklist, genome)

# The negative regions based on the idr peaks
idr_negative_regions_hesc <- negative_regions(narrowpeaks_hesc, PCHiC_results_hesc, regionsize, blacklist, genome)
idr_negative_regions_gm12878 <- negative_regions(narrowpeaks_gm12878, PCHiC_results_gm12878, regionsize, blacklist, genome)
```

## Annotation {.tabset .tabset-fade .tabset-pills}

The annotations for the negative and positive region set. The positive region set should not have any promoter regions. The negative region set should have a mix of intron, exon and intergenic regions.

### Negative region sets

The annotation for the self filtered GM12878 negative region set.


```r
negative_annotation_results_gm12878 <- annotateWithGeneParts(filtered_peaks_negative_regions_gm12878, annotations)
negative_annotation_results_gm12878 # Just for testing
```

```
##   promoter       exon     intron intergenic 
##      16.91      11.73      61.44      31.96 
##   promoter       exon     intron intergenic 
##      16.91       5.38      45.75      31.96 
## promoter     exon   intron 
##     9.84     1.21     4.72 
##    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
##       0    2720   13073   29427   34706 1418163
```

The annotation for the idr based hESC negative region set.


```r
idr_negative_annotation_results_hesc <- annotateWithGeneParts(idr_negative_regions_hesc, annotations)
idr_negative_annotation_results_hesc
```

```
##   promoter       exon     intron intergenic 
##      39.55      18.47      58.24      27.28 
##   promoter       exon     intron intergenic 
##      39.55       4.88      28.29      27.28 
## promoter     exon   intron 
##    18.91     1.61     5.06 
##    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
##       0     607    3482   21239   21969  852305
```

The annotation for the idr based GM12878 negative region set.


```r
idr_negative_annotation_results_gm12878 <- annotateWithGeneParts(idr_negative_regions_gm12878, annotations)
idr_negative_annotation_results_gm12878
```

```
##   promoter       exon     intron intergenic 
##      19.28      12.37      63.04      29.74 
##   promoter       exon     intron intergenic 
##      19.28       5.42      45.56      29.74 
## promoter     exon   intron 
##    12.52     1.40     5.41 
##    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
##       0    2078   11592   26920   32182  880491
```

### Positive region sets

The annotation for the positive hESC region set.


```r
positive_annotation_result_hesc <- annotateWithGeneParts(PCHiC_results_hesc, annotations)
positive_annotation_result_hesc
```

```
##   promoter       exon     intron intergenic 
##       0.00      11.17      48.76      47.57 
##   promoter       exon     intron intergenic 
##       0.00      11.17      41.25      47.57 
## promoter     exon   intron 
##     0.00     0.07     0.41 
##    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
##    1005    6078   14627   25331   29960  275803
```

The annotation for the positive GM12878 region set.


```r
positive_annotation_result_gm12878 <- annotateWithGeneParts(PCHiC_results_gm12878, annotations)
positive_annotation_result_gm12878
```

```
##   promoter       exon     intron intergenic 
##       0.00       6.85      62.63      35.75 
##   promoter       exon     intron intergenic 
##       0.00       6.85      57.40      35.75 
## promoter     exon   intron 
##     0.00     0.31     2.68 
##    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
##    1002    8361   19327   30811   39432  467104
```

## Build the output bed files

Create one bed file for the positive regions of each cell line.


```r
positive_df_hesc <- data.frame(seqnames=seqnames(PCHiC_results_hesc),
                               starts=start(PCHiC_results_hesc)-1,
                               ends=end(PCHiC_results_hesc),
                               names=c(rep(".", length(PCHiC_results_hesc))),
                               scores=c(rep(".", length(PCHiC_results_hesc))),
                               strands=strand(PCHiC_results_hesc))

write.table(positive_df_hesc, file="positive_regions_hesc.bed", quote=FALSE, sep="\t",
            row.names=FALSE, col.names=FALSE)

positive_df_gm12878 <- data.frame(seqnames=seqnames(PCHiC_results_gm12878),
                          starts=start(PCHiC_results_gm12878)-1,
                          ends=end(PCHiC_results_gm12878),
                          names=c(rep(".", length(PCHiC_results_gm12878))),
                          scores=c(rep(".", length(PCHiC_results_gm12878))),
                          strands=strand(PCHiC_results_gm12878))

write.table(positive_df_gm12878, file="positive_regions_gm12878.bed", quote=FALSE, sep="\t",
            row.names=FALSE, col.names=FALSE)
```

Create one bed file for the negative region of each cell line.


```r
negative_df_hesc <- data.frame(seqnames=seqnames(idr_negative_regions_hesc),
                               starts=start(idr_negative_regions_hesc)-1,
                               ends=end(idr_negative_regions_hesc),
                               names=c(rep(".", length(idr_negative_regions_hesc))),
                               scores=c(rep(".", length(idr_negative_regions_hesc))),
                               strands=strand(idr_negative_regions_hesc))

write.table(negative_df_hesc, file="negative_regions_hesc.bed", quote=FALSE, sep="\t",
            row.names=FALSE, col.names=FALSE)

negative_df_gm12878 <- data.frame(seqnames=seqnames(idr_negative_regions_gm12878),
                          starts=start(idr_negative_regions_gm12878)-1,
                          ends=end(idr_negative_regions_gm12878),
                          names=c(rep(".", length(idr_negative_regions_gm12878))),
                          scores=c(rep(".", length(idr_negative_regions_gm12878))),
                          strands=strand(idr_negative_regions_gm12878))

write.table(negative_df_gm12878, file="negative_regions_gm12878.bed", quote=FALSE, sep="\t",
            row.names=FALSE, col.names=FALSE)
```



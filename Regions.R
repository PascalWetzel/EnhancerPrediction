# Load packages
library(BSgenome)
library(GenomicRanges)
library(genomation)
library(rtracklayer)
library(GenomicAlignments)

##########

# Load the genome with BSgenome
library(BSgenome.Hsapiens.UCSC.hg19)
genome <- BSgenome.Hsapiens.UCSC.hg19
# The genome
Hsapiens

# Load the annotation data
annotations <- readTranscriptFeatures("files/annotation.bed")

# Load the blacklist regions
blacklist <- readBed("files/blacklist.bed.gz")

# Load the IDR P300 peaks
narrowpeaks_hesc <- sort(readNarrowPeak("files/hesc/p300_narrowpeak_hesc.bed"))
narrowpeaks_hesc
narrowpeaks_gm12878 <- sort(readNarrowPeak("files/gm12878/p300_narrowpeak_gm12878.bed"))
narrowpeaks_gm12878
# Load all unfiltered p300 peaks (just for testing)
allpeaks_hesc <- readNarrowPeak("files/hesc/all_peaks_hesc.regionPeak")
allpeaks_gm12878 <- readNarrowPeak("files/gm12878/all_peaks_gm12878.regionPeak")

# Set the region size
regionsize <- 500

##########

# Function to build the putative enhancer regions based on the HiC data / PCHiC data / both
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

##########

# Load the results of the HiC data
# https://www.cs.huji.ac.il/~tommy/PSYCHIC/
HiC_interactions_hesc <- import.bed("files/hesc/HiC_enhancer_hesc.bed")
HiC_interactions_gm12878 <- import.bed("files/gm12878/HiC_enhancer_GM12878.bed")

# Call the function to get the putative enhancer regions based on the HiC data
HiC_results_hesc <- enhancer_regions(narrowpeaks_hesc, allpeaks_hesc, HiC_interactions_hesc, regionsize)
HiC_results_gm12878 <- enhancer_regions(narrowpeaks_gm12878, allpeaks_gm12878, HiC_interactions_gm12878, regionsize)

# Use the data from the links (PCHiC)
# humanESC (https://www.ncbi.nlm.nih.gov/pmc/articles/PMC5407860/)
# GM12878 (http://promoter.bx.psu.edu/hi-c/chic.php)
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

# Combine the promoter capture Hi-C data witht the other HiC data
union_interactions_hesc <- union(HiC_interactions_hesc, PCHiC_interactions_hesc)
union_interactions_gm12878 <- union(HiC_interactions_gm12878, PCHiC_interactions_gm12878)

# Call the function to get the putative enhancer regions based on the HiC data and the PCHiC data
union_results_hesc <- enhancer_regions(narrowpeaks_hesc, allpeaks_hesc, union_interactions_hesc, regionsize)
union_results_gm12878 <- enhancer_regions(narrowpeaks_gm12878, allpeaks_gm12878, union_interactions_gm12878, regionsize)

##########

# Function to build the negative set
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

##########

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

# Concatenate the blacklist regions with the list of filtered peaks (just fo testing on GM12878)
filtered_peaks_union <- union(filtered_peaks_union, blacklist)

# Call the function to bulid the negative sets
# The negative regions sets based on the idr peaks don't include flanking regions of blacklist regions
# and only uses flanking regions of p300 peaks
# but they use the blacklist regions as a filter in the end
# this avoids getting regions on chrY or chrM in the negative sets

# The negative regions based on the manually filtered peaks of both replicates (GM12878)
filtered_peaks_negative_regions_gm12878 <- negative_regions(filtered_peaks_union, PCHiC_results_gm12878, regionsize, blacklist, genome)

# The negative regions based on the idr peaks
idr_negative_regions_hesc <- negative_regions(narrowpeaks_hesc, PCHiC_results_hesc,regionsize, blacklist, genome)
idr_negative_regions_gm12878 <- negative_regions(narrowpeaks_gm12878, PCHiC_results_gm12878,regionsize, blacklist, genome)

##########

# Check the annotation for the negative region sets
negative_annotation_results_gm12878 <- annotateWithGeneParts(filtered_peaks_negative_regions_gm12878, annotations)
negative_annotation_results_gm12878

idr_negative_annotation_results_hesc <- annotateWithGeneParts(idr_negative_regions_hesc, annotations)
idr_negative_annotation_results_hesc
idr_negative_annotation_results_gm12878 <- annotateWithGeneParts(idr_negative_regions_gm12878, annotations)
idr_negative_annotation_results_gm12878

#check the annotation for the positive region sets
positive_annotation_result_hesc <- annotateWithGeneParts(PCHiC_results_hesc, annotations)
positive_annotation_result_hesc
positive_annotation_result_gm12878 <- annotateWithGeneParts(PCHiC_results_gm12878, annotations)
positive_annotation_result_gm12878

##########

# Create one bed file for the positive regions of each cell line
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

# Create one bed file for the negative region of each cell line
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

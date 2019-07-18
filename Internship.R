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
narrowpeaks_hesc <- readNarrowPeak("files/hesc/p300_narrowpeak_hesc.bed")
narrowpeaks_hesc
narrowpeaks_gm12878 <- readNarrowPeak("files/gm12878/p300_narrowpeak_gm12878.bed")
narrowpeaks_gm12878
# Load all unfiltered p300 peaks
allpeaks_hesc <- readNarrowPeak("files/hesc/all_peaks_hesc.regionPeak")
allpeaks_gm12878 <- readNarrowPeak("files/gm12878/all_peaks_gm12878.regionPeak")

##########

# Load the results of the HiC data
# https://www.cs.huji.ac.il/~tommy/PSYCHIC/
interactions_hesc <- import.bed("files/hesc/HiC_enhancer_hesc.bed")
interactions_hesc
interactions_gm12878 <- import.bed("files/gm12878/HiC_enhancer_GM12878.bed")
interactions_gm12878

# Get the overlaps of the p300 peaks and the HiC data
# hESC
overlap_hesc <- subsetByOverlaps(narrowpeaks_hesc, interactions_hesc)
overlap_hesc
reduced_overlap_hesc <- reduce(overlap_hesc)
reduced_overlap_hesc
all_overlap_hesc <- subsetByOverlaps(allpeaks_hesc, interactions_hesc)
all_overlap_hesc
# GM12878
overlap_gm12878 <- subsetByOverlaps(narrowpeaks_gm12878, interactions_gm12878)
overlap_gm12878
reduced_overlap_gm12878 <- reduce(overlap_gm12878)
reduced_overlap_gm12878
all_overlap_gm12878 <- subsetByOverlaps(allpeaks_gm12878, interactions_gm12878)
all_overlap_gm12878

# Resize the overlaps to 500bp
resized_overlap_hesc <- resize(overlap_hesc, 500, fix = "center")
resized_overlap_gm12878 <- resize(overlap_gm12878, 500, fix = "center")
resized_reduced_overlap_hesc <- resize(reduced_overlap_hesc, 500, fix = "center")
resized_reduced_overlap_gm12878 <- resize(reduced_overlap_gm12878, 500, fix = "center")

##########

# Use the data from the links (PCHiC)
# Load hESC PCHiC data
PCHiC_hesc <- read.csv("files/hesc/PCHiC_hesc.txt", sep = "\t", header = TRUE)
PCHiC_hesc <- subset(PCHiC_hesc, NEConly == FALSE, c(PIR_chr, PIR_start, PIR_end))
PCHiC_interactions_hesc <- GRanges(seqnames = PCHiC_hesc$PIR_chr,
                     ranges = IRanges(start = PCHiC_hesc$PIR_start, end = PCHiC_hesc$PIR_end))
PCHiC_interactions_hesc

# hESC overlaps based on PCHiC data
PCHiC_overlap_hesc <- subsetByOverlaps(narrowpeaks_hesc, PCHiC_interactions_hesc)
PCHiC_overlap_hesc
reduced_PCHiC_overlap_hesc <- reduce(PCHiC_overlap_hesc)
reduced_PCHiC_overlap_hesc
all_PCHiC_overlap_hesc <- subsetByOverlaps(allpeaks_hesc, PCHiC_interactions_hesc)
all_PCHiC_overlap_hesc

# Load GM12878 PCHiC data
PCHiC_gm12878 <- read.csv("files/gm12878/PCHiC_gm12878.txt", header = TRUE, sep = "\t")
PCHiC_interactions_gm12878 <- GRanges(seqnames = PCHiC_gm12878$chr,
                                      ranges = IRanges(start = PCHiC_gm12878$start, end = PCHiC_gm12878$end))
PCHiC_interactions_gm12878

# GM12878 overlaps based on PCHiC data
PCHiC_overlap_gm12878 <- subsetByOverlaps(narrowpeaks_gm12878, PCHiC_interactions_gm12878)
PCHiC_overlap_gm12878
reduced_PCHiC_overlap_gm12878 <- reduce(PCHiC_overlap_gm12878)
reduced_PCHiC_overlap_gm12878
all_PCHiC_overlap_gm12878 <- subsetByOverlaps(allpeaks_gm12878, PCHiC_interactions_gm12878)
all_PCHiC_overlap_gm12878

# Resize the overlaps to 500bp
resized_PCHiC_overlap_hesc <- resize(PCHiC_overlap_hesc, 500, fix = "center")
resized_PCHiC_overlap_gm12878 <- resize(PCHiC_overlap_gm12878, 500, fix = "center")
resized_reduced_PCHiC_overlap_hesc <- resize(reduced_PCHiC_overlap_hesc, 500, fix = "center")
resized_reduced_PCHiC_overlap_gm12878 <- resize(reduced_PCHiC_overlap_gm12878, 500, fix = "center")

# Filter out the regions which overlap a promoter (currently only for gm12878)
resized_PCHiC_overlap_gm12878 <- subsetByOverlaps(resized_PCHiC_overlap_gm12878, annotations$promoters, invert = TRUE)
resized_reduced_PCHiC_overlap_gm12878 <- subsetByOverlaps(resized_reduced_PCHiC_overlap_gm12878,
                                                          annotations$promoters, invert = TRUE)

##########

# Combine the promoter capture Hi-C data witht the other HiC data
union_interactions_hesc <- union(interactions_hesc, PCHiC_interactions_hesc)
union_interactions_hesc
union_interactions_gm12878 <- union(interactions_gm12878, PCHiC_interactions_gm12878)
union_interactions_gm12878

# overlaps for the union of PCHiC and HiC data
# hESC
union_overlap_hesc <- subsetByOverlaps(narrowpeaks_hesc, union_interactions_hesc)
union_overlap_hesc
reduced_union_overlap_hesc <- reduce(union_overlap_hesc)
reduced_union_overlap_hesc
all_union_overlap_hesc <- subsetByOverlaps(allpeaks_hesc, union_interactions_hesc)
all_union_overlap_hesc
# GM12878
union_overlap_gm12878 <- subsetByOverlaps(narrowpeaks_gm12878, union_interactions_gm12878)
union_overlap_gm12878
reduced_union_overlap_gm12878 <- reduce(union_overlap_gm12878)
reduced_union_overlap_gm12878
all_union_overlap_gm12878 <- subsetByOverlaps(allpeaks_gm12878, union_interactions_gm12878)
all_union_overlap_gm12878

# Resize the overlaps to 500bp
resized_union_overlap_hesc <- resize(union_overlap_hesc, 500, fix = "center")
resized_union_overlap_gm12878 <- resize(union_overlap_gm12878, 500, fix = "center")
resized_reduced_union_overlap_hesc <- resize(reduced_union_overlap_hesc, 500, fix = "center")
resized_reduced_union_overlap_gm12878 <- resize(reduced_union_overlap_gm12878, 500, fix = "center")

##########

# Build the negative set (currently only for GM12878)
# Load all unfiltered p300 peaks for both replicates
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
# The alternative idr negative regions set doesn?t include flanking regions of blacklist regions
# but it uses the blacklist regions as a filter in the end
# this avoids getting regions on chrY or chrM in the negative set 
filtered_peaks_union <- union(filtered_peaks_union, blacklist)
filtered_peaks_union

idr_peaks <- union(narrowpeaks_gm12878, blacklist)
idr_peaks

# Shift the regions 500bp and get the 500bp flanking regions
start_flanks <- flank(IRanges::shift(filtered_peaks_union, -500), 500, start = TRUE)
end_flanks <- flank(IRanges::shift(filtered_peaks_union, 500), 500, start = FALSE)

start_idr_flanks <- flank(IRanges::shift(idr_peaks, -500), 500, start = TRUE)
end_idr_flanks <-  flank(IRanges::shift(idr_peaks, 500), 500, start = FALSE)

alternative_start_idr_flanks <- flank(IRanges::shift(narrowpeaks_gm12878, -500), 500, start = TRUE)
alternative_end_idr_flanks <-  flank(IRanges::shift(narrowpeaks_gm12878, 500), 500, start = FALSE)

# check wether some regions are out of range
start_flanks <- restrict(start_flanks, start = 1)
end_flanks <- restrict(end_flanks, end = seqlengths(Hsapiens)[seqlevels(end_flanks)])

start_idr_flanks <- restrict(start_idr_flanks, start = 1)
end_idr_flanks <- restrict(end_idr_flanks, end = seqlengths(Hsapiens)[seqlevels(end_idr_flanks)])

alternative_start_idr_flanks <- restrict(alternative_start_idr_flanks, start = 1)
alternative_end_idr_flanks <- restrict(alternative_end_idr_flanks,
                                       end = seqlengths(Hsapiens)[seqlevels(alternative_end_idr_flanks)])

# filter for flanking regions that don?t overlap with the filtered p300 peaks and combine both sets
negative_regions <- union(subsetByOverlaps(start_flanks, filtered_peaks_union, invert = TRUE),
                          subsetByOverlaps(end_flanks, filtered_peaks_union, invert = TRUE))


idr_negative_regions <- union(subsetByOverlaps(start_idr_flanks, idr_peaks, invert = TRUE),
                              subsetByOverlaps(end_idr_flanks, idr_peaks, invert = TRUE))

alternative_idr_negative_regions <- union(subsetByOverlaps(alternative_start_idr_flanks, idr_peaks, invert = TRUE),
                              subsetByOverlaps(alternative_end_idr_flanks, idr_peaks, invert = TRUE))

# Resize the final set of regions to 500bp regions
negative_regions <- resize(negative_regions, 500, fix = "center")
negative_regions

idr_negative_regions <- resize(idr_negative_regions, 500, fix = "center")
idr_negative_regions

alternative_idr_negative_regions <- resize(alternative_idr_negative_regions, 500, fix = "center")
alternative_idr_negative_regions

##########

# Check the annotation for the negative regions
annotation_results <- annotateWithGeneParts(negative_regions, annotations)
annotation_results

idr_annotation_results <- annotateWithGeneParts(idr_negative_regions, annotations)
idr_annotation_results

alternative_idr_annotation_results <- annotateWithGeneParts(alternative_idr_negative_regions, annotations)
alternative_idr_annotation_results

#check the annotation for the positive set
positive_annotation_result <- annotateWithGeneParts(resized_reduced_PCHiC_overlap_gm12878, annotations)
positive_annotation_result

# Create one bed file for the positive regions and one bed file for the negative regions
positive_df <- data.frame(seqnames=seqnames(resized_reduced_PCHiC_overlap_gm12878),
                 starts=start(resized_reduced_PCHiC_overlap_gm12878)-1,
                 ends=end(resized_reduced_PCHiC_overlap_gm12878),
                 names=c(rep(".", length(resized_reduced_PCHiC_overlap_gm12878))),
                 scores=c(rep(".", length(resized_reduced_PCHiC_overlap_gm12878))),
                 strands=strand(resized_reduced_PCHiC_overlap_gm12878))

write.table(positive_df, file="positive_regions.bed", quote=FALSE, sep="\t", row.names=FALSE, col.names=FALSE)

negative_df <- data.frame(seqnames=seqnames(alternative_idr_negative_regions),
                          starts=start(alternative_idr_negative_regions)-1,
                          ends=end(alternative_idr_negative_regions),
                          names=c(rep(".", length(alternative_idr_negative_regions))),
                          scores=c(rep(".", length(alternative_idr_negative_regions))),
                          strands=strand(alternative_idr_negative_regions))

write.table(negative_df, file="negative_regions.bed", quote=FALSE, sep="\t", row.names=FALSE, col.names=FALSE)

# for testing only
positive_gr <- resized_reduced_PCHiC_overlap_gm12878
negative_gr <- alternative_idr_negative_regions

##########

# The function to get the (di-/tri-)nucliotidefrequency
freq <- function(genome, positive_regions, negative_regions){
  # Get the subsequences from the GRanges objects
  positive_sequences <- getSeq(genome, positive_regions)
  negative_sequences <- getSeq(genome, negative_regions)
  # Nucleotidefrequency
  positive_mo <- alphabetFrequency(positive_sequences, baseOnly = TRUE, as.prob = TRUE)
  negative_mo <- alphabetFrequency(negative_sequences, baseOnly = TRUE, as.prob = TRUE)
  # Dinucleotidefrequency
  positive_di <- dinucleotideFrequency(positive_sequences, as.prob = TRUE)
  negative_di <- dinucleotideFrequency(negative_sequences, as.prob = TRUE)
  # Trinucleotidefrequency
  positive_tri <- trinucleotideFrequency(positive_sequences, as.prob = TRUE)
  negative_tri <- trinucleotideFrequency(negative_sequences, as.prob = TRUE)
  # Combine all frequencies to one table
  positve_moditri <- cbind(positive_mo, positive_di, positive_tri)
  negative_moditri <- cbind(negative_mo, negative_di, negative_tri)
  moditri <- rbind(positve_moditri, negative_moditri)
  # Add a annotation column
  moditri <- cbind(Annotation = c(rep(0,length(positive_regions)), rep(1,length(negative_regions))), moditri)
  # Add locations
  moditri <- cbind(End = c(end(positive_regions), end(negative_regions)), moditri)
  moditri <- cbind(Start = c(start(positive_regions), start(negative_regions)), moditri)
  moditri <- cbind(Seqnames = c(as.character(seqnames(positive_regions)),
                                as.character(seqnames(negative_regions))), moditri)
  # Return the finale frequencies
  return(moditri)
}

# Call the function with the genome and the GRanges object
nucleotidefreq <- freq(genome, positive_gr, negative_gr)

# Write the result to a file
write.table(nucleotidefreq, file = "nucleotidefreq.txt", quote = FALSE, sep = "\t", row.names = FALSE, col.names = TRUE)

##########

# Function to get signal from bam or bigwig
signal <- function(filepath1, positive_regions, negative_regions, filepath2, strandspecific=FALSE, covNA = FALSE){
  # Only signal from one strand (bam or bigwig)
  if(strandspecific == FALSE){
    positivematrix <- ScoreMatrix(filepath1, positive_regions, strand.aware = TRUE, is.noCovNA = covNA)
    negativematrix <- ScoreMatrix(filepath1, negative_regions, strand.aware = TRUE, is.noCovNA = covNA)
    positivesignals <- rowMeans(positivematrix)
    negativesignals <- rowMeans(negativematrix)
    signals <- c(positivesignals, negativesignals)
    # Add a annotation column
    signals <- cbind(Annotation = c(rep(0,length(positive_regions)), rep(1,length(negative_regions))), signals)
    # Add locations
    signals <- cbind(End = c(end(positive_regions), end(negative_regions)), signals)
    signals <- cbind(Start = c(start(positive_regions), start(negative_regions)), signals)
    signals <- cbind(Seqnames = c(as.character(seqnames(positive_regions)),
                                  as.character(seqnames(negative_regions))), signals)
    
    return(signals)
  }
  # Strandspecific (signal from both strands)
  else if(strandspecific == TRUE){
    # Only one bam file for both strands
    if(missing(filepath2)){
      # Plusstrand
      positiveplusmatrix <- ScoreMatrix(filepath1, positive_regions, strand.aware = TRUE,
                                        param = ScanBamParam(isMinusStrand = FALSE))
      negativeplusmatrix <- ScoreMatrix(filepath1, negative_regions, strand.aware = TRUE,
                                        param = ScanBamParam(isMinusStrand = FALSE))
      positiveplussignals <- rowMeans(positiveplusmatrix)
      negativeplussignals <- rowMeans(negativeplusmatrix)
      plussignal <- c(positiveplussignals, negativeplussignals)
      # Minusstrand
      positiveminusmatrix <- ScoreMatrix(filepath1, positive_regions, strand.aware = TRUE,
                                         param = ScanBamParam(isMinusStrand = TRUE))
      negativeminusmatrix <- ScoreMatrix(filepath1, negative_regions, strand.aware = TRUE,
                                         param = ScanBamParam(isMinusStrand = TRUE))
      positiveminussignals <- rowMeans(positiveminusmatrix)
      negativeminussignals <- rowMeans(negativeminusmatrix)
      minussignal <- c(positiveminussignals, negativeminussignals)
      # Combine the signal from both strands
      signals <- cbind(plussignal, minussignal)
      # Add a annotation column
      signals <- cbind(Annotation = c(rep(0,length(positive_regions)), rep(1,length(negative_regions))), signals)
      # Add locations
      signals <- cbind(End = c(end(positive_regions), end(negative_regions)), signals)
      signals <- cbind(Start = c(start(positive_regions), start(negative_regions)), signals)
      signals <- cbind(Seqnames = c(as.character(seqnames(positive_regions)),
                                    as.character(seqnames(negative_regions))), signals)
      return(signals)
    }
    # One bigwig file for each strand
    else{
      # Plusstrand
      positiveplusmatrix <- ScoreMatrix(filepath1, positive_regions, strand.aware = TRUE)
      negativeplusmatrix <- ScoreMatrix(filepath1, negative_regions, strand.aware = TRUE)
      positiveplussignals <- rowMeans(positiveplusmatrix)
      negativeplussignals <- rowMeans(negativeplusmatrix)
      plussignal <- c(positiveplussignals, negativeplussignals)
      # Minusstrand
      positiveminusmatrix <- ScoreMatrix(filepath2, positive_regions, strand.aware = TRUE)
      negativeminusmatrix <- ScoreMatrix(filepath2, negative_regions, strand.aware = TRUE)
      positiveminussignals <- rowMeans(positiveminusmatrix)
      negativeminussignals <- rowMeans(negativeminusmatrix)
      minussignal <- c(positiveminussignals, negativeminussignals)
      # Combine the signal from both strands
      signals <- cbind(plussignal, minussignal)
      # Add a annotation column
      signals <- cbind(Annotation = c(rep(0,length(positive_regions)), rep(1,length(negative_regions))), signals)
      # Add locations
      signals <- cbind(End = c(end(positive_regions), end(negative_regions)), signals)
      signals <- cbind(Start = c(start(positive_regions), start(negative_regions)), signals)
      signals <- cbind(Seqnames = c(as.character(seqnames(positive_regions)),
                                    as.character(seqnames(negative_regions))), signals)
      return(signals)
    }
  }
}

# List version of the function (maybe easier)
signallist <- function(filelist, gr){
  matrixlist <- ScoreMatrixList(filelist, gr, strand.aware = TRUE, unique = TRUE) # is.noCovNA = TRUE
  return(matrixlist)
}

##########

# Path to the files
bigwig <- "ENCFF440GZA.bigWig"
bam <- "ENCFF804NCH.bam"
plus <- "plus.bigwig"
minus <- "minus.bigwig"

##########

# Some tests for me
# First input is the signal file, second are the genomic regions, third obtional second signal file

# 1. test with one file
signals <- signal(filepath1 = bigwig, positive_regions = positive_gr, negative_regions = negative_gr)
write.table(signals, file = "signals.txt", quote = FALSE, sep = "\t", row.names = FALSE, col.names = TRUE)

# 2. test with two bigwig files
plusminus <- signal(plus, positive_regions = positive_gr, negative_regions = negative_gr, minus, strandspecific = TRUE)
write.table(plusminus, file = "plusminus.txt", quote = FALSE, sep = "\t", row.names = FALSE, col.names = TRUE)

# 3. test with filelist
#siglist <- signallist(c(bigwig, plus, minus), gr)
#siglist
#signalaverages <- sapply(siglist, function(matrix)rowMeans(matrix))
#signalaverages

# 4. test for WGBS
#wgbs <- import.bw("wgbs.bigWig", which = gr)
#wgbs
#mat <- ScoreMatrix("wgbs.bigWig", gr, strand.aware = TRUE, is.noCovNA = TRUE)
#rowMeans(mat)

# 5. test for bam file
# needs also the index file
# bamscore <- ScoreMatrix(bam, gr, type = "bam")

##########

# Probably not needed
# For bigwig
signalbigwig <- function(gr, bigwigfilePath, bigwigfilePath2){
  if(missing(bigwigfilePath2)){
    bigwig <- import.bw(bigwigfilePath, which = gr)
    return(bigwig)
  }
  else{
    bigwig <- import.bw(bigwigfilePath, which = gr)
    bigwig2 <- import.bw(bigwigfilePath2, which = gr)
    return(bigwig)
  }
}

# For bam
signalbam <- function(gr, bamfilePath){
  param <- ScanBamParam(which=gr)
  alns <- readGAlignments(bamfilePath, param = param)
  return(alns)
}

#chipseqbigwig <- signalbigwig(gr, bigwig)
#chipseqbigwig


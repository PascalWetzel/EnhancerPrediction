---
title: "Data construction"
author: "Pascal Wetzel"
date: "06 August, 2019"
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

Load the genome and the positive and negative regions of hESC and GM12878.


```r
genome <- BSgenome.Hsapiens.UCSC.hg19
positive_gr_hesc <- readBed("positive_regions_hesc.bed")
negative_gr_hesc <- readBed("negative_regions_hesc.bed")
positive_gr_gm12878 <- readBed("positive_regions_gm12878.bed")
negative_gr_gm12878 <- readBed("negative_regions_gm12878.bed")
```

## Nucleotidefrequency

The function to get the (di-/tri-)nucliotidefrequency.


```r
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
```

Call the function with the genome and the GRanges objects for the positive and negative regions. Write the results to a txt file.


```r
nucleotidefreq_hesc <- freq(genome, positive_gr_hesc, negative_gr_hesc)
nucleotidefreq_gm12878 <- freq(genome, positive_gr_gm12878, negative_gr_gm12878)

write.table(nucleotidefreq_hesc, file = "results/hesc/nucleotidefreq_hesc.txt", quote = FALSE, sep = "\t",
            row.names = FALSE, col.names = TRUE)
write.table(nucleotidefreq_gm12878, file = "results/gm12878/nucleotidefreq_gm12878.txt", quote = FALSE, sep = "\t",
            row.names = FALSE, col.names = TRUE)
```

## Signal from bam or bigWig files {.tabset .tabset-fade .tabset-pills}

The function to get the signal from bam or bigwig files (details see function).


```r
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
                                        param = ScanBamParam(flag = scanBamFlag(isMinusStrand = FALSE)))
      negativeplusmatrix <- ScoreMatrix(filepath1, negative_regions, strand.aware = TRUE,
                                        param = ScanBamParam(flag = scanBamFlag(isMinusStrand = FALSE)))
      positiveplussignals <- rowMeans(positiveplusmatrix)
      negativeplussignals <- rowMeans(negativeplusmatrix)
      plussignal <- c(positiveplussignals, negativeplussignals)
      # Minusstrand
      positiveminusmatrix <- ScoreMatrix(filepath1, positive_regions, strand.aware = TRUE,
                                         param = ScanBamParam(flag = scanBamFlag(isMinusStrand  =TRUE)))
      negativeminusmatrix <- ScoreMatrix(filepath1, negative_regions, strand.aware = TRUE,
                                         param = ScanBamParam(flag = scanBamFlag(isMinusStrand = TRUE)))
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
```

Use the function to get the signal from the different bigWig and bam files for both cell lines and write the result to a txt file.

### H3K27ac (non-strand-specific bigWig)


```r
H3K27ac_hesc <- signal("files/hesc/H3K27ac_hesc.bigWig", positive_gr_hesc, negative_gr_hesc)
H3K27ac_gm12878 <- signal("files/gm12878/H3K27ac_GM12878.bigWig", positive_gr_gm12878, negative_gr_gm12878)

write.table(H3K27ac_hesc, file = "results/hesc/H3K27ac_hesc.txt", quote = FALSE, sep = "\t",
            row.names = FALSE, col.names = TRUE)
write.table(H3K27ac_gm12878, file = "results/gm12878/H3K27ac_gm12878.txt", quote = FALSE, sep = "\t",
            row.names = FALSE, col.names = TRUE)
```

### H3K4me1(non-strand-specific bigWig)


```r
H3K4me1_hesc <- signal("files/hesc/H3K4me1_hesc.bigWig", positive_gr_hesc, negative_gr_hesc)
H3K4me1_gm12878 <- signal("files/gm12878/H3K4me1_GM12878.bigWig", positive_gr_gm12878, negative_gr_gm12878)

write.table(H3K4me1_hesc, file = "results/hesc/H3K4me1_hesc.txt", quote = FALSE, sep = "\t",
            row.names = FALSE, col.names = TRUE)
write.table(H3K4me1_gm12878, file = "results/gm12878/H3K4me1_gm12878.txt", quote = FALSE, sep = "\t",
            row.names = FALSE, col.names = TRUE)
```

### DNase-seq(non-strand-specific bigWig)


```r
DNase_seq_hesc <- signal("files/hesc/DNase-seq_hesc.bigWig", positive_gr_hesc, negative_gr_hesc)
DNase_seq_gm12878 <- signal("files/gm12878/DNase-seq_GM12878.bigWig", positive_gr_gm12878, negative_gr_gm12878)

write.table(DNase_seq_hesc, file = "results/hesc/DNase-seq_hesc.txt", quote = FALSE, sep = "\t",
            row.names = FALSE, col.names = TRUE)
write.table(DNase_seq_gm12878, file = "results/gm12878/DNase-seq_gm12878.txt", quote = FALSE, sep = "\t",
            row.names = FALSE, col.names = TRUE)
```

### WGBS (only hg38 available)

### CAGE (strand-specific bam)


```r
CAGE_hesc <- signal("files/hesc/CAGE_hesc.bam", positive_gr_hesc, negative_gr_hesc, strandspecific = TRUE)
CAGE_gm12878_1 <- signal("files/gm12878/CAGE_GM12878_1.bam", positive_gr_gm12878, negative_gr_gm12878, strandspecific = TRUE)
CAGE_gm12878_2 <- signal("files/gm12878/CAGE_GM12878_2.bam", positive_gr_gm12878, negative_gr_gm12878, strandspecific = TRUE)
# Build average of both isogenic replicates
CAGE_gm12878_1[,5] <- (as.numeric(CAGE_gm12878_1[,5]) + as.numeric(CAGE_gm12878_2[,5])) / 2
CAGE_gm12878_1[,6] <- (as.numeric(CAGE_gm12878_1[,6]) + as.numeric(CAGE_gm12878_2[,6])) / 2

write.table(CAGE_hesc, file = "results/hesc/CAGE_hesc.txt", quote = FALSE, sep = "\t",
            row.names = FALSE, col.names = TRUE)
write.table(CAGE_gm12878_1, file = "results/gm12878/CAGE_gm12878.txt", quote = FALSE, sep = "\t",
            row.names = FALSE, col.names = TRUE)
```

### GRO-seq(strand-specific bigWig)


```r
GRO_seq_hesc <- signal("files/hesc/GRO-seq_plus_hesc.bigWig", positive_gr_hesc, negative_gr_hesc,
                  "files/hesc/GRO-seq_minus_hesc.bigWig", strandspecific = TRUE)
GRO_seq_gm12878 <- signal("files/gm12878/GRO-seq_plus_GM12878.bigWig", positive_gr_gm12878, negative_gr_gm12878,
                  "files/gm12878/GRO-seq_minus_GM12878.bigWig", strandspecific = TRUE)

write.table(GRO_seq_hesc, file = "results/hesc/GRO-seq_hesc.txt", quote = FALSE, sep = "\t",
            row.names = FALSE, col.names = TRUE)
write.table(GRO_seq_gm12878, file = "results/gm12878/GRO-seq_gm12878.txt", quote = FALSE, sep = "\t",
            row.names = FALSE, col.names = TRUE)
```

### POLR2A(non-strand-specific bigWig)


```r
POLR2A_hesc <- signal("files/hesc/POLR2A_hesc.bigWig", positive_gr_hesc, negative_gr_hesc)
POLR2A_gm12878 <- signal("files/gm12878/POLR2A_GM12878.bigWig", positive_gr_gm12878, negative_gr_gm12878)

write.table(POLR2A_hesc, file = "results/hesc/POLR2A_hesc.txt", quote = FALSE, sep = "\t",
            row.names = FALSE, col.names = TRUE)
write.table(POLR2A_gm12878, file = "results/gm12878/POLR2A_gm12878.txt", quote = FALSE, sep = "\t",
            row.names = FALSE, col.names = TRUE)
```

### Total-RNA-seq (strand-specific bam)


```r
total_RNA_seq_hesc <- signal("files/hesc/total-RNA-seq_hesc.bam", positive_gr_hesc, negative_gr_hesc, strandspecific = TRUE)
total_RNA_seq_gm12878_3 <- signal("files/gm12878/total-RNA-seq_GM12878_3.bam", positive_gr_gm12878, negative_gr_gm12878,
                                  strandspecific = TRUE)
total_RNA_seq_gm12878_4 <- signal("files/gm12878/total-RNA-seq_GM12878_4.bam", positive_gr_gm12878, negative_gr_gm12878,
                                  strandspecific = TRUE)
# Build average of both isogenic replicates
total_RNA_seq_gm12878_3[,5] <- (as.numeric(total_RNA_seq_gm12878_3[,5]) + as.numeric(total_RNA_seq_gm12878_4[,5])) / 2
total_RNA_seq_gm12878_3[,6] <- (as.numeric(total_RNA_seq_gm12878_3[,6]) + as.numeric(total_RNA_seq_gm12878_4[,6])) / 2

write.table(total_RNA_seq_hesc, file = "results/hesc/total-RNA-seq_hesc.txt", quote = FALSE, sep = "\t",
            row.names = FALSE, col.names = TRUE)
write.table(total_RNA_seq_gm12878_3, file = "results/gm12878/total-RNA-seq_gm12878.txt", quote = FALSE, sep = "\t",
            row.names = FALSE, col.names = TRUE)
```

### RNA-seq(strand-specific bam)


```r
RNA_seq_hesc_1 <- signal("files/hesc/RNA-seq_hesc_1.bam", positive_gr_hesc, negative_gr_hesc, strandspecific = TRUE)
RNA_seq_hesc_2 <- signal("files/hesc/RNA-seq_hesc_2.bam", positive_gr_hesc, negative_gr_hesc, strandspecific = TRUE)
# Build average of both isogenic replicates
RNA_seq_hesc_1[,5] <- (as.numeric(RNA_seq_hesc_1[,5]) + as.numeric(RNA_seq_hesc_2[,5])) / 2
RNA_seq_hesc_1[,6] <- (as.numeric(RNA_seq_hesc_1[,6]) + as.numeric(RNA_seq_hesc_2[,6])) / 2
# Build average of both isogenic replicates
RNA_seq_gm12878_1 <- signal("files/gm12878/RNA-seq_GM12878_1.bam", positive_gr_gm12878, negative_gr_gm12878, strandspecific = TRUE)
RNA_seq_gm12878_2 <- signal("files/gm12878/RNA-seq_GM12878_2.bam", positive_gr_gm12878, negative_gr_gm12878, strandspecific = TRUE)
RNA_seq_gm12878_1[,5] <- (as.numeric(RNA_seq_gm12878_1[,5]) + as.numeric(RNA_seq_gm12878_2[,5])) / 2
RNA_seq_gm12878_1[,6] <- (as.numeric(RNA_seq_gm12878_1[,6]) + as.numeric(RNA_seq_gm12878_2[,6])) / 2

write.table(RNA_seq_hesc_1, file = "results/hesc/RNA-seq_hesc.txt", quote = FALSE, sep = "\t",
            row.names = FALSE, col.names = TRUE)
write.table(RNA_seq_gm12878_1, file = "results/gm12878/RNA-seq_gm12878.txt", quote = FALSE, sep = "\t",
            row.names = FALSE, col.names = TRUE)
```

List version of the signal function (maybe easier) but not useful rightnow.


```r
signallist <- function(filelist, gr){
  matrixlist <- ScoreMatrixList(filelist, gr, strand.aware = TRUE, unique = TRUE) # is.noCovNA = TRUE
  return(matrixlist)
}
```



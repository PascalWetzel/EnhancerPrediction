---
title: "Gradient boosting models"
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
library(caret)
library(pROC)
library(xgboost)
library(e1071)
library(DALEX)
library(ingredients)
```

## Load data

Load the data files for the different data types.


```r
# GM12878
nucleotidefreq <- read.csv("results/gm12878/nucleotidefreq_gm12878.txt", sep = "\t")
cage <- read.csv("results/gm12878/CAGE_gm12878.txt", sep = "\t")
dnase <- read.csv("results/gm12878/DNase-seq_gm12878.txt", sep = "\t")
groseq <- read.csv("results/gm12878/GRO-seq_gm12878.txt", sep = "\t")
h3k27ac <- read.csv("results/gm12878/H3K27ac_gm12878.txt", sep = "\t")
h3k4me1 <- read.csv("results/gm12878/H3K4me1_gm12878.txt", sep = "\t")
polr2a <- read.csv("results/gm12878/POLR2A_gm12878.txt", sep = "\t")
rnaseq <- read.csv("results/gm12878/RNA-seq_gm12878.txt", sep = "\t")
totalrnaseq <- read.csv("results/gm12878/total-RNA-seq_gm12878.txt", sep = "\t")

# hESC
nucleotidefreq_h <- read.csv("results/hesc/nucleotidefreq_hesc.txt", sep = "\t")
cage_h <- read.csv("results/hesc/CAGE_hesc.txt", sep = "\t")
dnase_h <- read.csv("results/hesc/DNase-seq_hesc.txt", sep = "\t")
groseq_h <- read.csv("results/hesc/GRO-seq_hesc.txt", sep = "\t")
h3k27ac_h <- read.csv("results/hesc/H3K27ac_hesc.txt", sep = "\t")
h3k4me1_h <- read.csv("results/hesc/H3K4me1_hesc.txt", sep = "\t")
polr2a_h <- read.csv("results/hesc/POLR2A_hesc.txt", sep = "\t")
rnaseq_h <- read.csv("results/hesc/RNA-seq_hesc.txt", sep = "\t")
totalrnaseq_h <- read.csv("results/hesc/total-RNA-seq_hesc.txt", sep = "\t")

# Set the random number seed for reproducibility
set.seed(3031)
```

## Functions for training

The function to split the data into training set and test set. Additionally a downsampled training set is produced. This avoids class imbalance by downsampling the negative set.


```r
traintest <- function(df, p = 0.8){
  # Build factor for annotation variable (if not already done)
  df$Annotation <- factor(df$Annotation)
  
  # Get indices for (p*100)% of the data set
  intrain <- createDataPartition(y = df$Annotation, p = p)[[1]]
  
  # Seperate test and training sets
  training <- df[intrain,]
  testing <- df[-intrain,]
  
  # Downsample the negative part of the training set to avoid class imbalance
  training_downsampled <- downSample(subset(training, select = -Annotation), training$Annotation,
                                     yname = "Annotation")

  # Return all 3 sets
  return(list(training, training_downsampled, testing))
}
```

A function to train a model based on gradient boosting.


```r
gradientboosting <- function(training){
  # 5-fold cross validation
  trctrl <- trainControl(method = "cv",number=5)
  
  # First three columns (location of the regions) and annotation column have to be excluded from training
  model <- train(x = subset(training, select = -c(1,2,3,Annotation)), y = training$Annotation,
                 method = "xgbTree", trControl=trctrl,
                 # paramters to try for tuning
                 tuneGrid = expand.grid(nrounds=c(200,500),
                                       eta=c(0.05,0.1),
                                       max_depth=c(4,6,8),
                                       gamma=0,
                                       colsample_bytree=1,
                                       subsample=c(1),
                                       min_child_weight=1),
                 nthread = 1)
  return(model)
}
```

## Models

1. Build models with different data types
2. Write the results of parameter tuning to a file.
3. Test the model on the test set
4. Test the model on the hESC set
5. Check the variable importance

### Full data model

A model based on all data.


```r
# Build the full GM12878 dataframe
df <- cbind(nucleotidefreq, cage$plussignal, cage$minussignal, dnase$signals, groseq$plussignal, groseq$minussignal, h3k27ac$signals,
            h3k4me1$signals, polr2a$signals, rnaseq$plussignal, rnaseq$minussignal, totalrnaseq$plussignal, totalrnaseq$minussignal)
df$Annotation <- factor(df$Annotation)

# Boxplot of kmers
boxplot(df[,5:89],outline=FALSE,col="cornflowerblue", main="kmers signals", xlab="kmers", ylab="Signals")
```

![](ml_files/figure-html/full dataframe-1.png)<!-- -->

```r
# Build the full hesc dataframe
df_h <- cbind(nucleotidefreq_h, cage_h$plussignal, cage_h$minussignal, dnase_h$signals, groseq_h$plussignal, groseq_h$minussignal,
              h3k27ac_h$signals, h3k4me1_h$signals, polr2a_h$signals, rnaseq_h$plussignal, rnaseq_h$minussignal,
              totalrnaseq_h$plussignal, totalrnaseq_h$minussignal)
df_h$Annotation <- factor(df_h$Annotation)
colnames(df_h) <- colnames(df) # Gm12878 and hESC dataframe must have the same colnames
```

Use the function to get the training set, the donwsampled training set and the test set.


```r
full_traintest <- traintest(df, 0.8)
full_training <- full_traintest[[1]]
full_downsampled_training <- full_traintest[[2]]
full_testing <- full_traintest[[3]]
```

Use the function to build the model with parameter tuning. One model based on the full training set and one model based on the downsampled training set.


```r
system.time(full_model <- gradientboosting(full_training))
```

```
##     user   system  elapsed 
## 3710.967    4.281 3714.569
```

```r
system.time(full_downsampled_model <- gradientboosting(full_downsampled_training))
```

```
##     user   system  elapsed 
## 2024.785    2.729 2027.592
```

The best parameters by cross-validation accuracy.


```r
full_model$bestTune
```

```
##   nrounds max_depth  eta gamma colsample_bytree min_child_weight subsample
## 4     500         6 0.05     0                1                1         1
```

```r
full_downsampled_model$bestTune
```

```
##   nrounds max_depth  eta gamma colsample_bytree min_child_weight subsample
## 4     500         6 0.05     0                1                1         1
```

Get the results from parameter tuning and write them to a file.


```r
# The results from parameter tuning
full_results <- full_model$results
full_downsampled_results <- full_downsampled_model$results

# Write the results to files
write.table(full_results, file = "results/full_results.txt", quote = FALSE, sep = "\t",
            row.names = TRUE, col.names = TRUE)
write.table(full_downsampled_results, file = "results/full_downsampled_results.txt", quote = FALSE, sep = "\t",
            row.names = TRUE, col.names = TRUE)
```

The results of the models on the test set.


```r
full_test_results <- predict(full_model, subset(full_testing, select = -Annotation))
full_test_results_confmatrix <- confusionMatrix(data = full_test_results, reference = full_testing$Annotation)
full_downsampled_test_results <- predict(full_downsampled_model, subset(full_testing, select = -Annotation))
full_downsampled_test_results_confmatrix <- confusionMatrix(data = full_downsampled_test_results, reference = full_testing$Annotation)
```

The results of the models on the hESC set.


```r
full_hESC_results <- predict(full_model, subset(df_h, select = -Annotation))
full_hESC_results_confmatrix <- confusionMatrix(data = full_hESC_results, reference = df_h$Annotation)
full_downsampled_hESC_results <- predict(full_downsampled_model, subset(df_h, select = -Annotation))
full_downsampled_hESC_results_confmatrix <- confusionMatrix(data = full_downsampled_hESC_results, reference = df_h$Annotation)
```

The variable importance for the models based on caret::varImp().


```r
full_varimp <- varImp(full_model)
full_varimp
```

```
## xgbTree variable importance
## 
##   only 20 most important variables shown (out of 97)
## 
##                         Overall
## dnase$signals           100.000
## CG                       10.676
## h3k4me1$signals           6.443
## CC                        3.315
## h3k27ac$signals           2.262
## groseq$minussignal        2.115
## GG                        2.096
## groseq$plussignal         2.033
## totalrnaseq$plussignal    1.988
## cage$minussignal          1.823
## totalrnaseq$minussignal   1.814
## cage$plussignal           1.768
## GCC                       1.579
## polr2a$signals            1.556
## GC                        1.504
## TCC                       1.462
## GGA                       1.438
## rnaseq$plussignal         1.167
## TCA                       1.113
## rnaseq$minussignal        1.023
```

```r
full_downsampled_varimp <- varImp(full_downsampled_model)
full_downsampled_varimp
```

```
## xgbTree variable importance
## 
##   only 20 most important variables shown (out of 97)
## 
##                         Overall
## dnase$signals           100.000
## CG                        6.975
## h3k4me1$signals           5.889
## CC                        3.108
## h3k27ac$signals           2.254
## groseq$minussignal        2.119
## GG                        1.978
## cage$minussignal          1.759
## groseq$plussignal         1.730
## cage$plussignal           1.665
## totalrnaseq$minussignal   1.643
## polr2a$signals            1.605
## totalrnaseq$plussignal    1.558
## TCC                       1.505
## TAA                       1.494
## GGA                       1.465
## GCC                       1.327
## rnaseq$plussignal         1.262
## TCA                       1.163
## GC                        1.027
```

### Nucleotidefrequency based model

A model based only on the nucleotidefrequency. Use the function to get the training set, the donwsampled training set and the test set.


```r
nucleotide_traintest <- traintest(nucleotidefreq, 0.8)
nucleotide_training <- nucleotide_traintest[[1]]
nucleotide_downsampled_training <- nucleotide_traintest[[2]]
nucleotide_testing <- nucleotide_traintest[[3]]
```

Use the function to build the model with parameter tuning. One model based on the full training set and one model based on the downsampled training set.


```r
system.time(nucleotide_model <- gradientboosting(nucleotide_training))
```

```
##     user   system  elapsed 
## 2989.135    4.052 2993.303
```

```r
system.time(nucleotide_downsampled_model <- gradientboosting(nucleotide_downsampled_training))
```

```
##     user   system  elapsed 
## 1679.906    2.584 1682.555
```

The best parameters by cross-validation accuracy.


```r
nucleotide_model$bestTune
```

```
##   nrounds max_depth  eta gamma colsample_bytree min_child_weight subsample
## 2     500         4 0.05     0                1                1         1
```

```r
nucleotide_downsampled_model$bestTune
```

```
##   nrounds max_depth  eta gamma colsample_bytree min_child_weight subsample
## 6     500         8 0.05     0                1                1         1
```

Get the results from parameter tuning and write them to a file.


```r
# The results from parameter tuning
nucleotide_results <- nucleotide_model$results
nucleotide_downsampled_results <- nucleotide_downsampled_model$results

# Write the results to files
write.table(nucleotide_results, file = "results/nucleotide_results.txt", quote = FALSE, sep = "\t",
            row.names = TRUE, col.names = TRUE)
write.table(nucleotide_downsampled_results, file = "results/nucleotide_downsampled_results.txt", quote = FALSE, sep = "\t",
            row.names = TRUE, col.names = TRUE)
```

The results of the models on the test set.


```r
nucleotide_test_results <- predict(nucleotide_model, subset(nucleotide_testing, select = -Annotation))
nucleotide_test_results_confmatrix <- confusionMatrix(data = nucleotide_test_results, reference = nucleotide_testing$Annotation)
nucleotide_downsampled_test_results <- predict(nucleotide_downsampled_model,
                                               subset(nucleotide_testing, select = -Annotation))
nucleotide_downsampled_test_results_confmatrix <- confusionMatrix(data = nucleotide_downsampled_test_results,
                                                                  reference = nucleotide_testing$Annotation)
```

The results of the models on the hESC set.


```r
nucleotide_hESC_results <- predict(nucleotide_model, subset(nucleotidefreq_h, select = -Annotation))
nucleotide_hESC_results_confmatrix <- confusionMatrix(data = nucleotide_hESC_results, reference = factor(nucleotidefreq_h$Annotation))
nucleotide_downsampled_hESC_results <- predict(nucleotide_downsampled_model,
                                               subset(nucleotidefreq_h, select = -Annotation))
nucleotide_downsampled_hESC_results_confmatrix <- confusionMatrix(data = nucleotide_downsampled_hESC_results,
                                                                  reference = factor(nucleotidefreq_h$Annotation))
```

The variable importance for the models based on caret::varImp().


```r
nucleotide_varimp <- varImp(nucleotide_model)
nucleotide_varimp
```

```
## xgbTree variable importance
## 
##   only 20 most important variables shown (out of 85)
## 
##     Overall
## AT   100.00
## TCA   73.92
## GAA   69.23
## TTC   66.47
## TCC   61.14
## GGA   58.80
## TGA   58.33
## GAT   46.90
## ATC   45.07
## AAC   43.04
## GT    34.42
## GCC   33.25
## GTT   31.91
## AC    29.58
## TTT   26.86
## TG    25.81
## AAA   24.58
## GGC   24.14
## CCC   22.84
## TA    22.07
```

```r
nucleotide_downsampled_varimp <- varImp(nucleotide_downsampled_model)
nucleotide_downsampled_varimp
```

```
## xgbTree variable importance
## 
##   only 20 most important variables shown (out of 85)
## 
##     Overall
## AT   100.00
## GAA   83.68
## TTC   80.98
## TCA   80.89
## TCC   65.46
## TGA   63.96
## GGA   61.18
## AAC   52.81
## GTT   50.83
## GAT   50.46
## ATC   49.37
## TG    49.03
## AC    46.48
## GT    44.81
## AAA   40.62
## TTT   39.20
## GTG   37.60
## CCC   36.57
## GGG   36.43
## GCC   34.89
```

### Nucleotidefrequency and DNAse-seq based model

A model based on the nucleotidefrequency and DNAse-seq data.


```r
# Build the GM12878 dataframe
nucleotide_dnase_df <- cbind(nucleotidefreq, dnase$signals)
nucleotide_dnase_df$Annotation <- factor(nucleotide_dnase_df$Annotation)

# Build the hESC dataframe
nucleotide_dnase_df_h <- cbind(nucleotidefreq_h, dnase_h$signals)
nucleotide_dnase_df_h$Annotation <- factor(nucleotide_dnase_df_h$Annotation)
colnames(nucleotide_dnase_df_h) <- colnames(nucleotide_dnase_df) # Gm12878 and hESC dataframe must have the same colnames
```

Use the function to get the training set, the donwsampled training set and the test set.


```r
nucleotide_dnase_traintest <- traintest(nucleotide_dnase_df, 0.8)
nucleotide_dnase_training <- nucleotide_dnase_traintest[[1]]
nucleotide_dnase_downsampled_training <- nucleotide_dnase_traintest[[2]]
nucleotide_dnase_testing <- nucleotide_dnase_traintest[[3]]
```

Use the function to build the model with parameter tuning. One model based on the full training set and one model based on the downsampled training set.


```r
system.time(nucleotide_dnase_model <- gradientboosting(nucleotide_dnase_training))
```

```
##     user   system  elapsed 
## 3008.917    3.788 3012.820
```

```r
system.time(nucleotide_dnase_downsampled_model <- gradientboosting(nucleotide_dnase_downsampled_training))
```

```
##     user   system  elapsed 
## 1643.120    2.574 1645.759
```

The best parameters by cross-validation accuracy.


```r
nucleotide_dnase_model$bestTune
```

```
##   nrounds max_depth  eta gamma colsample_bytree min_child_weight subsample
## 3     200         6 0.05     0                1                1         1
```

```r
nucleotide_dnase_downsampled_model$bestTune
```

```
##   nrounds max_depth  eta gamma colsample_bytree min_child_weight subsample
## 5     200         8 0.05     0                1                1         1
```

Get the results from parameter tuning and write them to a file.


```r
# The results from parameter tuning
nucleotide_dnase_results <- nucleotide_dnase_model$results
nucleotide_dnase_downsampled_results <- nucleotide_dnase_downsampled_model$results

# Write the results to files
write.table(nucleotide_dnase_results, file = "results/nucleotide_dnase_results.txt", quote = FALSE, sep = "\t",
            row.names = TRUE, col.names = TRUE)
write.table(nucleotide_dnase_downsampled_results, file = "results/nucleotide_dnase_downsampled_results.txt", quote = FALSE, sep = "\t",
            row.names = TRUE, col.names = TRUE)
```

The results of the models on the test set.


```r
nucleotide_dnase_test_results <- predict(nucleotide_dnase_model, subset(nucleotide_dnase_testing, select = -Annotation))
nucleotide_dnase_test_results_confmatrix <- confusionMatrix(data = nucleotide_dnase_test_results,
                                                            reference = nucleotide_dnase_testing$Annotation)
nucleotide_dnase_downsampled_test_results <- predict(nucleotide_dnase_downsampled_model,
                                                     subset(nucleotide_dnase_testing, select = -Annotation))
nucleotide_dnase_downsampled_test_results_confmatrix <- confusionMatrix(data = nucleotide_dnase_downsampled_test_results,
                                                                        reference = nucleotide_dnase_testing$Annotation)
```

The results of the models on the hESC set.


```r
nucleotide_dnase_hESC_results <- predict(nucleotide_dnase_model, subset(nucleotide_dnase_df_h, select = -Annotation))
nucleotide_dnase_hESC_results_confmatrix <- confusionMatrix(data = nucleotide_dnase_hESC_results,
                                                            reference = nucleotide_dnase_df_h$Annotation)
nucleotide_dnase_downsampled_hESC_results <- predict(nucleotide_dnase_downsampled_model,
                                                     subset(nucleotide_dnase_df_h, select = -Annotation))
nucleotide_dnase_downsampled_hESC_results_confmatrix <- confusionMatrix(data = nucleotide_dnase_downsampled_hESC_results,
                                                                        reference = nucleotide_dnase_df_h$Annotation)
```

The variable importance for the models based on caret::varImp().


```r
nucleotide_dnase_varimp <- varImp(nucleotide_dnase_model)
nucleotide_dnase_varimp
```

```
## xgbTree variable importance
## 
##   only 20 most important variables shown (out of 86)
## 
##                Overall
## dnase$signals 100.0000
## CG             11.6578
## GG              3.5424
## CC              2.8471
## TCC             1.8837
## GC              1.4644
## GCC             1.4580
## GGA             1.3329
## TCA             1.2137
## TGA             0.9982
## GTG             0.8380
## TG              0.8179
## GTT             0.8157
## TT              0.8118
## TAA             0.8104
## CA              0.8021
## TTT             0.7949
## AAC             0.7861
## CGC             0.7695
## CAC             0.6836
```

```r
nucleotide_dnase_downsampled_varimp <- varImp(nucleotide_dnase_downsampled_model)
nucleotide_dnase_downsampled_varimp
```

```
## xgbTree variable importance
## 
##   only 20 most important variables shown (out of 86)
## 
##                Overall
## dnase$signals 100.0000
## CG              7.7551
## GG              3.8094
## CC              2.7852
## TCC             2.0237
## GCC             1.9811
## GC              1.9097
## GGA             1.7622
## TAA             1.5140
## TGA             1.4252
## CCG             1.3932
## TCA             1.2009
## CAC             1.0364
## TG              1.0204
## GTT             1.0051
## TT              0.9905
## AAC             0.9892
## GTG             0.9811
## CA              0.9678
## ATC             0.9601
```

### Nucleotidefrequency and RNA-seq based model

A model based on the nucleotidefrequency and RNA-seq data.


```r
# Build the GM12878 dataframe
nucleotide_rnaseq_df <- cbind(nucleotidefreq, rnaseq$plussignal, rnaseq$minussignal)
nucleotide_rnaseq_df$Annotation <- factor(nucleotide_rnaseq_df$Annotation)

# Build the hESC dataframe
nucleotide_rnaseq_df_h <- cbind(nucleotidefreq_h, rnaseq_h$plussignal, rnaseq_h$minussignal)
nucleotide_rnaseq_df_h$Annotation <- factor(nucleotide_rnaseq_df_h$Annotation)
colnames(nucleotide_rnaseq_df_h) <- colnames(nucleotide_rnaseq_df) # Gm12878 and hESC dataframe must have the same colnames
```

Use the function to get the training set, the donwsampled training set and the test set.


```r
nucleotide_rnaseq_traintest <- traintest(nucleotide_rnaseq_df, 0.8)
nucleotide_rnaseq_training <- nucleotide_rnaseq_traintest[[1]]
nucleotide_rnaseq_downsampled_training <- nucleotide_rnaseq_traintest[[2]]
nucleotide_rnaseq_testing <- nucleotide_rnaseq_traintest[[3]]
```

Use the function to build the model with parameter tuning. One model based on the full training set and one model based on the downsampled training set.


```r
system.time(nucleotide_rnaseq_model <- gradientboosting(nucleotide_rnaseq_training))
```

```
##     user   system  elapsed 
## 3059.293    4.456 3063.870
```

```r
system.time(nucleotide_rnaseq_downsampled_model <- gradientboosting(nucleotide_rnaseq_downsampled_training))
```

```
##     user   system  elapsed 
## 1693.035    2.571 1695.670
```

The best parameters by cross-validation accuracy.


```r
nucleotide_rnaseq_model$bestTune
```

```
##   nrounds max_depth eta gamma colsample_bytree min_child_weight subsample
## 8     500         4 0.1     0                1                1         1
```

```r
nucleotide_rnaseq_downsampled_model$bestTune
```

```
##   nrounds max_depth  eta gamma colsample_bytree min_child_weight subsample
## 4     500         6 0.05     0                1                1         1
```

Get the results from parameter tuning and write them to a file.


```r
# The results from parameter tuning
nucleotide_rnaseq_results <- nucleotide_rnaseq_model$results
nucleotide_rnaseq_downsampled_results <- nucleotide_rnaseq_downsampled_model$results

# Write the results to files
write.table(nucleotide_rnaseq_results, file = "results/nucleotide_rnaseq_results.txt", quote = FALSE, sep = "\t",
            row.names = TRUE, col.names = TRUE)
write.table(nucleotide_rnaseq_downsampled_results, file = "results/nucleotide_rnaseq_downsampled_results.txt", quote = FALSE, sep = "\t",
            row.names = TRUE, col.names = TRUE)
```

The results of the models on the test set.


```r
nucleotide_rnaseq_test_results <- predict(nucleotide_rnaseq_model, subset(nucleotide_rnaseq_testing, select = -Annotation))
nucleotide_rnaseq_test_results_confmatrix <- confusionMatrix(data = nucleotide_rnaseq_test_results,
                                                            reference = nucleotide_rnaseq_testing$Annotation)
nucleotide_rnaseq_downsampled_test_results <- predict(nucleotide_rnaseq_downsampled_model,
                                                     subset(nucleotide_rnaseq_testing, select = -Annotation))
nucleotide_rnaseq_downsampled_test_results_confmatrix <- confusionMatrix(data = nucleotide_rnaseq_downsampled_test_results,
                                                                        reference = nucleotide_rnaseq_testing$Annotation)
```

The results of the models on the hESC set.


```r
nucleotide_rnaseq_hESC_results <- predict(nucleotide_rnaseq_model, subset(nucleotide_rnaseq_df_h, select = -Annotation))
nucleotide_rnaseq_hESC_results_confmatrix <- confusionMatrix(data = nucleotide_rnaseq_hESC_results,
                                                            reference = nucleotide_rnaseq_df_h$Annotation)
nucleotide_rnaseq_downsampled_hESC_results <- predict(nucleotide_rnaseq_downsampled_model,
                                                     subset(nucleotide_rnaseq_df_h, select = -Annotation))
nucleotide_rnaseq_downsampled_hESC_results_confmatrix <- confusionMatrix(data = nucleotide_rnaseq_downsampled_hESC_results,
                                                                        reference = nucleotide_rnaseq_df_h$Annotation)
```

The variable importance for the models based on caret::varImp().


```r
nucleotide_rnaseq_varimp <- varImp(nucleotide_rnaseq_model)
nucleotide_rnaseq_varimp
```

```
## xgbTree variable importance
## 
##   only 20 most important variables shown (out of 87)
## 
##                    Overall
## AT                  100.00
## TTC                  74.64
## TCA                  70.56
## GAA                  68.84
## TCC                  61.62
## TGA                  58.05
## GGA                  53.62
## GAT                  47.92
## rnaseq$plussignal    46.14
## ATC                  42.33
## GT                   40.06
## GCC                  36.62
## AC                   35.86
## rnaseq$minussignal   34.66
## AAC                  34.45
## TTT                  29.90
## GTT                  29.73
## TG                   27.43
## TA                   27.11
## TAC                  27.06
```

```r
nucleotide_rnaseq_downsampled_varimp <- varImp(nucleotide_rnaseq_downsampled_model)
nucleotide_rnaseq_downsampled_varimp
```

```
## xgbTree variable importance
## 
##   only 20 most important variables shown (out of 87)
## 
##                    Overall
## AT                  100.00
## TTC                  77.42
## TCA                  71.15
## GAA                  68.81
## TCC                  62.63
## TGA                  57.61
## GGA                  51.82
## GAT                  51.39
## rnaseq$plussignal    45.84
## AAC                  44.41
## GT                   44.26
## ATC                  43.64
## GCC                  43.09
## AC                   41.64
## rnaseq$minussignal   36.74
## GTT                  35.54
## TTT                  34.87
## AAA                  33.35
## GGC                  30.69
## CAC                  30.46
```

### Nucleotidefrequency and totalRNA-seq based model

A model based on the nucleotidefrequency and totalRNA-seq data.


```r
# Build the GM12878 dataframe
nucleotide_totalrnaseq_df <- cbind(nucleotidefreq, totalrnaseq$plussignal, totalrnaseq$minussignal)
nucleotide_totalrnaseq_df$Annotation <- factor(nucleotide_totalrnaseq_df$Annotation)

# Build the hESC dataframe
nucleotide_totalrnaseq_df_h <- cbind(nucleotidefreq_h, totalrnaseq_h$plussignal, totalrnaseq_h$minussignal)
nucleotide_totalrnaseq_df_h$Annotation <- factor(nucleotide_totalrnaseq_df_h$Annotation)
colnames(nucleotide_totalrnaseq_df_h) <- colnames(nucleotide_totalrnaseq_df) # Gm12878 and hESC dataframe must have the same colnames
```

Use the function to get the training set, the donwsampled training set and the test set.


```r
nucleotide_totalrnaseq_traintest <- traintest(nucleotide_totalrnaseq_df, 0.8)
nucleotide_totalrnaseq_training <- nucleotide_totalrnaseq_traintest[[1]]
nucleotide_totalrnaseq_downsampled_training <- nucleotide_totalrnaseq_traintest[[2]]
nucleotide_totalrnaseq_testing <- nucleotide_totalrnaseq_traintest[[3]]
```

Use the function to build the model with parameter tuning. One model based on the full training set and one model based on the downsampled training set.


```r
system.time(nucleotide_totalrnaseq_model <- gradientboosting(nucleotide_totalrnaseq_training))
```

```
##     user   system  elapsed 
## 3122.539    4.144 3126.800
```

```r
system.time(nucleotide_totalrnaseq_downsampled_model <- gradientboosting(nucleotide_totalrnaseq_downsampled_training))
```

```
##     user   system  elapsed 
## 1716.957    2.572 1719.594
```

The best parameters by cross-validation accuracy.


```r
nucleotide_totalrnaseq_model$bestTune
```

```
##   nrounds max_depth  eta gamma colsample_bytree min_child_weight subsample
## 2     500         4 0.05     0                1                1         1
```

```r
nucleotide_totalrnaseq_downsampled_model$bestTune
```

```
##   nrounds max_depth  eta gamma colsample_bytree min_child_weight subsample
## 2     500         4 0.05     0                1                1         1
```

Get the results from parameter tuning and write them to a file.


```r
# The results from parameter tuning
nucleotide_totalrnaseq_results <- nucleotide_totalrnaseq_model$results
nucleotide_totalrnaseq_downsampled_results <- nucleotide_totalrnaseq_downsampled_model$results

# Write the results to files
write.table(nucleotide_totalrnaseq_results, file = "results/nucleotide_totalrnaseq_results.txt", quote = FALSE, sep = "\t",
            row.names = TRUE, col.names = TRUE)
write.table(nucleotide_totalrnaseq_downsampled_results, file = "results/nucleotide_totalrnaseq_downsampled_results.txt",
            quote = FALSE, sep = "\t", row.names = TRUE, col.names = TRUE)
```

The results of the models on the test set.


```r
nucleotide_totalrnaseq_test_results <- predict(nucleotide_totalrnaseq_model, subset(nucleotide_totalrnaseq_testing, select = -Annotation))
nucleotide_totalrnaseq_test_results_confmatrix <- confusionMatrix(data = nucleotide_totalrnaseq_test_results,
                                                             reference = nucleotide_totalrnaseq_testing$Annotation)
nucleotide_totalrnaseq_downsampled_test_results <- predict(nucleotide_totalrnaseq_downsampled_model,
                                                      subset(nucleotide_totalrnaseq_testing, select = -Annotation))
nucleotide_totalrnaseq_downsampled_test_results_confmatrix <- confusionMatrix(data = nucleotide_totalrnaseq_downsampled_test_results,
                                                                         reference = nucleotide_totalrnaseq_testing$Annotation)
```

The results of the models on the hESC set.


```r
nucleotide_totalrnaseq_hESC_results <- predict(nucleotide_totalrnaseq_model, subset(nucleotide_totalrnaseq_df_h, select = -Annotation))
nucleotide_totalrnaseq_hESC_results_confmatrix <- confusionMatrix(data = nucleotide_totalrnaseq_hESC_results,
                                                             reference = nucleotide_totalrnaseq_df_h$Annotation)
nucleotide_totalrnaseq_downsampled_hESC_results <- predict(nucleotide_totalrnaseq_downsampled_model,
                                                      subset(nucleotide_totalrnaseq_df_h, select = -Annotation))
nucleotide_totalrnaseq_downsampled_hESC_results_confmatrix <- confusionMatrix(data = nucleotide_totalrnaseq_downsampled_hESC_results,
                                                                         reference = nucleotide_totalrnaseq_df_h$Annotation)
```

The variable importance for the models based on caret::varImp().


```r
nucleotide_totalrnaseq_varimp <- varImp(nucleotide_totalrnaseq_model)
nucleotide_totalrnaseq_varimp
```

```
## xgbTree variable importance
## 
##   only 20 most important variables shown (out of 87)
## 
##                         Overall
## AT                       100.00
## TTC                       79.84
## TCA                       79.16
## GAA                       71.50
## TGA                       62.91
## TCC                       62.62
## totalrnaseq$plussignal    59.47
## GGA                       54.65
## totalrnaseq$minussignal   50.03
## ATC                       49.39
## GAT                       48.61
## AAC                       42.08
## GT                        40.57
## AC                        35.11
## GCC                       34.00
## TTT                       27.84
## GTT                       25.43
## GTA                       23.90
## TG                        23.16
## GGC                       22.93
```

```r
nucleotide_totalrnaseq_downsampled_varimp <- varImp(nucleotide_totalrnaseq_downsampled_model)
nucleotide_totalrnaseq_downsampled_varimp
```

```
## xgbTree variable importance
## 
##   only 20 most important variables shown (out of 87)
## 
##                         Overall
## AT                       100.00
## TTC                       93.44
## GAA                       76.50
## TCA                       66.62
## TGA                       66.07
## totalrnaseq$plussignal    64.58
## GGA                       59.31
## totalrnaseq$minussignal   55.35
## TCC                       55.32
## GT                        49.82
## GAT                       48.12
## AAC                       44.92
## ATC                       43.10
## AC                        41.78
## GCC                       37.94
## TTT                       33.83
## TG                        33.76
## GGC                       29.95
## GTA                       27.11
## GTT                       26.68
```

### DNAse-seq based model

A model based only on the DNAse-seq data. Use the function to get the training set, the donwsampled training set and the test set.


```r
dnase_traintest <- traintest(dnase, 0.8)
dnase_training <- dnase_traintest[[1]]
dnase_downsampled_training <- dnase_traintest[[2]]
dnase_testing <- dnase_traintest[[3]]
```

Use the function to build the model with parameter tuning. One model based on the full training set and one model based on the downsampled training set.


```r
system.time(dnase_model <- gradientboosting(dnase_training))
```

```
##    user  system elapsed 
## 179.460   0.683 180.150
```

```r
system.time(dnase_downsampled_model <- gradientboosting(dnase_downsampled_training))
```

```
##    user  system elapsed 
## 105.003   0.549 105.556
```

The best parameters by cross-validation accuracy.


```r
dnase_model$bestTune
```

```
##   nrounds max_depth eta gamma colsample_bytree min_child_weight subsample
## 7     200         4 0.1     0                1                1         1
```

```r
dnase_downsampled_model$bestTune
```

```
##   nrounds max_depth eta gamma colsample_bytree min_child_weight subsample
## 7     200         4 0.1     0                1                1         1
```

Get the results from parameter tuning and write them to a file.


```r
# The results from parameter tuning
dnase_results <- dnase_model$results
dnase_downsampled_results <- dnase_downsampled_model$results

# Write the results to files
write.table(dnase_results, file = "results/dnase_results.txt", quote = FALSE, sep = "\t",
            row.names = TRUE, col.names = TRUE)
write.table(dnase_downsampled_results, file = "results/dnase_downsampled_results.txt", quote = FALSE, sep = "\t",
            row.names = TRUE, col.names = TRUE)
```

The results of the models on the test set.


```r
dnase_test_results <- predict(dnase_model, subset(dnase_testing, select = -Annotation))
dnase_test_results_confmatrix <- confusionMatrix(data = dnase_test_results, reference = dnase_testing$Annotation)
dnase_downsampled_test_results <- predict(dnase_downsampled_model,
                                               subset(dnase_testing, select = -Annotation))
dnase_downsampled_test_results_confmatrix <- confusionMatrix(data = dnase_downsampled_test_results,
                                                                  reference = dnase_testing$Annotation)
```

The results of the models on the hESC set.


```r
dnase_hESC_results <- predict(dnase_model, subset(dnase_h, select = -Annotation))
dnase_hESC_results_confmatrix <- confusionMatrix(data = dnase_hESC_results, reference = factor(dnase_h$Annotation))
dnase_downsampled_hESC_results <- predict(dnase_downsampled_model,
                                               subset(dnase_h, select = -Annotation))
dnase_downsampled_hESC_results_confmatrix <- confusionMatrix(data = dnase_downsampled_hESC_results,
                                                                  reference = factor(dnase_h$Annotation))
```

## Analysis

### Accuracy/Sensitivity/Specificity plots {.tabset .tabset-fade .tabset-pills}

#### Test set

The accuracy, sensitivity and specificity of the models on the test set.


```r
test_result_matrix <- matrix(c(full_test_results_confmatrix$overall["Accuracy"],
                          full_downsampled_test_results_confmatrix$overall["Accuracy"],
                          nucleotide_test_results_confmatrix$overall["Accuracy"],
                          nucleotide_downsampled_test_results_confmatrix$overall["Accuracy"],
                          nucleotide_dnase_test_results_confmatrix$overall["Accuracy"],
                          nucleotide_dnase_downsampled_test_results_confmatrix$overall["Accuracy"],
                          full_test_results_confmatrix$byClass["Sensitivity"],
                          full_downsampled_test_results_confmatrix$byClass["Sensitivity"],
                          nucleotide_test_results_confmatrix$byClass["Sensitivity"],
                          nucleotide_downsampled_test_results_confmatrix$byClass["Sensitivity"],
                          nucleotide_dnase_test_results_confmatrix$byClass["Sensitivity"],
                          nucleotide_dnase_downsampled_test_results_confmatrix$byClass["Sensitivity"],
                          full_test_results_confmatrix$byClass["Specificity"],
                          full_downsampled_test_results_confmatrix$byClass["Specificity"],
                          nucleotide_test_results_confmatrix$byClass["Specificity"],
                          nucleotide_downsampled_test_results_confmatrix$byClass["Specificity"],
                          nucleotide_dnase_test_results_confmatrix$byClass["Specificity"],
                          nucleotide_dnase_downsampled_test_results_confmatrix$byClass["Specificity"]),
                        nrow = 3, ncol = 6, byrow = TRUE,
                        dimnames = list(c("Accuracy", "Sensitivity", "Specificity"),
                                        c("full","full_down","nucleotide","nucleotide_down", "nucleotide_dnase", "nucleotide_dnase_down")))

barplot(test_result_matrix, beside = TRUE, legend.text = TRUE, ylim = c(0,1), main = "Results from test set",
        xlab = "Experiment", ylab = "Values", cex.names = 1, args.legend = list(x = "topright", inset = c(0,-0.1)))
```

![](ml_files/figure-html/results test set plot-1.png)<!-- -->

#### hESC set

The accuracy, sensitivity and specificity of the models on the hESC set.


```r
hESC_result_matrix <- matrix(c(full_hESC_results_confmatrix$overall["Accuracy"],
                               full_downsampled_hESC_results_confmatrix$overall["Accuracy"],
                               nucleotide_hESC_results_confmatrix$overall["Accuracy"],
                               nucleotide_downsampled_hESC_results_confmatrix$overall["Accuracy"],
                               nucleotide_dnase_hESC_results_confmatrix$overall["Accuracy"],
                               nucleotide_dnase_downsampled_hESC_results_confmatrix$overall["Accuracy"],
                               full_hESC_results_confmatrix$byClass["Sensitivity"],
                               full_downsampled_hESC_results_confmatrix$byClass["Sensitivity"],
                               nucleotide_hESC_results_confmatrix$byClass["Sensitivity"],
                               nucleotide_downsampled_hESC_results_confmatrix$byClass["Sensitivity"],
                               nucleotide_dnase_hESC_results_confmatrix$byClass["Sensitivity"],
                               nucleotide_dnase_downsampled_hESC_results_confmatrix$byClass["Sensitivity"],
                               full_hESC_results_confmatrix$byClass["Specificity"],
                               full_downsampled_hESC_results_confmatrix$byClass["Specificity"],
                               nucleotide_hESC_results_confmatrix$byClass["Specificity"],
                               nucleotide_downsampled_hESC_results_confmatrix$byClass["Specificity"],
                               nucleotide_dnase_hESC_results_confmatrix$byClass["Specificity"],
                               nucleotide_dnase_downsampled_hESC_results_confmatrix$byClass["Specificity"]),
                             nrow = 3, ncol = 6, byrow = TRUE,
                             dimnames = list(c("Accuracy", "Sensitivity", "Specificity"),
                                             c("full","full_down","nucleotide","nucleotide_down",
                                               "nucleotide_dnase", "nucleotide_dnase_down")))

barplot(hESC_result_matrix, beside = TRUE, legend.text = TRUE, ylim = c(0,1), main = "Reults from hESC set",
        xlab = "Experiment", ylab = "Values", cex.names = 1, args.legend = list(x = "topright", inset = c(0,-0.1)))
```

![](ml_files/figure-html/results hESC set plot-1.png)<!-- -->

#### Datatype ranking

Sorted order of the accuracy of the different models (only downsampled models)


```r
accuracy_results <- c(full = full_downsampled_test_results_confmatrix$overall["Accuracy"][[1]],
                      nucleotide = nucleotide_downsampled_test_results_confmatrix$overall["Accuracy"][[1]],
                      nucleotide_dnase = nucleotide_dnase_downsampled_test_results_confmatrix$overall["Accuracy"][[1]],
                      nucleotide_rnaseq = nucleotide_rnaseq_downsampled_test_results_confmatrix$overall["Accuracy"][[1]],
                      nucleotide_totalrnaseq = nucleotide_totalrnaseq_downsampled_test_results_confmatrix$overall["Accuracy"][[1]],
                      dnase = dnase_downsampled_test_results_confmatrix$overall["Accuracy"][[1]])
barplot(sort(accuracy_results, decreasing = TRUE), ylim = c(0,1), main = "Accuracy of the different models", xlab = "Model",
        ylab = "Accuracy"[[1]], cex.names = 0.7)
```

![](ml_files/figure-html/accuracy results-1.png)<!-- -->

### Variable importance plots (caret::varImp and DALEX::variable_importance) {.tabset .tabset-fade .tabset-pills}

#### Full model

Variable importance for the full data model.


```r
# Caret
plot(full_varimp, top = 10, main = "Variable importance full data (caret)")
```

![](ml_files/figure-html/full variable importance plots-1.png)<!-- -->

```r
# DALEX
full_explainer <- explain(full_model, data = subset(full_training, select = -c(1,2,3,Annotation)),
                          y = as.numeric(full_training$Annotation), label = "Variable importance full data (DALEX)")
full_vi <- variable_importance(full_explainer, n_sample = -1)
plot(full_vi)
```

![](ml_files/figure-html/full variable importance plots-2.png)<!-- -->

Variable importance for the full downsampled data model.


```r
# Caret
plot(full_downsampled_varimp, top = 10, main = "Variable importance full downsampled data (caret)")
```

![](ml_files/figure-html/full downsampled variable importance plots-1.png)<!-- -->

```r
# Dalex
full_downsampled_explainer <- explain(full_downsampled_model, data = subset(full_downsampled_training, select = -c(1,2,3,Annotation)),
                                      y = as.numeric(full_downsampled_training$Annotation),
                                      label = "Variable importance full downsampled data (DALEX)")
full_downsampled_vi <- variable_importance(full_downsampled_explainer, n_sample = -1)
plot(full_downsampled_vi)
```

![](ml_files/figure-html/full downsampled variable importance plots-2.png)<!-- -->

#### Nucleotidefreq model

Variable importance for the nucleotidefrequency based model.


```r
# Caret
plot(nucleotide_varimp, top = 10, main = "Variable importance nucleotidefreq (caret)")
```

![](ml_files/figure-html/nucleotide variable importance plots-1.png)<!-- -->

```r
# DALEX
nucleotide_explainer <- explain(nucleotide_model, data = subset(nucleotide_training, select = -c(1,2,3,Annotation)),
                          y = as.numeric(nucleotide_training$Annotation), label = "Variable importance nucleotidefreq (DALEX)")
nucleotide_vi <- variable_importance(nucleotide_explainer, n_sample = -1)
plot(nucleotide_vi)
```

![](ml_files/figure-html/nucleotide variable importance plots-2.png)<!-- -->

Variable importance for the nucleotidefrequency downsampled based model.


```r
# Caret
plot(nucleotide_downsampled_varimp, top = 10, main = "Variable importance downsampled nucleotidefreq (caret)")
```

![](ml_files/figure-html/nucleotide downsampled variable importance plots-1.png)<!-- -->

```r
# DALEX
nucleotide_downsampled_explainer <- explain(nucleotide_downsampled_model,
                                            data = subset(nucleotide_downsampled_training, select = -c(1,2,3,Annotation)),
                                            y = as.numeric(nucleotide_downsampled_training$Annotation),
                                            label = "Variable importance nucleotide downsampled nucleotidefreq (DALEX)")
nucleotide_downsampled_vi <- variable_importance(nucleotide_downsampled_explainer, n_sample = -1)
plot(nucleotide_downsampled_vi)
```

![](ml_files/figure-html/nucleotide downsampled variable importance plots-2.png)<!-- -->

#### Nucleotide_DNAse model

Variable importance for the nucleotidefrequency and DNAse-seq data based model.


```r
# Caret
plot(nucleotide_dnase_varimp, top = 10, main = "Variable importance nucleotidefreq and DNAse-seq (caret)")
```

![](ml_files/figure-html/nucleotide dnase variable importance plots-1.png)<!-- -->

```r
# Dalex
nucleotide_dnase_explainer <- explain(nucleotide_dnase_model, data = subset(nucleotide_dnase_training, select = -c(1,2,3,Annotation)),
                          y = as.numeric(nucleotide_dnase_training$Annotation),
                          label = "Variable importance nucleotidefreq and DNAse-seq(DALEX)")
nucleotide_dnase_vi <- variable_importance(nucleotide_dnase_explainer, n_sample = -1)
plot(nucleotide_dnase_vi)
```

![](ml_files/figure-html/nucleotide dnase variable importance plots-2.png)<!-- -->

Variable importance for the nucleotidefrequency and DNAse-seq data downsampled based model.


```r
# Caret
plot(nucleotide_dnase_downsampled_varimp, top = 10, main = "Variable importance downsampled nucleotidefreq and DNAse-seq (caret)")
```

![](ml_files/figure-html/nucleotide dnase downsampled variable importance plots-1.png)<!-- -->

```r
# Dalex
nucleotide_dnase_downsampled_explainer <- explain(nucleotide_dnase_downsampled_model,
                                                  data = subset(nucleotide_dnase_downsampled_training, select = -c(1,2,3,Annotation)),
                                                  y = as.numeric(nucleotide_dnase_downsampled_training$Annotation),
                                                  label = "Variable importance downsampled nucleotidefreq and DNAse-seq (DALEX)")
nucleotide_dnase_downsampled_vi <- variable_importance(nucleotide_dnase_downsampled_explainer, n_sample = -1)
plot(nucleotide_dnase_downsampled_vi)
```

![](ml_files/figure-html/nucleotide dnase downsampled variable importance plots-2.png)<!-- -->



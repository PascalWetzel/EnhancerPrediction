---
title: "Gradient boosting models"
author: "Pascal Wetzel"
date: "06 August, 2019"
output: 
  html_document: 
    keep_md: yes
    code_folding: hide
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
```

Set the random number seed for reproducibility


```r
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
##        user      system     elapsed 
## 1942150.988    7044.065   20138.940
```

```r
system.time(full_downsampled_model <- gradientboosting(full_downsampled_training))
```

```
##       user     system    elapsed 
## 314607.909    992.842   3029.989
```

The best parameters by cross-validation accuracy.


```r
full_model$bestTune
```

```
##    nrounds max_depth  eta gamma colsample_bytree min_child_weight
## 12     500         6 0.05     0                1                1
##    subsample
## 12         1
```

```r
full_downsampled_model$bestTune
```

```
##    nrounds max_depth  eta gamma colsample_bytree min_child_weight
## 12     500         6 0.05     0                1                1
##    subsample
## 12         1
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
##       user     system    elapsed 
## 107698.598    403.316    992.565
```

```r
system.time(nucleotide_downsampled_model <- gradientboosting(nucleotide_downsampled_training))
```

```
##       user     system    elapsed 
## 121694.821    332.001   1107.436
```

The best parameters by cross-validation accuracy.


```r
nucleotide_model$bestTune
```

```
##    nrounds max_depth  eta gamma colsample_bytree min_child_weight
## 12     500         6 0.05     0                1                1
##    subsample
## 12         1
```

```r
nucleotide_downsampled_model$bestTune
```

```
##   nrounds max_depth  eta gamma colsample_bytree min_child_weight subsample
## 3     500         4 0.05     0                1                1       0.5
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
## TCA   85.75
## TTC   77.01
## TGA   71.76
## GAA   69.27
## TCC   68.27
## GGA   60.29
## GAT   53.72
## AAC   52.79
## ATC   51.41
## GT    45.70
## AC    44.20
## GCC   41.47
## GTT   39.48
## AAA   34.22
## TTT   33.05
## GTG   32.70
## TG    31.35
## TA    30.87
## GGC   30.42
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
## TCA   95.40
## TTC   91.44
## GAA   87.82
## TGA   73.17
## TCC   62.07
## GGA   60.92
## AC    58.46
## GT    56.36
## GAT   49.99
## ATC   49.93
## AAC   48.07
## GCC   41.62
## GTT   39.57
## CCC   38.75
## GGG   36.20
## TG    36.12
## GTG   34.83
## TTT   34.44
## AAA   34.17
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
##       user     system    elapsed 
## 122874.528    352.529   1122.346
```

```r
system.time(nucleotide_dnase_downsampled_model <- gradientboosting(nucleotide_dnase_downsampled_training))
```

```
##      user    system   elapsed 
## 84229.580   168.079   772.025
```

The best parameters by cross-validation accuracy.


```r
nucleotide_dnase_model$bestTune
```

```
##   nrounds max_depth  eta gamma colsample_bytree min_child_weight subsample
## 3     500         4 0.05     0                1                1       0.5
```

```r
nucleotide_dnase_downsampled_model$bestTune
```

```
##   nrounds max_depth  eta gamma colsample_bytree min_child_weight subsample
## 6     500         4 0.05     0                1                1         1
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
## CG             11.3786
## GG              3.5291
## CC              3.1487
## TCC             1.9923
## GGA             1.8636
## GC              1.4454
## TCA             1.4434
## TTT             1.4095
## GCC             1.3781
## GGC             1.3231
## TGA             1.2652
## CA              1.2244
## AAC             1.1125
## GTT             1.0592
## GTG             1.0518
## AAA             1.0441
## ATC             1.0356
## CAC             0.9477
## TG              0.9456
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
## CG              7.1137
## GG              3.5749
## CC              2.3287
## TCC             1.9851
## GGA             1.9610
## GC              1.8085
## GCC             1.3335
## TCA             1.0522
## TTT             1.0126
## GCG             0.9965
## TAA             0.8519
## GTT             0.7734
## AAA             0.7177
## GGC             0.7007
## CA              0.6842
## CCG             0.6803
## AAC             0.6661
## CAC             0.6344
## TG              0.5974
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
## 3304.828   11.386 3315.268
```

```r
system.time(nucleotide_rnaseq_downsampled_model <- gradientboosting(nucleotide_rnaseq_downsampled_training))
```

```
##     user   system  elapsed 
## 1822.501    4.739 1827.392
```

The best parameters by cross-validation accuracy.


```r
nucleotide_rnaseq_model$bestTune
```

```
##   nrounds max_depth  eta gamma colsample_bytree min_child_weight subsample
## 2     500         4 0.05     0                1                1         1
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
## TTC                  80.81
## TCA                  77.00
## GAA                  74.80
## TCC                  65.61
## TGA                  61.31
## GGA                  54.50
## GAT                  53.40
## ATC                  50.46
## AAC                  45.76
## GT                   45.35
## AC                   37.98
## GCC                  32.47
## GGC                  29.98
## rnaseq$plussignal    29.56
## rnaseq$minussignal   28.13
## TA                   26.66
## TTT                  26.61
## GTT                  26.23
## AAA                  24.18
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
##                   Overall
## AT                 100.00
## TTC                 86.38
## GAA                 78.41
## TCA                 71.53
## TCC                 64.04
## TGA                 61.06
## GGA                 55.17
## GT                  52.37
## ATC                 51.96
## GAT                 50.90
## AAC                 48.67
## AAA                 45.46
## AC                  44.74
## GCC                 40.36
## rnaseq$plussignal   39.22
## TTT                 37.32
## TA                  36.80
## TG                  36.70
## GTT                 35.41
## GGC                 35.08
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
## 3403.775   17.207 3421.349
```

```r
system.time(nucleotide_totalrnaseq_downsampled_model <- gradientboosting(nucleotide_totalrnaseq_downsampled_training))
```

```
##     user   system  elapsed 
## 1725.013    5.257 1730.447
```

The best parameters by cross-validation accuracy.


```r
nucleotide_totalrnaseq_model$bestTune
```

```
##   nrounds max_depth  eta gamma colsample_bytree min_child_weight subsample
## 4     500         6 0.05     0                1                1         1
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
## TCA                       87.23
## totalrnaseq$plussignal    86.18
## totalrnaseq$minussignal   80.63
## GAA                       79.12
## TTC                       77.45
## TGA                       72.58
## TCC                       64.79
## GGA                       62.40
## GAT                       52.72
## ATC                       51.17
## AAC                       50.99
## AC                        43.84
## GTT                       43.64
## GCC                       38.25
## GT                        38.22
## TTT                       36.90
## GGC                       33.90
## CCC                       33.52
## TG                        32.64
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
## TTC                       78.74
## GAA                       76.40
## TCA                       76.12
## TCC                       61.38
## totalrnaseq$plussignal    59.49
## totalrnaseq$minussignal   57.54
## TGA                       56.08
## GAT                       43.88
## GGA                       42.94
## ATC                       42.75
## AAC                       39.61
## GT                        35.90
## AC                        35.51
## GCC                       35.39
## GTT                       31.14
## GGC                       28.44
## TG                        27.80
## TTT                       27.43
## TAC                       27.35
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
## 179.612   0.636 180.262
```

```r
system.time(dnase_downsampled_model <- gradientboosting(dnase_downsampled_training))
```

```
##    user  system elapsed 
## 105.286   0.489 105.783
```

The best parameters by cross-validation accuracy.


```r
dnase_model$bestTune
```

```
##   nrounds max_depth  eta gamma colsample_bytree min_child_weight subsample
## 1     200         4 0.05     0                1                1         1
```

```r
dnase_downsampled_model$bestTune
```

```
##   nrounds max_depth  eta gamma colsample_bytree min_child_weight subsample
## 1     200         4 0.05     0                1                1         1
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

### Accuracy/Sensitivity/Specificity plots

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
        xlab = "Experiment", ylab = "Values", cex.names = 1, args.legend = list(x = "topright", inset = c(0,-0.15)))
```

![](ml_files/figure-html/results test set plot-1.png)<!-- -->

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
        xlab = "Experiment", ylab = "Values", cex.names = 1, args.legend = list(x = "topright", inset = c(0,-0.15)))
```

![](ml_files/figure-html/results hESC set plot-1.png)<!-- -->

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

### Variable importance plots (caret::varImp and DALEX::variable_importance)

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
```

```
## Warning: Please note that 'variable_importance()' is now deprecated, it is better to use 'ingredients::feature_importance()' instead.
## Find examples and detailed introduction at: https://pbiecek.github.io/PM_VEE/featureImportance.html
```

```r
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

Variable importance of the nucleotidefrequency based model.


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

Variable importance of the nucleotidefrequency downsampled based model.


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

Variable importance of the nucleotidefrequency and DNAse-seq data based model.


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

Variable importance of the nucleotidefrequency and DNAse-seq data downsampled based model.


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



---
title: "Gradient boosting models"
author: "Pascal Wetzel"
date: "28 August, 2019"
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

A function to do all the analysis steps for a certain dataframe (including model building).


```r
model_analysis <- function(gm12878_df, hesc_df, name){
  # If not already done, convert the annotation column of the dataframes to factors
  gm12878_df$Annotation <- factor(gm12878_df$Annotation)
  hesc_df$Annotation <- factor(hesc_df$Annotation)
  
  # Use the traintest function to get training set, downsampled training set and test set
  traintestsplit <- traintest(gm12878_df, 0.8)
  training <- traintestsplit[[1]]
  downsampled_training <- traintestsplit[[2]]
  testing <- traintestsplit[[3]]
  
  # Use the gradientboosting function to build the model with parameter tuning
  system.time(model <- gradientboosting(training))
  system.time(downsampled_model <- gradientboosting(downsampled_training))
  
  # Best parameters by cross-validation accuracy
  bestTune <- model$bestTune
  downsampled_bestTune <- downsampled_model$bestTune
  
  # All results from parameter tuning
  results <- model$results
  downsampled_results <- downsampled_model$results
  
  # Write the results from parameter tuning to files
  write.table(results, file = paste0("results/", name, "_results.txt"), quote = FALSE, sep = "\t",
              row.names = TRUE, col.names = TRUE)
  write.table(downsampled_results, file = paste0("results/", name, "_downsampled_results.txt"), quote = FALSE, sep = "\t",
              row.names = TRUE, col.names = TRUE)
  
  # Results on the test set
  test_results <- predict(model, subset(testing, select = -Annotation))
  test_results_confmatrix <- confusionMatrix(data = test_results, reference = testing$Annotation)
  downsampled_test_results <- predict(downsampled_model, subset(testing, select = -Annotation))
  downsampled_test_results_confmatrix <- confusionMatrix(data = downsampled_test_results, reference = testing$Annotation)
  
  # Results on the hESC data
  hESC_results <- predict(model, subset(hesc_df, select = -Annotation))
  hESC_results_confmatrix <- confusionMatrix(data = hESC_results, reference = hesc_df$Annotation)
  downsampled_hESC_results <- predict(downsampled_model, subset(hesc_df, select = -Annotation))
  downsampled_hESC_results_confmatrix <- confusionMatrix(data = downsampled_hESC_results, reference = hesc_df$Annotation)

  # Return everything generated in a list
  return(list(model, downsampled_model, training, downsampled_training, # The models and training sets
              bestTune, downsampled_bestTune, results, downsampled_results, # Results from parameter tuning
              test_results_confmatrix, downsampled_test_results_confmatrix, # Resutls from the test set
              hESC_results_confmatrix, downsampled_hESC_results_confmatrix)) # Results from the hESC set
}
```

A function to generate the variable importance.


```r
variable_imp <- function(model, downsampled_model, training, downsampled_training, name){
  # Caret
  varimp <- varImp(model)
  downsampled_varimp <- varImp(downsampled_model)
  # DALEX
  explainer <- explain(model, data = subset(training, select = -c(1,2,3,Annotation)),
                            y = as.numeric(training$Annotation), label = paste0("Variable importance ", name, " data (DALEX)"))
  vi <- variable_importance(explainer, n_sample = -1)
  downsampled_explainer <- explain(downsampled_model, data = subset(downsampled_training, select = -c(1,2,3,Annotation)),
                                        y = as.numeric(downsampled_training$Annotation),
                                        label = paste0("Variable importance ", name, " downsampled data (DALEX)"))
  downsampled_vi <- variable_importance(downsampled_explainer, n_sample = -1)
  
  # Return the variable importance
  return(list(varimp, downsampled_varimp, vi, downsampled_vi))
}
```

## Models {.tabset .tabset-fade .tabset-pills}

1. Build models with different data types
2. Write the results of parameter tuning to a file.
3. Test the model on the test set
4. Test the model on the hESC set
5. Check the variable importance

### Full data model

A model based on all data.


```r
# Build the full dataframe
full_df <- cbind(nucleotidefreq, cage$plussignal, cage$minussignal, dnase$signals, groseq$plussignal, groseq$minussignal, h3k27ac$signals,
            h3k4me1$signals, polr2a$signals, rnaseq$plussignal, rnaseq$minussignal, totalrnaseq$plussignal, totalrnaseq$minussignal)
full_df$Annotation <- factor(full_df$Annotation)

# Boxplot of kmers
boxplot(full_df[,5:89],outline=FALSE,col="cornflowerblue", main="kmers signals", xlab="kmers", ylab="Signals")
```

![](ml_files/figure-html/full data-1.png)<!-- -->

```r
# hesc dataframe
full_df_h <- cbind(nucleotidefreq_h, cage_h$plussignal, cage_h$minussignal, dnase_h$signals, groseq_h$plussignal, groseq_h$minussignal,
              h3k27ac_h$signals, h3k4me1_h$signals, polr2a_h$signals, rnaseq_h$plussignal, rnaseq_h$minussignal,
              totalrnaseq_h$plussignal, totalrnaseq_h$minussignal)
full_df_h$Annotation <- factor(full_df_h$Annotation)
colnames(full_df_h) <- colnames(full_df) # Gm12878 and hESC dataframe must have the same colnames

# Call the model_analysis function to get all the results
full_analysis <- model_analysis(full_df, full_df_h, "full")
full_model <- full_analysis[[1]]
full_downsampled_model <- full_analysis[[2]]
full_training <- full_analysis[[3]]
full_downsampled_training <- full_analysis[[4]]
full_bestTune <- full_analysis[[5]]
full_downsampled_bestTune <- full_analysis[[6]]
full_results <- full_analysis[[7]]
full_downsampled_results <- full_analysis[[8]]
full_test_results_confmatrix <- full_analysis[[9]]
full_downsampled_test_results_confmatrix <- full_analysis[[10]]
full_hESC_results_confmatrix <- full_analysis[[11]]
full_downsampled_hESC_results_confmatrix <- full_analysis[[12]]
```

The best parameters by cross-validation accuracy.


```r
# Best parameters by cross-validation accuracy
full_bestTune
```

```
##   nrounds max_depth  eta gamma colsample_bytree min_child_weight subsample
## 4     500         6 0.05     0                1                1         1
```

```r
full_downsampled_bestTune
```

```
##   nrounds max_depth  eta gamma colsample_bytree min_child_weight subsample
## 4     500         6 0.05     0                1                1         1
```

The results from parameter tuning.


```r
# All results from parameter tuning
full_results
```

```
##     eta max_depth gamma colsample_bytree min_child_weight subsample
## 1  0.05         4     0                1                1         1
## 7  0.10         4     0                1                1         1
## 3  0.05         6     0                1                1         1
## 9  0.10         6     0                1                1         1
## 5  0.05         8     0                1                1         1
## 11 0.10         8     0                1                1         1
## 2  0.05         4     0                1                1         1
## 8  0.10         4     0                1                1         1
## 4  0.05         6     0                1                1         1
## 10 0.10         6     0                1                1         1
## 6  0.05         8     0                1                1         1
## 12 0.10         8     0                1                1         1
##    nrounds  Accuracy     Kappa  AccuracySD     KappaSD
## 1      200 0.9060259 0.7672923 0.003452268 0.008888631
## 7      200 0.9088125 0.7746423 0.002746595 0.007173321
## 3      200 0.9095850 0.7766068 0.003115942 0.007919343
## 9      200 0.9109922 0.7801817 0.003087736 0.008178755
## 5      200 0.9103024 0.7782080 0.003333882 0.008590184
## 11     200 0.9115163 0.7812768 0.002603854 0.006679504
## 2      500 0.9100541 0.7777571 0.003424237 0.008732615
## 8      500 0.9110750 0.7802681 0.003060400 0.008032200
## 4      500 0.9124821 0.7837668 0.003712119 0.009461882
## 10     500 0.9114889 0.7813311 0.002856166 0.007679974
## 6      500 0.9118199 0.7822369 0.002452622 0.006214007
## 12     500 0.9119026 0.7825855 0.002656435 0.006699865
```

```r
full_downsampled_results
```

```
##     eta max_depth gamma colsample_bytree min_child_weight subsample
## 1  0.05         4     0                1                1         1
## 7  0.10         4     0                1                1         1
## 3  0.05         6     0                1                1         1
## 9  0.10         6     0                1                1         1
## 5  0.05         8     0                1                1         1
## 11 0.10         8     0                1                1         1
## 2  0.05         4     0                1                1         1
## 8  0.10         4     0                1                1         1
## 4  0.05         6     0                1                1         1
## 10 0.10         6     0                1                1         1
## 6  0.05         8     0                1                1         1
## 12 0.10         8     0                1                1         1
##    nrounds  Accuracy     Kappa  AccuracySD     KappaSD
## 1      200 0.8928917 0.7857834 0.003670658 0.007341316
## 7      200 0.8958096 0.7916193 0.002365536 0.004731072
## 3      200 0.8948052 0.7896103 0.003675589 0.007351179
## 9      200 0.8962402 0.7924804 0.003366775 0.006733549
## 5      200 0.8948053 0.7896106 0.004887714 0.009775428
## 11     200 0.8950919 0.7901838 0.005060264 0.010120529
## 2      500 0.8963356 0.7926711 0.002326874 0.004653748
## 8      500 0.8966224 0.7932448 0.002843279 0.005686557
## 4      500 0.8974839 0.7949678 0.003442504 0.006885009
## 10     500 0.8974836 0.7949672 0.003013972 0.006027944
## 6      500 0.8958096 0.7916191 0.004146846 0.008293693
## 12     500 0.8966705 0.7933409 0.004112255 0.008224511
```

The variable importance for the models based on caret::varImp() and DALEX::variable_importance.


```r
# Call the variable_imp function to get the variable importance
full_varimp <- variable_imp(full_model, full_downsampled_model, full_training, full_downsampled_training, "full")
full_caret <- full_varimp[[1]]
full_downsampled_caret <- full_varimp[[2]]
full_DALEX <- full_varimp[[3]]
full_downsampled_DALEX <- full_varimp[[4]]

# Plot the variable importance
plot(full_caret, top = 10, main = "Variable importance full data (caret)")
```

![](ml_files/figure-html/full variable importance-1.png)<!-- -->

```r
plot(full_DALEX)
```

![](ml_files/figure-html/full variable importance-2.png)<!-- -->

```r
plot(full_downsampled_caret, top = 10, main = "Variable importance full downsampled data (caret)")
```

![](ml_files/figure-html/full variable importance-3.png)<!-- -->

```r
plot(full_downsampled_DALEX)
```

![](ml_files/figure-html/full variable importance-4.png)<!-- -->

### Nucleotidefrequency based model

A model based only on the nucleotidefrequency.


```r
# Call the model_analysis function to get all the results
nucleotide_analysis <- model_analysis(nucleotidefreq, nucleotidefreq_h, "nucleotide")
nucleotide_model <- nucleotide_analysis[[1]]
nucleotide_downsampled_model <- nucleotide_analysis[[2]]
nucleotide_training <- nucleotide_analysis[[3]]
nucleotide_downsampled_training <- nucleotide_analysis[[4]]
nucleotide_bestTune <- nucleotide_analysis[[5]]
nucleotide_downsampled_bestTune <- nucleotide_analysis[[6]]
nucleotide_results <- nucleotide_analysis[[7]]
nucleotide_downsampled_results <- nucleotide_analysis[[8]]
nucleotide_test_results_confmatrix <- nucleotide_analysis[[9]]
nucleotide_downsampled_test_results_confmatrix <- nucleotide_analysis[[10]]
nucleotide_hESC_results_confmatrix <- nucleotide_analysis[[11]]
nucleotide_downsampled_hESC_results_confmatrix <- nucleotide_analysis[[12]]
```

The best parameters by cross-validation accuracy.


```r
# Best parameters by cross-validation accuracy
nucleotide_bestTune
```

```
##   nrounds max_depth eta gamma colsample_bytree min_child_weight subsample
## 8     500         4 0.1     0                1                1         1
```

```r
nucleotide_downsampled_bestTune
```

```
##   nrounds max_depth  eta gamma colsample_bytree min_child_weight subsample
## 2     500         4 0.05     0                1                1         1
```

The results from parameter tuning.


```r
# All results from parameter tuning
nucleotide_results
```

```
##     eta max_depth gamma colsample_bytree min_child_weight subsample
## 1  0.05         4     0                1                1         1
## 7  0.10         4     0                1                1         1
## 3  0.05         6     0                1                1         1
## 9  0.10         6     0                1                1         1
## 5  0.05         8     0                1                1         1
## 11 0.10         8     0                1                1         1
## 2  0.05         4     0                1                1         1
## 8  0.10         4     0                1                1         1
## 4  0.05         6     0                1                1         1
## 10 0.10         6     0                1                1         1
## 6  0.05         8     0                1                1         1
## 12 0.10         8     0                1                1         1
##    nrounds  Accuracy     Kappa  AccuracySD     KappaSD
## 1      200 0.7522347 0.2777564 0.003310957 0.010080371
## 7      200 0.7569803 0.3185403 0.004217227 0.012569094
## 3      200 0.7548559 0.3080198 0.003875920 0.012343265
## 9      200 0.7544419 0.3223060 0.002291415 0.006461208
## 5      200 0.7562907 0.3176191 0.001722142 0.005286909
## 11     200 0.7544970 0.3222841 0.004739141 0.015441137
## 2      500 0.7577253 0.3241055 0.004137858 0.012164326
## 8      500 0.7578082 0.3377909 0.003887235 0.010321729
## 4      500 0.7562354 0.3278849 0.003447424 0.009497970
## 10     500 0.7537797 0.3289161 0.003685214 0.009834520
## 6      500 0.7560976 0.3259139 0.001823692 0.005958717
## 12     500 0.7552971 0.3302504 0.003897483 0.011141599
```

```r
nucleotide_downsampled_results
```

```
##     eta max_depth gamma colsample_bytree min_child_weight subsample
## 1  0.05         4     0                1                1         1
## 7  0.10         4     0                1                1         1
## 3  0.05         6     0                1                1         1
## 9  0.10         6     0                1                1         1
## 5  0.05         8     0                1                1         1
## 11 0.10         8     0                1                1         1
## 2  0.05         4     0                1                1         1
## 8  0.10         4     0                1                1         1
## 4  0.05         6     0                1                1         1
## 10 0.10         6     0                1                1         1
## 6  0.05         8     0                1                1         1
## 12 0.10         8     0                1                1         1
##    nrounds  Accuracy     Kappa  AccuracySD    KappaSD
## 1      200 0.6954657 0.3909318 0.007088964 0.01418018
## 7      200 0.7009670 0.4019342 0.007108260 0.01421850
## 3      200 0.6990057 0.3980119 0.010553129 0.02110785
## 9      200 0.6977147 0.3954297 0.010282517 0.02056602
## 5      200 0.6961835 0.3923669 0.008709794 0.01742141
## 11     200 0.6960396 0.3920792 0.009240540 0.01848262
## 2      500 0.7012060 0.4024124 0.009128109 0.01825877
## 8      500 0.7009667 0.4019337 0.004712205 0.00942396
## 4      500 0.6979532 0.3959068 0.010082447 0.02016655
## 10     500 0.6949876 0.3899751 0.010491094 0.02098247
## 6      500 0.6998190 0.3996381 0.006572147 0.01314520
## 12     500 0.6923085 0.3846164 0.009218154 0.01843790
```

The variable importance for the models based on caret::varImp() and DALEX::variable_importance.


```r
# Call the variable_imp function to get the variable importance
nucleotide_varimp <- variable_imp(nucleotide_model, nucleotide_downsampled_model,
                                  nucleotide_training, nucleotide_downsampled_training, "nucleotide")
nucleotide_caret <- nucleotide_varimp[[1]]
nucleotide_downsampled_caret <- nucleotide_varimp[[2]]
nucleotide_DALEX <- nucleotide_varimp[[3]]
nucleotide_downsampled_DALEX <- nucleotide_varimp[[4]]

# Plot the variable importance
plot(nucleotide_caret, top = 10, main = "Variable importance nucleotide data (caret)")
```

![](ml_files/figure-html/nucleotide variable importance-1.png)<!-- -->

```r
plot(nucleotide_DALEX)
```

![](ml_files/figure-html/nucleotide variable importance-2.png)<!-- -->

```r
plot(nucleotide_downsampled_caret, top = 10, main = "Variable importance nucleotide downsampled data (caret)")
```

![](ml_files/figure-html/nucleotide variable importance-3.png)<!-- -->

```r
plot(nucleotide_downsampled_DALEX)
```

![](ml_files/figure-html/nucleotide variable importance-4.png)<!-- -->

### Nucleotidefrequency and DNAse-seq based model

A model based on the nucleotidefrequency and DNAse-seq data.


```r
# Build the dataframe with nucleotidefreq and DNAse-seq data
nucleotide_dnase_df <- cbind(nucleotidefreq, dnase$signals)
nucleotide_dnase_df$Annotation <- factor(nucleotide_dnase_df$Annotation)

# hesc dataframe
nucleotide_dnase_df_h <- cbind(nucleotidefreq_h, dnase_h$signals)
nucleotide_dnase_df_h$Annotation <- factor(nucleotide_dnase_df_h$Annotation)
colnames(nucleotide_dnase_df_h) <- colnames(nucleotide_dnase_df) # Gm12878 and hESC dataframe must have the same colnames

# Call the model_analysis function to get all the results
nucleotide_dnase_analysis <- model_analysis(nucleotide_dnase_df, nucleotide_dnase_df_h, "nucleotide_dnase")
nucleotide_dnase_model <- nucleotide_dnase_analysis[[1]]
nucleotide_dnase_downsampled_model <- nucleotide_dnase_analysis[[2]]
nucleotide_dnase_training <- nucleotide_dnase_analysis[[3]]
nucleotide_dnase_downsampled_training <- nucleotide_dnase_analysis[[4]]
nucleotide_dnase_bestTune <- nucleotide_dnase_analysis[[5]]
nucleotide_dnase_downsampled_bestTune <- nucleotide_dnase_analysis[[6]]
nucleotide_dnase_results <- nucleotide_dnase_analysis[[7]]
nucleotide_dnase_downsampled_results <- nucleotide_dnase_analysis[[8]]
nucleotide_dnase_test_results_confmatrix <- nucleotide_dnase_analysis[[9]]
nucleotide_dnase_downsampled_test_results_confmatrix <- nucleotide_dnase_analysis[[10]]
nucleotide_dnase_hESC_results_confmatrix <- nucleotide_dnase_analysis[[11]]
nucleotide_dnase_downsampled_hESC_results_confmatrix <- nucleotide_dnase_analysis[[12]]
```

The best parameters by cross-validation accuracy.


```r
# Best parameters by cross-validation accuracy
nucleotide_dnase_bestTune
```

```
##   nrounds max_depth  eta gamma colsample_bytree min_child_weight subsample
## 5     200         8 0.05     0                1                1         1
```

```r
nucleotide_dnase_downsampled_bestTune
```

```
##   nrounds max_depth  eta gamma colsample_bytree min_child_weight subsample
## 2     500         4 0.05     0                1                1         1
```

The results from parameter tuning.


```r
# All results from parameter tuning
nucleotide_dnase_results
```

```
##     eta max_depth gamma colsample_bytree min_child_weight subsample
## 1  0.05         4     0                1                1         1
## 7  0.10         4     0                1                1         1
## 3  0.05         6     0                1                1         1
## 9  0.10         6     0                1                1         1
## 5  0.05         8     0                1                1         1
## 11 0.10         8     0                1                1         1
## 2  0.05         4     0                1                1         1
## 8  0.10         4     0                1                1         1
## 4  0.05         6     0                1                1         1
## 10 0.10         6     0                1                1         1
## 6  0.05         8     0                1                1         1
## 12 0.10         8     0                1                1         1
##    nrounds  Accuracy     Kappa  AccuracySD    KappaSD
## 1      200 0.8977761 0.7468003 0.005253787 0.01316716
## 7      200 0.8984935 0.7487446 0.004511949 0.01111004
## 3      200 0.8987970 0.7493410 0.004076303 0.01011521
## 9      200 0.8976381 0.7467030 0.006071875 0.01477966
## 5      200 0.8989626 0.7496391 0.004148006 0.01058463
## 11     200 0.8969484 0.7445858 0.006148200 0.01539042
## 2      500 0.8981072 0.7477683 0.004703208 0.01173790
## 8      500 0.8976106 0.7467526 0.004078352 0.00993204
## 4      500 0.8983003 0.7480301 0.004197135 0.01022145
## 10     500 0.8965621 0.7438750 0.005429049 0.01341065
## 6      500 0.8969484 0.7446851 0.005083651 0.01287847
## 12     500 0.8962586 0.7430722 0.006184818 0.01526365
```

```r
nucleotide_dnase_downsampled_results
```

```
##     eta max_depth gamma colsample_bytree min_child_weight subsample
## 1  0.05         4     0                1                1         1
## 7  0.10         4     0                1                1         1
## 3  0.05         6     0                1                1         1
## 9  0.10         6     0                1                1         1
## 5  0.05         8     0                1                1         1
## 11 0.10         8     0                1                1         1
## 2  0.05         4     0                1                1         1
## 8  0.10         4     0                1                1         1
## 4  0.05         6     0                1                1         1
## 10 0.10         6     0                1                1         1
## 6  0.05         8     0                1                1         1
## 12 0.10         8     0                1                1         1
##    nrounds  Accuracy     Kappa  AccuracySD     KappaSD
## 1      200 0.8839458 0.7678917 0.005212333 0.010424822
## 7      200 0.8819848 0.7639696 0.005779980 0.011560197
## 3      200 0.8823674 0.7647348 0.006572879 0.013146255
## 9      200 0.8825110 0.7650220 0.006875447 0.013751361
## 5      200 0.8825586 0.7651170 0.004451793 0.008904214
## 11     200 0.8820803 0.7641605 0.004863464 0.009727267
## 2      500 0.8840416 0.7680832 0.005658802 0.011318059
## 8      500 0.8821282 0.7642563 0.006779009 0.013558501
## 4      500 0.8832764 0.7665527 0.008870205 0.017740876
## 10     500 0.8816976 0.7633952 0.006605071 0.013210597
## 6      500 0.8823194 0.7646386 0.005326739 0.010654094
## 12     500 0.8818890 0.7637779 0.004927660 0.009855622
```

The variable importance for the models based on caret::varImp() and DALEX::variable_importance.


```r
# Call the variable_imp function to get the variable importance
nucleotide_dnase_varimp <- variable_imp(nucleotide_dnase_model, nucleotide_dnase_downsampled_model,
                                  nucleotide_dnase_training, nucleotide_dnase_downsampled_training, "nucleotide_dnase")
nucleotide_dnase_caret <- nucleotide_dnase_varimp[[1]]
nucleotide_dnase_downsampled_caret <- nucleotide_dnase_varimp[[2]]
nucleotide_dnase_DALEX <- nucleotide_dnase_varimp[[3]]
nucleotide_dnase_downsampled_DALEX <- nucleotide_dnase_varimp[[4]]

# Plot the variable importance
plot(nucleotide_dnase_caret, top = 10, main = "Variable importance nucleotide_dnase data (caret)")
```

![](ml_files/figure-html/nucleotide dnase variable importance-1.png)<!-- -->

```r
plot(nucleotide_dnase_DALEX)
```

![](ml_files/figure-html/nucleotide dnase variable importance-2.png)<!-- -->

```r
plot(nucleotide_dnase_downsampled_caret, top = 10, main = "Variable importance nucleotide_dnase downsampled data (caret)")
```

![](ml_files/figure-html/nucleotide dnase variable importance-3.png)<!-- -->

```r
plot(nucleotide_dnase_downsampled_DALEX)
```

![](ml_files/figure-html/nucleotide dnase variable importance-4.png)<!-- -->

### Nucleotidefrequency and RNA-seq based model

A model based on the nucleotidefrequency and RNA-seq data.


```r
# Build the dataframe with nucleotidefreq and RNA-seq data
nucleotide_rnaseq_df <- cbind(nucleotidefreq, rnaseq$plussignal, rnaseq$minussignal)
nucleotide_rnaseq_df$Annotation <- factor(nucleotide_rnaseq_df$Annotation)

# hesc dataframe
nucleotide_rnaseq_df_h <- cbind(nucleotidefreq_h, rnaseq_h$plussignal, rnaseq_h$minussignal)
nucleotide_rnaseq_df_h$Annotation <- factor(nucleotide_rnaseq_df_h$Annotation)
colnames(nucleotide_rnaseq_df_h) <- colnames(nucleotide_rnaseq_df) # Gm12878 and hESC dataframe must have the same colnames

# Call the model_analysis function to get all the results
nucleotide_rnaseq_analysis <- model_analysis(nucleotide_rnaseq_df, nucleotide_rnaseq_df_h, "nucleotide_rnaseq")
nucleotide_rnaseq_model <- nucleotide_rnaseq_analysis[[1]]
nucleotide_rnaseq_downsampled_model <- nucleotide_rnaseq_analysis[[2]]
nucleotide_rnaseq_training <- nucleotide_rnaseq_analysis[[3]]
nucleotide_rnaseq_downsampled_training <- nucleotide_rnaseq_analysis[[4]]
nucleotide_rnaseq_bestTune <- nucleotide_rnaseq_analysis[[5]]
nucleotide_rnaseq_downsampled_bestTune <- nucleotide_rnaseq_analysis[[6]]
nucleotide_rnaseq_results <- nucleotide_rnaseq_analysis[[7]]
nucleotide_rnaseq_downsampled_results <- nucleotide_rnaseq_analysis[[8]]
nucleotide_rnaseq_test_results_confmatrix <- nucleotide_rnaseq_analysis[[9]]
nucleotide_rnaseq_downsampled_test_results_confmatrix <- nucleotide_rnaseq_analysis[[10]]
nucleotide_rnaseq_hESC_results_confmatrix <- nucleotide_rnaseq_analysis[[11]]
nucleotide_rnaseq_downsampled_hESC_results_confmatrix <- nucleotide_rnaseq_analysis[[12]]
```

The best parameters by cross-validation accuracy.


```r
# Best parameters by cross-validation accuracy
nucleotide_rnaseq_bestTune
```

```
##   nrounds max_depth  eta gamma colsample_bytree min_child_weight subsample
## 2     500         4 0.05     0                1                1         1
```

```r
nucleotide_rnaseq_downsampled_bestTune
```

```
##   nrounds max_depth  eta gamma colsample_bytree min_child_weight subsample
## 2     500         4 0.05     0                1                1         1
```

The results from parameter tuning.


```r
# All results from parameter tuning
nucleotide_rnaseq_results
```

```
##     eta max_depth gamma colsample_bytree min_child_weight subsample
## 1  0.05         4     0                1                1         1
## 7  0.10         4     0                1                1         1
## 3  0.05         6     0                1                1         1
## 9  0.10         6     0                1                1         1
## 5  0.05         8     0                1                1         1
## 11 0.10         8     0                1                1         1
## 2  0.05         4     0                1                1         1
## 8  0.10         4     0                1                1         1
## 4  0.05         6     0                1                1         1
## 10 0.10         6     0                1                1         1
## 6  0.05         8     0                1                1         1
## 12 0.10         8     0                1                1         1
##    nrounds  Accuracy     Kappa  AccuracySD     KappaSD
## 1      200 0.7527865 0.2735944 0.004316402 0.015070268
## 7      200 0.7596565 0.3250227 0.005011727 0.015873634
## 3      200 0.7578908 0.3148090 0.003829968 0.013084118
## 9      200 0.7569250 0.3303688 0.005576734 0.015106514
## 5      200 0.7573665 0.3203820 0.005777435 0.016549681
## 11     200 0.7553247 0.3253953 0.003997757 0.010872659
## 2      500 0.7603739 0.3310073 0.003802614 0.011667320
## 8      500 0.7591321 0.3422647 0.006065931 0.017384041
## 4      500 0.7594357 0.3378811 0.004863883 0.016414330
## 10     500 0.7551040 0.3356281 0.004309768 0.013010412
## 6      500 0.7568145 0.3280492 0.006136196 0.015980074
## 12     500 0.7543867 0.3276593 0.003283336 0.008828732
```

```r
nucleotide_rnaseq_downsampled_results
```

```
##     eta max_depth gamma colsample_bytree min_child_weight subsample
## 1  0.05         4     0                1                1         1
## 7  0.10         4     0                1                1         1
## 3  0.05         6     0                1                1         1
## 9  0.10         6     0                1                1         1
## 5  0.05         8     0                1                1         1
## 11 0.10         8     0                1                1         1
## 2  0.05         4     0                1                1         1
## 8  0.10         4     0                1                1         1
## 4  0.05         6     0                1                1         1
## 10 0.10         6     0                1                1         1
## 6  0.05         8     0                1                1         1
## 12 0.10         8     0                1                1         1
##    nrounds  Accuracy     Kappa  AccuracySD     KappaSD
## 1      200 0.7015407 0.4030826 0.005439167 0.010876098
## 7      200 0.7063247 0.4126503 0.005353563 0.010706701
## 3      200 0.7061804 0.4123618 0.003203466 0.006404645
## 9      200 0.7043154 0.4086317 0.005899513 0.011796824
## 5      200 0.7048418 0.4096842 0.005053356 0.010107033
## 11     200 0.7048411 0.4096832 0.005242003 0.010481710
## 2      500 0.7127347 0.4254701 0.005237530 0.010473156
## 8      500 0.7081899 0.4163805 0.005695310 0.011389933
## 4      500 0.7085725 0.4171458 0.002779333 0.005557089
## 10     500 0.7022583 0.4045175 0.005348970 0.010695840
## 6      500 0.7082383 0.4164776 0.005407014 0.010814614
## 12     500 0.7036930 0.4073864 0.004999931 0.009997164
```

The variable importance for the models based on caret::varImp() and DALEX::variable_importance.


```r
# Call the variable_imp function to get the variable importance
nucleotide_rnaseq_varimp <- variable_imp(nucleotide_rnaseq_model, nucleotide_rnaseq_downsampled_model,
                                        nucleotide_rnaseq_training, nucleotide_rnaseq_downsampled_training, "nucleotide_rnaseq")
nucleotide_rnaseq_caret <- nucleotide_rnaseq_varimp[[1]]
nucleotide_rnaseq_downsampled_caret <- nucleotide_rnaseq_varimp[[2]]
nucleotide_rnaseq_DALEX <- nucleotide_rnaseq_varimp[[3]]
nucleotide_rnaseq_downsampled_DALEX <- nucleotide_rnaseq_varimp[[4]]

# Plot the variable importance
plot(nucleotide_rnaseq_caret, top = 10, main = "Variable importance nucleotide_rnaseq data (caret)")
```

![](ml_files/figure-html/nucleotide rna variable importance-1.png)<!-- -->

```r
plot(nucleotide_rnaseq_DALEX)
```

![](ml_files/figure-html/nucleotide rna variable importance-2.png)<!-- -->

```r
plot(nucleotide_rnaseq_downsampled_caret, top = 10, main = "Variable importance nucleotide_rnaseq downsampled data (caret)")
```

![](ml_files/figure-html/nucleotide rna variable importance-3.png)<!-- -->

```r
plot(nucleotide_rnaseq_downsampled_DALEX)
```

![](ml_files/figure-html/nucleotide rna variable importance-4.png)<!-- -->

### Nucleotidefrequency and totalRNA-seq based model

A model based on the nucleotidefrequency and totalRNA-seq data.


```r
# Build the dataframe with nucleotidefreq and totalRNA-seq data
nucleotide_totalrnaseq_df <- cbind(nucleotidefreq, totalrnaseq$plussignal, totalrnaseq$minussignal)
nucleotide_totalrnaseq_df$Annotation <- factor(nucleotide_totalrnaseq_df$Annotation)

# hesc dataframe
nucleotide_totalrnaseq_df_h <- cbind(nucleotidefreq_h, totalrnaseq_h$plussignal, totalrnaseq_h$minussignal)
nucleotide_totalrnaseq_df_h$Annotation <- factor(nucleotide_totalrnaseq_df_h$Annotation)
colnames(nucleotide_totalrnaseq_df_h) <- colnames(nucleotide_totalrnaseq_df) # Gm12878 and hESC dataframe must have the same colnames

# Call the model_analysis function to get all the results
nucleotide_totalrnaseq_analysis <- model_analysis(nucleotide_totalrnaseq_df, nucleotide_totalrnaseq_df_h, "nucleotide_totalrnaseq")
nucleotide_totalrnaseq_model <- nucleotide_totalrnaseq_analysis[[1]]
nucleotide_totalrnaseq_downsampled_model <- nucleotide_totalrnaseq_analysis[[2]]
nucleotide_totalrnaseq_training <- nucleotide_totalrnaseq_analysis[[3]]
nucleotide_totalrnaseq_downsampled_training <- nucleotide_totalrnaseq_analysis[[4]]
nucleotide_totalrnaseq_bestTune <- nucleotide_totalrnaseq_analysis[[5]]
nucleotide_totalrnaseq_downsampled_bestTune <- nucleotide_totalrnaseq_analysis[[6]]
nucleotide_totalrnaseq_results <- nucleotide_totalrnaseq_analysis[[7]]
nucleotide_totalrnaseq_downsampled_results <- nucleotide_totalrnaseq_analysis[[8]]
nucleotide_totalrnaseq_test_results_confmatrix <- nucleotide_totalrnaseq_analysis[[9]]
nucleotide_totalrnaseq_downsampled_test_results_confmatrix <- nucleotide_totalrnaseq_analysis[[10]]
nucleotide_totalrnaseq_hESC_results_confmatrix <- nucleotide_totalrnaseq_analysis[[11]]
nucleotide_totalrnaseq_downsampled_hESC_results_confmatrix <- nucleotide_totalrnaseq_analysis[[12]]
```

The best parameters by cross-validation accuracy.


```r
# Best parameters by cross-validation accuracy
nucleotide_totalrnaseq_bestTune
```

```
##   nrounds max_depth  eta gamma colsample_bytree min_child_weight subsample
## 2     500         4 0.05     0                1                1         1
```

```r
nucleotide_totalrnaseq_downsampled_bestTune
```

```
##   nrounds max_depth eta gamma colsample_bytree min_child_weight subsample
## 8     500         4 0.1     0                1                1         1
```

The results from parameter tuning.


```r
# All results from parameter tuning
nucleotide_totalrnaseq_results
```

```
##     eta max_depth gamma colsample_bytree min_child_weight subsample
## 1  0.05         4     0                1                1         1
## 7  0.10         4     0                1                1         1
## 3  0.05         6     0                1                1         1
## 9  0.10         6     0                1                1         1
## 5  0.05         8     0                1                1         1
## 11 0.10         8     0                1                1         1
## 2  0.05         4     0                1                1         1
## 8  0.10         4     0                1                1         1
## 4  0.05         6     0                1                1         1
## 10 0.10         6     0                1                1         1
## 6  0.05         8     0                1                1         1
## 12 0.10         8     0                1                1         1
##    nrounds  Accuracy     Kappa  AccuracySD     KappaSD
## 1      200 0.7536972 0.2782422 0.002343689 0.009037946
## 7      200 0.7592153 0.3242814 0.001767139 0.007879905
## 3      200 0.7586084 0.3159501 0.001843370 0.007407815
## 9      200 0.7583600 0.3346788 0.002890312 0.009886324
## 5      200 0.7595465 0.3255778 0.001489638 0.005313049
## 11     200 0.7583049 0.3340566 0.004815491 0.014471671
## 2      500 0.7620296 0.3357876 0.002255143 0.008546509
## 8      500 0.7614227 0.3485401 0.002670769 0.009028457
## 4      500 0.7610640 0.3434104 0.002002729 0.005932259
## 10     500 0.7584704 0.3456336 0.003364120 0.010539976
## 6      500 0.7604017 0.3397081 0.001747772 0.007307066
## 12     500 0.7578910 0.3366576 0.002051648 0.007408906
```

```r
nucleotide_totalrnaseq_downsampled_results
```

```
##     eta max_depth gamma colsample_bytree min_child_weight subsample
## 1  0.05         4     0                1                1         1
## 7  0.10         4     0                1                1         1
## 3  0.05         6     0                1                1         1
## 9  0.10         6     0                1                1         1
## 5  0.05         8     0                1                1         1
## 11 0.10         8     0                1                1         1
## 2  0.05         4     0                1                1         1
## 8  0.10         4     0                1                1         1
## 4  0.05         6     0                1                1         1
## 10 0.10         6     0                1                1         1
## 6  0.05         8     0                1                1         1
## 12 0.10         8     0                1                1         1
##    nrounds  Accuracy     Kappa  AccuracySD     KappaSD
## 1      200 0.7011569 0.4023138 0.004978478 0.009956956
## 7      200 0.7069934 0.4139867 0.002525999 0.005051998
## 3      200 0.7032620 0.4065239 0.007154821 0.014309643
## 9      200 0.7067059 0.4134119 0.006551994 0.013103989
## 5      200 0.7046022 0.4092043 0.002506090 0.005012180
## 11     200 0.7025450 0.4050901 0.003246788 0.006493575
## 2      500 0.7086672 0.4173343 0.006471180 0.012942361
## 8      500 0.7101507 0.4203014 0.006371878 0.012743756
## 4      500 0.7047938 0.4095875 0.004953802 0.009907603
## 10     500 0.7057975 0.4115949 0.005348674 0.010697347
## 6      500 0.7076638 0.4153277 0.004137562 0.008275124
## 12     500 0.7023534 0.4047068 0.003176287 0.006352573
```

The variable importance for the models based on caret::varImp() and DALEX::variable_importance.


```r
# Call the variable_imp function to get the variable importance
nucleotide_totalrnaseq_varimp <- variable_imp(nucleotide_totalrnaseq_model, nucleotide_totalrnaseq_downsampled_model,
                                         nucleotide_totalrnaseq_training, nucleotide_totalrnaseq_downsampled_training,
                                         "nucleotide_totalrnaseq")
nucleotide_totalrnaseq_caret <- nucleotide_totalrnaseq_varimp[[1]]
nucleotide_totalrnaseq_downsampled_caret <- nucleotide_totalrnaseq_varimp[[2]]
nucleotide_totalrnaseq_DALEX <- nucleotide_totalrnaseq_varimp[[3]]
nucleotide_totalrnaseq_downsampled_DALEX <- nucleotide_totalrnaseq_varimp[[4]]

# Plot the variable importance
plot(nucleotide_totalrnaseq_caret, top = 10, main = "Variable importance nucleotide_totalrnaseq data (caret)")
```

![](ml_files/figure-html/nucleotide totalrna variable importance-1.png)<!-- -->

```r
plot(nucleotide_totalrnaseq_DALEX)
```

![](ml_files/figure-html/nucleotide totalrna variable importance-2.png)<!-- -->

```r
plot(nucleotide_totalrnaseq_downsampled_caret, top = 10, main = "Variable importance nucleotide_totalrnaseq downsampled data (caret)")
```

![](ml_files/figure-html/nucleotide totalrna variable importance-3.png)<!-- -->

```r
plot(nucleotide_totalrnaseq_downsampled_DALEX)
```

![](ml_files/figure-html/nucleotide totalrna variable importance-4.png)<!-- -->

### Nucleotidefrequency and H3K27ac based model

A model based on the nucleotidefrequency and H3K27ac data.


```r
# Build the dataframe with nucleotidefreq and H3K27ac data
nucleotide_h3k27ac_df <- cbind(nucleotidefreq, h3k27ac$signals)
nucleotide_h3k27ac_df$Annotation <- factor(nucleotide_h3k27ac_df$Annotation)

# hesc dataframe
nucleotide_h3k27ac_df_h <- cbind(nucleotidefreq_h, h3k27ac_h$signals)
nucleotide_h3k27ac_df_h$Annotation <- factor(nucleotide_h3k27ac_df_h$Annotation)
colnames(nucleotide_h3k27ac_df_h) <- colnames(nucleotide_h3k27ac_df) # Gm12878 and hESC dataframe must have the same colnames

# Call the model_analysis function to get all the results
nucleotide_h3k27ac_analysis <- model_analysis(nucleotide_h3k27ac_df, nucleotide_h3k27ac_df_h, "nucleotide_h3k27ac")
nucleotide_h3k27ac_model <- nucleotide_h3k27ac_analysis[[1]]
nucleotide_h3k27ac_downsampled_model <- nucleotide_h3k27ac_analysis[[2]]
nucleotide_h3k27ac_training <- nucleotide_h3k27ac_analysis[[3]]
nucleotide_h3k27ac_downsampled_training <- nucleotide_h3k27ac_analysis[[4]]
nucleotide_h3k27ac_bestTune <- nucleotide_h3k27ac_analysis[[5]]
nucleotide_h3k27ac_downsampled_bestTune <- nucleotide_h3k27ac_analysis[[6]]
nucleotide_h3k27ac_results <- nucleotide_h3k27ac_analysis[[7]]
nucleotide_h3k27ac_downsampled_results <- nucleotide_h3k27ac_analysis[[8]]
nucleotide_h3k27ac_test_results_confmatrix <- nucleotide_h3k27ac_analysis[[9]]
nucleotide_h3k27ac_downsampled_test_results_confmatrix <- nucleotide_h3k27ac_analysis[[10]]
nucleotide_h3k27ac_hESC_results_confmatrix <- nucleotide_h3k27ac_analysis[[11]]
nucleotide_h3k27ac_downsampled_hESC_results_confmatrix <- nucleotide_h3k27ac_analysis[[12]]
```

The best parameters by cross-validation accuracy.


```r
# Best parameters by cross-validation accuracy
nucleotide_h3k27ac_bestTune
```

```
##   nrounds max_depth eta gamma colsample_bytree min_child_weight subsample
## 8     500         4 0.1     0                1                1         1
```

```r
nucleotide_h3k27ac_downsampled_bestTune
```

```
##   nrounds max_depth eta gamma colsample_bytree min_child_weight subsample
## 7     200         4 0.1     0                1                1         1
```

The results from parameter tuning.


```r
# All results from parameter tuning
nucleotide_h3k27ac_results
```

```
##     eta max_depth gamma colsample_bytree min_child_weight subsample
## 1  0.05         4     0                1                1         1
## 7  0.10         4     0                1                1         1
## 3  0.05         6     0                1                1         1
## 9  0.10         6     0                1                1         1
## 5  0.05         8     0                1                1         1
## 11 0.10         8     0                1                1         1
## 2  0.05         4     0                1                1         1
## 8  0.10         4     0                1                1         1
## 4  0.05         6     0                1                1         1
## 10 0.10         6     0                1                1         1
## 6  0.05         8     0                1                1         1
## 12 0.10         8     0                1                1         1
##    nrounds  Accuracy     Kappa  AccuracySD     KappaSD
## 1      200 0.7619466 0.3293735 0.002862481 0.005860415
## 7      200 0.7670506 0.3653368 0.005424887 0.012783245
## 3      200 0.7669959 0.3614725 0.003603079 0.008553641
## 9      200 0.7664992 0.3722840 0.003018570 0.006598988
## 5      200 0.7671612 0.3656230 0.003166678 0.006802655
## 11     200 0.7655058 0.3674351 0.003667973 0.008128611
## 2      500 0.7670782 0.3683176 0.005447906 0.013235748
## 8      500 0.7682370 0.3823415 0.004888535 0.011002167
## 4      500 0.7679889 0.3762832 0.002857559 0.006443913
## 10     500 0.7645401 0.3722389 0.002538854 0.004640603
## 6      500 0.7676855 0.3720161 0.002910030 0.006976157
## 12     500 0.7632710 0.3624990 0.002743043 0.006446005
```

```r
nucleotide_h3k27ac_downsampled_results
```

```
##     eta max_depth gamma colsample_bytree min_child_weight subsample
## 1  0.05         4     0                1                1         1
## 7  0.10         4     0                1                1         1
## 3  0.05         6     0                1                1         1
## 9  0.10         6     0                1                1         1
## 5  0.05         8     0                1                1         1
## 11 0.10         8     0                1                1         1
## 2  0.05         4     0                1                1         1
## 8  0.10         4     0                1                1         1
## 4  0.05         6     0                1                1         1
## 10 0.10         6     0                1                1         1
## 6  0.05         8     0                1                1         1
## 12 0.10         8     0                1                1         1
##    nrounds  Accuracy     Kappa  AccuracySD     KappaSD
## 1      200 0.7209622 0.4419228 0.007805163 0.015614663
## 7      200 0.7262242 0.4524479 0.007113934 0.014231465
## 3      200 0.7258417 0.4516828 0.006711797 0.013426538
## 9      200 0.7251720 0.4503429 0.010180469 0.020363857
## 5      200 0.7239283 0.4478556 0.005096229 0.010195836
## 11     200 0.7200533 0.4401059 0.007515080 0.015032199
## 2      500 0.7252197 0.4504380 0.006429464 0.012862416
## 8      500 0.7237847 0.4475684 0.006419320 0.012842381
## 4      500 0.7239762 0.4479517 0.006355409 0.012712780
## 10     500 0.7226845 0.4453683 0.007846413 0.015695067
## 6      500 0.7224931 0.4449858 0.005907635 0.011817545
## 12     500 0.7207711 0.4415412 0.004757641 0.009517732
```

The variable importance for the models based on caret::varImp() and DALEX::variable_importance.


```r
# Call the variable_imp function to get the variable importance
nucleotide_h3k27ac_varimp <- variable_imp(nucleotide_h3k27ac_model, nucleotide_h3k27ac_downsampled_model,
                                  nucleotide_h3k27ac_training, nucleotide_h3k27ac_downsampled_training, "nucleotide_h3k27ac")
nucleotide_h3k27ac_caret <- nucleotide_h3k27ac_varimp[[1]]
nucleotide_h3k27ac_downsampled_caret <- nucleotide_h3k27ac_varimp[[2]]
nucleotide_h3k27ac_DALEX <- nucleotide_h3k27ac_varimp[[3]]
nucleotide_h3k27ac_downsampled_DALEX <- nucleotide_h3k27ac_varimp[[4]]

# Plot the variable importance
plot(nucleotide_h3k27ac_caret, top = 10, main = "Variable importance nucleotide_h3k27ac data (caret)")
```

![](ml_files/figure-html/nucleotide h3k27ac variable importance-1.png)<!-- -->

```r
plot(nucleotide_h3k27ac_DALEX)
```

![](ml_files/figure-html/nucleotide h3k27ac variable importance-2.png)<!-- -->

```r
plot(nucleotide_h3k27ac_downsampled_caret, top = 10, main = "Variable importance nucleotide_h3k27ac downsampled data (caret)")
```

![](ml_files/figure-html/nucleotide h3k27ac variable importance-3.png)<!-- -->

```r
plot(nucleotide_h3k27ac_downsampled_DALEX)
```

![](ml_files/figure-html/nucleotide h3k27ac variable importance-4.png)<!-- -->

### Nucleotidefrequency and H3K4me1 based model

A model based on the nucleotidefrequency and H3K4me1 data.


```r
# Build the dataframe with nucleotidefreq and H3K4me1 data
nucleotide_h3k4me1_df <- cbind(nucleotidefreq, h3k4me1$signals)
nucleotide_h3k4me1_df$Annotation <- factor(nucleotide_h3k4me1_df$Annotation)

# hesc dataframe
nucleotide_h3k4me1_df_h <- cbind(nucleotidefreq_h, h3k4me1_h$signals)
nucleotide_h3k4me1_df_h$Annotation <- factor(nucleotide_h3k4me1_df_h$Annotation)
colnames(nucleotide_h3k4me1_df_h) <- colnames(nucleotide_h3k4me1_df) # Gm12878 and hESC dataframe must have the same colnames

# Call the model_analysis function to get all the results
nucleotide_h3k4me1_analysis <- model_analysis(nucleotide_h3k4me1_df, nucleotide_h3k4me1_df_h, "nucleotide_h3k4me1")
nucleotide_h3k4me1_model <- nucleotide_h3k4me1_analysis[[1]]
nucleotide_h3k4me1_downsampled_model <- nucleotide_h3k4me1_analysis[[2]]
nucleotide_h3k4me1_training <- nucleotide_h3k4me1_analysis[[3]]
nucleotide_h3k4me1_downsampled_training <- nucleotide_h3k4me1_analysis[[4]]
nucleotide_h3k4me1_bestTune <- nucleotide_h3k4me1_analysis[[5]]
nucleotide_h3k4me1_downsampled_bestTune <- nucleotide_h3k4me1_analysis[[6]]
nucleotide_h3k4me1_results <- nucleotide_h3k4me1_analysis[[7]]
nucleotide_h3k4me1_downsampled_results <- nucleotide_h3k4me1_analysis[[8]]
nucleotide_h3k4me1_test_results_confmatrix <- nucleotide_h3k4me1_analysis[[9]]
nucleotide_h3k4me1_downsampled_test_results_confmatrix <- nucleotide_h3k4me1_analysis[[10]]
nucleotide_h3k4me1_hESC_results_confmatrix <- nucleotide_h3k4me1_analysis[[11]]
nucleotide_h3k4me1_downsampled_hESC_results_confmatrix <- nucleotide_h3k4me1_analysis[[12]]
```

The best parameters by cross-validation accuracy.


```r
# Best parameters by cross-validation accuracy
nucleotide_h3k4me1_bestTune
```

```
##   nrounds max_depth  eta gamma colsample_bytree min_child_weight subsample
## 5     200         8 0.05     0                1                1         1
```

```r
nucleotide_h3k4me1_downsampled_bestTune
```

```
##   nrounds max_depth  eta gamma colsample_bytree min_child_weight subsample
## 2     500         4 0.05     0                1                1         1
```

The results from parameter tuning.


```r
# All results from parameter tuning
nucleotide_h3k4me1_results
```

```
##     eta max_depth gamma colsample_bytree min_child_weight subsample
## 1  0.05         4     0                1                1         1
## 7  0.10         4     0                1                1         1
## 3  0.05         6     0                1                1         1
## 9  0.10         6     0                1                1         1
## 5  0.05         8     0                1                1         1
## 11 0.10         8     0                1                1         1
## 2  0.05         4     0                1                1         1
## 8  0.10         4     0                1                1         1
## 4  0.05         6     0                1                1         1
## 10 0.10         6     0                1                1         1
## 6  0.05         8     0                1                1         1
## 12 0.10         8     0                1                1         1
##    nrounds  Accuracy     Kappa  AccuracySD     KappaSD
## 1      200 0.7622778 0.3261077 0.001728522 0.006342608
## 7      200 0.7670511 0.3651842 0.002452313 0.005871801
## 3      200 0.7658923 0.3585553 0.002211064 0.006293853
## 9      200 0.7668026 0.3742157 0.004086869 0.010216318
## 5      200 0.7682099 0.3677851 0.003274245 0.008191839
## 11     200 0.7634367 0.3624081 0.005082213 0.015864727
## 2      500 0.7672165 0.3689291 0.003106711 0.008410027
## 8      500 0.7671891 0.3787966 0.002784124 0.006456268
## 4      500 0.7672717 0.3742323 0.002841960 0.007268562
## 10     500 0.7613673 0.3647886 0.005779036 0.014584831
## 6      500 0.7667199 0.3706563 0.003899118 0.009610252
## 12     500 0.7624711 0.3628756 0.003502069 0.009857583
```

```r
nucleotide_h3k4me1_downsampled_results
```

```
##     eta max_depth gamma colsample_bytree min_child_weight subsample
## 1  0.05         4     0                1                1         1
## 7  0.10         4     0                1                1         1
## 3  0.05         6     0                1                1         1
## 9  0.10         6     0                1                1         1
## 5  0.05         8     0                1                1         1
## 11 0.10         8     0                1                1         1
## 2  0.05         4     0                1                1         1
## 8  0.10         4     0                1                1         1
## 4  0.05         6     0                1                1         1
## 10 0.10         6     0                1                1         1
## 6  0.05         8     0                1                1         1
## 12 0.10         8     0                1                1         1
##    nrounds  Accuracy     Kappa  AccuracySD    KappaSD
## 1      200 0.7261757 0.4523519 0.008913244 0.01782793
## 7      200 0.7259368 0.4518741 0.009456176 0.01891083
## 3      200 0.7257934 0.4515871 0.008733756 0.01746810
## 9      200 0.7246447 0.4492895 0.010788389 0.02157724
## 5      200 0.7281376 0.4562751 0.007625751 0.01525089
## 11     200 0.7222057 0.4444119 0.005969737 0.01194010
## 2      500 0.7294766 0.4589532 0.009325532 0.01864990
## 8      500 0.7246930 0.4493868 0.008121098 0.01624317
## 4      500 0.7263675 0.4527352 0.007562306 0.01512432
## 10     500 0.7201965 0.4403928 0.005029854 0.01005983
## 6      500 0.7232107 0.4464214 0.006127885 0.01225396
## 12     500 0.7189530 0.4379066 0.005893367 0.01178642
```

The variable importance for the models based on caret::varImp() and DALEX::variable_importance.


```r
# Call the variable_imp function to get the variable importance
nucleotide_h3k4me1_varimp <- variable_imp(nucleotide_h3k4me1_model, nucleotide_h3k4me1_downsampled_model,
                                  nucleotide_h3k4me1_training, nucleotide_h3k4me1_downsampled_training, "nucleotide_h3k4me1")
nucleotide_h3k4me1_caret <- nucleotide_h3k4me1_varimp[[1]]
nucleotide_h3k4me1_downsampled_caret <- nucleotide_h3k4me1_varimp[[2]]
nucleotide_h3k4me1_DALEX <- nucleotide_h3k4me1_varimp[[3]]
nucleotide_h3k4me1_downsampled_DALEX <- nucleotide_h3k4me1_varimp[[4]]

# Plot the variable importance
plot(nucleotide_h3k4me1_caret, top = 10, main = "Variable importance nucleotide_h3k4me1 data (caret)")
```

![](ml_files/figure-html/nucleotide h3k4me1 variable importance-1.png)<!-- -->

```r
plot(nucleotide_h3k4me1_DALEX)
```

![](ml_files/figure-html/nucleotide h3k4me1 variable importance-2.png)<!-- -->

```r
plot(nucleotide_h3k4me1_downsampled_caret, top = 10, main = "Variable importance nucleotide_h3k4me1 downsampled data (caret)")
```

![](ml_files/figure-html/nucleotide h3k4me1 variable importance-3.png)<!-- -->

```r
plot(nucleotide_h3k4me1_downsampled_DALEX)
```

![](ml_files/figure-html/nucleotide h3k4me1 variable importance-4.png)<!-- -->

### Nucleotidefrequency and CAGE based model

A model based on the nucleotidefrequency and CAGE data.


```r
# Build the dataframe with nucleotidefreq and CAGE data
nucleotide_cage_df <- cbind(nucleotidefreq, cage$plussignal, cage$minussignal)
nucleotide_cage_df$Annotation <- factor(nucleotide_cage_df$Annotation)

# hesc dataframe
nucleotide_cage_df_h <- cbind(nucleotidefreq_h, cage_h$plussignal, cage_h$minussignal)
nucleotide_cage_df_h$Annotation <- factor(nucleotide_cage_df_h$Annotation)
colnames(nucleotide_cage_df_h) <- colnames(nucleotide_cage_df) # Gm12878 and hESC dataframe must have the same colnames

# Call the model_analysis function to get all the results
nucleotide_cage_analysis <- model_analysis(nucleotide_cage_df, nucleotide_cage_df_h, "nucleotide_cage")
nucleotide_cage_model <- nucleotide_cage_analysis[[1]]
nucleotide_cage_downsampled_model <- nucleotide_cage_analysis[[2]]
nucleotide_cage_training <- nucleotide_cage_analysis[[3]]
nucleotide_cage_downsampled_training <- nucleotide_cage_analysis[[4]]
nucleotide_cage_bestTune <- nucleotide_cage_analysis[[5]]
nucleotide_cage_downsampled_bestTune <- nucleotide_cage_analysis[[6]]
nucleotide_cage_results <- nucleotide_cage_analysis[[7]]
nucleotide_cage_downsampled_results <- nucleotide_cage_analysis[[8]]
nucleotide_cage_test_results_confmatrix <- nucleotide_cage_analysis[[9]]
nucleotide_cage_downsampled_test_results_confmatrix <- nucleotide_cage_analysis[[10]]
nucleotide_cage_hESC_results_confmatrix <- nucleotide_cage_analysis[[11]]
nucleotide_cage_downsampled_hESC_results_confmatrix <- nucleotide_cage_analysis[[12]]
```

The best parameters by cross-validation accuracy.


```r
# Best parameters by cross-validation accuracy
nucleotide_cage_bestTune
```

```
##   nrounds max_depth  eta gamma colsample_bytree min_child_weight subsample
## 4     500         6 0.05     0                1                1         1
```

```r
nucleotide_cage_downsampled_bestTune
```

```
##   nrounds max_depth  eta gamma colsample_bytree min_child_weight subsample
## 4     500         6 0.05     0                1                1         1
```

The results from parameter tuning.


```r
# All results from parameter tuning
nucleotide_cage_results
```

```
##     eta max_depth gamma colsample_bytree min_child_weight subsample
## 1  0.05         4     0                1                1         1
## 7  0.10         4     0                1                1         1
## 3  0.05         6     0                1                1         1
## 9  0.10         6     0                1                1         1
## 5  0.05         8     0                1                1         1
## 11 0.10         8     0                1                1         1
## 2  0.05         4     0                1                1         1
## 8  0.10         4     0                1                1         1
## 4  0.05         6     0                1                1         1
## 10 0.10         6     0                1                1         1
## 6  0.05         8     0                1                1         1
## 12 0.10         8     0                1                1         1
##    nrounds  Accuracy     Kappa  AccuracySD     KappaSD
## 1      200 0.7624435 0.3084627 0.002252486 0.005838186
## 7      200 0.7696724 0.3587297 0.003441864 0.011234609
## 3      200 0.7712728 0.3591545 0.003286567 0.012616474
## 9      200 0.7741971 0.3816955 0.002889243 0.005497766
## 5      200 0.7730383 0.3689058 0.002593232 0.007037798
## 11     200 0.7739212 0.3821788 0.002905650 0.004728427
## 2      500 0.7745836 0.3762439 0.002389193 0.009684194
## 8      500 0.7761837 0.3926130 0.002775857 0.005899346
## 4      500 0.7769839 0.3921399 0.002583704 0.005851800
## 10     500 0.7747215 0.3919125 0.002937940 0.008578089
## 6      500 0.7764322 0.3873584 0.003580623 0.009144448
## 12     500 0.7746112 0.3887199 0.004950560 0.011525269
```

```r
nucleotide_cage_downsampled_results
```

```
##     eta max_depth gamma colsample_bytree min_child_weight subsample
## 1  0.05         4     0                1                1         1
## 7  0.10         4     0                1                1         1
## 3  0.05         6     0                1                1         1
## 9  0.10         6     0                1                1         1
## 5  0.05         8     0                1                1         1
## 11 0.10         8     0                1                1         1
## 2  0.05         4     0                1                1         1
## 8  0.10         4     0                1                1         1
## 4  0.05         6     0                1                1         1
## 10 0.10         6     0                1                1         1
## 6  0.05         8     0                1                1         1
## 12 0.10         8     0                1                1         1
##    nrounds  Accuracy     Kappa  AccuracySD     KappaSD
## 1      200 0.7225413 0.4450826 0.007319348 0.014637070
## 7      200 0.7248846 0.4497692 0.006835204 0.013667988
## 3      200 0.7267030 0.4534062 0.004229193 0.008457287
## 9      200 0.7275638 0.4551275 0.003492983 0.006984688
## 5      200 0.7227329 0.4454666 0.006835496 0.013669722
## 11     200 0.7231150 0.4462302 0.004330798 0.008660294
## 2      500 0.7284253 0.4568507 0.003954961 0.007906940
## 8      500 0.7278508 0.4557018 0.005159082 0.010315658
## 4      500 0.7307690 0.4615384 0.002388372 0.004776324
## 10     500 0.7275637 0.4551273 0.003040711 0.006081274
## 6      500 0.7273731 0.4547460 0.004192793 0.008385244
## 12     500 0.7286165 0.4572334 0.003822170 0.007642851
```

The variable importance for the models based on caret::varImp() and DALEX::variable_importance.


```r
# Call the variable_imp function to get the variable importance
nucleotide_cage_varimp <- variable_imp(nucleotide_cage_model, nucleotide_cage_downsampled_model,
                                        nucleotide_cage_training, nucleotide_cage_downsampled_training, "nucleotide_cage")
nucleotide_cage_caret <- nucleotide_cage_varimp[[1]]
nucleotide_cage_downsampled_caret <- nucleotide_cage_varimp[[2]]
nucleotide_cage_DALEX <- nucleotide_cage_varimp[[3]]
nucleotide_cage_downsampled_DALEX <- nucleotide_cage_varimp[[4]]

# Plot the variable importance
plot(nucleotide_cage_caret, top = 10, main = "Variable importance nucleotide_cage data (caret)")
```

![](ml_files/figure-html/nucleotide cage variable importance-1.png)<!-- -->

```r
plot(nucleotide_cage_DALEX)
```

![](ml_files/figure-html/nucleotide cage variable importance-2.png)<!-- -->

```r
plot(nucleotide_cage_downsampled_caret, top = 10, main = "Variable importance nucleotide_cage downsampled data (caret)")
```

![](ml_files/figure-html/nucleotide cage variable importance-3.png)<!-- -->

```r
plot(nucleotide_cage_downsampled_DALEX)
```

![](ml_files/figure-html/nucleotide cage variable importance-4.png)<!-- -->

### Nucleotidefrequency and GRO-seq based model

A model based on the nucleotidefrequency and GRO-seq data.


```r
# Build the dataframe with nucleotidefreq and GRO-seq data
nucleotide_groseq_df <- cbind(nucleotidefreq, groseq$plussignal, groseq$minussignal)
nucleotide_groseq_df$Annotation <- factor(nucleotide_groseq_df$Annotation)

# hesc dataframe
nucleotide_groseq_df_h <- cbind(nucleotidefreq_h, groseq_h$plussignal, groseq_h$minussignal)
nucleotide_groseq_df_h$Annotation <- factor(nucleotide_groseq_df_h$Annotation)
colnames(nucleotide_groseq_df_h) <- colnames(nucleotide_groseq_df) # Gm12878 and hESC dataframe must have the same colnames

# Call the model_analysis function to get all the results
nucleotide_groseq_analysis <- model_analysis(nucleotide_groseq_df, nucleotide_groseq_df_h, "nucleotide_groseq")
nucleotide_groseq_model <- nucleotide_groseq_analysis[[1]]
nucleotide_groseq_downsampled_model <- nucleotide_groseq_analysis[[2]]
nucleotide_groseq_training <- nucleotide_groseq_analysis[[3]]
nucleotide_groseq_downsampled_training <- nucleotide_groseq_analysis[[4]]
nucleotide_groseq_bestTune <- nucleotide_groseq_analysis[[5]]
nucleotide_groseq_downsampled_bestTune <- nucleotide_groseq_analysis[[6]]
nucleotide_groseq_results <- nucleotide_groseq_analysis[[7]]
nucleotide_groseq_downsampled_results <- nucleotide_groseq_analysis[[8]]
nucleotide_groseq_test_results_confmatrix <- nucleotide_groseq_analysis[[9]]
nucleotide_groseq_downsampled_test_results_confmatrix <- nucleotide_groseq_analysis[[10]]
nucleotide_groseq_hESC_results_confmatrix <- nucleotide_groseq_analysis[[11]]
nucleotide_groseq_downsampled_hESC_results_confmatrix <- nucleotide_groseq_analysis[[12]]
```

The best parameters by cross-validation accuracy.


```r
# Best parameters by cross-validation accuracy
nucleotide_groseq_bestTune
```

```
##   nrounds max_depth  eta gamma colsample_bytree min_child_weight subsample
## 4     500         6 0.05     0                1                1         1
```

```r
nucleotide_groseq_downsampled_bestTune
```

```
##   nrounds max_depth  eta gamma colsample_bytree min_child_weight subsample
## 4     500         6 0.05     0                1                1         1
```

The results from parameter tuning.


```r
# All results from parameter tuning
nucleotide_groseq_results
```

```
##     eta max_depth gamma colsample_bytree min_child_weight subsample
## 1  0.05         4     0                1                1         1
## 7  0.10         4     0                1                1         1
## 3  0.05         6     0                1                1         1
## 9  0.10         6     0                1                1         1
## 5  0.05         8     0                1                1         1
## 11 0.10         8     0                1                1         1
## 2  0.05         4     0                1                1         1
## 8  0.10         4     0                1                1         1
## 4  0.05         6     0                1                1         1
## 10 0.10         6     0                1                1         1
## 6  0.05         8     0                1                1         1
## 12 0.10         8     0                1                1         1
##    nrounds  Accuracy     Kappa  AccuracySD    KappaSD
## 1      200 0.7719069 0.3674537 0.004678958 0.01391639
## 7      200 0.7765972 0.3963001 0.007359679 0.02285141
## 3      200 0.7767352 0.3946259 0.006398046 0.01799696
## 9      200 0.7771214 0.4054657 0.008746062 0.02476067
## 5      200 0.7753556 0.3942275 0.005944204 0.01647349
## 11     200 0.7753005 0.3987619 0.005709908 0.01626656
## 2      500 0.7780596 0.4038833 0.005261260 0.01632244
## 8      500 0.7785010 0.4112744 0.007036954 0.02031098
## 4      500 0.7789977 0.4109687 0.006627567 0.01870081
## 10     500 0.7772319 0.4100218 0.008088824 0.02299214
## 6      500 0.7761282 0.4007938 0.005829797 0.01639266
## 12     500 0.7750522 0.4002461 0.004767838 0.01420552
```

```r
nucleotide_groseq_downsampled_results
```

```
##     eta max_depth gamma colsample_bytree min_child_weight subsample
## 1  0.05         4     0                1                1         1
## 7  0.10         4     0                1                1         1
## 3  0.05         6     0                1                1         1
## 9  0.10         6     0                1                1         1
## 5  0.05         8     0                1                1         1
## 11 0.10         8     0                1                1         1
## 2  0.05         4     0                1                1         1
## 8  0.10         4     0                1                1         1
## 4  0.05         6     0                1                1         1
## 10 0.10         6     0                1                1         1
## 6  0.05         8     0                1                1         1
## 12 0.10         8     0                1                1         1
##    nrounds  Accuracy     Kappa  AccuracySD     KappaSD
## 1      200 0.7336394 0.4672783 0.002540719 0.005079903
## 7      200 0.7358881 0.4717759 0.005143095 0.010287484
## 3      200 0.7370838 0.4741673 0.003160374 0.006321051
## 9      200 0.7391886 0.4783767 0.003729832 0.007463007
## 5      200 0.7361749 0.4723492 0.004115164 0.008230520
## 11     200 0.7353139 0.4706273 0.002711082 0.005423333
## 2      500 0.7383278 0.4766549 0.005820200 0.011643407
## 8      500 0.7351703 0.4703398 0.004945409 0.009892447
## 4      500 0.7391890 0.4783776 0.005465065 0.010930166
## 10     500 0.7365579 0.4731156 0.005145419 0.010289911
## 6      500 0.7358399 0.4716794 0.003525473 0.007051413
## 12     500 0.7356490 0.4712976 0.005970498 0.011941264
```

The variable importance for the models based on caret::varImp() and DALEX::variable_importance.


```r
# Call the variable_imp function to get the variable importance
nucleotide_groseq_varimp <- variable_imp(nucleotide_groseq_model, nucleotide_groseq_downsampled_model,
                                        nucleotide_groseq_training, nucleotide_groseq_downsampled_training, "nucleotide_groseq")
nucleotide_groseq_caret <- nucleotide_groseq_varimp[[1]]
nucleotide_groseq_downsampled_caret <- nucleotide_groseq_varimp[[2]]
nucleotide_groseq_DALEX <- nucleotide_groseq_varimp[[3]]
nucleotide_groseq_downsampled_DALEX <- nucleotide_groseq_varimp[[4]]

# Plot the variable importance
plot(nucleotide_groseq_caret, top = 10, main = "Variable importance nucleotide_groseq data (caret)")
```

![](ml_files/figure-html/nucleotide groseq variable importance-1.png)<!-- -->

```r
plot(nucleotide_groseq_DALEX)
```

![](ml_files/figure-html/nucleotide groseq variable importance-2.png)<!-- -->

```r
plot(nucleotide_groseq_downsampled_caret, top = 10, main = "Variable importance nucleotide_groseq downsampled data (caret)")
```

![](ml_files/figure-html/nucleotide groseq variable importance-3.png)<!-- -->

```r
plot(nucleotide_groseq_downsampled_DALEX)
```

![](ml_files/figure-html/nucleotide groseq variable importance-4.png)<!-- -->

### Nucleotidefrequency and PolII based model

A model based on the nucleotidefrequency and PolII data.


```r
# Build the dataframe with nucleotidefreq and PolII data
nucleotide_polr2a_df <- cbind(nucleotidefreq, polr2a$signals)
nucleotide_polr2a_df$Annotation <- factor(nucleotide_polr2a_df$Annotation)

# hesc dataframe
nucleotide_polr2a_df_h <- cbind(nucleotidefreq_h, polr2a_h$signals)
nucleotide_polr2a_df_h$Annotation <- factor(nucleotide_polr2a_df_h$Annotation)
colnames(nucleotide_polr2a_df_h) <- colnames(nucleotide_polr2a_df) # Gm12878 and hESC dataframe must have the same colnames

# Call the model_analysis function to get all the results
nucleotide_polr2a_analysis <- model_analysis(nucleotide_polr2a_df, nucleotide_polr2a_df_h, "nucleotide_polr2a")
nucleotide_polr2a_model <- nucleotide_polr2a_analysis[[1]]
nucleotide_polr2a_downsampled_model <- nucleotide_polr2a_analysis[[2]]
nucleotide_polr2a_training <- nucleotide_polr2a_analysis[[3]]
nucleotide_polr2a_downsampled_training <- nucleotide_polr2a_analysis[[4]]
nucleotide_polr2a_bestTune <- nucleotide_polr2a_analysis[[5]]
nucleotide_polr2a_downsampled_bestTune <- nucleotide_polr2a_analysis[[6]]
nucleotide_polr2a_results <- nucleotide_polr2a_analysis[[7]]
nucleotide_polr2a_downsampled_results <- nucleotide_polr2a_analysis[[8]]
nucleotide_polr2a_test_results_confmatrix <- nucleotide_polr2a_analysis[[9]]
nucleotide_polr2a_downsampled_test_results_confmatrix <- nucleotide_polr2a_analysis[[10]]
nucleotide_polr2a_hESC_results_confmatrix <- nucleotide_polr2a_analysis[[11]]
nucleotide_polr2a_downsampled_hESC_results_confmatrix <- nucleotide_polr2a_analysis[[12]]
```

The best parameters by cross-validation accuracy.


```r
# Best parameters by cross-validation accuracy
nucleotide_polr2a_bestTune
```

```
##   nrounds max_depth  eta gamma colsample_bytree min_child_weight subsample
## 2     500         4 0.05     0                1                1         1
```

```r
nucleotide_polr2a_downsampled_bestTune
```

```
##   nrounds max_depth  eta gamma colsample_bytree min_child_weight subsample
## 2     500         4 0.05     0                1                1         1
```

The results from parameter tuning.


```r
# All results from parameter tuning
nucleotide_polr2a_results
```

```
##     eta max_depth gamma colsample_bytree min_child_weight subsample
## 1  0.05         4     0                1                1         1
## 7  0.10         4     0                1                1         1
## 3  0.05         6     0                1                1         1
## 9  0.10         6     0                1                1         1
## 5  0.05         8     0                1                1         1
## 11 0.10         8     0                1                1         1
## 2  0.05         4     0                1                1         1
## 8  0.10         4     0                1                1         1
## 4  0.05         6     0                1                1         1
## 10 0.10         6     0                1                1         1
## 6  0.05         8     0                1                1         1
## 12 0.10         8     0                1                1         1
##    nrounds  Accuracy     Kappa  AccuracySD    KappaSD
## 1      200 0.7713277 0.3688325 0.006703294 0.01815310
## 7      200 0.7747213 0.3926969 0.005750318 0.01547712
## 3      200 0.7751075 0.3907053 0.005284387 0.01436756
## 9      200 0.7750799 0.3991511 0.005279062 0.01278787
## 5      200 0.7754938 0.3943476 0.004137632 0.01195315
## 11     200 0.7739487 0.3972803 0.006437421 0.01595566
## 2      500 0.7762939 0.3990788 0.005734107 0.01515023
## 8      500 0.7755765 0.4044355 0.007078773 0.01714629
## 4      500 0.7745282 0.3984761 0.004944537 0.01345024
## 10     500 0.7728726 0.3986617 0.005167134 0.01214914
## 6      500 0.7753282 0.3979574 0.004517119 0.01266482
## 12     500 0.7742798 0.4004497 0.006298601 0.01496926
```

```r
nucleotide_polr2a_downsampled_results
```

```
##     eta max_depth gamma colsample_bytree min_child_weight subsample
## 1  0.05         4     0                1                1         1
## 7  0.10         4     0                1                1         1
## 3  0.05         6     0                1                1         1
## 9  0.10         6     0                1                1         1
## 5  0.05         8     0                1                1         1
## 11 0.10         8     0                1                1         1
## 2  0.05         4     0                1                1         1
## 8  0.10         4     0                1                1         1
## 4  0.05         6     0                1                1         1
## 10 0.10         6     0                1                1         1
## 6  0.05         8     0                1                1         1
## 12 0.10         8     0                1                1         1
##    nrounds  Accuracy     Kappa  AccuracySD     KappaSD
## 1      200 0.7313905 0.4627800 0.008081560 0.016162034
## 7      200 0.7350741 0.4701474 0.007586516 0.015171297
## 3      200 0.7305775 0.4611544 0.005336627 0.010673147
## 9      200 0.7303382 0.4606755 0.004400737 0.008798356
## 5      200 0.7303378 0.4606747 0.006614009 0.013226305
## 11     200 0.7286154 0.4572299 0.009229833 0.018458191
## 2      500 0.7362702 0.4725397 0.007543103 0.015084520
## 8      500 0.7357436 0.4714863 0.008181770 0.016361406
## 4      500 0.7330651 0.4661293 0.006779304 0.013557877
## 10     500 0.7268941 0.4537874 0.003758442 0.007515004
## 6      500 0.7315343 0.4630675 0.005542332 0.011081869
## 12     500 0.7326823 0.4653639 0.005261517 0.010519951
```

The variable importance for the models based on caret::varImp() and DALEX::variable_importance.


```r
# Call the variable_imp function to get the variable importance
nucleotide_polr2a_varimp <- variable_imp(nucleotide_polr2a_model, nucleotide_polr2a_downsampled_model,
                                  nucleotide_polr2a_training, nucleotide_polr2a_downsampled_training, "nucleotide_polr2a")
nucleotide_polr2a_caret <- nucleotide_polr2a_varimp[[1]]
nucleotide_polr2a_downsampled_caret <- nucleotide_polr2a_varimp[[2]]
nucleotide_polr2a_DALEX <- nucleotide_polr2a_varimp[[3]]
nucleotide_polr2a_downsampled_DALEX <- nucleotide_polr2a_varimp[[4]]

# Plot the variable importance
plot(nucleotide_polr2a_caret, top = 10, main = "Variable importance nucleotide_polr2a data (caret)")
```

![](ml_files/figure-html/nucleotide polr2a variable importance-1.png)<!-- -->

```r
plot(nucleotide_polr2a_DALEX)
```

![](ml_files/figure-html/nucleotide polr2a variable importance-2.png)<!-- -->

```r
plot(nucleotide_polr2a_downsampled_caret, top = 10, main = "Variable importance nucleotide_polr2a downsampled data (caret)")
```

![](ml_files/figure-html/nucleotide polr2a variable importance-3.png)<!-- -->

```r
plot(nucleotide_polr2a_downsampled_DALEX)
```

![](ml_files/figure-html/nucleotide polr2a variable importance-4.png)<!-- -->

### DNAse-seq based model

A model based only on the DNAse-seq data.


```r
# Call the model_analysis function to get all the results
dnase_analysis <- model_analysis(dnase, dnase_h, "dnase")
dnase_model <- dnase_analysis[[1]]
dnase_downsampled_model <- dnase_analysis[[2]]
dnase_training <- dnase_analysis[[3]]
dnase_downsampled_training <- dnase_analysis[[4]]
dnase_bestTune <- dnase_analysis[[5]]
dnase_downsampled_bestTune <- dnase_analysis[[6]]
dnase_results <- dnase_analysis[[7]]
dnase_downsampled_results <- dnase_analysis[[8]]
dnase_test_results_confmatrix <- dnase_analysis[[9]]
dnase_downsampled_test_results_confmatrix <- dnase_analysis[[10]]
dnase_hESC_results_confmatrix <- dnase_analysis[[11]]
dnase_downsampled_hESC_results_confmatrix <- dnase_analysis[[12]]
```

The best parameters by cross-validation accuracy.


```r
# Best parameters by cross-validation accuracy
dnase_bestTune
```

```
##   nrounds max_depth  eta gamma colsample_bytree min_child_weight subsample
## 1     200         4 0.05     0                1                1         1
```

```r
dnase_downsampled_bestTune
```

```
##   nrounds max_depth  eta gamma colsample_bytree min_child_weight subsample
## 2     500         4 0.05     0                1                1         1
```

Results from parameter tuning.


```r
# All results from parameter tuning
dnase_results
```

```
##     eta max_depth gamma colsample_bytree min_child_weight subsample
## 1  0.05         4     0                1                1         1
## 7  0.10         4     0                1                1         1
## 3  0.05         6     0                1                1         1
## 9  0.10         6     0                1                1         1
## 5  0.05         8     0                1                1         1
## 11 0.10         8     0                1                1         1
## 2  0.05         4     0                1                1         1
## 8  0.10         4     0                1                1         1
## 4  0.05         6     0                1                1         1
## 10 0.10         6     0                1                1         1
## 6  0.05         8     0                1                1         1
## 12 0.10         8     0                1                1         1
##    nrounds  Accuracy     Kappa  AccuracySD     KappaSD
## 1      200 0.8482781 0.6267936 0.003557943 0.007774736
## 7      200 0.8479194 0.6253276 0.003747439 0.008325710
## 3      200 0.8478367 0.6258622 0.003790191 0.007664501
## 9      200 0.8478366 0.6254868 0.003844100 0.008125410
## 5      200 0.8468986 0.6230082 0.003901266 0.008314115
## 11     200 0.8465123 0.6219473 0.003784816 0.008087894
## 2      500 0.8479746 0.6255121 0.003862624 0.009200940
## 8      500 0.8477814 0.6244654 0.004170551 0.008045637
## 4      500 0.8474780 0.6241185 0.003755592 0.008074017
## 10     500 0.8465399 0.6214904 0.004301223 0.009958816
## 6      500 0.8459605 0.6206972 0.003588993 0.007436067
## 12     500 0.8455466 0.6193838 0.003933461 0.008487524
```

```r
dnase_downsampled_results
```

```
##     eta max_depth gamma colsample_bytree min_child_weight subsample
## 1  0.05         4     0                1                1         1
## 7  0.10         4     0                1                1         1
## 3  0.05         6     0                1                1         1
## 9  0.10         6     0                1                1         1
## 5  0.05         8     0                1                1         1
## 11 0.10         8     0                1                1         1
## 2  0.05         4     0                1                1         1
## 8  0.10         4     0                1                1         1
## 4  0.05         6     0                1                1         1
## 10 0.10         6     0                1                1         1
## 6  0.05         8     0                1                1         1
## 12 0.10         8     0                1                1         1
##    nrounds  Accuracy     Kappa  AccuracySD     KappaSD
## 1      200 0.8369212 0.6738424 0.002281328 0.004561395
## 7      200 0.8363950 0.6727897 0.002578913 0.005156984
## 3      200 0.8355817 0.6711633 0.003074823 0.006148386
## 9      200 0.8354382 0.6708763 0.001989317 0.003978161
## 5      200 0.8344815 0.6689629 0.003029459 0.006058294
## 11     200 0.8344337 0.6688671 0.002357024 0.004714079
## 2      500 0.8370647 0.6741295 0.002315070 0.004629020
## 8      500 0.8370169 0.6740338 0.002801453 0.005602048
## 4      500 0.8353904 0.6707807 0.003219480 0.006437870
## 10     500 0.8352947 0.6705891 0.001461496 0.002922730
## 6      500 0.8342424 0.6684844 0.002735094 0.005469471
## 12     500 0.8340031 0.6680061 0.002402870 0.004805437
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
                      dnase = nucleotide_dnase_downsampled_test_results_confmatrix$overall["Accuracy"][[1]],
                      rnaseq = nucleotide_rnaseq_downsampled_test_results_confmatrix$overall["Accuracy"][[1]],
                      h3k27ac = nucleotide_totalrnaseq_downsampled_test_results_confmatrix$overall["Accuracy"][[1]],
                      h3k4me1 = nucleotide_totalrnaseq_downsampled_test_results_confmatrix$overall["Accuracy"][[1]],
                      cage = nucleotide_totalrnaseq_downsampled_test_results_confmatrix$overall["Accuracy"][[1]],
                      groseq = nucleotide_totalrnaseq_downsampled_test_results_confmatrix$overall["Accuracy"][[1]],
                      polr2a = nucleotide_totalrnaseq_downsampled_test_results_confmatrix$overall["Accuracy"][[1]],
                      totalrnaseq = nucleotide_totalrnaseq_downsampled_test_results_confmatrix$overall["Accuracy"][[1]],
                      dnase_only = dnase_downsampled_test_results_confmatrix$overall["Accuracy"][[1]])
barplot(sort(accuracy_results, decreasing = TRUE), ylim = c(0,1), main = "Accuracy of the different models", xlab = "Model",
        ylab = "Accuracy", cex.names = 0.7)
```

![](ml_files/figure-html/accuracy results-1.png)<!-- -->



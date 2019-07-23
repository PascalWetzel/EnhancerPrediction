# Load packages
library(caret)
library(pROC)
library(xgboost)
library(e1071)

# Load data
nucleotidefreq <- read.csv("results/gm12878/nucleotidefreq_gm12878.txt", sep = "\t")
cage <- read.csv("results/gm12878/CAGE_gm12878.txt", sep = "\t")
dnase <- read.csv("results/gm12878/DNase-seq_gm12878.txt", sep = "\t")
groseq <- read.csv("results/gm12878/GRO-seq_gm12878.txt", sep = "\t")
h3k27ac <- read.csv("results/gm12878/H3K27ac_gm12878.txt", sep = "\t")
h3k4me1 <- read.csv("results/gm12878/H3K4me1_gm12878.txt", sep = "\t")
polr2a <- read.csv("results/gm12878/POLR2A_gm12878.txt", sep = "\t")
rnaseq <- read.csv("results/gm12878/RNA-seq_gm12878.txt", sep = "\t")
totalrnaseq <- read.csv("results/gm12878/total-RNA-seq_gm12878.txt", sep = "\t")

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

##########

# Function to build training set, downsampled training set and test set
traintest <- function(df, p = 0.8){
  # Build factor for annotation variable (if not already)
  df$Annotation <- factor(df$Annotation)
  
  # Get indices for (p*100)% of the data set
  intrain <- createDataPartition(y = df$Annotation, p = p)[[1]]
  
  # Seperate test and training sets
  training <- df[intrain,]
  testing <- df[-intrain,]
  
  # Downsample to tackle the class imbalance
  training_downsampled <- downSample(subset(training, select = -Annotation), training$Annotation,
                                     yname = "Annotation")

  # Return all 3 sets
  return(list(training, training_downsampled, testing))
}

# Function to train a model based on gradient boosting
gradientboosting <- function(training){
  # 5-fold cross validation
  trctrl <- trainControl(method = "cv",number=5)
  
  # First three columns and annotation column have to be excluded from training
  model <- train(x = subset(training, select = -c(1,2,3,Annotation)), y = training$Annotation,
                 method = "xgbTree", trControl=trctrl,
                 # paramters to try for tuning
                 tuneGrid = expand.grid(nrounds=c(100,200,500),
                                       eta=c(0.05,0.1,0.3,0.5),
                                       max_depth=c(4,6,8),
                                       gamma=0,
                                       colsample_bytree=1,
                                       subsample=c(0.5,1),
                                       min_child_weight=1))
  return(model)
}

##########

# Build the full dataframe
df <- cbind(nucleotidefreq, cage[,-(1:4)], dnase[,-(1:4)], groseq[,-(1:4)], h3k27ac[,-(1:4)], h3k4me1[,-(1:4)],
            polr2a[,-(1:4)], rnaseq[,-(1:4)], totalrnaseq[,-(1:4)])
boxplot(df[,5:89],outline=FALSE,col="cornflowerblue")
df$Annotation <- factor(df$Annotation)

# hesc dataframe
df_h <- cbind(nucleotidefreq_h, cage_h[,-(1:4)], dnase_h[,-(1:4)], groseq_h[,-(1:4)], h3k27ac_h[,-(1:4)],
              h3k4me1_h[,-(1:4)], polr2a_h[,-(1:4)], rnaseq_h[,-(1:4)], totalrnaseq_h[,-(1:4)])
df_h$Annotation <- factor(df_h$Annotation)
colnames(df_h) <- colnames(df) # Gm12878 and hESC dataframe must have the same colnames

##########

# Tests

##########

# Full data
# Use function to get training set, downsampled training set and test set
full_traintest <- traintest(df, 0.8)
full_training <- full_traintest[[1]]
full_downsampled_training <- full_traintest[[2]]
full_testing <- full_traintest[[3]]

# Use the function to build the model with parameter tuning
system.time(full_model <- gradientboosting(full_training))
system.time(full_downsampled_model <- gradientboosting(full_downsampled_training))

# Best parameters by cross-validation accuracy
full_model$bestTune
full_downsampled_model$bestTune

# All results
full_results <- full_model$results
full_downsampled_results <- full_downsampled_model$results

# Write the results to files
write.table(full_results, file = "results/full_results.txt", quote = FALSE, sep = "\t",
            row.names = TRUE, col.names = TRUE)
write.table(full_downsampled_results, file = "results/full_downsampled_results.txt", quote = FALSE, sep = "\t",
            row.names = TRUE, col.names = TRUE)

# Results on the test set
full_test_results <- predict(full_model, subset(full_testing, select = -Annotation))
full_test_results_confmatrix <- confusionMatrix(data = full_test_results, reference = full_testing$Annotation)
full_downsampled_test_results <- predict(full_downsampled_model, subset(full_testing, select = -Annotation))
full_downsampled_test_results_confmatrix <- confusionMatrix(data = full_downsampled_test_results, reference = full_testing$Annotation)
### observation from class imbalance: lower sensitivity and higher specificity (slightly higher accuracy)

# Results on the hESC data
full_hESC_results <- predict(full_model, subset(df_h, select = -Annotation))
full_hESC_results_confmatrix <- confusionMatrix(data = full_hESC_results, reference = df_h$Annotation)
full_downsampled_hESC_results <- predict(full_downsampled_model, subset(df_h, select = -Annotation))
full_downsampled_hESC_results_confmatrix <- confusionMatrix(data = full_downsampled_hESC_results, reference = df_h$Annotation)
### observation from test on hesc: low sensitivity and high specificity (only for class imbalance?)

# Variable importance
full_varimp <- varImp(full_model)
full_varimp
full_downsampled_varimp <- varImp(full_downsampled_model)
full_downsampled_varimp

##########

# Only nucleotidefreq data
# Use function to get training set, downsampled training set and test set
nucleotide_traintest <- traintest(nucleotidefreq, 0.8)
nucleotide_training <- nucleotide_traintest[[1]]
nucleotide_downsampled_training <- nucleotide_traintest[[2]]
nucleotide_testing <- nucleotide_traintest[[3]]

# Use the function to build the model with parameter tuning
system.time(nucleotide_model <- gradientboosting(nucleotide_training))
system.time(nucleotide_downsampled_model <- gradientboosting(nucleotide_downsampled_training))

# Best parameters by cross-validation accuracy
nucleotide_model$bestTune
nucleotide_downsampled_model$bestTune

# All results
nucleotide_results <- nucleotide_model$results
nucleotide_downsampled_results <- nucleotide_downsampled_model$results

# Write the results to files
write.table(nucleotide_results, file = "results/nucleotide_results.txt", quote = FALSE, sep = "\t",
            row.names = TRUE, col.names = TRUE)
write.table(nucleotide_downsampled_results, file = "results/nucleotide_downsampled_results.txt", quote = FALSE, sep = "\t",
            row.names = TRUE, col.names = TRUE)

# Results on the test set
nucleotide_test_results <- predict(nucleotide_model, subset(nucleotide_testing, select = -Annotation))
nucleotide_test_results_confmatrix <- confusionMatrix(data = nucleotide_test_results, reference = nucleotide_testing$Annotation)
nucleotide_downsampled_test_results <- predict(nucleotide_downsampled_model,
                                               subset(nucleotide_testing, select = -Annotation))
nucleotide_downsampled_test_results_confmatrix <- confusionMatrix(data = nucleotide_downsampled_test_results,
                                                                  reference = nucleotide_testing$Annotation)
### observation from class imbalance: lower sensitivity and higher specificity (slightly higher accuracy)

# Results on the hESC data
nucleotide_hESC_results <- predict(nucleotide_model, subset(nucleotidefreq_h, select = -Annotation))
nucleotide_hESC_results_confmatrix <- confusionMatrix(data = nucleotide_hESC_results, reference = factor(nucleotidefreq_h$Annotation))
nucleotide_downsampled_hESC_results <- predict(nucleotide_downsampled_model,
                                               subset(nucleotidefreq_h, select = -Annotation))
nucleotide_downsampled_hESC_results_confmatrix <- confusionMatrix(data = nucleotide_downsampled_hESC_results,
                                                                  reference = factor(nucleotidefreq_h$Annotation))
### observation from test on hesc: low sensitivity and high specificity (only for class imbalance?)

# Variable importance
nucleotide_varimp <- varImp(nucleotide_model)
nucleotide_varimp
nucleotide_downsampled_varimp <- varImp(nucleotide_downsampled_model)
nucleotide_downsampled_varimp

##########

# Analysis

##########

# Results of the test set
test_result_matrix <- matrix(c(full_test_results_confmatrix$overall["Accuracy"],
                          full_downsampled_test_results_confmatrix$overall["Accuracy"],
                          nucleotide_test_results_confmatrix$overall["Accuracy"],
                          nucleotide_downsampled_test_results_confmatrix$overall["Accuracy"],
                          full_test_results_confmatrix$byClass["Sensitivity"],
                          full_downsampled_test_results_confmatrix$byClass["Sensitivity"],
                          nucleotide_test_results_confmatrix$byClass["Sensitivity"],
                          nucleotide_downsampled_test_results_confmatrix$byClass["Sensitivity"],
                          full_test_results_confmatrix$byClass["Specificity"],
                          full_downsampled_test_results_confmatrix$byClass["Specificity"],
                          nucleotide_test_results_confmatrix$byClass["Specificity"],
                          nucleotide_downsampled_test_results_confmatrix$byClass["Specificity"]),
                        nrow = 3, ncol = 4, byrow = TRUE,
                        dimnames = list(c("Accuracy", "Sensitivity", "Specificity"),
                                        c("full","full_downsampled","nucleotide","nucleotide_downssampled")))

barplot(test_result_matrix, beside = TRUE, legend.text = TRUE, ylim = c(0,1), main = "Results from test set",
        xlab = "Experiment", cex.names = 0.9)

# Results of the hESC set
hESC_result_matrix <- matrix(c(full_hESC_results_confmatrix$overall["Accuracy"],
                               full_downsampled_hESC_results_confmatrix$overall["Accuracy"],
                               nucleotide_hESC_results_confmatrix$overall["Accuracy"],
                               nucleotide_downsampled_hESC_results_confmatrix$overall["Accuracy"],
                               full_hESC_results_confmatrix$byClass["Sensitivity"],
                               full_downsampled_hESC_results_confmatrix$byClass["Sensitivity"],
                               nucleotide_hESC_results_confmatrix$byClass["Sensitivity"],
                               nucleotide_downsampled_hESC_results_confmatrix$byClass["Sensitivity"],
                               full_hESC_results_confmatrix$byClass["Specificity"],
                               full_downsampled_hESC_results_confmatrix$byClass["Specificity"],
                               nucleotide_hESC_results_confmatrix$byClass["Specificity"],
                               nucleotide_downsampled_hESC_results_confmatrix$byClass["Specificity"]),
                             nrow = 3, ncol = 4, byrow = TRUE,
                             dimnames = list(c("Accuracy", "Sensitivity", "Specificity"),
                                             c("full","full_downsampled","nucleotide","nucleotide_downsampled")))

barplot(hESC_result_matrix, beside = TRUE, legend.text = TRUE, ylim = c(0,1), main = "Reults from hESC set",
        xlab = "Experiment", cex.names = 0.9)

# Variable importance plots
barplot(head(full_varimp[["importance"]][["Overall"]], 10), names.arg = row.names(head(full_varimp[["importance"]], 10)), cex.names = 0.5)

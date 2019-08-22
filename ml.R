# Load packages
library(caret)
library(pROC)
library(xgboost)
library(e1071)
library(DALEX)
library(ingredients)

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

### Functions

##########

# Function to build training set, downsampled training set and test set
traintest <- function(df, p = 0.8){
  # Build factor for annotation variable (if not already done)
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

# Function to do all the analysis steps for a certain dataframe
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

# Function for generating the variable importance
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

##########

### Models

##########

## Full data

# Build the full dataframe
full_df <- cbind(nucleotidefreq, cage$plussignal, cage$minussignal, dnase$signals, groseq$plussignal, groseq$minussignal, h3k27ac$signals,
            h3k4me1$signals, polr2a$signals, rnaseq$plussignal, rnaseq$minussignal, totalrnaseq$plussignal, totalrnaseq$minussignal)
full_df$Annotation <- factor(full_df$Annotation)

# Boxplot of kmers
boxplot(full_df[,5:89],outline=FALSE,col="cornflowerblue", main="kmers signals", xlab="kmers", ylab="Signals")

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

# Best parameters by cross-validation accuracy
full_bestTune
full_downsampled_bestTune

# All results from parameter tuning
full_results
full_downsampled_results

# Call the variable_imp function to get the variable importance
full_varimp <- variable_imp(full_model, full_downsampled_model, full_training, full_downsampled_training, "full")
full_caret <- full_varimp[[1]]
full_downsampled_caret <- full_varimp[[2]]
full_DALEX <- full_varimp[[3]]
full_downsampled_DALEX <- full_varimp[[4]]

# Plot the variable importance
plot(full_caret, top = 10, main = "Variable importance full data (caret)")
plot(full_DALEX)
plot(full_downsampled_caret, top = 10, main = "Variable importance full downsampled data (caret)")
plot(full_downsampled_DALEX)

##########

## Only nucleotidefreq data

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

# Best parameters by cross-validation accuracy
nucleotide_bestTune
nucleotide_downsampled_bestTune

# All results from parameter tuning
nucleotide_results
nucleotide_downsampled_results

# Call the variable_imp function to get the variable importance
nucleotide_varimp <- variable_imp(nucleotide_model, nucleotide_downsampled_model,
                                  nucleotide_training, nucleotide_downsampled_training, "nucleotide")
nucleotide_caret <- nucleotide_varimp[[1]]
nucleotide_downsampled_caret <- nucleotide_varimp[[2]]
nucleotide_DALEX <- nucleotide_varimp[[3]]
nucleotide_downsampled_DALEX <- nucleotide_varimp[[4]]

# Plot the variable importance
plot(nucleotide_caret, top = 10, main = "Variable importance nucleotide data (caret)")
plot(nucleotide_DALEX)
plot(nucleotide_downsampled_caret, top = 10, main = "Variable importance nucleotide downsampled data (caret)")
plot(nucleotide_downsampled_DALEX)

##########

## Nucleotidefreq and DNAse-seq data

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

# Best parameters by cross-validation accuracy
nucleotide_dnase_bestTune
nucleotide_dnase_downsampled_bestTune

# All results from parameter tuning
nucleotide_dnase_results
nucleotide_dnase_downsampled_results

# Call the variable_imp function to get the variable importance
nucleotide_dnase_varimp <- variable_imp(nucleotide_dnase_model, nucleotide_dnase_downsampled_model,
                                  nucleotide_dnase_training, nucleotide_dnase_downsampled_training, "nucleotide_dnase")
nucleotide_dnase_caret <- nucleotide_dnase_varimp[[1]]
nucleotide_dnase_downsampled_caret <- nucleotide_dnase_varimp[[2]]
nucleotide_dnase_DALEX <- nucleotide_dnase_varimp[[3]]
nucleotide_dnase_downsampled_DALEX <- nucleotide_dnase_varimp[[4]]

# Plot the variable importance
plot(nucleotide_dnase_caret, top = 10, main = "Variable importance nucleotide_dnase data (caret)")
plot(nucleotide_dnase_DALEX)
plot(nucleotide_dnase_downsampled_caret, top = 10, main = "Variable importance nucleotide_dnase downsampled data (caret)")
plot(nucleotide_dnase_downsampled_DALEX)

##########

## Nucleotidefreq and RNA-seq data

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

# Best parameters by cross-validation accuracy
nucleotide_rnaseq_bestTune
nucleotide_rnaseq_downsampled_bestTune

# All results from parameter tuning
nucleotide_rnaseq_results
nucleotide_rnaseq_downsampled_results

# Call the variable_imp function to get the variable importance
nucleotide_rnaseq_varimp <- variable_imp(nucleotide_rnaseq_model, nucleotide_rnaseq_downsampled_model,
                                        nucleotide_rnaseq_training, nucleotide_rnaseq_downsampled_training, "nucleotide_rnaseq")
nucleotide_rnaseq_caret <- nucleotide_rnaseq_varimp[[1]]
nucleotide_rnaseq_downsampled_caret <- nucleotide_rnaseq_varimp[[2]]
nucleotide_rnaseq_DALEX <- nucleotide_rnaseq_varimp[[3]]
nucleotide_rnaseq_downsampled_DALEX <- nucleotide_rnaseq_varimp[[4]]

# Plot the variable importance
plot(nucleotide_rnaseq_caret, top = 10, main = "Variable importance nucleotide_rnaseq data (caret)")
plot(nucleotide_rnaseq_DALEX)
plot(nucleotide_rnaseq_downsampled_caret, top = 10, main = "Variable importance nucleotide_rnaseq downsampled data (caret)")
plot(nucleotide_rnaseq_downsampled_DALEX)

##########

## Nucleotidefreq and totalRNA-seq data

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

# Best parameters by cross-validation accuracy
nucleotide_totalrnaseq_bestTune
nucleotide_totalrnaseq_downsampled_bestTune

# All results from parameter tuning
nucleotide_totalrnaseq_results
nucleotide_totalrnaseq_downsampled_results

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
plot(nucleotide_totalrnaseq_DALEX)
plot(nucleotide_totalrnaseq_downsampled_caret, top = 10, main = "Variable importance nucleotide_totalrnaseq downsampled data (caret)")
plot(nucleotide_totalrnaseq_downsampled_DALEX)

##########

## Only DNAse-seq data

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

# Best parameters by cross-validation accuracy
dnase_bestTune
dnase_downsampled_bestTune

# All results from parameter tuning
dnase_results
dnase_downsampled_results

##########

### Analysis

##########

# Results of the test set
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

# Results of the hESC set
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

# Sorted order of the accuracy of the different models (only downsampled models)
accuracy_results <- c(full = full_downsampled_test_results_confmatrix$overall["Accuracy"][[1]],
                      nucleotide = nucleotide_downsampled_test_results_confmatrix$overall["Accuracy"][[1]],
                      nucleotide_dnase = nucleotide_dnase_downsampled_test_results_confmatrix$overall["Accuracy"][[1]],
                      nucleotide_rnaseq = nucleotide_rnaseq_downsampled_test_results_confmatrix$overall["Accuracy"][[1]],
                      nucleotide_totalrnaseq = nucleotide_totalrnaseq_downsampled_test_results_confmatrix$overall["Accuracy"][[1]],
                      dnase = dnase_downsampled_test_results_confmatrix$overall["Accuracy"][[1]])
barplot(sort(accuracy_results, decreasing = TRUE), ylim = c(0,1), main = "Accuracy of the different models", xlab = "Model",
        ylab = "Accuracy", cex.names = 0.7)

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

# Function to build training set, subsampled training set and test set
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
gradientboosting <- function(training, training_downsampled, testing){
  # 5-fold cross validation
  trctrl <- trainControl(method = "cv",number=5)
  
  model <- train(x = training[5:ncol(training)], y = training$Annotation, method = "xgbTree", trControl=trctrl,
                 # paramters to try for tuning
                 tuneGrid = expand.grid(nrounds=10,
                                       eta=c(0.05,0.1,0.3),
                                       max_depth=4,
                                       gamma=0,
                                       colsample_bytree=1,
                                       subsample=0.5,
                                       min_child_weight=1))
  return(model)
}

##########

# Build the full dataframe
df <- cbind(nucleotidefreq, cage[,-(1:4)], dnase[,-(1:4)], groseq[,-(1:4)], h3k27ac[,-(1:4)], h3k4me1[,-(1:4)],
            polr2a[,-(1:4)], rnaseq[,-(1:4)], totalrnaseq[,-(1:4)])
head(df[,1:8])
anyNA(df)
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

dataframe <- traintest(df, 0.8)
res <- gradientboosting(dataframe[[1]], dataframe[[2]], dataframe[[3]])

# best parameters by cross-validation accuracy
res$bestTune
res$results

results <- predict(res, dataframe[[3]][,-4])
confusionMatrix(data=results,reference=dataframe[[3]][,4])
### observation from class inbalance: lower sensitivity and higher specificity (slightly higher accuracy)

results_hESC <- predict(res, df_h[,-4])
confusionMatrix(data = results_hESC, reference = df_h[,4])
### observation from test on hesc: low sensitivity and high specificity (only for class inbalance?)

# Variable importance
varimp <- varImp(res)
varimp

##########

# we will now train elastic net model
# it will try
gbFit <- train(x = test[,-c(1,2,3,101)], y = test$Annotation,
               method = "xgbTree",
               trControl=trctrl,
               # paramters to try
               tuneGrid = expand.grid(nrounds=10,
                                     eta=c(0.05,0.1,0.3),
                                     max_depth=c(4,6,8),
                                     gamma=0,
                                     colsample_bytree=1,
                                     subsample=c(0.5,1),
                                     min_child_weight=1))


# best parameters by cross-validation accuracy
gbFit$bestTune
gbFit$results

results <- predict(gbFit, testing[,-4])
confusionMatrix(data=results,reference=testing[,4])

results2 <- predict(gbFit, df_h[,-4])
confusionMatrix(data = results2, reference = df_h[,4])

# Variable importance
varimp1 <- varImp(gbFit)
varimp1

##########

# Test with full class inbalanced data
fullFit <- train(factor(Annotation)~., data = training[,-c(1,2,3)], 
               method = "xgbTree",
               trControl=trctrl,
               # paramters to try
               tuneGrid = data.frame(nrounds=c(rep(50,3),rep(100,3),rep(200,3)),
                                     eta=c(0.05,0.1,0.3),
                                     max_depth=4,
                                     gamma=0,
                                     colsample_bytree=1,
                                     subsample=0.5,
                                     min_child_weight=1))


# best parameters by cross-validation accuracy
fullFit$bestTune
fullFit$results

results3 <- predict(fullFit, testing[,-4])
confusionMatrix(data=results3,reference=factor(testing[,4]))
### observation from class inbalance: lower sensitivity and higher specificity (slightly higher accuracy)

results4 <- predict(fullFit, df_h[,-4])
confusionMatrix(data = results4, reference = factor(df_h[,4]))
### observation from test on hesc: low sensitivity and high specificity (only for class inbalance?)

# Variable importance
varimp2 <- varImp(fullFit)
varimp2

##########

# Train with only nucleotidefreq
# get indices for 80% of the data set
nucleotide_trainint <- createDataPartition(y = nucleotidefreq[,4], p = 0.8)[[1]]

# seperate test and training sets
nucleotide_train <- nucleotidefreq[nucleotide_trainint,]
nucleotide_test <- nucleotidefreq[-nucleotide_trainint,]

# Downsampling
nucleotide_downsampled_train <- downSample(nucleotide_train[,-4], factor(nucleotide_train[,4]),
                                           yname = "Annotation")

# we will now train elastic net model
# it will try
nucleotideFit <- train(x = nucleotide_train[,-c(1,2,3,4)], y = factor(nucleotide_train$Annotation), 
               method = "xgbTree",
               trControl=trctrl,
               # paramters to try
               tuneGrid = data.frame(nrounds=10,
                                     eta=c(0.05,0.1,0.3),
                                     max_depth=4,
                                     gamma=0,
                                     colsample_bytree=1,
                                     subsample=0.5,
                                     min_child_weight=1))


# best parameters by cross-validation accuracy
nucleotideFit$bestTune
nucleotideFit$results

results5 <- predict(nucleotideFit, nucleotide_test[,-4])
confusionMatrix(data=results5,reference=factor(nucleotide_test[,4]))

results6 <- predict(nucleotideFit, nucleotidefreq_h[,-4])
confusionMatrix(data = results6, reference = factor(nucleotidefreq_h[,4]))

# Variable importance
varimp3 <- varImp(nucleotideFit)
varimp3

##########

# Nucleotidefreq only but downsampled
nucleotide_downfit <- train(factor(Annotation)~., data = nucleotide_downsampled_train[,-c(1,2,3)], 
                       method = "xgbTree",
                       trControl=trctrl,
                       # paramters to try
                       tuneGrid = data.frame(nrounds=c(rep(50,3),rep(100,3),rep(200,3)),
                                             eta=c(0.05,0.1,0.3),
                                             max_depth=4,
                                             gamma=0,
                                             colsample_bytree=1,
                                             subsample=0.5,
                                             min_child_weight=1))


# best parameters by cross-validation accuracy
nucleotide_downfit$bestTune
nucleotide_downfit$results

results7 <- predict(nucleotide_downfit, nucleotide_test[,-4])
confusionMatrix(data=results7,reference=factor(nucleotide_test[,4]))

results8 <- predict(nucleotide_downfit, nucleotidefreq_h[,-4])
confusionMatrix(data = results8, reference = factor(nucleotidefreq_h[,4]))

# Variable importance
varimp4 <- varImp(nucleotide_downfit)
varimp4

##########

# DNase only model
# get indices for 80% of the data set
dnase_trainint <- createDataPartition(y = dnase[,4], p = 0.8)[[1]]

# seperate test and training sets
dnase_train <- dnase[dnase_trainint,]
dnase_test <- dnase[-dnase_trainint,]

# Downsampling
dnase_downsampled_train <- downSample(dnase_train[,-4], factor(dnase_train[,4]), yname = "Annotation")

# we will now train elastic net model
# it will try
dnaseFit <- train(factor(Annotation)~., data = dnase_train[,-c(1,2,3)], 
                       method = "xgbTree",
                       trControl=trctrl,
                       # paramters to try
                       tuneGrid = data.frame(nrounds=c(rep(50,3),rep(100,3),rep(200,3)),
                                             eta=c(0.05,0.1,0.3),
                                             max_depth=4,
                                             gamma=0,
                                             colsample_bytree=1,
                                             subsample=0.5,
                                             min_child_weight=1))


# best parameters by cross-validation accuracy
dnaseFit$bestTune
dnaseFit$results

results9 <- predict(dnaseFit, dnase_test[,-4])
confusionMatrix(data=results9,reference=factor(dnase_test[,4]))

results10 <- predict(dnaseFit, dnase_h[,-4])
confusionMatrix(data = results10, reference = factor(dnase_h[,4]))

##########

# DNase only but downsampled
dnase_downfit <- train(factor(Annotation)~., data = dnase_downsampled_train[,-c(1,2,3)], 
                            method = "xgbTree",
                            trControl=trctrl,
                            # paramters to try
                            tuneGrid = data.frame(nrounds=c(rep(50,3),rep(100,3),rep(200,3)),
                                                  eta=c(0.05,0.1,0.3),
                                                  max_depth=4,
                                                  gamma=0,
                                                  colsample_bytree=1,
                                                  subsample=0.5,
                                                  min_child_weight=1))


# best parameters by cross-validation accuracy
dnase_downfit$bestTune
dnase_downfit$results

results11 <- predict(dnase_downfit, dnase_test[,-4])
confusionMatrix(data=results11,reference=factor(dnase_test[,4]))

results12 <- predict(dnase_downfit, dnase_h[,-4])
confusionMatrix(data = results12, reference = factor(dnase_h[,4]))

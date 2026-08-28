###############################################################
###############################################################
# STRATIFIED SAMPLING APPROACH
# EVALUATION OF DISTRIBUTION OF PHENOTYPES
# IN THE TRAINING SET
#
# Training set:
# 50 plots from each of 11 lodging severity groups
# Total = 550 plots
#
# Testing set:
# 550 plots randomly selected from the remaining dataset
#
# Models:
# MLR
# RR
# PLSR
# KNN
# SVM Radial
# RF
# Naive Ensemble
#
# Model evaluation:
# Pearson correlation coefficient (r)
# Coefficient of determination (R2)
# Root mean square error (RMSE)
###############################################################
###############################################################


###############################################################
# Step 1. Clear R environment
###############################################################

rm(list = ls())

graphics.off()

options(stringsAsFactors = FALSE)


###############################################################
# Step 2. Load required libraries
###############################################################

library(tidyverse)

library(caret)

library(glmnet)

library(caretEnsemble)

library(ranger)


###############################################################
# Step 3. Set working directory containing data
###############################################################

setwd(
  "R:/PhD_Srini-Q8792/2_PhD_Manuscrpits/1_Model_Development_lodging_UAV/4_Plant_Phenome_Journal/3_Part1_Minor_Revision/1_Data_Cord_Availability/3_Generating_Predictors_PCA_Pairwise_Correlations"
)


###############################################################
# Step 4. Read UAV phenotypic data
###############################################################

UAV_data <- as.data.frame(
  read.csv(
    "3_UAV_Pheno_data_with_All_Predictors.csv",
    header = TRUE,
    sep = ",",
    as.is = TRUE
  )
)


###############################################################
# Step 5. Check imported dataset
###############################################################

names(UAV_data)

summary(UAV_data)

str(UAV_data)

dim(UAV_data)


###############################################################
# Step 6. Convert lodging to numeric
###############################################################

UAV_data$Lodging <- as.numeric(
  UAV_data$Lodging
)


###############################################################
# Step 7. Check lodging and selected predictors
###############################################################

summary(UAV_data$Lodging)

summary(UAV_data$DPHI95_65)

summary(UAV_data$DPHI95_75)

summary(UAV_data$DPHI95_85)

summary(UAV_data$DPHI95_95)


###############################################################
###############################################################
# CREATE 11 LODGING SEVERITY GROUPS
###############################################################
###############################################################


###############################################################
# Step 8. Create lodging severity grouping variable
###############################################################

UAV_data$LGD3 <- NA


###############################################################
# 0% lodging
###############################################################

UAV_data$LGD3[
  UAV_data$Lodging == 0
] <- "0"


###############################################################
# 5-10% lodging
###############################################################

UAV_data$LGD3[
  UAV_data$Lodging >= 5 &
    UAV_data$Lodging <= 10
] <- "5-10"


###############################################################
# 15-20% lodging
###############################################################

UAV_data$LGD3[
  UAV_data$Lodging >= 15 &
    UAV_data$Lodging <= 20
] <- "15-20"


###############################################################
# 25-30% lodging
###############################################################

UAV_data$LGD3[
  UAV_data$Lodging >= 25 &
    UAV_data$Lodging <= 30
] <- "25-30"


###############################################################
# 35-40% lodging
###############################################################

UAV_data$LGD3[
  UAV_data$Lodging >= 35 &
    UAV_data$Lodging <= 40
] <- "35-40"


###############################################################
# 45-50% lodging
###############################################################

UAV_data$LGD3[
  UAV_data$Lodging >= 45 &
    UAV_data$Lodging <= 50
] <- "45-50"


###############################################################
# 55-60% lodging
###############################################################

UAV_data$LGD3[
  UAV_data$Lodging >= 55 &
    UAV_data$Lodging <= 60
] <- "55-60"


###############################################################
# 65-70% lodging
###############################################################

UAV_data$LGD3[
  UAV_data$Lodging >= 65 &
    UAV_data$Lodging <= 70
] <- "65-70"


###############################################################
# 75-80% lodging
###############################################################

UAV_data$LGD3[
  UAV_data$Lodging >= 75 &
    UAV_data$Lodging <= 80
] <- "75-80"


###############################################################
# 85-90% lodging
###############################################################

UAV_data$LGD3[
  UAV_data$Lodging >= 85 &
    UAV_data$Lodging <= 90
] <- "85-90"


###############################################################
# 95-100% lodging
###############################################################

UAV_data$LGD3[
  UAV_data$Lodging >= 95 &
    UAV_data$Lodging <= 100
] <- "95-100"


###############################################################
# Step 9. Set lodging group order
###############################################################

UAV_data$LGD3 <- factor(
  UAV_data$LGD3,
  levels = c(
    "0",
    "5-10",
    "15-20",
    "25-30",
    "35-40",
    "45-50",
    "55-60",
    "65-70",
    "75-80",
    "85-90",
    "95-100"
  )
)


###############################################################
# Step 10. Check number of plots in each group
###############################################################

table(UAV_data$LGD3)


###############################################################
# Step 11. Check missing groups
###############################################################

sum(
  is.na(
    UAV_data$LGD3
  )
)


###############################################################
# Step 12. Set output directory
###############################################################

output_directory <- paste0(
  "R:/PhD_Srini-Q8792/",
  "2_PhD_Manuscrpits/",
  "1_Model_Development_lodging_UAV/",
  "4_Plant_Phenome_Journal/",
  "3_Part1_Minor_Revision/",
  "1_Data_Cord_Availability/",
  "5_Evaluation of distribution of phenotypes in the training set/",
  "1_Stratified_Sampling_Aapproach"
)


###############################################################
# Step 13. Create output directory if needed
###############################################################

if(!dir.exists(output_directory)){
  
  dir.create(
    output_directory,
    recursive = TRUE
  )
}


###############################################################
# Step 14. Set output working directory
###############################################################

setwd(
  output_directory
)


###############################################################
# Step 15. Set seed
###############################################################

set.seed(12324)


###############################################################
# Step 16. Set number of iterations
#
# Use 5 for testing.
#
# Final analysis:
#
# iterations <- 100
###############################################################

iterations <- 5


###############################################################
# Step 17. Initialize data structures
###############################################################

cv_results <- data.frame()

training_data <- data.frame()

testing_data <- data.frame()

predict_test_data <- data.frame()

RF_best_parameters <- data.frame()


###############################################################
###############################################################
# STRATIFIED TRAINING AND TESTING
###############################################################
###############################################################


###############################################################
# Step 18. Begin iterations
###############################################################

for(i in 1:iterations){
  
  
  print(
    paste(
      "Commencing Iteration =",
      i
    )
  )
  
  
  #############################################################
  # Select 50 plots from each lodging severity group
  #############################################################
  
  n_samples <- 50
  
  
  train_set_list <- lapply(
    
    levels(UAV_data$LGD3),
    
    function(group){
      
      
      group_indices <- which(
        UAV_data$LGD3 == group
      )
      
      
      sampled_indices <- sample(
        group_indices,
        n_samples,
        replace = FALSE
      )
      
      
      return(
        sampled_indices
      )
    }
  )
  
  
  #############################################################
  # Combine sampled indices
  #############################################################
  
  train_set_indices <- unlist(
    train_set_list
  )
  
  
  #############################################################
  # Create stratified training set
  #############################################################
  
  Train_set2 <- UAV_data[
    train_set_indices,
  ]
  
  
  #############################################################
  # Check stratified training set
  #############################################################
  
  nrow(Train_set2)
  
  table(Train_set2$LGD3)
  
  
  #############################################################
  # Store training data with all columns
  #############################################################
  
  training_1 <- data.frame(
    
    Iteration = i,
    
    Train_set2,
    
    check.names = FALSE
  )
  
  
  training_data <- rbind(
    
    training_data,
    
    training_1
  )
  
  
  #############################################################
  # Remove training plots from complete dataset
  #############################################################
  
  remaining_data <- UAV_data[
    -train_set_indices,
  ]
  
  
  #############################################################
  # Randomly select 550 independent testing plots
  #############################################################
  
  test_indices <- sample(
    
    rownames(remaining_data),
    
    size = 550,
    
    replace = FALSE
  )
  
  
  test_set1 <- remaining_data[
    test_indices,
  ]
  
  
  #############################################################
  # Check testing dataset
  #############################################################
  
  nrow(test_set1)
  
  table(test_set1$LGD3)
  
  
  #############################################################
  # Select response and four predictors for training
  #############################################################
  
  Train_set <- Train_set2 %>%
    select(
      Lodging,
      DPHI95_65,
      DPHI95_75,
      DPHI95_85,
      DPHI95_95
    ) %>%
    drop_na()
  
  
  #############################################################
  # Select response and predictors for testing
  #############################################################
  
  test_set <- test_set1 %>%
    select(
      Lodging,
      DPHI95_65,
      DPHI95_75,
      DPHI95_85,
      DPHI95_95
    ) %>%
    drop_na()
  
  
  #############################################################
  # Check training and testing dimensions
  #############################################################
  
  dim(Train_set)
  
  dim(test_set)
  
  
  #############################################################
  # Create five folds
  #############################################################
  
  myFolds <- createFolds(
    Train_set[,1],
    k = 5
  )
  
  
  #############################################################
  # Repeated fivefold cross-validation
  #############################################################
  
  myControl <- trainControl(
    
    classProbs = FALSE,
    
    verboseIter = FALSE,
    
    savePredictions = TRUE,
    
    index = myFolds,
    
    number = 5,
    
    repeats = 1000,
    
    method = "repeatedcv"
  )
  
  
  #############################################################
  # Model formula
  #############################################################
  
  q <- paste(
    colnames(Train_set)[1],
    "~.",
    sep = ""
  )
  
  
  #############################################################
  # KNN parameters
  #############################################################
  
  k_values <- c(
    
    1,
    
    seq(
      5,
      25,
      by = 2
    ),
    
    seq(
      30,
      50,
      by = 5
    )
  )
  
  
  #############################################################
  # Random Forest tree numbers
  #############################################################
  
  ntree_values <- c(
    500,
    1000,
    1500,
    2000,
    2500,
    3000
  )
  
  
  #############################################################
  # Random Forest tuning grid
  #############################################################
  
  RF_tunegrid <- expand.grid(
    
    mtry = 1:(
      ncol(Train_set) - 1
    ),
    
    splitrule = "variance",
    
    min.node.size = c(
      5,
      10,
      15,
      20,
      25,
      30,
      35,
      40,
      45
    )
  )
  
  
  #############################################################
  # SVM radial tuning grid
  #############################################################
  
  svm_tunegrid <- expand.grid(
    
    sigma = seq(
      0.001,
      0.010,
      by = 0.001
    ),
    
    C = seq(
      1,
      91,
      by = 10
    )
  )
  
  
  #############################################################
  # Multiple Linear Regression
  #############################################################
  
  lm_model <- train(
    
    formula(q),
    
    data = Train_set,
    
    method = "lm",
    
    metric = "RMSE",
    
    trControl = myControl,
    
    preProc = c(
      "center",
      "scale"
    )
  )
  
  
  #############################################################
  # K-Nearest Neighbours
  #############################################################
  
  knn_model <- train(
    
    formula(q),
    
    data = Train_set,
    
    method = "knn",
    
    metric = "RMSE",
    
    tuneGrid = expand.grid(
      k = k_values
    ),
    
    trControl = myControl,
    
    preProc = c(
      "center",
      "scale"
    )
  )
  
  
  #############################################################
  # Random Forest
  #############################################################
  
  rf_models <- list()
  
  
  for(ntree in ntree_values){
    
    
    print(
      paste(
        "Training RF model with",
        ntree,
        "trees"
      )
    )
    
    
    rf_model <- train(
      
      formula(q),
      
      data = Train_set,
      
      method = "ranger",
      
      metric = "RMSE",
      
      tuneGrid = RF_tunegrid,
      
      trControl = myControl,
      
      num.trees = ntree,
      
      importance = "impurity"
    )
    
    
    rf_models[[as.character(ntree)]] <- rf_model
  }
  
  
  #############################################################
  # Calculate minimum RMSE for each RF tree number
  #############################################################
  
  rmse_values <- sapply(
    
    rf_models,
    
    function(model)
      min(
        model$results$RMSE
      )
  )
  
  
  #############################################################
  # Select best tree number
  #############################################################
  
  best_ntree <- ntree_values[
    which.min(
      rmse_values
    )
  ]
  
  
  print(
    paste(
      "Best ntree value for iteration",
      i,
      ":",
      best_ntree
    )
  )
  
  
  #############################################################
  # Select optimized RF model
  #############################################################
  
  rf_model <- rf_models[[as.character(best_ntree)]]
  
  
  #############################################################
  # Ridge Regression
  #############################################################
  
  rr_model <- train(
    
    formula(q),
    
    data = Train_set,
    
    method = "glmnet",
    
    metric = "RMSE",
    
    trControl = myControl,
    
    tuneGrid = expand.grid(
      
      alpha = 0,
      
      lambda = seq(
        0.0001,
        1,
        length = 20
      )
    )
  )
  
  
  #############################################################
  # Support Vector Machine Radial
  #############################################################
  
  svmR <- train(
    
    formula(q),
    
    data = Train_set,
    
    method = "svmRadial",
    
    metric = "RMSE",
    
    tuneGrid = svm_tunegrid,
    
    trControl = myControl,
    
    preProc = c(
      "center",
      "scale"
    )
  )
  
  
  #############################################################
  # Partial Least Squares Regression
  #############################################################
  
  pls <- train(
    
    formula(q),
    
    data = Train_set,
    
    method = "pls",
    
    metric = "RMSE",
    
    trControl = myControl,
    
    tuneGrid = expand.grid(
      
      ncomp = 1:(
        ncol(Train_set) - 1
      )
    ),
    
    preProc = c(
      "center",
      "scale"
    )
  )
  
  
  #############################################################
  # Predictions
  #############################################################
  
  pred_lm <- predict(
    lm_model,
    test_set[,-1]
  )
  
  
  pred_knn <- predict(
    knn_model,
    test_set[,-1]
  )
  
  
  pred_rf <- predict(
    rf_model,
    test_set[,-1]
  )
  
  
  pred_rr <- predict(
    rr_model,
    test_set[,-1]
  )
  
  
  pred_svmR <- predict(
    svmR,
    test_set[,-1]
  )
  
  
  pred_pls <- predict(
    pls,
    test_set[,-1]
  )
  
  
  #############################################################
  # Naive ensemble prediction
  #############################################################
  
  ensemble_pred <- rowMeans(
    
    data.frame(
      pred_lm,
      pred_knn,
      pred_rf,
      pred_rr,
      pred_svmR,
      pred_pls
    )
  )
  
  
  #############################################################
  #############################################################
  # MODEL EVALUATION
  #############################################################
  #############################################################
  
  for(j in c(
    "pred_lm",
    "pred_knn",
    "pred_rf",
    "pred_rr",
    "pred_svmR",
    "pred_pls",
    "ensemble_pred"
  )){
    
    
    ###########################################################
    # Identify model
    ###########################################################
    
    if(j == "pred_lm"){
      
      a <- pred_lm
      
      name <- "MLR"
      
    } else if(j == "pred_knn"){
      
      a <- pred_knn
      
      name <- "KNN"
      
    } else if(j == "pred_rf"){
      
      a <- pred_rf
      
      name <- "RF"
      
    } else if(j == "pred_rr"){
      
      a <- pred_rr
      
      name <- "RR"
      
    } else if(j == "pred_svmR"){
      
      a <- pred_svmR
      
      name <- "SVM Radial"
      
    } else if(j == "pred_pls"){
      
      a <- pred_pls
      
      name <- "PLSR"
      
    } else if(j == "ensemble_pred"){
      
      a <- ensemble_pred
      
      name <- "Ensemble"
    }
    
    
    ###########################################################
    # Pearson correlation
    ###########################################################
    
    correlation_test <- cor.test(
      
      test_set[,1],
      
      a,
      
      method = "pearson"
    )
    
    
    r <- as.numeric(
      correlation_test$estimate
    )
    
    
    ###########################################################
    # R2
    ###########################################################
    
    R2 <- r^2
    
    
    ###########################################################
    # RMSE
    ###########################################################
    
    RMSE <- sqrt(
      
      mean(
        
        (
          test_set[,1] -
            a
        )^2
      )
    )
    
    
    ###########################################################
    # Store model performance
    ###########################################################
    
    results_row <- data.frame(
      
      Iteration = i,
      
      Model = name,
      
      r = r,
      
      R2 = R2,
      
      RMSE = RMSE,
      
      check.names = FALSE
    )
    
    
    cv_results <- rbind(
      
      cv_results,
      
      results_row
    )
    
    
    ###########################################################
    # Store testing data WITH ALL ORIGINAL COLUMNS
    #
    # Same structure as old analysis:
    #
    # Iteration
    # Predict
    # All columns in test_set1
    # Model
    ###########################################################
    
    testing_1 <- data.frame(
      
      Iteration = i,
      
      Predict = a,
      
      test_set1,
      
      Model = name,
      
      check.names = FALSE
    )
    
    
    testing_data <- rbind(
      
      testing_data,
      
      testing_1
    )
    
    
    ###########################################################
    # Store compact observed and predicted data
    ###########################################################
    
    predict_test <- data.frame(
      
      Iteration = i,
      
      Predict = a,
      
      Observed = test_set[,1],
      
      Model = name,
      
      check.names = FALSE
    )
    
    
    predict_test_data <- rbind(
      
      predict_test_data,
      
      predict_test
    )
  }
  
  
  #############################################################
  # Store RF optimized parameters
  #############################################################
  
  best_params <- data.frame(
    
    Iteration = i,
    
    Best_ntree = best_ntree,
    
    Best_mtry =
      rf_model$bestTune$mtry,
    
    Best_min_node_size =
      rf_model$bestTune$min.node.size,
    
    Best_RMSE =
      min(
        rmse_values
      )
  )
  
  
  RF_best_parameters <- rbind(
    
    RF_best_parameters,
    
    best_params
  )
}


###############################################################
###############################################################
# SUMMARIZE MODEL PERFORMANCE
###############################################################
###############################################################


###############################################################
# Step 19. Check model results
###############################################################

cv_results


###############################################################
# Step 20. Summarize r, R2 and RMSE
###############################################################

ff_cv_sum <- cv_results %>%
  
  group_by(Model) %>%
  
  summarise(
    
    `Min r` = min(r),
    
    `Max r` = max(r),
    
    `Mean r` = mean(r),
    
    `SD r` = sd(r),
    
    
    `Min R2` = min(R2),
    
    `Max R2` = max(R2),
    
    `Mean R2` = mean(R2),
    
    `SD R2` = sd(R2),
    
    
    `Min RMSE` = min(RMSE),
    
    `Max RMSE` = max(RMSE),
    
    `Mean RMSE` = mean(RMSE),
    
    `SD RMSE` = sd(RMSE)
  )


###############################################################
# Step 21. Display summary
###############################################################

ff_cv_sum


###############################################################
# Step 22. Check RF parameters
###############################################################

RF_best_parameters


###############################################################
# Step 23. Check training data with all columns
###############################################################

str(training_data)

names(training_data)

dim(training_data)


###############################################################
# Step 24. Check testing data with all columns
###############################################################

str(testing_data)

names(testing_data)

dim(testing_data)

head(testing_data)


###############################################################
# Step 25. Check compact prediction data
###############################################################

str(predict_test_data)

head(predict_test_data)


###############################################################
###############################################################
# SAVE STRATIFIED SAMPLING RESULTS
###############################################################
###############################################################


###############################################################
# Set working directory for saving results
###############################################################

setwd("R:/PhD_Srini-Q8792/2_PhD_Manuscrpits/1_Model_Development_lodging_UAV/4_Plant_Phenome_Journal/3_Part1_Minor_Revision/1_Data_Cord_Availability/5_Evalution_Training_Sets/1_Stratified_Sampling_Aapproach")

###############################################################
# Check current working directory
###############################################################

getwd()


###############################################################
# Save model-performance summary
###############################################################

write.csv(
  ff_cv_sum,
  "1_Stratified_Summary_predictions_5_iter.csv",
  row.names = FALSE
)


###############################################################
# Save r, R2 and RMSE for every model and iteration
###############################################################

write.csv(
  cv_results,
  "2_Stratified_results_5_iterations.csv",
  row.names = FALSE
)


###############################################################
# Save stratified training data with all original columns
###############################################################

write.csv(
  training_data,
  "3_Stratified_training_data_with_all_columns_5_iterations.csv",
  row.names = FALSE
)


###############################################################
# Save testing data with all original columns
###############################################################

write.csv(
  testing_data,
  "4_Stratified_testing_data_with_all_columns_5_iterations.csv",
  row.names = FALSE
)


###############################################################
# Save observed and predicted values
###############################################################

write.csv(
  predict_test_data,
  "5_Stratified_predict_test_data_5_iterations.csv",
  row.names = FALSE
)


###############################################################
# Save optimized Random Forest parameters
###############################################################

write.csv(
  RF_best_parameters,
  "6_Stratified_RF_best_parameters_5_iterations.csv",
  row.names = FALSE
)


###############################################################
# Save complete R workspace
###############################################################

save.image(
  "1_Stratified_training_set_5_iterations.RData"
)


###############################################################
# Check files saved in the directory
###############################################################

list.files()


###############################################################
# Final checks
###############################################################

ff_cv_sum

RF_best_parameters

str(cv_results)

str(training_data)

str(testing_data)

str(predict_test_data)

dim(training_data)

dim(testing_data)

names(training_data)

names(testing_data)

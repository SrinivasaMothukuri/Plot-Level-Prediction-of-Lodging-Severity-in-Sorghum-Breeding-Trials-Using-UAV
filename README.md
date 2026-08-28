## Analysis workflow

The analysis was conducted in the following steps.

### Step 1. Raw phenotypic and UAV data

The analysis started with the raw phenotypic and UAV-derived percentile height data.

The dataset included:

- Year
- Site
- Trial series
- Plot ID
- Row
- Column
- Transformed genotype identifiers
- Manual lodging counts
- Establishment scores
- UAV-derived percentile canopy heights

Original genotype names were replaced with transformed genotype identifiers such as Genotype1, Genotype2, and so on.

### Step 2. Data cleaning

The raw dataset was checked and cleaned before further analysis.

The cleaned dataset was then saved and used for generating UAV-derived predictors and subsequent statistical analyses.

### Step 3. Generation of UAV-derived lodging predictors

Changes in canopy height between flowering and the lodging assessment stage were used to generate UAV-derived lodging predictors.

Four predictors were generated:

- DPHI95_65
- DPHI95_75
- DPHI95_85
- DPHI95_95

These predictors were subsequently used for model development.

### Step 4. PCA and pairwise correlation analysis

Principal component analysis and pairwise correlation analyses were conducted to examine relationships among the UAV-derived predictors.

Pairwise correlations between manual lodging and the selected predictors were also evaluated.

These analyses were used to understand relationships among predictors before model development.

### Step 5. Model development and cross-validation

The complete dataset was randomly divided into:

- 80% training data
- 20% independent testing data

This process was repeated across 100 iterations.

Within each iteration, the training data were used to develop and optimize the following models:

- Multiple Linear Regression (MLR)
- Ridge Regression (RR)
- Partial Least Squares Regression (PLSR)
- K-Nearest Neighbours (KNN)
- Support Vector Machine with radial kernel (SVM Radial)
- Random Forest (RF)
- Ensemble naïve average

The optimized models were used to predict lodging in the corresponding independent testing dataset.

Model performance was evaluated using:

- Pearson correlation coefficient (r)
- Coefficient of determination (R²)
- Root mean square error (RMSE)

The ensemble naïve average was selected for further investigation.

### Step 6. Save testing data with all plot information

After model prediction, the testing results were saved with all original plot information.

For each model and iteration, the output included:

- Iteration
- Model
- Observed lodging
- Predicted lodging
- Year
- Site
- Trial series
- Plot ID
- Row
- Column
- Transformed genotype identifier
- Establishment
- UAV-derived predictor values

These data were then used for further investigation of prediction errors.

### Step 7. Identification of poorly predicted plots

The testing results from the selected ensemble model were used to investigate plots with large prediction errors.

For each of the 100 iterations, RMSE was calculated and the mean RMSE across all iterations was obtained.

A stringent threshold was calculated as:

Threshold = (2 × Mean RMSE)²

For each prediction, the squared residual was calculated as:

Squared residual = (Observed lodging - Predicted lodging)²

Predictions with residual squares greater than the threshold were classified as poorly predicted.

The corresponding individual plots were then identified using the plot information available in the saved testing dataset.

### Step 8. Visual inspection of poorly predicted plots

Individual plot images were available for all plots.

The plots identified as poorly predicted were visually inspected by comparing:

- The individual plot image
- The recorded manual lodging count
- The UAV-predicted lodging value

This allowed us to determine whether the large prediction errors were associated with actual limitations of the UAV prediction or with problems in the field data.

Two main issues were identified during this inspection.

#### 1. Transcription or plot-assignment errors

Some plots showed a clear inconsistency between the plot image and the recorded manual lodging value.

For example, a plot image could show plants standing upright with little or no lodging, while the recorded manual lodging count was very high.

These cases were considered likely transcription or plot-assignment errors, where an incorrect lodging value may have been recorded or assigned to the wrong plot.

#### 2. Poor establishment

Some poorly predicted plots also had poor establishment.

These plots contained fewer plants and more visible ground, which could reduce the reliability of lodging assessment and UAV-based prediction.

Therefore, transcription or plot-assignment errors and poor establishment were the two main issues associated with high prediction errors.

### Step 9. Evaluation after removing problematic plots

After identifying these two issues, model performance was further examined after removing:

- Plots affected by transcription or plot-assignment errors
- Plots with poor establishment
- Both types of problematic plots

The model was also retrained after removing both types of problematic plots.

This analysis was used to determine whether model performance improved after removing unreliable observations.

### Step 10. Evaluation of site and germplasm effects

The resampling results from the cross-validation analysis were then used to examine whether prediction accuracy differed across sites and germplasm sets.

The study included two sites, and each site contained two different trial series.

Because the trial series represented different germplasm sets, prediction results were compared across:

- Sites
- Trial series

Model performance distributions were plotted and compared across these groups.

The results showed no major differences, indicating that prediction accuracy was generally consistent across sites and trial series.

### Step 11. Evaluation of phenotype distribution in the training set

The distribution of lodging severity was not equal across the complete dataset.

To determine whether this uneven distribution affected prediction accuracy, two different training-set sampling approaches were compared.

#### Random sampling

Plots were randomly selected for the training set while preserving the natural distribution of lodging severity in the dataset.

#### Stratified sampling

Plots were grouped into lodging severity classes and an equal number of plots was selected from each group to create a balanced training set.

Model performance was compared between the random and stratified sampling approaches.

Stratified sampling provided only a small improvement compared with random sampling, indicating that prediction accuracy was generally stable across both training-set sampling approaches.

## Overall analysis sequence

Raw data  
→ Data cleaning  
→ Generation of UAV-derived predictors  
→ PCA and pairwise correlations  
→ 80/20 cross-validation across 100 iterations  
→ Model comparison  
→ Selection of ensemble model  
→ Save testing data with all plot information  
→ Calculate prediction errors  
→ Apply RMSE-based threshold  
→ Identify poorly predicted plots  
→ Inspect individual plot images  
→ Identify transcription or plot-assignment errors and poor establishment  
→ Re-evaluate model performance after removing problematic plots  
→ Examine site and germplasm effects  
→ Compare random and stratified training-set sampling approaches

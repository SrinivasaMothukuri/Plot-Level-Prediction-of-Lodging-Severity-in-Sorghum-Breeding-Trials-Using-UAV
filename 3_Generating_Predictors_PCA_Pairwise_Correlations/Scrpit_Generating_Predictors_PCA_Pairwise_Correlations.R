###############################################################
# GENERATION AND SELECTION OF UAV-DERIVED PREDICTORS
# PCA AND PAIRWISE CORRELATION ANALYSIS
###############################################################


###############################################################
# Step 1. Clear the R environment
###############################################################

rm(list = ls())


###############################################################
# Step 2. Set the working directory
###############################################################

setwd(
  "R:/PhD_Srini-Q8792/2_PhD_Manuscrpits/1_Model_Development_lodging_UAV/4_Plant_Phenome_Journal/3_Part1_Minor_Revision/1_Data_Cord_Availability/2_Data_Cleaning"
)


###############################################################
# Step 3. Load the cleaned UAV and phenotypic dataset
###############################################################

UAV_data <- as.data.frame(
  read.csv(
    "2_Cleaned_UAV_Pheno_data.csv",
    header = TRUE,
    sep = ",",
    as.is = TRUE
  )
)


###############################################################
# Step 4. View the dataset
###############################################################

names(UAV_data)

summary(UAV_data)

str(UAV_data)

dim(UAV_data)


###############################################################
# Step 5. Load required libraries
###############################################################

library(ggplot2)

library(gridExtra)

library(factoextra)

library(GGally)

library(tidyverse)

library(viridis)


###############################################################
###############################################################
# GENERATION OF UAV-DERIVED PREDICTORS
###############################################################
###############################################################


###############################################################
# Step 6. Generate DPHI predictors
#
# DPHI = percentage change in percentile height between
# Flight 1 around flowering (D76) and Flight 2 when lodging
# was assessed (D120).
###############################################################


# Difference between D76 95th percentile height
# and D120 65th percentile height

UAV_data$DPHI95_65 <-
  (UAV_data$D76_95th.Percentile -
     UAV_data$D120_65th.Percentile) /
  UAV_data$D76_95th.Percentile * 100


# Difference between D76 95th percentile height
# and D120 75th percentile height

UAV_data$DPHI95_75 <-
  (UAV_data$D76_95th.Percentile -
     UAV_data$D120_75th.Percentile) /
  UAV_data$D76_95th.Percentile * 100


# Difference between D76 95th percentile height
# and D120 85th percentile height

UAV_data$DPHI95_85 <-
  (UAV_data$D76_95th.Percentile -
     UAV_data$D120_85th.Percentile) /
  UAV_data$D76_95th.Percentile * 100


# Difference between D76 95th percentile height
# and D120 95th percentile height

UAV_data$DPHI95_95 <-
  (UAV_data$D76_95th.Percentile -
     UAV_data$D120_95th.Percentile) /
  UAV_data$D76_95th.Percentile * 100


# Difference between D76 50th percentile height
# and D120 50th percentile height

UAV_data$DPHI50_50 <-
  (UAV_data$D76_50th.Percentile -
     UAV_data$D120_50th.Percentile) /
  UAV_data$D76_50th.Percentile * 100


# Difference between D76 75th percentile height
# and D120 75th percentile height

UAV_data$DPHI75_75 <-
  (UAV_data$D76_75th.Percentile -
     UAV_data$D120_75th.Percentile) /
  UAV_data$D76_75th.Percentile * 100


###############################################################
# Step 7. Check the generated predictors
###############################################################

summary(UAV_data$DPHI95_65)

summary(UAV_data$DPHI95_75)

summary(UAV_data$DPHI95_85)

summary(UAV_data$DPHI95_95)

summary(UAV_data$DPHI50_50)

summary(UAV_data$DPHI75_75)


###############################################################
###############################################################
# INITIAL PCA USING ALL UAV-DERIVED VARIABLES
###############################################################
###############################################################


###############################################################
# Step 8. Select variables for the initial PCA
#
# Initial PCA contains 17 variables:
#
# Flight 1 percentile heights:
# D76_50
# D76_75
# D76_95
#
# Flight 2 percentile heights:
# D120_50
# D120_55
# D120_60
# D120_65
# D120_75
# D120_85
# D120_95
#
# DPHI variables:
# DPHI95_65
# DPHI95_75
# DPHI95_85
# DPHI95_95
# DPHI50_50
# DPHI75_75
#
# Target trait:
# Lodging
###############################################################

Variables_PCA <- UAV_data %>%
  select(
    D76_50th.Percentile,
    D76_75th.Percentile,
    D76_95th.Percentile,
    D120_50th.Percentile,
    D120_55th.Percentile,
    D120_60th.Percentile,
    D120_65th.Percentile,
    D120_75th.Percentile,
    D120_85th.Percentile,
    D120_95th.Percentile,
    DPHI95_65,
    DPHI95_75,
    DPHI95_85,
    DPHI95_95,
    DPHI50_50,
    DPHI75_75,
    Lodging
  ) %>%
  drop_na()


###############################################################
# Step 9. Rename variables for the PCA figure
###############################################################

colnames(Variables_PCA) <- c(
  "D76_50",
  "D76_75",
  "D76_95",
  "D120_50",
  "D120_55",
  "D120_60",
  "D120_65",
  "D120_75",
  "D120_85",
  "D120_95",
  "DPHI95_65",
  "DPHI95_75",
  "DPHI95_85",
  "DPHI95_95",
  "DPHI50_50",
  "DPHI75_75",
  "LGD"
)


###############################################################
# Step 10. Check the variables used in the initial PCA
###############################################################

names(Variables_PCA)

dim(Variables_PCA)

summary(Variables_PCA)


###############################################################
# Step 11. Make sure lodging is numeric
###############################################################

Variables_PCA$LGD <- as.numeric(
  Variables_PCA$LGD
)


###############################################################
# Step 12. Run the initial PCA
#
# Variables are centred and scaled before PCA.
###############################################################

pheno_pca1 <- prcomp(
  Variables_PCA,
  center = TRUE,
  scale. = TRUE
)


###############################################################
# Step 13. Check the initial PCA results
###############################################################

summary(pheno_pca1)

summary(pheno_pca1)$importance


###############################################################
# Step 14. Create the initial PCA figure
###############################################################

PCA <- fviz_pca_var(
  pheno_pca1,
  col.var = "contrib",
  gradient.cols = viridis(
    4,
    option = "magma",
    begin = 0.2,
    end = 0.8
  ),
  repel = TRUE,
  labelsize = 4,
  title = "(A) Initial PCA of UAV variables and lodging",
  legend.title = "Contribution",
  xlab = paste0(
    "PC1 (",
    round(
      summary(pheno_pca1)$importance[2, 1] * 100,
      1
    ),
    "%)"
  ),
  ylab = paste0(
    "PC2 (",
    round(
      summary(pheno_pca1)$importance[2, 2] * 100,
      1
    ),
    "%)"
  ),
  ggtheme =
    theme_minimal(
      base_size = 14,
      base_family = "Arial"
    ) +
    theme(
      plot.title = element_text(
        size = 14,
        face = "bold",
        hjust = 0.5
      ),
      axis.title = element_text(
        size = 14,
        face = "bold"
      ),
      axis.text = element_text(
        size = 14,
        color = "black"
      ),
      panel.grid.major = element_line(
        color = "gray90",
        linewidth = 0.3
      ),
      panel.grid.minor = element_blank(),
      legend.position = "right",
      legend.title = element_text(
        size = 14,
        face = "bold"
      ),
      legend.text = element_text(
        size = 14
      )
    )
)


###############################################################
# Step 15. Display the initial PCA
###############################################################

PCA


###############################################################
###############################################################
# FINAL PCA USING THE FOUR SELECTED DPHI PREDICTORS
###############################################################
###############################################################


###############################################################
# Step 16. Select the final predictors
#
# Four DPHI predictors were selected:
#
# DPHI95_65
# DPHI95_75
# DPHI95_85
# DPHI95_95
#
# Lodging is included as the target trait.
###############################################################

Variables_PCA_2 <- UAV_data %>%
  select(
    DPHI95_65,
    DPHI95_75,
    DPHI95_85,
    DPHI95_95,
    Lodging
  ) %>%
  drop_na()


###############################################################
# Step 17. Rename lodging for the PCA figure
###############################################################

colnames(Variables_PCA_2) <- c(
  "DPHI95_65",
  "DPHI95_75",
  "DPHI95_85",
  "DPHI95_95",
  "LGD"
)


###############################################################
# Step 18. Check variables used in the final PCA
###############################################################

names(Variables_PCA_2)

dim(Variables_PCA_2)

summary(Variables_PCA_2)


###############################################################
# Step 19. Make sure lodging is numeric
###############################################################

Variables_PCA_2$LGD <- as.numeric(
  Variables_PCA_2$LGD
)


###############################################################
# Step 20. Run the final PCA
###############################################################

pheno_pca2 <- prcomp(
  Variables_PCA_2,
  center = TRUE,
  scale. = TRUE
)


###############################################################
# Step 21. Check the final PCA results
###############################################################

summary(pheno_pca2)

summary(pheno_pca2)$importance


###############################################################
# Step 22. Create the final PCA figure
###############################################################

PCA_2 <- fviz_pca_var(
  pheno_pca2,
  col.var = "contrib",
  gradient.cols = viridis(
    4,
    option = "magma",
    begin = 0.2,
    end = 0.8
  ),
  repel = TRUE,
  labelsize = 4,
  title = "(B) Final PCA with selected predictors.",
  legend.title = "Contribution",
  xlab = paste0(
    "PC1 (",
    round(
      summary(pheno_pca2)$importance[2, 1] * 100,
      1
    ),
    "%)"
  ),
  ylab = paste0(
    "PC2 (",
    round(
      summary(pheno_pca2)$importance[2, 2] * 100,
      1
    ),
    "%)"
  ),
  ggtheme =
    theme_minimal(
      base_size = 14,
      base_family = "Arial"
    ) +
    theme(
      plot.title = element_text(
        size = 14,
        face = "bold",
        hjust = 0.5
      ),
      axis.title = element_text(
        size = 14,
        face = "bold"
      ),
      axis.text = element_text(
        size = 14,
        color = "black"
      ),
      panel.grid.major = element_line(
        color = "gray90",
        linewidth = 0.3
      ),
      panel.grid.minor = element_blank(),
      legend.position = "right",
      legend.title = element_text(
        size = 14,
        face = "bold"
      ),
      legend.text = element_text(
        size = 14
      )
    )
)


###############################################################
# Step 23. Display the final PCA
###############################################################

PCA_2



###############################################################
###############################################################
# PAIRWISE RELATIONSHIPS BETWEEN MANUAL LODGING AND
# FOUR SELECTED DPHI PREDICTORS
###############################################################
###############################################################


###############################################################
# Step 24. Select the variables for the pairwise matrix
###############################################################

predictor_data <- UAV_data[
  ,
  c(
    "Lodging",
    "DPHI95_65",
    "DPHI95_75",
    "DPHI95_85",
    "DPHI95_95"
  )
]


###############################################################
# Step 25. Check the selected dataset
###############################################################

str(predictor_data)

summary(predictor_data)


###############################################################
# Step 26. Remove rows containing missing values
###############################################################

predictor_data <- predictor_data[
  complete.cases(predictor_data),
]


###############################################################
# Step 27. Check the number of observations retained
###############################################################

nrow(predictor_data)


###############################################################
# Step 28. Confirm that there are no missing values
###############################################################

colSums(is.na(predictor_data))


###############################################################
# Step 29. Confirm that all values are finite
###############################################################

predictor_data <- predictor_data[
  apply(
    predictor_data,
    1,
    function(x) all(is.finite(x))
  ),
]


###############################################################
# Step 30. Check the final number of observations
###############################################################

nrow(predictor_data)


###############################################################
# Step 31. Rename the variables for the figure
###############################################################

names(predictor_data) <- c(
  "Lodging",
  "DPHI95_65",
  "DPHI95_75",
  "DPHI95_85",
  "DPHI95_95"
)


###############################################################
# Step 32. Check the final variable names
###############################################################

names(predictor_data)


###############################################################
# Step 33. Calculate the Pearson correlation matrix
###############################################################

correlation_matrix <- cor(
  predictor_data,
  method = "pearson",
  use = "complete.obs"
)


###############################################################
# Step 34. Round the correlation coefficients
# to three decimal places
###############################################################

correlation_matrix <- round(
  correlation_matrix,
  digits = 3
)


###############################################################
# Step 35. Display the correlation matrix
###############################################################

print(correlation_matrix)


###############################################################
# Step 36. Create the pairwise correlation matrix
###############################################################

plot_matrix <- ggpairs(
  
  data = predictor_data,
  
  columns = 1:5,
  
  
  # Pearson correlations in the upper triangle
  
  upper = list(
    continuous = wrap(
      "cor",
      method = "pearson",
      digits = 3,
      stars = FALSE,
      size = 6.5,
      colour = "black"
    )
  ),
  
  
  # Density distributions along the diagonal
  
  diag = list(
    continuous = wrap(
      "densityDiag",
      fill = "grey80",
      colour = "black",
      alpha = 0.85,
      linewidth = 0.65
    )
  ),
  
  
  # Scatterplots in the lower triangle
  
  lower = list(
    continuous = wrap(
      "points",
      shape = 16,
      size = 0.55,
      alpha = 0.22,
      colour = "grey35"
    )
  ),
  
  
  # Show the outside axis labels
  
  axisLabels = "show",
  
  
  # Turn off the progress display
  
  progress = FALSE
)


###############################################################
# Step 37. Apply manuscript-quality formatting
###############################################################

plot_matrix <- plot_matrix +
  
  theme_bw(
    base_size = 15
  ) +
  
  theme(
    
    
    # No title inside the figure
    
    plot.title = element_blank(),
    
    
    # Background of the variable-name strips
    
    strip.background = element_rect(
      fill = "grey85",
      colour = "black",
      linewidth = 0.70
    ),
    
    
    # Variable names across the top
    
    strip.text.x = element_text(
      size = 15,
      face = "bold",
      colour = "black",
      margin = margin(
        t = 7,
        r = 3,
        b = 7,
        l = 3
      )
    ),
    
    
    # Variable names along the right side
    
    strip.text.y = element_text(
      size = 12.5,
      face = "bold",
      colour = "black",
      margin = margin(
        t = 3,
        r = 5,
        b = 3,
        l = 5
      )
    ),
    
    
    # X-axis values
    
    axis.text.x = element_text(
      size = 12,
      face = "plain",
      colour = "black",
      angle = 0
    ),
    
    
    # Y-axis values
    
    axis.text.y = element_text(
      size = 12,
      face = "plain",
      colour = "black"
    ),
    
    
    # Remove additional axis titles
    
    axis.title = element_blank(),
    
    
    # Light major gridlines
    
    panel.grid.major = element_line(
      colour = "grey88",
      linewidth = 0.35
    ),
    
    
    # Remove minor gridlines
    
    panel.grid.minor = element_blank(),
    
    
    # Panel borders
    
    panel.border = element_rect(
      colour = "black",
      fill = NA,
      linewidth = 0.70
    ),
    
    
    # Axis tick lines
    
    axis.ticks = element_line(
      colour = "black",
      linewidth = 0.50
    ),
    
    
    # Axis tick length
    
    axis.ticks.length = unit(
      0.12,
      "cm"
    ),
    
    
    # White background
    
    plot.background = element_rect(
      fill = "white",
      colour = NA
    ),
    
    
    # Margins around the complete pairwise matrix
    
    plot.margin = margin(
      t = 10,
      r = 20,
      b = 10,
      l = 12
    )
  )


###############################################################
# Step 38. Display the pairwise matrix
###############################################################

print(plot_matrix)



###############################################################
# Step 40. Save the pairwise matrix as PNG
###############################################################

#ggsave(
#  filename = "Fig_6_Pairwise_Matrix_Lodging_DPHI.png",
#  plot = plot_matrix,
#  width = 7.5,
#  height = 7.2,
#  units = "in",
#  dpi = 600,
#  bg = "white"
#)


###############################################################
# Step 41. Save the pairwise matrix as TIFF
###############################################################

#ggsave(
#  filename = "Fig_6_Pairwise_Matrix_Lodging_DPHI.tiff",
#  plot = plot_matrix,
#  width = 7.5,
#  height = 7.2,
#  units = "in",
#  dpi = 600,
#  compression = "lzw",
#  bg = "white"
#)

###############################################################
# Step 39. Save the Pearson correlation matrix
###############################################################
setwd("R:/PhD_Srini-Q8792/2_PhD_Manuscrpits/1_Model_Development_lodging_UAV/4_Plant_Phenome_Journal/3_Part1_Minor_Revision/1_Data_Cord_Availability/3_Generating_Predictors_PCA_Pairwise_Correlations")

write.csv(
  UAV_data,
  file = "Data_Lodging_Selected_Predictors.csv",
  row.names = TRUE
)

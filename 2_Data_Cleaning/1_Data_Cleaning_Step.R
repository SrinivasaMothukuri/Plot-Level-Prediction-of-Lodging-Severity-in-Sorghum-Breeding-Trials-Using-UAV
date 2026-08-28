###############################################################
# DATA CLEANING
#
# UAV-based photogrammetry data cleaning using Tukey's method
# for the 75th and 95th percentile heights at flight 1.
###############################################################


###############################################################
# Step 1. Clear the R environment
###############################################################

rm(list = ls())

graphics.off()

options(stringsAsFactors = FALSE)


###############################################################
# Step 2. Load required libraries
###############################################################

library(ggplot2)

library(dplyr)


###############################################################
# Step 3. Set working directory for raw data
###############################################################

setwd("R:/PhD_Srini-Q8792/2_PhD_Manuscrpits/1_Model_Development_lodging_UAV/4_Plant_Phenome_Journal/3_Part1_Minor_Revision/1_Data_Cord_Availability/1_Raw_Phenotypic_UAV_Percentiles_Data")


###############################################################
# Step 4. Read the original phenotypic and UAV data
###############################################################

UAV_data <- as.data.frame(
  
  read.csv(
    
    "1_Complete_Manual_Lodging_UAV_Data_Two_Sites.csv",
    
    header = TRUE,
    
    sep = ",",
    
    as.is = TRUE
    
  )
  
)


###############################################################
# Step 5. Check the dataset
###############################################################

names(UAV_data)

str(UAV_data)

dim(UAV_data)


###############################################################
# Step 6. Identify potential outliers using Tukey's method
#
# Potential outliers were identified when either the 75th
# percentile height or the 95th percentile height was outside
# Q1 - 1.5 x IQR or Q3 + 1.5 x IQR.
###############################################################

UAV_data <- UAV_data %>%
  
  mutate(
    
    is_outlier =
      
      D76_75th.Percentile <
      quantile(
        D76_75th.Percentile,
        0.25
      ) -
      1.5 *
      IQR(
        D76_75th.Percentile
      ) |
      
      D76_75th.Percentile >
      quantile(
        D76_75th.Percentile,
        0.75
      ) +
      1.5 *
      IQR(
        D76_75th.Percentile
      ) |
      
      D76_95th.Percentile <
      quantile(
        D76_95th.Percentile,
        0.25
      ) -
      1.5 *
      IQR(
        D76_95th.Percentile
      ) |
      
      D76_95th.Percentile >
      quantile(
        D76_95th.Percentile,
        0.75
      ) +
      1.5 *
      IQR(
        D76_95th.Percentile
      )
    
  )


###############################################################
# Step 7. Check number of potential outliers
###############################################################

table(
  UAV_data$is_outlier
)


###############################################################
# Step 8. Figure S2
#
# Relationship between the 75th and 95th percentile heights
# at flight 1, around the flowering stage.
#
# Red points indicate plots identified as potential outliers
# using Tukey's method, while blue points indicate plots
# retained in the dataset.
###############################################################

Fig_S2 <- ggplot(
  
  UAV_data,
  
  aes(
    
    x = D76_75th.Percentile,
    
    y = D76_95th.Percentile
    
  )
  
) +
  
  geom_point(
    
    aes(
      color = is_outlier
    ),
    
    size = 3,
    
    alpha = 0.7
    
  ) +
  
  scale_color_manual(
    
    values = c(
      
      "FALSE" = "#00BFC4",
      
      "TRUE" = "red"
      
    ),
    
    labels = c(
      
      "Retained",
      
      "Potential outlier"
      
    )
    
  ) +
  
  labs(
    
    x = "75th Percentile Height (m)",
    
    y = "95th Percentile Height (m)",
    
    color = NULL
    
  ) +
  
  scale_x_continuous(
    
    limits = c(
      0.25,
      1.40
    ),
    
    breaks = seq(
      0.25,
      1.25,
      by = 0.25
    )
    
  ) +
  
  scale_y_continuous(
    
    limits = c(
      0.30,
      1.60
    ),
    
    breaks = seq(
      0.4,
      1.6,
      by = 0.4
    )
    
  ) +
  
  theme_minimal(
    base_size = 14
  ) +
  
  theme(
    
    axis.title = element_text(
      size = 16,
      face = "bold"
    ),
    
    axis.text = element_text(
      size = 14,
      face = "bold"
    ),
    
    legend.text = element_text(
      size = 14
    ),
    
    legend.position = "right"
    
  )


Fig_S2


###############################################################
# Step 9. Calculate Tukey bounds
###############################################################

IQR_bounds <- UAV_data %>%
  
  summarise(
    
    lower_bound_75 =
      quantile(
        D76_75th.Percentile,
        0.25
      ) -
      1.5 *
      IQR(
        D76_75th.Percentile
      ),
    
    
    upper_bound_75 =
      quantile(
        D76_75th.Percentile,
        0.75
      ) +
      1.5 *
      IQR(
        D76_75th.Percentile
      ),
    
    
    lower_bound_95 =
      quantile(
        D76_95th.Percentile,
        0.25
      ) -
      1.5 *
      IQR(
        D76_95th.Percentile
      ),
    
    
    upper_bound_95 =
      quantile(
        D76_95th.Percentile,
        0.75
      ) +
      1.5 *
      IQR(
        D76_95th.Percentile
      )
    
  )


###############################################################
# Step 10. Calculate outlier score
###############################################################

UAV_data <- UAV_data %>%
  
  mutate(
    
    outlier_score = case_when(
      
      D76_75th.Percentile <
        IQR_bounds$lower_bound_75 ~
        abs(
          D76_75th.Percentile -
            IQR_bounds$lower_bound_75
        ),
      
      D76_75th.Percentile >
        IQR_bounds$upper_bound_75 ~
        abs(
          D76_75th.Percentile -
            IQR_bounds$upper_bound_75
        ),
      
      D76_95th.Percentile <
        IQR_bounds$lower_bound_95 ~
        abs(
          D76_95th.Percentile -
            IQR_bounds$lower_bound_95
        ),
      
      D76_95th.Percentile >
        IQR_bounds$upper_bound_95 ~
        abs(
          D76_95th.Percentile -
            IQR_bounds$upper_bound_95
        ),
      
      TRUE ~ 0
      
    )
    
  )


###############################################################
# Step 11. Rank the potential outliers
###############################################################

UAV_data <- UAV_data %>%
  
  mutate(
    
    outlier_rank =
      
      ifelse(
        
        outlier_score > 0,
        
        dense_rank(
          desc(
            outlier_score
          )
        ),
        
        NA_integer_
        
      )
    
  )


###############################################################
# Step 12. View ranked potential outliers
#
# The relationship between the 75th and 95th percentile heights
# was visually inspected.
#
# The UAV-derived plot images and point cloud data were also
# inspected.
###############################################################

outliers_ranked <- UAV_data %>%
  
  filter(
    outlier_score > 0
  ) %>%
  
  arrange(
    outlier_rank
  )


outliers_ranked


###############################################################
# Step 13. View the top 25 potential outliers
###############################################################

top_25_outliers <- UAV_data %>%
  
  filter(
    !is.na(
      outlier_rank
    )
  ) %>%
  
  filter(
    outlier_rank <= 25
  ) %>%
  
  arrange(
    outlier_rank
  )


top_25_outliers


###############################################################
# Step 14. View important information for the top 25 outliers
###############################################################

top_25_outliers %>%
  
  select(
    
    Year,
    
    Site,
    
    Trial,
    
    Plot,
    
    Column,
    
    Row,
    
    Replicate,
    
    D76_75th.Percentile,
    
    D76_95th.Percentile,
    
    outlier_score,
    
    outlier_rank
    
  )


###############################################################
# Step 15. Remove the top 25 confirmed outliers
#
# These plots were identified by Tukey's method and showed
# clear deviation from the expected relationship between the
# 75th and 95th percentile heights after visual inspection.
###############################################################

UAV_data_cleaned <- UAV_data %>%
  
  filter(
    
    is.na(
      outlier_rank
    ) |
      
      outlier_rank > 25
    
  )


###############################################################
# Step 16. Check number of observations before and after
# outlier removal
###############################################################

nrow(
  UAV_data
)

nrow(
  UAV_data_cleaned
)


###############################################################
# Step 17. Figure S3
#
# Relationship between the 75th and 95th percentile heights
# at flight 1, around the flowering stage, after removing
# confirmed outliers.
###############################################################

Fig_S3 <- ggplot(
  
  UAV_data_cleaned,
  
  aes(
    
    x = D76_75th.Percentile,
    
    y = D76_95th.Percentile,
    
    color = Site
    
  )
  
) +
  
  geom_point(
    
    size = 3,
    
    alpha = 0.7
    
  ) +
  
  labs(
    
    x = "75th Percentile Height (m)",
    
    y = "95th Percentile Height (m)",
    
    color = "Site"
    
  ) +
  
  scale_x_continuous(
    
    limits = c(
      0.25,
      1.25
    ),
    
    breaks = seq(
      0.25,
      1.25,
      by = 0.25
    )
    
  ) +
  
  scale_y_continuous(
    
    limits = c(
      0.4,
      1.6
    ),
    
    breaks = seq(
      0.4,
      1.6,
      by = 0.4
    )
    
  ) +
  
  theme_minimal(
    base_size = 14
  ) +
  
  theme(
    
    axis.title = element_text(
      size = 16,
      face = "bold"
    ),
    
    axis.text = element_text(
      size = 14,
      face = "bold"
    ),
    
    legend.title = element_text(
      size = 16,
      face = "bold"
    ),
    
    legend.text = element_text(
      size = 14,
      face = "bold"
    ),
    
    legend.position = "right"
    
  )


Fig_S3


###############################################################
# Step 18. Remove temporary columns used for data cleaning
###############################################################

UAV_data_cleaned <- UAV_data_cleaned %>%
  
  select(
    
    -is_outlier,
    
    -outlier_score,
    
    -outlier_rank
    
  )


###############################################################
# Step 19. Check final cleaned dataset
###############################################################

names(
  UAV_data_cleaned
)

dim(
  UAV_data_cleaned
)

head(
  UAV_data_cleaned
)


###############################################################
# Step 20. Set working directory for cleaned data
###############################################################

setwd("R:/PhD_Srini-Q8792/2_PhD_Manuscrpits/1_Model_Development_lodging_UAV/4_Plant_Phenome_Journal/3_Part1_Minor_Revision/1_Data_Cord_Availability/2_Data_Cleaning")


###############################################################
# Step 21. Save cleaned dataset
###############################################################

write.csv(
  
  UAV_data_cleaned,
  
  "2_Cleaned_UAV_Pheno_data.csv",
  
  row.names = FALSE
  
)


###############################################################
# End of Data Cleaning
###############################################################
# ================================================================
# CALIBRATION METRICS FOR DIFFERENT LAMBDA VALUES
# Calibration period: 01 September 2024 to 04 September 2024
#
# Metrics:
# 1. R-squared (R2)
# 2. Root Mean Square Error (RMSE)
# 3. Index of Agreement (IOA)
# 4. Mean Absolute Percentage Error (MAPE)
# 5. Mean Absolute Error (MAE)
# 6. Nash-Sutcliffe Efficiency (NSE)
# ================================================================


# ================================================================
# 1. INSTALL AND LOAD REQUIRED PACKAGES
# ================================================================

required_packages <- c(
  "readr",
  "dplyr",
  "tidyr",
  "lubridate",
  "stringr",
  "ggplot2"
)

new_packages <- required_packages[
  !(required_packages %in% installed.packages()[, "Package"])
]

if (length(new_packages) > 0) {
  install.packages(new_packages)
}

library(readr)
library(dplyr)
library(tidyr)
library(lubridate)
library(stringr)
library(ggplot2)


# ================================================================
# 2. SET INPUT AND OUTPUT PATHS
# ================================================================

input_file <- "E:/PhD_WORK/PhD/Obj1/DissolvedOxygen/Arranged_Cal_Val/Cal_01Sep_04Sep_DEPTHWISE.csv"

# Output folder
output_folder <- dirname(input_file)


# ================================================================
# 3. READ THE CALIBRATION CSV FILE
# ================================================================

df <- read_csv(
  input_file,
  show_col_types = FALSE
)

cat("\nColumns available in the file:\n")
print(names(df))

cat("\nNumber of rows:", nrow(df), "\n")
cat("Number of columns:", ncol(df), "\n")


# ================================================================
# 4. CONVERT DATE-TIME AND FILTER CALIBRATION PERIOD
# ================================================================

df <- df %>%
  mutate(
    DateTimeStamp = dmy_hm(DateTimeStamp),
    Date = as.Date(DateTimeStamp)
  ) %>%
  filter(
    Date >= as.Date("2024-09-01"),
    Date <= as.Date("2024-09-04")
  )

cat("\nCalibration period after filtering:\n")
cat("Starting date-time:", format(min(df$DateTimeStamp)), "\n")
cat("Ending date-time:", format(max(df$DateTimeStamp)), "\n")
cat("Total observations:", nrow(df), "\n")


# ================================================================
# 5. IDENTIFY ALL LAMBDA PREDICTION COLUMNS
# ================================================================

prediction_columns <- names(df)[
  str_detect(names(df), "^DO_pred_")
]

if (length(prediction_columns) == 0) {
  stop("No prediction columns beginning with 'DO_pred_' were found.")
}

cat("\nPrediction columns identified:\n")
print(prediction_columns)


# ================================================================
# 6. CONVERT DATA FROM WIDE TO LONG FORMAT
# ================================================================

calibration_long <- df %>%
  pivot_longer(
    cols = all_of(prediction_columns),
    names_to = "Prediction_column",
    values_to = "DO_pred"
  ) %>%
  mutate(
    Lambda = str_remove(Prediction_column, "^DO_pred_"),
    Lambda_numeric = as.numeric(Lambda)
  ) %>%
  arrange(
    Lambda_numeric,
    Depth,
    DateTimeStamp
  )

cat("\nLambda values available in the file:\n")
print(sort(unique(calibration_long$Lambda_numeric)))


# ================================================================
# 7. DEFINE CALIBRATION METRIC FUNCTION
# ================================================================

calculate_metrics <- function(observed, predicted) {
  
  # Remove rows containing missing or non-finite values
  valid_rows <- is.finite(observed) & is.finite(predicted)
  
  observed <- observed[valid_rows]
  predicted <- predicted[valid_rows]
  
  n <- length(observed)
  
  if (n < 2) {
    return(
      tibble(
        N = n,
        R2 = NA_real_,
        RMSE = NA_real_,
        IOA = NA_real_,
        MAPE = NA_real_,
        MAE = NA_real_,
        NSE = NA_real_
      )
    )
  }
  
  # ------------------------------------------------
  # Mean observed value
  # ------------------------------------------------
  
  mean_observed <- mean(observed)
  
  
  # ------------------------------------------------
  # 1. Coefficient of determination: R-squared
  # ------------------------------------------------
  
  if (
    sd(observed) == 0 ||
    sd(predicted) == 0
  ) {
    r_squared <- NA_real_
  } else {
    r_squared <- cor(
      observed,
      predicted,
      method = "pearson"
    )^2
  }
  
  
  # ------------------------------------------------
  # 2. Root Mean Square Error
  # ------------------------------------------------
  
  rmse <- sqrt(
    mean(
      (predicted - observed)^2
    )
  )
  
  
  # ------------------------------------------------
  # 3. Willmott Index of Agreement
  # ------------------------------------------------
  
  ioa_denominator <- sum(
    (
      abs(predicted - mean_observed) +
        abs(observed - mean_observed)
    )^2
  )
  
  if (ioa_denominator == 0) {
    ioa <- NA_real_
  } else {
    ioa <- 1 -
      (
        sum((predicted - observed)^2) /
          ioa_denominator
      )
  }
  
  
  # ------------------------------------------------
  # 4. Mean Absolute Percentage Error
  #
  # Observed values equal to zero are removed only
  # from the MAPE calculation.
  # ------------------------------------------------
  
  nonzero_observed <- observed != 0
  
  if (sum(nonzero_observed) == 0) {
    mape <- NA_real_
  } else {
    mape <- mean(
      abs(
        (
          observed[nonzero_observed] -
            predicted[nonzero_observed]
        ) /
          observed[nonzero_observed]
      )
    ) * 100
  }
  
  
  # ------------------------------------------------
  # 5. Mean Absolute Error
  # ------------------------------------------------
  
  mae <- mean(
    abs(
      predicted - observed
    )
  )
  
  
  # ------------------------------------------------
  # 6. Nash-Sutcliffe Efficiency
  # ------------------------------------------------
  
  nse_denominator <- sum(
    (observed - mean_observed)^2
  )
  
  if (nse_denominator == 0) {
    nse <- NA_real_
  } else {
    nse <- 1 -
      (
        sum((predicted - observed)^2) /
          nse_denominator
      )
  }
  
  
  # ------------------------------------------------
  # Return all calculated metrics
  # ------------------------------------------------
  
  tibble(
    N = n,
    R2 = r_squared,
    RMSE = rmse,
    IOA = ioa,
    MAPE = mape,
    MAE = mae,
    NSE = nse
  )
}


# ================================================================
# 8. CALCULATE OVERALL METRICS FOR EACH LAMBDA
# ================================================================

overall_metrics <- calibration_long %>%
  group_by(
    Lambda,
    Lambda_numeric
  ) %>%
  group_modify(
    ~ calculate_metrics(
      observed = .x$DO_obs,
      predicted = .x$DO_pred
    )
  ) %>%
  ungroup() %>%
  arrange(Lambda_numeric) %>%
  mutate(
    across(
      c(R2, RMSE, IOA, MAPE, MAE, NSE),
      ~ round(.x, 6)
    )
  )

cat("\n====================================================\n")
cat("OVERALL CALIBRATION METRICS FOR EACH LAMBDA\n")
cat("====================================================\n")

print(overall_metrics, n = Inf)


# ================================================================
# 9. CALCULATE DEPTH-WISE METRICS FOR EACH LAMBDA
# ================================================================

depthwise_metrics <- calibration_long %>%
  group_by(
    Depth,
    Lambda,
    Lambda_numeric
  ) %>%
  group_modify(
    ~ calculate_metrics(
      observed = .x$DO_obs,
      predicted = .x$DO_pred
    )
  ) %>%
  ungroup() %>%
  arrange(
    Depth,
    Lambda_numeric
  ) %>%
  mutate(
    across(
      c(R2, RMSE, IOA, MAPE, MAE, NSE),
      ~ round(.x, 6)
    )
  )

cat("\n====================================================\n")
cat("DEPTH-WISE CALIBRATION METRICS\n")
cat("====================================================\n")

print(depthwise_metrics, n = Inf)


# ================================================================
# 10. RANK LAMBDA VALUES
#
# Higher values are preferable for:
# R2, IOA and NSE
#
# Lower values are preferable for:
# RMSE, MAPE and MAE
# ================================================================

lambda_ranking <- overall_metrics %>%
  mutate(
    Rank_R2 = rank(
      -R2,
      ties.method = "min",
      na.last = "keep"
    ),
    
    Rank_RMSE = rank(
      RMSE,
      ties.method = "min",
      na.last = "keep"
    ),
    
    Rank_IOA = rank(
      -IOA,
      ties.method = "min",
      na.last = "keep"
    ),
    
    Rank_MAPE = rank(
      MAPE,
      ties.method = "min",
      na.last = "keep"
    ),
    
    Rank_MAE = rank(
      MAE,
      ties.method = "min",
      na.last = "keep"
    ),
    
    Rank_NSE = rank(
      -NSE,
      ties.method = "min",
      na.last = "keep"
    ),
    
    Mean_rank = rowMeans(
      across(
        c(
          Rank_R2,
          Rank_RMSE,
          Rank_IOA,
          Rank_MAPE,
          Rank_MAE,
          Rank_NSE
        )
      ),
      na.rm = TRUE
    )
  ) %>%
  arrange(
    Mean_rank,
    RMSE
  ) %>%
  mutate(
    Overall_rank = row_number()
  )

cat("\n====================================================\n")
cat("OVERALL RANKING OF LAMBDA VALUES\n")
cat("====================================================\n")

print(lambda_ranking, n = Inf)


# ================================================================
# 11. IDENTIFY THE BEST LAMBDA
# ================================================================

best_lambda <- lambda_ranking %>%
  slice(1)

cat("\n====================================================\n")
cat("BEST-PERFORMING LAMBDA\n")
cat("====================================================\n")

cat("Best lambda value:", best_lambda$Lambda_numeric, "\n")
cat("R-squared:", best_lambda$R2, "\n")
cat("RMSE:", best_lambda$RMSE, "mg/L\n")
cat("IOA:", best_lambda$IOA, "\n")
cat("MAPE:", best_lambda$MAPE, "%\n")
cat("MAE:", best_lambda$MAE, "mg/L\n")
cat("NSE:", best_lambda$NSE, "\n")
cat("Overall mean rank:", best_lambda$Mean_rank, "\n")


# ================================================================
# 12. IDENTIFY THE BEST LAMBDA AT EACH DEPTH
# ================================================================

best_lambda_depthwise <- depthwise_metrics %>%
  group_by(Depth) %>%
  mutate(
    Rank_R2 = rank(
      -R2,
      ties.method = "min",
      na.last = "keep"
    ),
    
    Rank_RMSE = rank(
      RMSE,
      ties.method = "min",
      na.last = "keep"
    ),
    
    Rank_IOA = rank(
      -IOA,
      ties.method = "min",
      na.last = "keep"
    ),
    
    Rank_MAPE = rank(
      MAPE,
      ties.method = "min",
      na.last = "keep"
    ),
    
    Rank_MAE = rank(
      MAE,
      ties.method = "min",
      na.last = "keep"
    ),
    
    Rank_NSE = rank(
      -NSE,
      ties.method = "min",
      na.last = "keep"
    ),
    
    Mean_rank = rowMeans(
      across(
        c(
          Rank_R2,
          Rank_RMSE,
          Rank_IOA,
          Rank_MAPE,
          Rank_MAE,
          Rank_NSE
        )
      ),
      na.rm = TRUE
    )
  ) %>%
  arrange(
    Depth,
    Mean_rank,
    RMSE
  ) %>%
  group_by(Depth) %>%
  slice(1) %>%
  ungroup()

cat("\n====================================================\n")
cat("BEST LAMBDA AT EACH DEPTH\n")
cat("====================================================\n")

print(best_lambda_depthwise, n = Inf)


# ================================================================
# 13. PREPARE OBSERVED AND PREDICTED DATA FOR THE BEST LAMBDA
# ================================================================

best_lambda_value <- best_lambda$Lambda_numeric

best_lambda_data <- calibration_long %>%
  filter(
    Lambda_numeric == best_lambda_value
  ) %>%
  select(
    DateTimeStamp,
    Date,
    Depth,
    DO_obs,
    DO_pred,
    Lambda_numeric
  ) %>%
  mutate(
    Error = DO_pred - DO_obs,
    Absolute_error = abs(Error),
    Squared_error = Error^2
  )


# ================================================================
# 14. SAVE RESULTS AS CSV FILES
# ================================================================

write_csv(
  overall_metrics,
  file.path(
    output_folder,
    "Calibration_Overall_Metrics_01Sep_04Sep.csv"
  )
)

write_csv(
  depthwise_metrics,
  file.path(
    output_folder,
    "Calibration_Depthwise_Metrics_01Sep_04Sep.csv"
  )
)

write_csv(
  lambda_ranking,
  file.path(
    output_folder,
    "Calibration_Lambda_Ranking_01Sep_04Sep.csv"
  )
)

write_csv(
  best_lambda,
  file.path(
    output_folder,
    "Calibration_Best_Lambda_01Sep_04Sep.csv"
  )
)

write_csv(
  best_lambda_depthwise,
  file.path(
    output_folder,
    "Calibration_Best_Lambda_Depthwise_01Sep_04Sep.csv"
  )
)

write_csv(
  best_lambda_data,
  file.path(
    output_folder,
    "Calibration_Best_Lambda_Predictions_01Sep_04Sep.csv"
  )
)


# ================================================================
# 15. CREATE COMPARATIVE PLOT FOR ALL LAMBDA VALUES
# ================================================================

metric_plot_data <- overall_metrics %>%
  select(
    Lambda_numeric,
    R2,
    RMSE,
    IOA,
    MAPE,
    MAE,
    NSE
  ) %>%
  pivot_longer(
    cols = c(R2, RMSE, IOA, MAPE, MAE, NSE),
    names_to = "Metric",
    values_to = "Value"
  )

metrics_plot <- ggplot(
  metric_plot_data,
  aes(
    x = factor(Lambda_numeric),
    y = Value,
    group = Metric
  )
) +
  geom_line(
    linewidth = 0.8
  ) +
  geom_point(
    size = 2.5
  ) +
  facet_wrap(
    ~ Metric,
    scales = "free_y",
    ncol = 2
  ) +
  labs(
    title = "Calibration Performance for Different Lambda Values",
    subtitle = "Calibration period: 01 September to 04 September 2024",
    x = expression(lambda),
    y = "Metric value"
  ) +
  theme_bw(base_size = 12) +
  theme(
    plot.title = element_text(
      face = "bold",
      hjust = 0.5
    ),
    plot.subtitle = element_text(
      hjust = 0.5
    ),
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    ),
    strip.text = element_text(
      face = "bold"
    )
  )

ggsave(
  filename = file.path(
    output_folder,
    "Calibration_Metrics_Different_Lambda_01Sep_04Sep.png"
  ),
  plot = metrics_plot,
  width = 10,
  height = 10,
  units = "in",
  dpi = 600
)


# ================================================================
# 16. OBSERVED VERSUS PREDICTED PLOT FOR BEST LAMBDA
# ================================================================

observed_predicted_plot <- ggplot(
  best_lambda_data,
  aes(
    x = DO_obs,
    y = DO_pred
  )
) +
  geom_point(
    size = 2,
    alpha = 0.7
  ) +
  geom_abline(
    intercept = 0,
    slope = 1,
    linetype = "dashed",
    linewidth = 0.8
  ) +
  coord_equal() +
  labs(
    title = paste0(
      "Observed versus Predicted DO for Best Lambda = ",
      best_lambda_value
    ),
    subtitle = paste0(
      "R² = ", best_lambda$R2,
      "; RMSE = ", best_lambda$RMSE,
      " mg/L; NSE = ", best_lambda$NSE
    ),
    x = "Observed DO (mg/L)",
    y = "Predicted DO (mg/L)"
  ) +
  theme_bw(base_size = 12) +
  theme(
    plot.title = element_text(
      face = "bold",
      hjust = 0.5
    ),
    plot.subtitle = element_text(
      hjust = 0.5
    )
  )

ggsave(
  filename = file.path(
    output_folder,
    "Observed_vs_Predicted_Best_Lambda_01Sep_04Sep.png"
  ),
  plot = observed_predicted_plot,
  width = 7,
  height = 7,
  units = "in",
  dpi = 600
)


# ================================================================
# 17. FINAL MESSAGE
# ================================================================

cat("\n====================================================\n")
cat("CALIBRATION ANALYSIS COMPLETED SUCCESSFULLY\n")
cat("====================================================\n")

cat("\nResults saved in:\n")
cat(output_folder, "\n")

cat("\nGenerated files:\n")
cat("1. Calibration_Overall_Metrics_01Sep_04Sep.csv\n")
cat("2. Calibration_Depthwise_Metrics_01Sep_04Sep.csv\n")
cat("3. Calibration_Lambda_Ranking_01Sep_04Sep.csv\n")
cat("4. Calibration_Best_Lambda_01Sep_04Sep.csv\n")
cat("5. Calibration_Best_Lambda_Depthwise_01Sep_04Sep.csv\n")
cat("6. Calibration_Best_Lambda_Predictions_01Sep_04Sep.csv\n")
cat("7. Calibration_Metrics_Different_Lambda_01Sep_04Sep.png\n")
cat("8. Observed_vs_Predicted_Best_Lambda_01Sep_04Sep.png\n")
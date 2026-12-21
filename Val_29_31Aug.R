# ================================================================
# VALIDATION METRICS FOR SELECTED LAMBDA
# Validation period: 29 August 2024 to 31 August 2024
# Selected lambda: 0.0001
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
  "lubridate",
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
library(lubridate)
library(ggplot2)


# ================================================================
# 2. SET INPUT FILE
# ================================================================

input_file <- "E:/PhD_WORK/PhD/Obj1/DissolvedOxygen/Arranged_Cal_Val/Val_29Aug_01Sep_DEPTHWISE.csv"

# Results will be saved in the same folder as the input CSV
output_folder <- dirname(input_file)


# ================================================================
# 3. READ VALIDATION CSV FILE
# ================================================================

df <- read_csv(
  input_file,
  show_col_types = FALSE
)

cat("\nColumns available in the validation file:\n")
print(names(df))

cat("\nNumber of rows:", nrow(df), "\n")
cat("Number of columns:", ncol(df), "\n")


# ================================================================
# 4. CHECK REQUIRED COLUMNS
# ================================================================

required_columns <- c(
  "DateTimeStamp",
  "DO_obs",
  "Depth",
  "DO_pred_0.0001"
)

missing_columns <- setdiff(
  required_columns,
  names(df)
)

if (length(missing_columns) > 0) {
  stop(
    paste(
      "The following required columns are missing:",
      paste(missing_columns, collapse = ", ")
    )
  )
}


# ================================================================
# 5. CONVERT DATE-TIME AND FILTER VALIDATION PERIOD
# ================================================================

df <- df %>%
  mutate(
    DateTimeStamp = dmy_hm(DateTimeStamp),
    Date = as.Date(DateTimeStamp),
    
    DO_obs = as.numeric(DO_obs),
    DO_pred = as.numeric(DO_pred_0.0001),
    Depth = as.numeric(Depth),
    
    Lambda = 0.0001
  ) %>%
  filter(
    Date >= as.Date("2024-08-29"),
    Date <= as.Date("2024-08-31")
  ) %>%
  arrange(
    Depth,
    DateTimeStamp
  )

cat("\nValidation period after filtering:\n")
cat(
  "Starting date-time:",
  format(min(df$DateTimeStamp, na.rm = TRUE)),
  "\n"
)

cat(
  "Ending date-time:",
  format(max(df$DateTimeStamp, na.rm = TRUE)),
  "\n"
)

cat("Total validation observations:", nrow(df), "\n")
cat("Selected lambda value:", unique(df$Lambda), "\n")


# ================================================================
# 6. REMOVE INVALID OBSERVATIONS
# ================================================================

validation_data <- df %>%
  filter(
    is.finite(DO_obs),
    is.finite(DO_pred),
    is.finite(Depth)
  )

cat(
  "\nValid observation-prediction pairs:",
  nrow(validation_data),
  "\n"
)

cat(
  "Rows removed due to missing or invalid values:",
  nrow(df) - nrow(validation_data),
  "\n"
)


# ================================================================
# 7. DEFINE VALIDATION METRIC FUNCTION
# ================================================================

calculate_metrics <- function(observed, predicted) {
  
  valid_rows <- is.finite(observed) &
    is.finite(predicted)
  
  observed <- observed[valid_rows]
  predicted <- predicted[valid_rows]
  
  n <- length(observed)
  
  if (n < 2) {
    return(
      tibble(
        N = n,
        Mean_observed = NA_real_,
        Mean_predicted = NA_real_,
        R2 = NA_real_,
        RMSE = NA_real_,
        IOA = NA_real_,
        MAPE = NA_real_,
        MAE = NA_real_,
        NSE = NA_real_,
        Bias = NA_real_
      )
    )
  }
  
  
  # ------------------------------------------------
  # Mean observed and predicted DO
  # ------------------------------------------------
  
  mean_observed <- mean(observed)
  mean_predicted <- mean(predicted)
  
  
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
  # Observed values equal to zero are excluded only
  # from the MAPE calculation.
  # ------------------------------------------------
  
  nonzero_observed <- observed != 0
  
  if (sum(nonzero_observed) == 0) {
    mape <- NA_real_
  } else {
    mape <- mean(
      abs(
        (
          predicted[nonzero_observed] -
            observed[nonzero_observed]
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
  # Additional useful metric: Mean Bias
  #
  # Positive bias = model overprediction
  # Negative bias = model underprediction
  # ------------------------------------------------
  
  bias <- mean(
    predicted - observed
  )
  
  
  # ------------------------------------------------
  # Return results
  # ------------------------------------------------
  
  tibble(
    N = n,
    Mean_observed = mean_observed,
    Mean_predicted = mean_predicted,
    R2 = r_squared,
    RMSE = rmse,
    IOA = ioa,
    MAPE = mape,
    MAE = mae,
    NSE = nse,
    Bias = bias
  )
}


# ================================================================
# 8. CALCULATE OVERALL VALIDATION METRICS
# ================================================================

overall_validation_metrics <- calculate_metrics(
  observed = validation_data$DO_obs,
  predicted = validation_data$DO_pred
) %>%
  mutate(
    Lambda = 0.0001,
    Validation_start = as.Date("2024-08-29"),
    Validation_end = as.Date("2024-08-31"),
    .before = 1
  ) %>%
  mutate(
    across(
      c(
        Mean_observed,
        Mean_predicted,
        R2,
        RMSE,
        IOA,
        MAPE,
        MAE,
        NSE,
        Bias
      ),
      ~ round(.x, 6)
    )
  )

cat("\n====================================================\n")
cat("OVERALL VALIDATION METRICS\n")
cat("====================================================\n")

print(
  overall_validation_metrics,
  n = Inf
)


# ================================================================
# 9. CALCULATE DEPTH-WISE VALIDATION METRICS
# ================================================================

depthwise_validation_metrics <- validation_data %>%
  group_by(Depth) %>%
  group_modify(
    ~ calculate_metrics(
      observed = .x$DO_obs,
      predicted = .x$DO_pred
    )
  ) %>%
  ungroup() %>%
  mutate(
    Lambda = 0.0001,
    .after = Depth
  ) %>%
  arrange(Depth) %>%
  mutate(
    across(
      c(
        Mean_observed,
        Mean_predicted,
        R2,
        RMSE,
        IOA,
        MAPE,
        MAE,
        NSE,
        Bias
      ),
      ~ round(.x, 6)
    )
  )

cat("\n====================================================\n")
cat("DEPTH-WISE VALIDATION METRICS\n")
cat("====================================================\n")

print(
  depthwise_validation_metrics,
  n = Inf
)


# ================================================================
# 10. CALCULATE DATE-WISE VALIDATION METRICS
# ================================================================

datewise_validation_metrics <- validation_data %>%
  group_by(Date) %>%
  group_modify(
    ~ calculate_metrics(
      observed = .x$DO_obs,
      predicted = .x$DO_pred
    )
  ) %>%
  ungroup() %>%
  mutate(
    Lambda = 0.0001,
    .after = Date
  ) %>%
  arrange(Date) %>%
  mutate(
    across(
      c(
        Mean_observed,
        Mean_predicted,
        R2,
        RMSE,
        IOA,
        MAPE,
        MAE,
        NSE,
        Bias
      ),
      ~ round(.x, 6)
    )
  )

cat("\n====================================================\n")
cat("DATE-WISE VALIDATION METRICS\n")
cat("====================================================\n")

print(
  datewise_validation_metrics,
  n = Inf
)


# ================================================================
# 11. CALCULATE ERROR FOR EACH OBSERVATION
# ================================================================

validation_predictions <- validation_data %>%
  mutate(
    Error = DO_pred - DO_obs,
    
    Absolute_error = abs(Error),
    
    Squared_error = Error^2,
    
    Percentage_error = if_else(
      DO_obs != 0,
      abs(Error / DO_obs) * 100,
      NA_real_
    )
  ) %>%
  select(
    DateTimeStamp,
    Date,
    Depth,
    Lambda,
    DO_obs,
    DO_pred,
    Error,
    Absolute_error,
    Squared_error,
    Percentage_error
  )


# ================================================================
# 12. SAVE VALIDATION RESULTS AS CSV FILES
# ================================================================

write_csv(
  overall_validation_metrics,
  file.path(
    output_folder,
    "Validation_Overall_Metrics_29Aug_31Aug_Lambda_0.0001.csv"
  )
)

write_csv(
  depthwise_validation_metrics,
  file.path(
    output_folder,
    "Validation_Depthwise_Metrics_29Aug_31Aug_Lambda_0.0001.csv"
  )
)

write_csv(
  datewise_validation_metrics,
  file.path(
    output_folder,
    "Validation_Datewise_Metrics_29Aug_31Aug_Lambda_0.0001.csv"
  )
)

write_csv(
  validation_predictions,
  file.path(
    output_folder,
    "Validation_Observed_Predicted_Errors_29Aug_31Aug_Lambda_0.0001.csv"
  )
)


# ================================================================
# 13. OBSERVED VERSUS PREDICTED SCATTER PLOT
# ================================================================

r2_value <- overall_validation_metrics$R2
rmse_value <- overall_validation_metrics$RMSE
nse_value <- overall_validation_metrics$NSE
ioa_value <- overall_validation_metrics$IOA

observed_predicted_plot <- ggplot(
  validation_data,
  aes(
    x = DO_obs,
    y = DO_pred
  )
) +
  geom_point(
    size = 2.5,
    alpha = 0.75
  ) +
  geom_abline(
    intercept = 0,
    slope = 1,
    linetype = "dashed",
    linewidth = 0.9
  ) +
  coord_equal() +
  labs(
    title = "Observed versus Predicted Dissolved Oxygen",
    subtitle = paste0(
      "Validation: 29–31 August 2024; ",
      expression(lambda),
      " = 0.0001"
    ),
    x = "Observed DO (mg/L)",
    y = "Predicted DO (mg/L)",
    caption = paste0(
      "R² = ", round(r2_value, 3),
      " | RMSE = ", round(rmse_value, 3), " mg/L",
      " | NSE = ", round(nse_value, 3),
      " | IOA = ", round(ioa_value, 3)
    )
  ) +
  theme_bw(base_size = 13) +
  theme(
    plot.title = element_text(
      face = "bold",
      hjust = 0.5
    ),
    
    plot.subtitle = element_text(
      hjust = 0.5
    ),
    
    plot.caption = element_text(
      face = "bold",
      hjust = 0.5
    ),
    
    axis.title = element_text(
      face = "bold"
    )
  )

ggsave(
  filename = file.path(
    output_folder,
    "Validation_Observed_vs_Predicted_Lambda_0.0001.png"
  ),
  plot = observed_predicted_plot,
  width = 7,
  height = 7,
  units = "in",
  dpi = 600
)


# ================================================================
# 14. OBSERVED AND PREDICTED TIME-SERIES PLOT
# ================================================================

time_series_plot <- ggplot(
  validation_data,
  aes(x = DateTimeStamp)
) +
  geom_line(
    aes(
      y = DO_obs,
      linetype = "Observed"
    ),
    linewidth = 0.8
  ) +
  geom_line(
    aes(
      y = DO_pred,
      linetype = "Predicted"
    ),
    linewidth = 0.8
  ) +
  facet_wrap(
    ~ Depth,
    scales = "free_x",
    ncol = 2,
    labeller = label_both
  ) +
  scale_linetype_manual(
    name = NULL,
    values = c(
      "Observed" = "solid",
      "Predicted" = "dashed"
    )
  ) +
  labs(
    title = "Observed and Predicted Dissolved Oxygen during Validation",
    subtitle = "Validation period: 29–31 August 2024; Lambda = 0.0001",
    x = "Date and time",
    y = "Dissolved oxygen (mg/L)"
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
    
    axis.title = element_text(
      face = "bold"
    ),
    
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    ),
    
    strip.text = element_text(
      face = "bold"
    ),
    
    legend.position = "top"
  )

ggsave(
  filename = file.path(
    output_folder,
    "Validation_TimeSeries_Depthwise_Lambda_0.0001.png"
  ),
  plot = time_series_plot,
  width = 12,
  height = 10,
  units = "in",
  dpi = 600
)


# ================================================================
# 15. DEPTH-WISE METRIC PLOTS
# ================================================================

depthwise_rmse_plot <- ggplot(
  depthwise_validation_metrics,
  aes(
    x = Depth,
    y = RMSE
  )
) +
  geom_line(
    linewidth = 0.9
  ) +
  geom_point(
    size = 3
  ) +
  scale_x_continuous(
    breaks = sort(unique(depthwise_validation_metrics$Depth))
  ) +
  labs(
    title = "Depth-Wise RMSE during Validation",
    subtitle = "Lambda = 0.0001",
    x = "Depth (m)",
    y = "RMSE (mg/L)"
  ) +
  theme_bw(base_size = 13) +
  theme(
    plot.title = element_text(
      face = "bold",
      hjust = 0.5
    ),
    
    plot.subtitle = element_text(
      hjust = 0.5
    ),
    
    axis.title = element_text(
      face = "bold"
    )
  )

ggsave(
  filename = file.path(
    output_folder,
    "Validation_Depthwise_RMSE_Lambda_0.0001.png"
  ),
  plot = depthwise_rmse_plot,
  width = 7,
  height = 6,
  units = "in",
  dpi = 600
)


# ================================================================
# 16. PRINT FINAL SUMMARY
# ================================================================

cat("\n====================================================\n")
cat("VALIDATION ANALYSIS COMPLETED SUCCESSFULLY\n")
cat("====================================================\n")

cat("\nSelected lambda: 0.0001\n")

cat(
  "R-squared:",
  overall_validation_metrics$R2,
  "\n"
)

cat(
  "RMSE:",
  overall_validation_metrics$RMSE,
  "mg/L\n"
)

cat(
  "IOA:",
  overall_validation_metrics$IOA,
  "\n"
)

cat(
  "MAPE:",
  overall_validation_metrics$MAPE,
  "%\n"
)

cat(
  "MAE:",
  overall_validation_metrics$MAE,
  "mg/L\n"
)

cat(
  "NSE:",
  overall_validation_metrics$NSE,
  "\n"
)

cat(
  "Bias:",
  overall_validation_metrics$Bias,
  "mg/L\n"
)

cat("\nResults saved in:\n")
cat(output_folder, "\n")

cat("\nGenerated files:\n")
cat("1. Validation_Overall_Metrics_29Aug_31Aug_Lambda_0.0001.csv\n")
cat("2. Validation_Depthwise_Metrics_29Aug_31Aug_Lambda_0.0001.csv\n")
cat("3. Validation_Datewise_Metrics_29Aug_31Aug_Lambda_0.0001.csv\n")
cat("4. Validation_Observed_Predicted_Errors_29Aug_31Aug_Lambda_0.0001.csv\n")
cat("5. Validation_Observed_vs_Predicted_Lambda_0.0001.png\n")
cat("6. Validation_TimeSeries_Depthwise_Lambda_0.0001.png\n")
cat("7. Validation_Depthwise_RMSE_Lambda_0.0001.png\n")
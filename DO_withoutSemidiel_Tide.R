# ============================================================
# FINAL ROBUST DO RECONSTRUCTION + VALIDATION + BETA OUTPUT
# INPUT CSV columns required:
# DateTimeStamp, DO_obs, Temp, Sal, PAR, WSpd
# ============================================================

# -------------------------
# 0) PACKAGES
# -------------------------
pkgs <- c("readr", "dplyr", "lubridate", "gsw", "glmnet")
to_install <- pkgs[!pkgs %in% rownames(installed.packages())]
if (length(to_install) > 0) install.packages(to_install)

library(readr)
library(dplyr)
library(lubridate)
library(gsw)
library(glmnet)

# -------------------------
# 1) SETTINGS
# -------------------------
DATA_FILE <- "E:/PhD_WORK/PhD/Obj1/DissolvedOxygen/Lambda_10/0.5M/1/DATA_0.5m.csv"
TIDE_FILE <- "E:/PhD_WORK/Tidal_data_Bidyadhari/Bidyadhari_TPXO10_Tide_30min.csv"

TZ <- "Asia/Kolkata"

# Final calibrated lambda
RIDGE_LAMBDA <-10

SUPERSAT_MAX <- 1.50
EPS_DO       <- 0.01

PEAK_START_HR <- 7
PEAK_END_HR   <- 18
CAND_STEP_MIN <- 10

TEST_FRAC <- 0.30

OUT_DIR <- "E:/PhD_WORK/PhD/Obj1/DissolvedOxygen/Lambda_10/0.5M/1"
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

OUT_RECON        <- file.path(OUT_DIR, "DATA_24hr_final.csv")
OUT_DAY_COVERAGE <- file.path(OUT_DIR, "DO_day_coverage.csv")
OUT_VAL_POINTS   <- file.path(OUT_DIR, "DO_validation_points.csv")
OUT_VAL_STATUS   <- file.path(OUT_DIR, "DO_validation_status.csv")
OUT_VAL_OVERALL  <- file.path(OUT_DIR, "DO_validation_metrics_overall.csv")
OUT_VAL_DAYWISE  <- file.path(OUT_DIR, "DO_validation_metrics_daywise.csv")
OUT_BETA_VALUES  <- file.path(OUT_DIR, "DO_beta_coefficients.csv")

# -------------------------
# 2) HELPER FUNCTIONS
# -------------------------
to_num <- function(x) {
  as.numeric(gsub(",", ".", gsub("[^0-9eE+\\-\\.]", "", as.character(x))))
}

parse_dt_IST <- function(x, tz = TZ) {
  parse_date_time(
    x,
    orders = c(
      "d-m-Y HM", "d-m-Y HMS",
      "Y-m-d HM", "Y-m-d HMS",
      "d-b-Y HM", "d-b-Y HMS",
      "d-B-Y HM", "d-B-Y HMS"
    ),
    tz = tz,
    exact = FALSE
  )
}

fmt_IST <- function(dt) {
  format(dt, tz = TZ, format = "%Y-%m-%d %H:%M:%S")
}

require_cols <- function(df, needed) {
  miss <- setdiff(needed, colnames(df))
  if (length(miss) > 0) {
    stop("Missing columns in CSV: ", paste(miss, collapse = ", "))
  }
  df
}

fill_linear <- function(x) {
  idx <- which(!is.na(x))
  if (length(idx) >= 2) {
    approx(x = idx, y = x[idx], xout = seq_along(x), rule = 2)$y
  } else {
    x
  }
}

fill_with_median <- function(x) {
  if (all(is.na(x))) return(x)
  x[is.na(x)] <- median(x, na.rm = TRUE)
  x
}

fill_par_day <- function(hour_vec, par_vec) {
  out <- rep(0, length(par_vec))
  idx <- which(!is.na(par_vec))
  
  if (length(idx) == 0) return(out)
  
  if (length(idx) == 1) {
    out[idx] <- max(par_vec[idx], 0)
    return(out)
  }
  
  inside <- seq(min(idx), max(idx))
  
  out[inside] <- approx(
    x = hour_vec[idx],
    y = pmax(par_vec[idx], 0),
    xout = hour_vec[inside],
    rule = 2
  )$y
  
  out[out < 0] <- 0
  out
}

apply_sat_cap <- function(do_hat, o2sat_vec, max_mult = SUPERSAT_MAX) {
  idx <- which(!is.na(o2sat_vec))
  if (length(idx) > 0) {
    do_hat[idx] <- pmin(do_hat[idx], max_mult * o2sat_vec[idx])
  }
  do_hat
}

safe_interp_recon <- function(dt_full, dt_obs, do_obs, o2sat_vec) {
  idx <- which(!is.na(do_obs))
  
  if (length(idx) >= 2) {
    pred <- approx(
      x = as.numeric(dt_obs[idx]),
      y = do_obs[idx],
      xout = as.numeric(dt_full),
      rule = 2
    )$y
  } else if (length(idx) == 1) {
    pred <- rep(do_obs[idx], length(dt_full))
  } else {
    pred <- rep(NA_real_, length(dt_full))
  }
  
  apply_sat_cap(pred, o2sat_vec, SUPERSAT_MAX)
}

calc_metrics_vec <- function(obs, pred) {
  ok <- complete.cases(obs, pred)
  obs <- obs[ok]
  pred <- pred[ok]
  
  if (length(obs) < 2) {
    return(data.frame(
      n_test = length(obs),
      RMSE = NA_real_,
      MAE = NA_real_,
      Bias = NA_real_,
      MAPE = NA_real_,
      Accuracy_percent = NA_real_,
      NSE = NA_real_,
      R2_cor = NA_real_
    ))
  }
  
  rmse <- sqrt(mean((obs - pred)^2))
  mae  <- mean(abs(obs - pred))
  bias <- mean(pred - obs)
  mape <- mean(abs((obs - pred) / obs)) * 100
  
  denom <- sum((obs - mean(obs))^2)
  nse <- ifelse(denom == 0, NA_real_, 1 - sum((obs - pred)^2) / denom)
  
  r2 <- tryCatch(cor(obs, pred)^2, error = function(e) NA_real_)
  
  data.frame(
    n_test = length(obs),
    RMSE = rmse,
    MAE = mae,
    Bias = bias,
    MAPE = mape,
    Accuracy_percent = 100 - mape,
    NSE = nse,
    R2_cor = r2
  )
}

# -------------------------
# 3) MODEL MATRIX
# -------------------------
build_X <- function(hour_vec, temp_vec, sal_vec, par_vec, wspd_vec, pk_hr) {
  
  omega <- 2 * pi / 24
  
  X <- cbind(
    diel   = cos(omega * (hour_vec - pk_hr)),
    Temp   = temp_vec,
    Sal    = sal_vec,
    logPAR = log1p(pmax(par_vec, 0)),
    WSpd   = pmax(wspd_vec, 0)
  )
  
  X[is.na(X)] <- 0
  
  return(X)
}
  
  X[is.na(X)] <- 0
  X
}

# -------------------------
# 4) FIT MODEL AND SAVE BEST BETA
# -------------------------
fit_with_candidates <- function(d_day, d_train, cand_peak_hours) {
  best_score <- Inf
  best_pred  <- NULL
  best_sse   <- Inf
  best_peak  <- NA_real_
  best_beta  <- NULL
  
  for (pk_hr in cand_peak_hours) {
    
    X_train <- build_X(
      hour_vec = d_train$hour,
      temp_vec = d_train$Temp,
      sal_vec  = d_train$Sal,
      par_vec  = d_train$PAR,
      wspd_vec = d_train$WSpd,
      pk_hr    = pk_hr
    )
    
    y_train_log <- log(pmax(d_train$DO_obs, EPS_DO))
    
    fit <- tryCatch(
      glmnet(
        x = X_train,
        y = y_train_log,
        alpha = 0,
        lambda = RIDGE_LAMBDA,
        standardize = TRUE,
        intercept = TRUE
      ),
      error = function(e) NULL
    )
    
    if (is.null(fit)) next
    
    X_all <- build_X(
      hour_vec = d_day$hour,
      temp_vec = d_day$Temp,
      sal_vec  = d_day$Sal,
      par_vec  = d_day$PAR,
      wspd_vec = d_day$WSpd,
      pk_hr    = pk_hr
    )
    
    yhat_log <- tryCatch(
      as.numeric(predict(fit, newx = X_all, s = RIDGE_LAMBDA)),
      error = function(e) NULL
    )
    
    if (is.null(yhat_log)) next
    
    do_hat <- exp(yhat_log)
    do_hat <- apply_sat_cap(do_hat, d_day$O2sat_mgL, SUPERSAT_MAX)
    
    idx_train <- match(d_train$dt, d_day$dt)
    do_hat_train <- do_hat[idx_train]
    
    sse <- sum((d_train$DO_obs - do_hat_train)^2, na.rm = TRUE)
    if (!is.finite(sse)) next
    
    if (sse < best_score) {
      best_score <- sse
      best_pred  <- do_hat
      best_sse   <- sse
      best_peak  <- pk_hr
      
      beta_mat <- as.matrix(coef(fit, s = RIDGE_LAMBDA))
      
      best_beta <- data.frame(
        coefficient = rownames(beta_mat),
        beta_value  = as.numeric(beta_mat[, 1]),
        peak_hr     = pk_hr,
        lambda      = RIDGE_LAMBDA
      )
    }
  }
  
  list(
    pred = best_pred,
    sse = best_sse,
    peak_hr = best_peak,
    beta = best_beta
  )
}

# -------------------------
# 5) READ DO INPUT CSV
# -------------------------
dat <- read_csv(DATA_FILE, show_col_types = FALSE)
dat <- require_cols(dat, c("DateTimeStamp", "DO_obs", "Temp", "Sal", "PAR", "WSpd"))

dat <- dat %>%
  mutate(
    dt     = parse_dt_IST(DateTimeStamp, TZ),
    DO_obs = to_num(DO_obs),
    Temp   = to_num(Temp),
    Sal    = to_num(Sal),
    PAR    = to_num(PAR),
    WSpd   = to_num(WSpd),
    date   = as.Date(dt, tz = TZ)
  ) %>%
  arrange(dt)

if (any(is.na(dat$dt))) {
  print(dat %>% filter(is.na(dt)) %>% head(10))
  stop("Some DateTimeStamp values could not be parsed.")
}

cat("\nObserved DO points per day:\n")
print(
  dat %>%
    group_by(date) %>%
    summarise(n_DO = sum(!is.na(DO_obs)), .groups = "drop")
)

# -------------------------
# 6) BUILD COMPLETE HOURLY GRID
# -------------------------
dates <- sort(unique(dat$date))

grid <- bind_rows(lapply(dates, function(dd) {
  data.frame(
    dt = seq(
      from = as.POSIXct(paste0(dd, " 00:00:00"), tz = TZ),
      to   = as.POSIXct(paste0(dd, " 23:00:00"), tz = TZ),
      by   = "1 hour"
    )
  ) %>%
    mutate(date = as.Date(dt, tz = TZ))
}))

dat_full <- grid %>%
  left_join(dat %>% select(dt, DO_obs, Temp, Sal, PAR, WSpd), by = "dt") %>%
  mutate(hour = hour(dt) + minute(dt) / 60) %>%
  arrange(dt)

dat_full <- dat_full %>%
  mutate(
    Temp = fill_with_median(fill_linear(Temp)),
    Sal  = fill_with_median(fill_linear(Sal)),
    WSpd = fill_with_median(fill_linear(WSpd))
  ) %>%
  group_by(date) %>%
  mutate(PAR = fill_par_day(hour, PAR)) %>%
  ungroup()

# -------------------------
# 7) READ TIDE DATA
# -------------------------
tide <- read_csv(TIDE_FILE, show_col_types = FALSE)
tide <- require_cols(tide, c("Time", "Tide_m"))

tide <- tide %>%
  mutate(
    dt     = parse_dt_IST(Time, TZ),
    Tide_m = to_num(Tide_m)
  ) %>%
  arrange(dt)

if (any(is.na(tide$dt))) {
  print(tide %>% filter(is.na(dt)) %>% head(10))
  stop("Some Time values in tide file could not be parsed.")
}

tide_hr <- tide %>%
  mutate(dt_hr = floor_date(dt, unit = "hour")) %>%
  group_by(dt_hr) %>%
  summarise(H = mean(Tide_m, na.rm = TRUE), .groups = "drop") %>%
  arrange(dt_hr)

dat2 <- dat_full %>%
  left_join(tide_hr, by = c("dt" = "dt_hr")) %>%
  arrange(dt)

if (any(is.na(dat2$H))) {
  idx <- which(!is.na(dat2$H))
  dat2$H <- if (length(idx) >= 2) {
    approx(
      x = as.numeric(dat2$dt[idx]),
      y = dat2$H[idx],
      xout = as.numeric(dat2$dt),
      rule = 2
    )$y
  } else {
    rep(0, nrow(dat2))
  }
}

dat2 <- dat2 %>%
  mutate(dHdt = c(NA, diff(H)))

# -------------------------
# 8) DO SATURATION
# -------------------------
dat2 <- dat2 %>%
  mutate(
    O2sat_umolkg = ifelse(
      is.na(Temp) | is.na(Sal),
      NA_real_,
      gsw_O2sol_SP_pt(SP = Sal, pt = Temp)
    ),
    O2sat_mgL = O2sat_umolkg * 32e-3
  )

# -------------------------
# 9) DAILY RECONSTRUCTION FUNCTION
# -------------------------
fit_day_with_train <- function(d_day, train_dt = NULL) {
  
  d_obs <- d_day %>%
    filter(!is.na(DO_obs)) %>%
    arrange(dt)
  
  if (nrow(d_obs) == 0) {
    out_day <- d_day %>%
      mutate(
        DO_recon = NA_real_,
        peak_time_used = NA_real_,
        fit_sse = NA_real_,
        fit_mode = "failed_no_observed_DO"
      )
    attr(out_day, "beta") <- NULL
    return(out_day)
  }
  
  if (is.null(train_dt)) {
    d_train <- d_obs
  } else {
    d_train <- d_obs %>%
      filter(dt %in% train_dt) %>%
      arrange(dt)
  }
  
  if (nrow(d_train) < 2) {
    pred <- safe_interp_recon(d_day$dt, d_obs$dt, d_obs$DO_obs, d_day$O2sat_mgL)
    
    out_day <- d_day %>%
      mutate(
        DO_recon = pred,
        peak_time_used = NA_real_,
        fit_sse = NA_real_,
        fit_mode = "fallback_interp_too_few_training_points"
      )
    attr(out_day, "beta") <- NULL
    return(out_day)
  }
  
  cand_peak_hours <- seq(PEAK_START_HR, PEAK_END_HR, by = CAND_STEP_MIN / 60)
  obs_peak_hr <- d_train$hour[which.max(d_train$DO_obs)]
  cand_peak_hours <- sort(unique(c(cand_peak_hours, obs_peak_hr)))
  
  best <- fit_with_candidates(d_day, d_train, cand_peak_hours)
  
  if (is.null(best$pred)) {
    pred <- safe_interp_recon(d_day$dt, d_obs$dt, d_obs$DO_obs, d_day$O2sat_mgL)
    
    out_day <- d_day %>%
      mutate(
        DO_recon = pred,
        peak_time_used = NA_real_,
        fit_sse = NA_real_,
        fit_mode = "fallback_interp_after_failed_ridge"
      )
    attr(out_day, "beta") <- NULL
    return(out_day)
  }
  
  out_day <- d_day %>%
    mutate(
      DO_recon = best$pred,
      peak_time_used = best$peak_hr,
      fit_sse = best$sse,
      fit_mode = paste0("ridge_lambda_", RIDGE_LAMBDA, "_PAR_WSpd")
    )
  
  attr(out_day, "beta") <- best$beta
  
  out_day
}

# -------------------------
# 10) RECONSTRUCT ALL DAYS + SAVE BETA VALUES
# -------------------------
day_list <- split(dat2, as.character(dat2$date))

recon_list <- lapply(day_list, function(dd) {
  fit_day_with_train(dd, train_dt = NULL)
})

beta_list <- lapply(names(recon_list), function(day_name) {
  b <- attr(recon_list[[day_name]], "beta")
  
  if (is.null(b)) return(NULL)
  
  b$date <- day_name
  b
})

beta_values <- bind_rows(beta_list)

if (nrow(beta_values) > 0) {
  beta_values <- beta_values %>%
    select(date, coefficient, beta_value, peak_hr, lambda)
  
  write_csv(beta_values, OUT_BETA_VALUES)
  
  cat("\nBeta coefficients saved here:\n", OUT_BETA_VALUES, "\n")
  print(beta_values)
}

recon <- bind_rows(recon_list) %>%
  ungroup()

# Safety patch if any day is missing
input_dates  <- sort(unique(as.character(dat2$date)))
output_dates <- sort(unique(as.character(recon$date)))
missing_dates <- setdiff(input_dates, output_dates)

if (length(missing_dates) > 0) {
  patch_list <- lapply(missing_dates, function(md) {
    d_day <- dat2 %>% filter(as.character(date) == md)
    pred <- safe_interp_recon(d_day$dt, d_day$dt, d_day$DO_obs, d_day$O2sat_mgL)
    
    d_day %>%
      mutate(
        DO_recon = pred,
        peak_time_used = NA_real_,
        fit_sse = NA_real_,
        fit_mode = "patched_missing_day_by_interp"
      )
  })
  
  recon <- bind_rows(recon, bind_rows(patch_list)) %>%
    arrange(dt)
}

# -------------------------
# 11) DAY COVERAGE
# -------------------------
day_coverage <- recon %>%
  group_by(date) %>%
  summarise(
    n_rows = n(),
    n_obs = sum(!is.na(DO_obs)),
    n_recon_nonNA = sum(!is.na(DO_recon)),
    fit_mode_day = first(fit_mode),
    .groups = "drop"
  )

write_csv(day_coverage, OUT_DAY_COVERAGE)

cat("\nDAY COVERAGE:\n")
print(day_coverage)

# -------------------------
# 12) FINAL OUTPUT
# -------------------------
final_out <- recon %>%
  mutate(
    dt_IST = fmt_IST(dt),
    peak_time_used_IST = ifelse(
      is.na(peak_time_used),
      NA_character_,
      sprintf("%.2f", peak_time_used)
    ),
    DO_hourly = ifelse(!is.na(DO_obs), DO_obs, DO_recon),
    DO_source = ifelse(!is.na(DO_obs), "observed", "modelled")
  ) %>%
  select(
    dt_IST, date, hour,
    Temp, Sal, PAR, WSpd, H, dHdt, O2sat_mgL,
    DO_obs, DO_recon, DO_hourly, DO_source,
    peak_time_used_IST, fit_sse, fit_mode
  ) %>%
  arrange(dt_IST)

write_csv(final_out, OUT_RECON)

cat("\nDONE. Final reconstructed file saved here:\n", OUT_RECON, "\n")

# -------------------------
# 13) VALIDATION FUNCTION
# -------------------------
validate_one_day <- function(d_day) {
  
  d_obs <- d_day %>%
    filter(!is.na(DO_obs)) %>%
    arrange(dt)
  
  n_obs <- nrow(d_obs)
  
  if (n_obs < 3) {
    return(list(
      points = data.frame(),
      status = data.frame(
        date = unique(d_day$date)[1],
        n_obs = n_obs,
        n_test = 0,
        status = "not_enough_points_for_validation"
      )
    ))
  }
  
  n_test <- max(1, floor(TEST_FRAC * n_obs))
  n_test <- min(n_test, n_obs - 2)
  
  start_i <- floor((n_obs - n_test) / 2) + 1
  end_i   <- start_i + n_test - 1
  
  test_dt  <- d_obs$dt[start_i:end_i]
  train_dt <- setdiff(d_obs$dt, test_dt)
  
  pred_day <- fit_day_with_train(d_day, train_dt = train_dt)
  
  points <- pred_day %>%
    filter(dt %in% test_dt) %>%
    transmute(
      date,
      dt,
      DO_obs,
      DO_pred = DO_recon,
      fit_mode
    )
  
  status <- data.frame(
    date = unique(d_day$date)[1],
    n_obs = n_obs,
    n_test = nrow(points),
    status = ifelse(nrow(points) > 0, "validated", "validation_failed")
  )
  
  list(points = points, status = status)
}

# -------------------------
# 14) VALIDATE ALL DAYS
# -------------------------
val_results <- lapply(day_list, validate_one_day)

val_points <- bind_rows(lapply(val_results, function(x) x$points))
val_status <- bind_rows(lapply(val_results, function(x) x$status))

write_csv(val_points, OUT_VAL_POINTS)
write_csv(val_status, OUT_VAL_STATUS)

overall_metrics <- calc_metrics_vec(val_points$DO_obs, val_points$DO_pred)
write_csv(overall_metrics, OUT_VAL_OVERALL)

all_dates_df <- data.frame(date = as.Date(sort(unique(dat2$date))))

daywise_list <- lapply(all_dates_df$date, function(dd) {
  pts <- val_points %>% filter(date == dd)
  st  <- val_status %>% filter(date == dd)
  
  if (nrow(pts) == 0) {
    cbind(
      data.frame(date = dd),
      calc_metrics_vec(numeric(0), numeric(0)),
      st
    )
  } else {
    cbind(
      data.frame(date = dd),
      calc_metrics_vec(pts$DO_obs, pts$DO_pred),
      st
    )
  }
})

daywise_metrics <- bind_rows(daywise_list)

write_csv(daywise_metrics, OUT_VAL_DAYWISE)

cat("\nValidation points saved:\n", OUT_VAL_POINTS, "\n")
cat("Validation status saved:\n", OUT_VAL_STATUS, "\n")
cat("Overall validation metrics saved:\n", OUT_VAL_OVERALL, "\n")
cat("Daywise validation metrics saved:\n", OUT_VAL_DAYWISE, "\n")

cat("\nOVERALL VALIDATION METRICS:\n")
print(overall_metrics)

cat("\nDAYWISE VALIDATION METRICS:\n")
print(daywise_metrics)
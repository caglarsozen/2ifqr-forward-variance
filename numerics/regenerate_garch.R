# Regenerate the frozen paired-loss input with base R (>= 4.0).
# Rscript regenerate_garch.R /path/to/analysis [output-directory]
# The published coefficients are fixed. No model is refitted here.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) %in% 1:2)
root <- args[1L]
dest <- if (length(args) == 2L) args[2L] else "output"
dir.create(dest, showWarnings = FALSE, recursive = TRUE)
read_table <- function(name) read.csv(file.path(root, "tables_csv", name))
parameters <- read_table("r1_garch_parameters.csv")
timing <- read_table("r1_garch_forecast_origins.csv")
baseline <- read_table("r1_horizon_origin_losses.csv")
archive <- read_table("r1_garch_paired_inference.csv")
tau <- c(.05, .10, .25, .50, .75, .90, .95)
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
origin_seed <- function(asset, pos) {
  code <- utf8ToInt(paste("garch-main", asset, pos, collapse = "|"))
  as.integer((20260818 + sum(seq_along(code) * code)) %% 2147483646 + 1)
}

loss_series <- function(k) {
  p <- parameters[k, ]
  asset <- p$Asset
  filename <- paste0(gsub("-", "_", asset), "_adjusted.csv")
  quotes <- read.csv(file.path(root, "data_raw", filename))
  test <- subset(timing, Asset == asset & Partition == "test")
  pos <- match(test$OriginDate, quotes$Date)
  stopifnot(all(diff(pos) == 1L), all(test$Draws == 20000L), all(test$TrainingParametersFixed))
  x <- c(NA_real_, diff(log(quotes$Adjusted)) * p$ReturnScale)
  omega <- p$OmegaPercentReturnUnits
  variance <- rep(NA_real_, length(x))
  variance[2L] <- mean(x[2:(p$TrainingReturns + 1L)]^2)
  for (j in 3:length(x)) {
    variance[j] <- omega + p$Alpha * x[j-1L]^2 + p$Beta * variance[j-1L]
  }
  losses <- vapply(pos, function(i) {
    set.seed(origin_seed(asset, i))
    truth <- cumsum((x[i + seq_len(30L)] / p$ReturnScale)^2)
    v <- rep(variance[i+1L], 20000L)
    cumulative <- numeric(length(v))
    scores <- numeric(30L)
    for (h in seq_along(truth)) {
      z <- rt(length(v), df = p$Nu) * sqrt((p$Nu - 2) / p$Nu)
      r <- sqrt(v) * z
      cumulative <- cumulative + (r / p$ReturnScale)^2
      error <- truth[h] - quantile(cumulative, tau, type = 8, names = FALSE)
      scores[h] <- mean(error * (tau - (error < 0)))
      v <- omega + p$Alpha * r^2 + p$Beta * v
    }
    mean(scores)
  }, numeric(1L))
  expected <- archive$MeanPinballGainOfSelected[archive$Asset == asset]
  observed <- mean(losses) - mean(baseline$SelectedLoss[baseline$Asset == asset])
  stopifnot(length(expected) == 1L, abs(observed - expected) < 1e-12)
  data.frame(Asset = asset, OriginDate = test$OriginDate, GARCH = losses)
}

out <- do.call(rbind, lapply(seq_len(nrow(parameters)), loss_series))
write.csv(out, file.path(dest, "garch_origin_losses.csv"), row.names = FALSE)

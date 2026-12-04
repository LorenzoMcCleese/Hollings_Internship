# ROMS SMHW -- Historical vs Projection, Fixed vs True Per-Year Moving Baseline

library(ncdf4)
library(matrixStats)
library(ggplot2)
library(sf)
library(rnaturalearth)
library(scales)

sst_folder <- "D:/LorenzoRFM_ Hollings/Downloads/ROMS_updated"  
out_dir <- file.path(sst_folder, "SMHW_results_v2")
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

present_date <- as.POSIXct("2021-01-01", tz = "UTC")

# century sub-period boundaries -- adjust here if you want different splits
early_start <- present_date
early_end   <- as.POSIXct("2051-01-01", tz = "UTC")   # early: 2021-2050
mid_end     <- as.POSIXct("2076-01-01", tz = "UTC")   # mid:   2051-2075
late_end    <- as.POSIXct("2101-01-01", tz = "UTC")   # late:  2076-2100

# Generic functions ------------------------------------------------------------

compute_threshold <- function(ts, months, percentile = 0.90, window = 1) {
  thresh <- numeric(12)
  for (m in 1:12) {
    window_months <- ((m - 1 - window):(m - 1 + window)) %% 12 + 1
    idx <- which(months %in% window_months)
    thresh[m] <- quantile(ts[idx], probs = percentile, na.rm = TRUE)
  }
  thresh
}

compute_threshold_matrix <- function(ts_mat, months, percentile = 0.90, window = 1) {
  n_cells <- nrow(ts_mat)
  thresh_mat <- matrix(NA_real_, n_cells, 12)
  for (m in 1:12) {
    window_months <- ((m - 1 - window):(m - 1 + window)) %% 12 + 1
    idx <- which(months %in% window_months)
    thresh_mat[, m] <- rowQuantiles(ts_mat[, idx, drop = FALSE],
                                    probs = percentile, na.rm = TRUE)
  }
  thresh_mat
}

merge_events <- function(exceeds, max_gap = 1) {
  extreme_idx <- which(exceeds == 1)
  if (length(extreme_idx) == 0) return(exceeds)
  gaps <- diff(extreme_idx)
  fill_positions <- which(gaps > 1 & gaps <= max_gap + 1)
  for (pos in fill_positions) {
    start_fill <- extreme_idx[pos] + 1
    end_fill   <- extreme_idx[pos + 1] - 1
    if (start_fill <= end_fill) exceeds[start_fill:end_fill] <- 1
  }
  exceeds
}

remove_short_events <- function(exceeds, min_duration = 2) {
  r <- rle(exceeds)
  r$values[r$values == 1 & r$lengths < min_duration] <- 0
  inverse.rle(r)
}

compute_anomaly <- function(ts, months) {
  clim_mean <- tapply(ts, months, mean, na.rm = TRUE)
  clim_sd   <- tapply(ts, months, sd,   na.rm = TRUE)
  (ts - clim_mean[months]) / clim_sd[months]
}

compute_climatology_matrix <- function(ts_mat, months) {
  n_cells <- nrow(ts_mat)
  mean_mat <- matrix(NA_real_, n_cells, 12)
  sd_mat   <- matrix(NA_real_, n_cells, 12)
  for (m in 1:12) {
    idx <- which(months == m)
    mean_mat[, m] <- rowMeans(ts_mat[, idx, drop = FALSE], na.rm = TRUE)
    sd_mat[, m]   <- rowSds(ts_mat[, idx, drop = FALSE], na.rm = TRUE)
  }
  list(mean = mean_mat, sd = sd_mat)
}

fraction_over_time <- function(events_array, mask) {
  apply(events_array, 3, function(x) mean(x[mask] == 1, na.rm = TRUE))
}

# Time parsing -----------------------------------------------------------------

get_roms_time <- function(file) {
  nc <- nc_open(file)
  on.exit(nc_close(nc))
  tvarname <- if ("ocean_time" %in% names(nc$var) || "ocean_time" %in% names(nc$dim)) {
    "ocean_time"
  } else {
    "time"
  }
  raw <- as.numeric(ncvar_get(nc, tvarname))
  units <- ncatt_get(nc, tvarname, "units")$value
  fac <- switch(tolower(substr(units, 1, 4)),
                "mill" = 86400e3, "seco" = 86400, "minu" = 1440,
                "hour" = 24, "days" = 1, stop("unrecognized units: ", units))
  since_pos <- regexpr("since", units)
  tsince <- trimws(substr(units, since_pos + 5, nchar(units)))
  tsince <- gsub("UTC", "", tsince); tsince <- gsub("Z", "", tsince); tsince <- gsub("T", " ", tsince)
  base_date <- as.POSIXct(trimws(tsince), tz = "UTC")
  base_date + (raw / fac) * 86400
}

# Read + stitch a set of SST files into one (eta, xi, time) stack --------------

build_sst_stack <- function(files) {
  
  nc1 <- nc_open(files[1])
  lon <- t(ncvar_get(nc1, "longitude"))
  lat <- t(ncvar_get(nc1, "latitude"))
  mask <- t(ncvar_get(nc1, "mask"))
  nc_close(nc1)
  
  n_eta <- nrow(lon); n_xi <- ncol(lon)
  
  all_sst <- list()
  all_time <- list()
  
  for (f in seq_along(files)) {
    cat("Reading", basename(files[f]), "\n")
    nc <- nc_open(files[f])
    raw <- ncvar_get(nc, "sst")            # (xi, eta, time)
    nc_close(nc)
    sst_slice <- aperm(raw, c(2, 1, 3))     # -> (eta, xi, time)
    all_sst[[f]] <- sst_slice
    all_time[[f]] <- get_roms_time(files[f])
  }
  
  n_total <- sum(sapply(all_time, length))
  sst_arr <- array(NA_real_, dim = c(n_eta, n_xi, n_total))
  time_vec <- as.POSIXct(character(0), tz = "UTC")
  
  g <- 0
  for (f in seq_along(files)) {
    nt <- dim(all_sst[[f]])[3]
    sst_arr[, , (g + 1):(g + nt)] <- all_sst[[f]]
    time_vec <- c(time_vec, all_time[[f]])
    g <- g + nt
  }
  
  # sort by time in case files weren't read in chronological order
  ord <- order(time_vec)
  sst_arr <- sst_arr[, , ord, drop = FALSE]
  time_vec <- time_vec[ord]
  
  list(sst = sst_arr, time = time_vec, lon = lon, lat = lat, mask = mask == 1)
}

# Split a stack into historical (before `present`) and projection (on/after)--------------

split_by_present <- function(stack, present = present_date) {
  hist_idx <- stack$time < present
  proj_idx <- stack$time >= present
  list(
    hist = list(sst = stack$sst[, , hist_idx, drop = FALSE], time = stack$time[hist_idx],
                lon = stack$lon, lat = stack$lat, mask = stack$mask),
    proj = list(sst = stack$sst[, , proj_idx, drop = FALSE], time = stack$time[proj_idx],
                lon = stack$lon, lat = stack$lat, mask = stack$mask)
  )
}

# Full-grid SMHW computation ---------------------------------------------------
# compute_smhw_full v3
#
#   threshold_mode:
#     "own"           -- one threshold from this stack's own full period
#                        (historical segments)
#     "external"      -- supplied (n_eta,n_xi,12) threshold array
#                        (fixed-baseline projections)
#     "moving_window" -- threshold recomputed per year from a centered
#                        N-year window (default 30) of surrounding years
#                        (moving-baseline projections)
#
#   intensity_clim: optional list(mean, sd), each (n_eta,n_xi,12). If
#     supplied, intensity (anomaly) is measured against THIS climatology
#     instead of the run's own period. Used for both fixed and moving
#     projection runs, referencing the hindcast.
#
#   Now also returns anomaly_ts (n_eta,n_xi,n_total) so century sub-periods
#   can be split later without needing raw SST reloaded.


compute_smhw_full <- function(sst_arr, time_vec, ocean_mask,
                              threshold_mode = c("own", "external", "moving_window"),
                              external_thresh = NULL,
                              window_years_n = 30,
                              window_source_sst = NULL,
                              window_source_time = NULL,
                              intensity_clim = NULL,
                              percentile = 0.90, window = 1,
                              min_duration = 1) {
  
  threshold_mode <- match.arg(threshold_mode)
  
  n_eta <- dim(sst_arr)[1]; n_xi <- dim(sst_arr)[2]; n_total <- dim(sst_arr)[3]
  months <- as.integer(format(time_vec, "%m"))
  years  <- as.integer(format(time_vec, "%Y"))
  n_years <- as.numeric(difftime(max(time_vec), min(time_vec), units = "days")) / 365.25
  if (n_years <= 0) n_years <- 1
  unique_years <- sort(unique(years))
  
  half_before <- floor((window_years_n - 1) / 2)
  half_after  <- ceiling((window_years_n - 1) / 2)
  
  # window_source_* lets moving_window pull threshold data from a LARGER
  # record than what's actually being flagged/output (sst_arr/time_vec).
  # e.g. sst_arr/time_vec = projection-only (2021-2100), but
  # window_source_sst/time = the model's FULL record (1995-2100), so a
  # window centered on an early projection year (e.g. 2025) can reach
  # back into that model's own historical years instead of hitting a
  # wall at the projection start date. Defaults to sst_arr/time_vec
  # (old self-contained behavior) if not supplied.
  if (is.null(window_source_sst)) window_source_sst <- sst_arr
  if (is.null(window_source_time)) window_source_time <- time_vec
  years_source <- as.integer(format(window_source_time, "%Y"))
  months_source_all <- as.integer(format(window_source_time, "%m"))
  
  out_n_events <- matrix(NA_real_, n_eta, n_xi)
  out_freq <- matrix(NA_real_, n_eta, n_xi)
  out_mean_duration <- matrix(NA_real_, n_eta, n_xi)
  out_mean_intensity <- matrix(NA_real_, n_eta, n_xi)
  out_events_ts <- array(NA_integer_, dim = c(n_eta, n_xi, n_total))
  out_anomaly_ts <- array(NA_real_, dim = c(n_eta, n_xi, n_total))
  out_thresh <- if (threshold_mode == "moving_window") NULL else array(NA_real_, dim = c(n_eta, n_xi, 12))
  
  start_time <- Sys.time()
  
  for (j in seq_len(n_eta)) {
    if (j %% 50 == 0) {
      cat("Row", j, "of", n_eta, "| Elapsed:",
          round(difftime(Sys.time(), start_time, units = "mins"), 1), "mins\n")
    }
    if (!any(ocean_mask[j, ], na.rm = TRUE)) next
    
    sst_row <- sst_arr[j, , ]
    window_source_row <- window_source_sst[j, , ]  # only used in moving_window mode
    thresh_ts_row <- matrix(NA_real_, n_xi, n_total)
    
    if (threshold_mode == "own") {
      thresh_row <- compute_threshold_matrix(sst_row, months, percentile, window)
      out_thresh[j, , ] <- thresh_row
      thresh_ts_row <- thresh_row[, months]
      
    } else if (threshold_mode == "external") {
      thresh_row <- external_thresh[j, , ]
      out_thresh[j, , ] <- thresh_row
      thresh_ts_row <- thresh_row[, months]
      
    } else if (threshold_mode == "moving_window") {
      for (y in unique_years) {
        window_years <- (y - half_before):(y + half_after)
        # pull window DATA from the full source record (can reach back
        # into pre-projection years), but only produce OUTPUT for this
        # row's own target months (idx_target, from time_vec/sst_arr)
        idx_window <- which(years_source %in% window_years)
        idx_target <- which(years == y)
        if (length(idx_window) == 0 || length(idx_target) == 0) next
        ts_window <- window_source_row[, idx_window, drop = FALSE]
        months_window <- months_source_all[idx_window]
        thresh_window <- compute_threshold_matrix(ts_window, months_window, percentile, window)
        thresh_ts_row[, idx_target] <- thresh_window[, months[idx_target]]
      }
    }
    
    exceeds_row <- ifelse(sst_row > thresh_ts_row, 1, 0)
    exceeds_row[is.na(exceeds_row)] <- 0
    exceeds_row[!ocean_mask[j, ], ] <- 0
    
    # anomaly: own-period (tapply per row) or hindcast-referenced
    if (is.null(intensity_clim)) {
      anomaly_row <- t(apply(sst_row, 1, function(x) compute_anomaly(x, months)))
    } else {
      mean_row <- intensity_clim$mean[j, , ]
      sd_row   <- intensity_clim$sd[j, , ]
      anomaly_row <- (sst_row - mean_row[, months]) / sd_row[, months]
    }
    out_anomaly_ts[j, , ] <- anomaly_row
    
    for (i in seq_len(n_xi)) {
      if (!ocean_mask[j, i]) next
      
      events <- remove_short_events(exceeds_row[i, ], min_duration = min_duration)
      anomaly <- anomaly_row[i, ]
      
      r <- rle(events)
      ends <- cumsum(r$lengths); starts <- ends - r$lengths + 1
      durations <- c(); intensities <- c()
      for (k in seq_along(r$values)) {
        if (r$values[k] == 1) {
          idx2 <- starts[k]:ends[k]
          durations <- c(durations, length(idx2))
          intensities <- c(intensities, mean(anomaly[idx2], na.rm = TRUE))
        }
      }
      
      out_n_events[j, i] <- length(durations)
      out_freq[j, i] <- length(durations) / n_years
      out_mean_duration[j, i] <- ifelse(length(durations) > 0, mean(durations), 0)
      out_mean_intensity[j, i] <- ifelse(length(intensities) > 0, mean(intensities), 0)
      out_events_ts[j, i, ] <- events
    }
  }
  
  cat("Done:", round(difftime(Sys.time(), start_time, units = "mins"), 1), "mins\n")
  
  list(n_events = out_n_events, freq = out_freq, mean_duration = out_mean_duration,
       mean_intensity = out_mean_intensity, events_ts = out_events_ts,
       anomaly_ts = out_anomaly_ts, thresh = out_thresh, time = time_vec,
       months = months, years = years, n_years = n_years, threshold_mode = threshold_mode)
}

# compute_period_stats ---------------------------------------------------------
# re-derive freq/duration/intensity for a sub-period
# from an already-computed events_ts + anomaly_ts, without rerunning
# threshold logic. Events are cut at period boundaries (an event spanning
# a boundary gets split into two pieces, one per period).


compute_period_stats <- function(events_ts, anomaly_ts, time_vec, ocean_mask,
                                 start_date, end_date) {
  keep <- time_vec >= start_date & time_vec < end_date
  events_sub <- events_ts[, , keep, drop = FALSE]
  anomaly_sub <- anomaly_ts[, , keep, drop = FALSE]
  time_sub <- time_vec[keep]
  
  n_eta <- dim(events_sub)[1]; n_xi <- dim(events_sub)[2]
  n_years <- as.numeric(difftime(max(time_sub), min(time_sub), units = "days")) / 365.25
  if (n_years <= 0) n_years <- 1
  
  n_events <- matrix(NA_real_, n_eta, n_xi)
  freq <- matrix(NA_real_, n_eta, n_xi)
  mean_duration <- matrix(NA_real_, n_eta, n_xi)
  mean_intensity <- matrix(NA_real_, n_eta, n_xi)
  
  for (j in seq_len(n_eta)) {
    if (!any(ocean_mask[j, ], na.rm = TRUE)) next
    for (i in seq_len(n_xi)) {
      if (!ocean_mask[j, i]) next
      ev <- events_sub[j, i, ]; an <- anomaly_sub[j, i, ]
      if (all(is.na(ev))) next
      ev[is.na(ev)] <- 0
      
      r <- rle(ev)
      ends <- cumsum(r$lengths); starts <- ends - r$lengths + 1
      durations <- c(); intensities <- c()
      for (k in seq_along(r$values)) {
        if (r$values[k] == 1) {
          idx <- starts[k]:ends[k]
          durations <- c(durations, length(idx))
          intensities <- c(intensities, mean(an[idx], na.rm = TRUE))
        }
      }
      n_events[j, i] <- length(durations)
      freq[j, i] <- length(durations) / n_years
      mean_duration[j, i] <- ifelse(length(durations) > 0, mean(durations), 0)
      mean_intensity[j, i] <- ifelse(length(intensities) > 0, mean(intensities), 0)
    }
  }
  
  list(n_events = n_events, freq = freq, mean_duration = mean_duration,
       mean_intensity = mean_intensity, n_years = n_years,
       start_date = start_date, end_date = end_date)
}

# Step 1: HINDCAST + its climatology (entirely historical, own threshold) ---------------
# used as intensity reference for every fixed and moving projection run below 

hind_files <- sort(list.files(sst_folder, pattern = "^sst_HINDCAST.*\\.nc$",
                              full.names = TRUE, ignore.case = TRUE))
cat("Hindcast SST files:", length(hind_files), "\n")

hind_stack <- build_sst_stack(hind_files)
res_hindcast <- compute_smhw_full(hind_stack$sst, hind_stack$time, hind_stack$mask,
                                  threshold_mode = "own")

saveRDS(list(result = res_hindcast, lon = hind_stack$lon, lat = hind_stack$lat, mask = hind_stack$mask),
        file.path(out_dir, "smhw_hindcast.rds"))

hindcast_thresh <- res_hindcast$thresh

hind_months <- as.integer(format(hind_stack$time, "%m"))
n_eta <- dim(hind_stack$sst)[1]; n_xi <- dim(hind_stack$sst)[2]
hindcast_clim_mean <- array(NA_real_, dim = c(n_eta, n_xi, 12))
hindcast_clim_sd   <- array(NA_real_, dim = c(n_eta, n_xi, 12))

for (j in seq_len(n_eta)) {
  if (!any(hind_stack$mask[j, ], na.rm = TRUE)) next
  clim <- compute_climatology_matrix(hind_stack$sst[j, , ], hind_months)
  hindcast_clim_mean[j, , ] <- clim$mean
  hindcast_clim_sd[j, , ]   <- clim$sd
}
hindcast_clim <- list(mean = hindcast_clim_mean, sd = hindcast_clim_sd)
saveRDS(hindcast_clim, file.path(out_dir, "hindcast_climatology.rds"))

cat("Hindcast freq range:", round(range(res_hindcast$freq, na.rm = TRUE), 2), "\n")
# 0 - .35

# Step 2: run every model-------------------------------------------------------
# (historical own-thresh, projection fixed, projection moving window)
# split projections into century periods

model_patterns <- list(
  gfdl  = "^sst_GFDL.*\\.nc$",
  ukesm = "^sst_UKESM.*\\.nc$",
  ipsl  = "^sst_IPSL.*\\.nc$"
)

period_bounds <- list(
  early = c(early_start, early_end),
  mid   = c(early_end, mid_end),
  late  = c(mid_end, late_end)
)

all_model_results <- list()

for (model_name in names(model_patterns)) {
  
  files <- sort(list.files(sst_folder, pattern = model_patterns[[model_name]],
                           full.names = TRUE, ignore.case = TRUE))
  if (length(files) == 0) {
    cat("No files found for", model_name, "-- skipping\n")
    next
  }
  cat("\n===== ", toupper(model_name), " (", length(files), " files) =====\n")
  
  stack <- build_sst_stack(files)
  split <- split_by_present(stack)
  
  # historical -- own threshold, own-period intensity (unchanged behavior)
  res_hist <- compute_smhw_full(split$hist$sst, split$hist$time, split$hist$mask,
                                threshold_mode = "own")
  
  # projection, fixed baseline -- hindcast threshold, hindcast intensity
  res_fixed <- compute_smhw_full(split$proj$sst, split$proj$time, split$proj$mask,
                                 threshold_mode = "external", external_thresh = hindcast_thresh,
                                 intensity_clim = hindcast_clim)
  
  # projection, moving baseline -- 30yr centered window threshold, hindcast intensity
  # window_source = the FULL model stack (hist + proj), so early projection
  # years can reach back into this model's own historical record instead
  # of hitting a wall at present_date
  res_moving <- compute_smhw_full(split$proj$sst, split$proj$time, split$proj$mask,
                                  threshold_mode = "moving_window", window_years_n = 30,
                                  window_source_sst = stack$sst, window_source_time = stack$time,
                                  intensity_clim = hindcast_clim)
  
  saveRDS(list(result = res_hist, lon = stack$lon, lat = stack$lat, mask = stack$mask),
          file.path(out_dir, paste0("smhw_", model_name, "_historical.rds")))
  saveRDS(list(result = res_fixed, lon = stack$lon, lat = stack$lat, mask = stack$mask),
          file.path(out_dir, paste0("smhw_", model_name, "_projection_fixed.rds")))
  saveRDS(list(result = res_moving, lon = stack$lon, lat = stack$lat, mask = stack$mask),
          file.path(out_dir, paste0("smhw_", model_name, "_projection_moving.rds")))
  
  cat(model_name, "freq -- hist:", round(mean(res_hist$freq, na.rm = TRUE), 3),
      "| fixed:", round(mean(res_fixed$freq, na.rm = TRUE), 3),
      "| moving:", round(mean(res_moving$freq, na.rm = TRUE), 3), "\n")
  
  # century sub-period splits, for BOTH fixed and moving
  period_results <- list()
  for (baseline in c("fixed", "moving")) {
    res <- if (baseline == "fixed") res_fixed else res_moving
    for (period_name in names(period_bounds)) {
      bounds <- period_bounds[[period_name]]
      stats <- compute_period_stats(res$events_ts, res$anomaly_ts, split$proj$time,
                                    split$proj$mask, bounds[1], bounds[2])
      period_results[[paste(baseline, period_name, sep = "_")]] <- stats
      cat("  ", baseline, period_name, "-- freq:", round(mean(stats$freq, na.rm = TRUE), 3), "\n")
    }
  }
  saveRDS(period_results, file.path(out_dir, paste0("smhw_", model_name, "_period_splits.rds")))
  
  all_model_results[[model_name]] <- list(
    stack = stack, res_hist = res_hist, res_fixed = res_fixed, res_moving = res_moving,
    period_results = period_results
  )
}

# Step 3: Map helpers ----------------------------------------------------------

build_roms_cell_grid <- function(mat, mask, lon, lat, every_nth = 1) {
  n_eta <- nrow(mat); n_xi <- ncol(mat)
  lon_b <- matrix(NA_real_, n_eta + 1, n_xi + 1)
  lat_b <- matrix(NA_real_, n_eta + 1, n_xi + 1)
  
  lon_b[2:n_eta, 2:n_xi] <- (lon[1:(n_eta-1), 1:(n_xi-1)] + lon[2:n_eta, 1:(n_xi-1)] +
                               lon[1:(n_eta-1), 2:n_xi] + lon[2:n_eta, 2:n_xi]) / 4
  lat_b[2:n_eta, 2:n_xi] <- (lat[1:(n_eta-1), 1:(n_xi-1)] + lat[2:n_eta, 1:(n_xi-1)] +
                               lat[1:(n_eta-1), 2:n_xi] + lat[2:n_eta, 2:n_xi]) / 4
  
  lon_b[2:n_eta, 1] <- 2 * lon_b[2:n_eta, 2] - lon_b[2:n_eta, 3]
  lon_b[2:n_eta, n_xi + 1] <- 2 * lon_b[2:n_eta, n_xi] - lon_b[2:n_eta, n_xi - 1]
  lat_b[2:n_eta, 1] <- 2 * lat_b[2:n_eta, 2] - lat_b[2:n_eta, 3]
  lat_b[2:n_eta, n_xi + 1] <- 2 * lat_b[2:n_eta, n_xi] - lat_b[2:n_eta, n_xi - 1]
  
  lon_b[1, 2:n_xi] <- 2 * lon_b[2, 2:n_xi] - lon_b[3, 2:n_xi]
  lon_b[n_eta + 1, 2:n_xi] <- 2 * lon_b[n_eta, 2:n_xi] - lon_b[n_eta - 1, 2:n_xi]
  lat_b[1, 2:n_xi] <- 2 * lat_b[2, 2:n_xi] - lat_b[3, 2:n_xi]
  lat_b[n_eta + 1, 2:n_xi] <- 2 * lat_b[n_eta, 2:n_xi] - lat_b[n_eta - 1, 2:n_xi]
  
  lon_b[1,1] <- 2*lon_b[2,2]-lon_b[3,3]; lon_b[1,n_xi+1] <- 2*lon_b[2,n_xi]-lon_b[3,n_xi-1]
  lon_b[n_eta+1,1] <- 2*lon_b[n_eta,2]-lon_b[n_eta-1,3]; lon_b[n_eta+1,n_xi+1] <- 2*lon_b[n_eta,n_xi]-lon_b[n_eta-1,n_xi-1]
  lat_b[1,1] <- 2*lat_b[2,2]-lat_b[3,3]; lat_b[1,n_xi+1] <- 2*lat_b[2,n_xi]-lat_b[3,n_xi-1]
  lat_b[n_eta+1,1] <- 2*lat_b[n_eta,2]-lat_b[n_eta-1,3]; lat_b[n_eta+1,n_xi+1] <- 2*lat_b[n_eta,n_xi]-lat_b[n_eta-1,n_xi-1]
  
  j_idx <- seq(1, n_eta, by = every_nth); i_idx <- seq(1, n_xi, by = every_nth)
  polys <- list(); values <- c(); counter <- 0
  
  for (j in j_idx) for (i in i_idx) {
    if (!mask[j, i]) next
    # removed: if (!is.finite(mat[j, i])) next
    lons <- c(lon_b[j,i], lon_b[j+1,i], lon_b[j+1,i+1], lon_b[j,i+1], lon_b[j,i])
    lats <- c(lat_b[j,i], lat_b[j+1,i], lat_b[j+1,i+1], lat_b[j,i+1], lat_b[j,i])
    if (any(!is.finite(lons)) || any(!is.finite(lats))) next   # keep this -- geometry must still be finite
    counter <- counter + 1
    polys[[counter]] <- sf::st_polygon(list(cbind(lons, lats)))
    values[counter] <- mat[j, i]   # NA passes through fine now
  }
  sf::st_sf(value = values, geometry = sf::st_sfc(polys, crs = 4326))
}

plot_smhw_map <- function(mat, mask, lon, lat, title, legend_label, limits = NULL,
                          colors = c("white", "#fc9272", "#de2d26", "#67000d"), every_nth = 1) {
  sf_grid <- build_roms_cell_grid(mat, mask, lon, lat, every_nth)
  land <- ne_countries(scale = "medium", returnclass = "sf")
  p <- ggplot() +
    geom_sf(data = sf_grid, aes(fill = value), color = NA) +
    geom_sf(data = land, fill = "grey70", color = "black", linewidth = 0.3) +
    coord_sf(xlim = range(lon, na.rm = TRUE), ylim = range(lat, na.rm = TRUE), expand = FALSE) +
    labs(title = title, x = "Longitude", y = "Latitude") + theme_light()
  if (!is.null(limits)) {
    p + scale_fill_gradientn(colours = colors, name = legend_label, na.value = "white",
                             limits = limits, oob = scales::squish)
  } else {
    p + scale_fill_gradientn(colours = colors, name = legend_label, na.value = "white")
  }
}

plot_smhw_map_intensity <- function(mat, mask, lon, lat, title, legend_label, every_nth = 1) {
  sf_grid <- build_roms_cell_grid(mat, mask, lon, lat, every_nth)
  land <- ne_countries(scale = "medium", returnclass = "sf")
  ggplot() +
    geom_sf(data = sf_grid, aes(fill = value), color = NA) +
    geom_sf(data = land, fill = "grey50", color = "black", linewidth = 0.3) +
    coord_sf(xlim = range(lon, na.rm = TRUE), ylim = range(lat, na.rm = TRUE), expand = FALSE) +
    scale_fill_gradientn(colours = c("white", "#fee090", "#fc8d59", "#d73027"),
                         name = legend_label, na.value = "grey70") +
    labs(title = title, x = "Longitude", y = "Latitude") + theme_light()
}

model_name <- "ukesm"
m <- all_model_results[[model_name]]
pr <- m$period_results[["moving_mid"]]

print(plot_smhw_map_intensity(pr$mean_intensity, m$stack$mask, m$stack$lon, m$stack$lat,
                              paste(toupper(model_name), "Moving -- Mid Century Intensity"), "Z-Score"))

sum(pr$n_events[m$stack$mask] == 0, na.rm = TRUE)
sum(is.na(pr$mean_intensity[m$stack$mask]))

pr_intensity_masked <- pr$mean_intensity
pr_intensity_masked[pr$n_events == 0] <- NA

print(plot_smhw_map_intensity(pr_intensity_masked, m$stack$mask, m$stack$lon, m$stack$lat,
                              paste(toupper(model_name), "Moving -- Mid Century Intensity"), "Z-Score"))


# Step 4: Global ranges across hist + all period splits for shared color scales --------------------------

get_global_range_periods <- function(all_model_results, field, exclude_zero_events = TRUE) {
  vals <- c()
  for (m in all_model_results) {
    v <- m$res_hist[[field]]
    if (exclude_zero_events && field %in% c("mean_duration", "mean_intensity")) v[m$res_hist$n_events == 0] <- NA
    vals <- c(vals, v[m$stack$mask])
    for (pr in m$period_results) {
      v2 <- pr[[field]]
      if (exclude_zero_events && field %in% c("mean_duration", "mean_intensity")) v2[pr$n_events == 0] <- NA
      vals <- c(vals, v2[m$stack$mask])
    }
  }
  range(vals, na.rm = TRUE)
}
 
freq_range      <- get_global_range_periods(all_model_results, "freq")
# duration_range  <- get_global_range_periods(all_model_results, "mean_duration")
# intensity_range <- get_global_range_periods(all_model_results, "mean_intensity")
# max_abs_intensity <- max(abs(intensity_range))
 
cat("Freq range:", round(freq_range, 3), "\n")
cat("Duration range:", round(duration_range, 2), "\n")
cat("Intensity range:", round(intensity_range, 2), "\n")

## Confirm intensity range -----------------------------------------------------
model_name <- "ukesm"
m <- all_model_results[[model_name]]
j <- 498; i <- 9

cat("Grid dimensions: eta =", nrow(m$stack$mask), " xi =", ncol(m$stack$mask), "\n")
cat("This cell's position: eta =", j, "(", round(100 * j / nrow(m$stack$mask), 1),
    "% ) xi =", i, "(", round(100 * i / ncol(m$stack$mask), 1), "% along each dimension )\n")
cat("lon:", m$stack$lon[j, i], " lat:", m$stack$lat[j, i], "\n")
cat("Is ocean (mask):", m$stack$mask[j, i], "\n")

cat("Ocean cells in column xi=9:", sum(m$stack$mask[, i]), "of", nrow(m$stack$mask), "\n")

sst_ts_at_cell <- m$stack$sst[j, i, ]
time_vec_at_cell <- m$stack$time

cat("\nSST summary at this cell across the full UKESM record:\n")
print(summary(sst_ts_at_cell))

plot(time_vec_at_cell, sst_ts_at_cell, type = "l",
     main = paste("UKESM SST at eta=", j, "xi=", i, "(suspect boundary cell)"),
     xlab = NULL, ylab = "SST (degC)")
abline(h = hindcast_clim$mean[j, i, ], col = "blue", lty = 2)  # hindcast monthly means for reference

model_name <- "ukesm"
m <- all_model_results[[model_name]]
j <- 498; i <- 9

late_idx <- which(m$stack$time >= mid_end & m$stack$time < late_end)
sst_late <- m$stack$sst[j, i, late_idx]
time_late <- m$stack$time[late_idx]
months_late <- as.integer(format(time_late, "%m"))

anomaly_late <- (sst_late - hindcast_clim$mean[j, i, months_late]) / hindcast_clim$sd[j, i, months_late]
peak_idx <- which.max(anomaly_late)

cat("Peak month:", format(time_late[peak_idx], "%Y-%m"), "\n")
cat("Actual SST that month:", round(sst_late[peak_idx], 2), "degC\n")
cat("Hindcast normal for that calendar month:", round(hindcast_clim$mean[j, i, months_late[peak_idx]], 2), "degC\n")
cat("Hindcast SD for that specific calendar month:", round(hindcast_clim$sd[j, i, months_late[peak_idx]], 3), "degC\n")
cat("Real anomaly (actual minus normal):", round(sst_late[peak_idx] - hindcast_clim$mean[j, i, months_late[peak_idx]], 2), "degC\n")
cat("Z-score:", round(anomaly_late[peak_idx], 2), "\n")

cat("\nHindcast SD by month at this cell:\n")
print(round(hindcast_clim$sd[j, i, ], 3))


mask_no_events <- function(mat, n_events) {
  mat[n_events == 0] <- NA
  mat
}


# Step 5: generate maps --------------------------------------------------------

for (model_name in names(all_model_results)) {
  m <- all_model_results[[model_name]]
  
  print(plot_smhw_map(m$res_hist$freq, m$stack$mask, m$stack$lon, m$stack$lat,
                      paste(toupper(model_name), "Historical SMHW Frequency"), "Events/yr", limits = freq_range))
  print(plot_smhw_map(mask_no_events(m$res_hist$mean_duration, m$res_hist$n_events),
                      m$stack$mask, m$stack$lon, m$stack$lat,
                      paste(toupper(model_name), "Historical SMHW Duration"), "Months"))
  print(plot_smhw_map_intensity(mask_no_events(m$res_hist$mean_intensity, m$res_hist$n_events),
                                m$stack$mask, m$stack$lon, m$stack$lat,
                                paste(toupper(model_name), "Historical SMHW Intensity"), "Z-Score"))
  
  for (baseline in c("fixed", "moving")) {
    for (period_name in names(period_bounds)) {
      key <- paste(baseline, period_name, sep = "_")
      pr <- m$period_results[[key]]
      
      title_suffix <- paste0(toupper(model_name), " ", tools::toTitleCase(baseline),
                             " -- ", tools::toTitleCase(period_name), " Century")
      
      print(plot_smhw_map(pr$freq, m$stack$mask, m$stack$lon, m$stack$lat,
                          paste(title_suffix, "Frequency"), "Events/yr", limits = freq_range))
      print(plot_smhw_map(mask_no_events(pr$mean_duration, pr$n_events),
                          m$stack$mask, m$stack$lon, m$stack$lat,
                          paste(title_suffix, "Duration"), "Months"))
      print(plot_smhw_map_intensity(mask_no_events(pr$mean_intensity, pr$n_events),
                                    m$stack$mask, m$stack$lon, m$stack$lat,
                                    paste(title_suffix, "Intensity"), "Z-Score"))
    }
  }
}

sum(!is.na(m$res_hist$mean_intensity[m$stack$mask]))
sum(m$stack$mask)
# are there cells with intensity very close to zero specifically (not NA)?
summary(m$res_hist$mean_intensity[m$stack$mask])
range(m$res_hist$mean_intensity[m$stack$mask], na.rm = TRUE)

# Hindcast maps (1995-2020) ------------------------------------------------
print(plot_smhw_map(res_hindcast$freq, hind_stack$mask, hind_stack$lon, hind_stack$lat,
                    "Hindcast SMHW Frequency", "Events/yr", limits = freq_range))
print(plot_smhw_map(mask_no_events(res_hindcast$mean_duration, res_hindcast$n_events),
                    hind_stack$mask, hind_stack$lon, hind_stack$lat,
                    "Hindcast SMHW Duration", "Months"))
print(plot_smhw_map_intensity(mask_no_events(res_hindcast$mean_intensity, res_hindcast$n_events),
                              hind_stack$mask, hind_stack$lon, hind_stack$lat,
                              "Hindcast SMHW Intensity", "Z-Score"))

# Step 6: summary table --------------------------------------------------------

summary_rows <- list()
for (model_name in names(all_model_results)) {
  m <- all_model_results[[model_name]]
  summary_rows[[length(summary_rows) + 1]] <- data.frame(
    model = model_name, run = "historical", period = "all",
    mean_freq = mean(m$res_hist$freq, na.rm = TRUE))
  for (baseline in c("fixed", "moving")) {
    for (period_name in names(period_bounds)) {
      pr <- m$period_results[[paste(baseline, period_name, sep = "_")]]
      summary_rows[[length(summary_rows) + 1]] <- data.frame(
        model = model_name, run = baseline, period = period_name,
        mean_freq = mean(pr$freq, na.rm = TRUE))
    }
  }
}
summary_table <- do.call(rbind, summary_rows)
print(summary_table)






















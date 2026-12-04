# ROMS BMHW

bT_folder <- sst_folder
out_dir_bT <- file.path(bT_folder, "BMHW_results_v2")
if (!dir.exists(out_dir_bT)) dir.create(out_dir_bT, recursive = TRUE)

build_bT_stack <- function(files) {
  nc1 <- nc_open(files[1])
  lon <- t(ncvar_get(nc1, "lon_rho"))
  lat <- t(ncvar_get(nc1, "lat_rho"))
  nc_close(nc1)
  
  n_eta <- nrow(lon); n_xi <- ncol(lon)
  all_bT <- list(); all_time <- list()
  
  for (f in seq_along(files)) {
    cat("Reading", basename(files[f]), "\n")
    nc <- nc_open(files[f])
    raw <- ncvar_get(nc, "temp")             # (xi, eta, s_rho=1, time)
    nc_close(nc)
    raw <- drop(raw)                          # -> (xi, eta, time)
    all_bT[[f]] <- aperm(raw, c(2, 1, 3))     # -> (eta, xi, time)
    all_time[[f]] <- get_roms_time(files[f])
  }
  
  n_total <- sum(sapply(all_time, length))
  bT_arr <- array(NA_real_, dim = c(n_eta, n_xi, n_total))
  time_vec <- as.POSIXct(character(0), tz = "UTC")
  
  g <- 0
  for (f in seq_along(files)) {
    nt <- dim(all_bT[[f]])[3]
    bT_arr[, , (g + 1):(g + nt)] <- all_bT[[f]]
    time_vec <- c(time_vec, all_time[[f]])
    g <- g + nt
  }
  
  ord <- order(time_vec)
  bT_arr <- bT_arr[, , ord, drop = FALSE]
  time_vec <- time_vec[ord]
  
  mask <- apply(!is.na(bT_arr), c(1, 2), any)  # ocean if valid at any timestep
  
  list(sst = bT_arr, time = time_vec, lon = lon, lat = lat, mask = mask)
}

# --- Step 1: HINDCAST bT + climatology --------------

hind_bT_files <- sort(list.files(bT_folder, pattern = "^bT_atl_hind_monavg_.*\\.nc$",
                                 full.names = TRUE, ignore.case = TRUE))
cat("Hindcast bT files:", length(hind_bT_files), "\n")

hind_bT_stack <- build_bT_stack(hind_bT_files)
res_bT_hindcast <- compute_smhw_full(hind_bT_stack$sst, hind_bT_stack$time, hind_bT_stack$mask,
                                     threshold_mode = "own")

saveRDS(list(result = res_bT_hindcast, lon = hind_bT_stack$lon, lat = hind_bT_stack$lat,
             mask = hind_bT_stack$mask),
        file.path(out_dir_bT, "bmhw_hindcast.rds"))

hindcast_thresh_bT <- res_bT_hindcast$thresh   
cat("bT Hindcast: freq range", round(range(res_bT_hindcast$freq, na.rm = TRUE), 2), "\n")

hind_bT_months <- as.integer(format(hind_bT_stack$time, "%m"))
n_eta_bT <- dim(hind_bT_stack$sst)[1]; n_xi_bT <- dim(hind_bT_stack$sst)[2]

hindcast_bT_clim_mean <- array(NA_real_, dim = c(n_eta_bT, n_xi_bT, 12))
hindcast_bT_clim_sd   <- array(NA_real_, dim = c(n_eta_bT, n_xi_bT, 12))

for (j in seq_len(n_eta_bT)) {
  if (!any(hind_bT_stack$mask[j, ], na.rm = TRUE)) next
  clim <- compute_climatology_matrix(hind_bT_stack$sst[j, , ], hind_bT_months)
  hindcast_bT_clim_mean[j, , ] <- clim$mean
  hindcast_bT_clim_sd[j, , ]   <- clim$sd
}
hindcast_bT_clim <- list(mean = hindcast_bT_clim_mean, sd = hindcast_bT_clim_sd)
saveRDS(hindcast_bT_clim, file.path(out_dir_bT, "hindcast_bT_climatology.rds"))

# --- Step 2: run every model  ----------------

model_patterns_bT <- list(
  gfdl  = "^bT_atl_gfdl_monavg_.*\\.nc$",
  ukesm = "^bT_atl_ukesm_monavg_.*\\.nc$",
  ipsl  = "^bT_atl_ispl_monavg_.*\\.nc$"
)

all_model_results_bT <- list()

for (model_name in names(model_patterns_bT)) {
  
  files <- sort(list.files(bT_folder, pattern = model_patterns_bT[[model_name]],
                           full.names = TRUE, ignore.case = TRUE))
  if (length(files) == 0) {
    cat("No bT files found for", model_name, "-- skipping\n")
    next
  }
  cat("\n===== bT", toupper(model_name), " (", length(files), " files) =====\n")
  
  stack <- build_bT_stack(files)
  split <- split_by_present(stack)
  cat(model_name, "bT historical:", length(split$hist$time), "months | projection:",
      length(split$proj$time), "months\n")
  
  res_hist <- compute_smhw_full(split$hist$sst, split$hist$time, split$hist$mask,
                                threshold_mode = "own")
  
  res_fixed <- compute_smhw_full(split$proj$sst, split$proj$time, split$proj$mask,
                                 threshold_mode = "external", external_thresh = hindcast_thresh_bT,
                                 intensity_clim = hindcast_bT_clim)
  
  res_moving <- compute_smhw_full(split$proj$sst, split$proj$time, split$proj$mask,
                                  threshold_mode = "moving_window", window_years_n = 30,
                                  window_source_sst = stack$sst, window_source_time = stack$time,
                                  intensity_clim = hindcast_bT_clim)
  
  saveRDS(list(result = res_hist, lon = stack$lon, lat = stack$lat, mask = stack$mask),
          file.path(out_dir_bT, paste0("bmhw_", model_name, "_historical.rds")))
  saveRDS(list(result = res_fixed, lon = stack$lon, lat = stack$lat, mask = stack$mask),
          file.path(out_dir_bT, paste0("bmhw_", model_name, "_projection_fixed.rds")))
  saveRDS(list(result = res_moving, lon = stack$lon, lat = stack$lat, mask = stack$mask),
          file.path(out_dir_bT, paste0("bmhw_", model_name, "_projection_moving.rds")))
  
  cat(model_name, "bT freq -- hist:", round(mean(res_hist$freq, na.rm = TRUE), 3),
      "| fixed:", round(mean(res_fixed$freq, na.rm = TRUE), 3),
      "| moving:", round(mean(res_moving$freq, na.rm = TRUE), 3), "\n")
  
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
  saveRDS(period_results, file.path(out_dir_bT, paste0("bmhw_", model_name, "_period_splits.rds")))
  
  all_model_results_bT[[model_name]] <- list(
    stack = stack, res_hist = res_hist, res_fixed = res_fixed, res_moving = res_moving,
    period_results = period_results
  )
}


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
saveRDS(period_results, file.path(out_dir_bT, "bmhw_gfdl_period_splits.rds"))
strip_ts <- function(res) {
  res$events_ts <- NULL
  res$anomaly_ts <- NULL
  res
}
all_model_results_bT[["gfdl"]] <- list(
  stack = stack,
  res_hist = strip_ts(res_hist),
  res_fixed = strip_ts(res_fixed),
  res_moving = strip_ts(res_moving),
  period_results = period_results
)

rm(res_hist, res_fixed, res_moving, stack, split)
gc()


## just for running if only partially completed -------------------------------
strip_ts <- function(res) { res$events_ts <- NULL; res$anomaly_ts <- NULL; res }

if (!exists("all_model_results_bT")) all_model_results_bT <- list()

for (model_name in names(model_patterns_bT)) {
  
  hist_path   <- file.path(out_dir_bT, paste0("bmhw_", model_name, "_historical.rds"))
  fixed_path  <- file.path(out_dir_bT, paste0("bmhw_", model_name, "_projection_fixed.rds"))
  moving_path <- file.path(out_dir_bT, paste0("bmhw_", model_name, "_projection_moving.rds"))
  splits_path <- file.path(out_dir_bT, paste0("bmhw_", model_name, "_period_splits.rds"))
  
  # already fully saved (GFDL) -- load from disk, skip recompute entirely
  if (file.exists(hist_path) && file.exists(fixed_path) &&
      file.exists(moving_path) && file.exists(splits_path)) {
    cat(model_name, "already complete -- loading from disk\n")
    saved_hist <- readRDS(hist_path)
    all_model_results_bT[[model_name]] <- list(
      stack = list(lon = saved_hist$lon, lat = saved_hist$lat, mask = saved_hist$mask),
      res_hist   = strip_ts(saved_hist$result),
      res_fixed  = strip_ts(readRDS(fixed_path)$result),
      res_moving = strip_ts(readRDS(moving_path)$result),
      period_results = readRDS(splits_path)
    )
    next
  }
  
  files <- sort(list.files(bT_folder, pattern = model_patterns_bT[[model_name]],
                           full.names = TRUE, ignore.case = TRUE))
  if (length(files) == 0) { cat("No bT files for", model_name, "-- skipping\n"); next }
  cat("\n===== bT", toupper(model_name), " (", length(files), " files) =====\n")
  
  stack <- build_bT_stack(files)
  split <- split_by_present(stack)
  cat(model_name, "bT historical:", length(split$hist$time), "months | projection:",
      length(split$proj$time), "months\n")
  
  res_hist <- compute_smhw_full(split$hist$sst, split$hist$time, split$hist$mask,
                                threshold_mode = "own")
  saveRDS(list(result = res_hist, lon = stack$lon, lat = stack$lat, mask = stack$mask), hist_path)
  cat(model_name, "hist saved\n")
  
  res_fixed <- compute_smhw_full(split$proj$sst, split$proj$time, split$proj$mask,
                                 threshold_mode = "external", external_thresh = hindcast_thresh_bT,
                                 intensity_clim = hindcast_bT_clim)
  saveRDS(list(result = res_fixed, lon = stack$lon, lat = stack$lat, mask = stack$mask), fixed_path)
  cat(model_name, "fixed saved\n")
  
  gc()
  
  res_moving <- compute_smhw_full(split$proj$sst, split$proj$time, split$proj$mask,
                                  threshold_mode = "moving_window", window_years_n = 30,
                                  window_source_sst = stack$sst, window_source_time = stack$time,
                                  intensity_clim = hindcast_bT_clim)
  saveRDS(list(result = res_moving, lon = stack$lon, lat = stack$lat, mask = stack$mask), moving_path)
  cat(model_name, "moving saved\n")
  
  cat(model_name, "bT freq -- hist:", round(mean(res_hist$freq, na.rm = TRUE), 3),
      "| fixed:", round(mean(res_fixed$freq, na.rm = TRUE), 3),
      "| moving:", round(mean(res_moving$freq, na.rm = TRUE), 3), "\n")
  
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
  saveRDS(period_results, splits_path)
  
  all_model_results_bT[[model_name]] <- list(
    stack = stack, res_hist = strip_ts(res_hist), res_fixed = strip_ts(res_fixed),
    res_moving = strip_ts(res_moving), period_results = period_results
  )
  
  rm(res_hist, res_fixed, res_moving, stack, split)
  gc()
}


# --- Step 3: shared freq range -----------------------

freq_range_bT <- get_global_range_periods(all_model_results_bT, "freq")
cat("bT Freq range:", round(freq_range_bT, 3), "\n")

# --- Step 4: maps, hindcast + every model  ----------

print(plot_smhw_map(res_bT_hindcast$freq, hind_bT_stack$mask, hind_bT_stack$lon, hind_bT_stack$lat,
                    "Hindcast BMHW Frequency", "Events/yr", limits = freq_range_bT))
print(plot_smhw_map(mask_no_events(res_bT_hindcast$mean_duration, res_bT_hindcast$n_events),
                    hind_bT_stack$mask, hind_bT_stack$lon, hind_bT_stack$lat,
                    "Hindcast BMHW Duration", "Months"))
print(plot_smhw_map_intensity(mask_no_events(res_bT_hindcast$mean_intensity, res_bT_hindcast$n_events),
                              hind_bT_stack$mask, hind_bT_stack$lon, hind_bT_stack$lat,
                              "Hindcast BMHW Intensity", "Z-Score"))

for (model_name in names(all_model_results_bT)) {
  m <- all_model_results_bT[[model_name]]
  
  print(plot_smhw_map(m$res_hist$freq, m$stack$mask, m$stack$lon, m$stack$lat,
                      paste(toupper(model_name), "Historical BMHW Frequency"), "Events/yr", limits = freq_range_bT))
  print(plot_smhw_map(mask_no_events(m$res_hist$mean_duration, m$res_hist$n_events),
                      m$stack$mask, m$stack$lon, m$stack$lat,
                      paste(toupper(model_name), "Historical BMHW Duration"), "Months"))
  print(plot_smhw_map_intensity(mask_no_events(m$res_hist$mean_intensity, m$res_hist$n_events),
                                m$stack$mask, m$stack$lon, m$stack$lat,
                                paste(toupper(model_name), "Historical BMHW Intensity"), "Z-Score"))
  
  for (baseline in c("fixed", "moving")) {
    for (period_name in names(period_bounds)) {
      pr <- m$period_results[[paste(baseline, period_name, sep = "_")]]
      title_suffix <- paste0(toupper(model_name), " ", tools::toTitleCase(baseline),
                             " -- ", tools::toTitleCase(period_name), " Century")
      
      print(plot_smhw_map(pr$freq, m$stack$mask, m$stack$lon, m$stack$lat,
                          paste(title_suffix, "Frequency"), "Events/yr", limits = freq_range_bT))
      print(plot_smhw_map(mask_no_events(pr$mean_duration, pr$n_events),
                          m$stack$mask, m$stack$lon, m$stack$lat,
                          paste(title_suffix, "Duration"), "Months"))
      print(plot_smhw_map_intensity(mask_no_events(pr$mean_intensity, pr$n_events),
                                    m$stack$mask, m$stack$lon, m$stack$lat,
                                    paste(title_suffix, "Intensity"), "Z-Score"))
    }
  }
}

# --- Step 5: summary table  ---------------------------
summary_rows_bT <- list(data.frame(model = "hindcast", run = "hindcast", period = "1995-2020",
                                   mean_freq = mean(res_bT_hindcast$freq, na.rm = TRUE)))
for (model_name in names(all_model_results_bT)) {
  m <- all_model_results_bT[[model_name]]
  summary_rows_bT[[length(summary_rows_bT) + 1]] <- data.frame(
    model = model_name, run = "historical", period = "all",
    mean_freq = mean(m$res_hist$freq, na.rm = TRUE))
  for (baseline in c("fixed", "moving")) {
    for (period_name in names(period_bounds)) {
      pr <- m$period_results[[paste(baseline, period_name, sep = "_")]]
      summary_rows_bT[[length(summary_rows_bT) + 1]] <- data.frame(
        model = model_name, run = baseline, period = period_name,
        mean_freq = mean(pr$freq, na.rm = TRUE))
    }
  }
}
summary_table_bT <- do.call(rbind, summary_rows_bT)
print(summary_table_bT)
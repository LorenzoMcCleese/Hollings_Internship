# =========================================================================
# ROMS SMHW — Hindcast + GFDL + UKESM Projections, Moving & Fixed Baselines
# =========================================================================

library(ncdf4)
library(matrixStats)
library(ggplot2)
library(sf)

sst_folder <- "D:/LorenzoRFM_ Hollings/Downloads/ROMs"  # adjust as needed
out_dir <- file.path(sst_folder, "SMHW_results")
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

# -------------------------------------------------------------------------
# Generic functions (same as your MOM6 script -- unchanged)
# -------------------------------------------------------------------------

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

fraction_over_time <- function(events_array, mask) {
  apply(events_array, 3, function(x) mean(x[mask] == 1, na.rm = TRUE))
}

# -------------------------------------------------------------------------
# Time parsing -- auto-detects "ocean_time" or "time" variable name
# -------------------------------------------------------------------------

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

# -------------------------------------------------------------------------
# Read + stitch a set of SST files into one (eta, xi, time) stack
# -------------------------------------------------------------------------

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
  
  list(sst = sst_arr, time = time_vec, lon = lon, lat = lat, mask = mask == 1)
}

# -------------------------------------------------------------------------
# Full-grid SMHW computation. If external_thresh is NULL, computes its own
# moving/contemporary threshold from this stack's own data. If supplied
# (an n_eta x n_xi x 12 array), uses that instead -- the fixed-baseline case.
# -------------------------------------------------------------------------

compute_smhw_full <- function(sst_arr, time_vec, ocean_mask, external_thresh = NULL,
                              percentile = 0.90, window = 1, max_gap = 1, min_duration = 2) {
  
  n_eta <- dim(sst_arr)[1]; n_xi <- dim(sst_arr)[2]; n_total <- dim(sst_arr)[3]
  months <- as.integer(format(time_vec, "%m"))
  n_years <- as.numeric(difftime(max(time_vec), min(time_vec), units = "days")) / 365.25
  
  out_n_events <- matrix(NA_real_, n_eta, n_xi)
  out_freq <- matrix(NA_real_, n_eta, n_xi)
  out_mean_duration <- matrix(NA_real_, n_eta, n_xi)
  out_mean_intensity <- matrix(NA_real_, n_eta, n_xi)
  out_events_ts <- array(NA_integer_, dim = c(n_eta, n_xi, n_total))
  out_thresh <- array(NA_real_, dim = c(n_eta, n_xi, 12))
  
  start_time <- Sys.time()
  
  for (j in seq_len(n_eta)) {
    if (j %% 50 == 0) {
      cat("Row", j, "of", n_eta, "| Elapsed:",
          round(difftime(Sys.time(), start_time, units = "mins"), 1), "mins\n")
    }
    if (!any(ocean_mask[j, ], na.rm = TRUE)) next
    
    sst_row <- sst_arr[j, , ]
    
    if (is.null(external_thresh)) {
      thresh_row <- compute_threshold_matrix(sst_row, months, percentile, window)
    } else {
      thresh_row <- external_thresh[j, , ]
    }
    out_thresh[j, , ] <- thresh_row
    thresh_ts_row <- thresh_row[, months]
    
    exceeds_row <- ifelse(sst_row > thresh_ts_row, 1, 0)
    exceeds_row[is.na(exceeds_row)] <- 0
    exceeds_row[!ocean_mask[j, ], ] <- 0
    
    for (i in seq_len(n_xi)) {
      if (!ocean_mask[j, i]) next
      
      exceeds_merged <- merge_events(exceeds_row[i, ], max_gap = max_gap)
      events <- remove_short_events(exceeds_merged, min_duration = min_duration)
      anomaly <- compute_anomaly(sst_row[i, ], months)
      
      r <- rle(events)
      ends <- cumsum(r$lengths)
      starts <- ends - r$lengths + 1
      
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
       thresh = out_thresh, time = time_vec, months = months, n_years = n_years)
}

# =========================================================================
# Step 1: Hindcast
# =========================================================================

hind_files <- sort(list.files(sst_folder, pattern = "^sst_HINDCAST.*\\.nc$",
                              full.names = TRUE, ignore.case = TRUE))
cat("Hindcast SST files:", length(hind_files), "\n")

hind_stack <- build_sst_stack(hind_files)
res_hindcast <- compute_smhw_full(hind_stack$sst, hind_stack$time, hind_stack$mask)

saveRDS(list(result = res_hindcast, lon = hind_stack$lon, lat = hind_stack$lat,
             mask = hind_stack$mask),
        file.path(out_dir, "smhw_hindcast.rds"))

# this threshold becomes the FIXED baseline for every projection below
hindcast_thresh <- res_hindcast$thresh

cat("Hindcast: freq range", round(range(res_hindcast$freq, na.rm = TRUE), 2), "\n")

# =========================================================================
# Step 2: GFDL projection (1995-2100) -- both baselines
# =========================================================================

gfdl_files <- sort(list.files(sst_folder, pattern = "^sst_GFDL.*\\.nc$",
                              full.names = TRUE, ignore.case = TRUE))
cat("GFDL SST files:", length(gfdl_files), "\n")

gfdl_stack <- build_sst_stack(gfdl_files)

res_gfdl_moving <- compute_smhw_full(gfdl_stack$sst, gfdl_stack$time, gfdl_stack$mask)
res_gfdl_fixed  <- compute_smhw_full(gfdl_stack$sst, gfdl_stack$time, gfdl_stack$mask,
                                     external_thresh = hindcast_thresh)

saveRDS(list(result = res_gfdl_moving, lon = gfdl_stack$lon, lat = gfdl_stack$lat, mask = gfdl_stack$mask),
        file.path(out_dir, "smhw_gfdl_moving.rds"))
saveRDS(list(result = res_gfdl_fixed, lon = gfdl_stack$lon, lat = gfdl_stack$lat, mask = gfdl_stack$mask),
        file.path(out_dir, "smhw_gfdl_fixed.rds"))

# =========================================================================
# Step 3: UKESM projection (2010-2100) -- both baselines
# =========================================================================

ukesm_files <- sort(list.files(sst_folder, pattern = "^sst_UKESM.*\\.nc$",
                               full.names = TRUE, ignore.case = TRUE))
cat("UKESM SST files:", length(ukesm_files), "\n")

ukesm_stack <- build_sst_stack(ukesm_files)

res_ukesm_moving <- compute_smhw_full(ukesm_stack$sst, ukesm_stack$time, ukesm_stack$mask)
res_ukesm_fixed  <- compute_smhw_full(ukesm_stack$sst, ukesm_stack$time, ukesm_stack$mask,
                                      external_thresh = hindcast_thresh)

saveRDS(list(result = res_ukesm_moving, lon = ukesm_stack$lon, lat = ukesm_stack$lat, mask = ukesm_stack$mask),
        file.path(out_dir, "smhw_ukesm_moving.rds"))
saveRDS(list(result = res_ukesm_fixed, lon = ukesm_stack$lon, lat = ukesm_stack$lat, mask = ukesm_stack$mask),
        file.path(out_dir, "smhw_ukesm_fixed.rds"))

# =========================================================================
# Step 4: quick summary table across all five runs
# =========================================================================

hindcast_rds <- readRDS(file.path(out_dir, "smhw_hindcast.rds"))
gfdl_m_rds   <- readRDS(file.path(out_dir, "smhw_gfdl_moving.rds"))
gfdl_f_rds   <- readRDS(file.path(out_dir, "smhw_gfdl_fixed.rds"))
ukesm_m_rds  <- readRDS(file.path(out_dir, "smhw_ukesm_moving.rds"))
ukesm_f_rds  <- readRDS(file.path(out_dir, "smhw_ukesm_fixed.rds"))

res_hindcast     <- hindcast_rds$result
res_gfdl_moving  <- gfdl_m_rds$result
res_gfdl_fixed   <- gfdl_f_rds$result
res_ukesm_moving <- ukesm_m_rds$result
res_ukesm_fixed  <- ukesm_f_rds$result


summary_table <- data.frame(
  run = c("hindcast", "gfdl_moving", "gfdl_fixed", "ukesm_moving", "ukesm_fixed"),
  mean_freq = c(
    mean(res_hindcast$freq, na.rm = TRUE),
    mean(res_gfdl_moving$freq, na.rm = TRUE),
    mean(res_gfdl_fixed$freq, na.rm = TRUE),
    mean(res_ukesm_moving$freq, na.rm = TRUE),
    mean(res_ukesm_fixed$freq, na.rm = TRUE)
  )
)
print(summary_table)

# =========================================================================
# Step 5: domain fraction over time, all five runs on one plot
# =========================================================================

frac_hindcast <- fraction_over_time(
  res_hindcast$events_ts,
  hindcast_rds$mask
) * 100

frac_gfdl_m <- fraction_over_time(
  res_gfdl_moving$events_ts,
  gfdl_m_rds$mask
) * 100

frac_gfdl_f <- fraction_over_time(
  res_gfdl_fixed$events_ts,
  gfdl_f_rds$mask
) * 100

frac_ukesm_m <- fraction_over_time(
  res_ukesm_moving$events_ts,
  ukesm_m_rds$mask
) * 100

frac_ukesm_f <- fraction_over_time(
  res_ukesm_fixed$events_ts,
  ukesm_f_rds$mask
) * 100


# Get time directly from the RDS result objects
time_hindcast <- res_hindcast$time
time_gfdl     <- res_gfdl_moving$time
time_ukesm    <- res_ukesm_moving$time

df_all <- rbind(
  data.frame(
    time = time_hindcast,
    frac = frac_hindcast,
    run = "Hindcast"
  ),
  
  data.frame(
    time = time_gfdl,
    frac = frac_gfdl_m,
    run = "GFDL (moving)"
  ),
  
  data.frame(
    time = res_gfdl_fixed$time,
    frac = frac_gfdl_f,
    run = "GFDL (fixed hindcast)"
  ),
  
  data.frame(
    time = time_ukesm,
    frac = frac_ukesm_m,
    run = "UKESM (moving)"
  ),
  
  data.frame(
    time = res_ukesm_fixed$time,
    frac = frac_ukesm_f,
    run = "UKESM (fixed hindcast)"
  )
)

ggplot(df_all, aes(x = time, y = frac, color = run)) +
  geom_line(linewidth = 0.6, alpha = 0.85) +
  labs(title = "SMHW Spatial Extent -- Hindcast + Projections",
       subtitle = "Moving = each model's own baseline | Fixed = applied hindcast baseline",
       y = "% domain in SMHW", x = NULL, color = NULL) +
  theme_light()



library(sf)
library(ggplot2)
library(rnaturalearth)

# =========================================================================
# RDS-only ROMS spatial plotting
# Constructs cell boundaries from the saved rho-point lon/lat coordinates
# =========================================================================

build_roms_cell_grid <- function(mat, mask, lon, lat, every_nth = 1) {
  
  n_eta <- nrow(mat)
  n_xi  <- ncol(mat)
  
  # Approximate cell boundaries from rho-point centers
  lon_b <- matrix(NA_real_, n_eta + 1, n_xi + 1)
  lat_b <- matrix(NA_real_, n_eta + 1, n_xi + 1)
  
  # Interior corners = average of surrounding rho points
  lon_b[2:n_eta, 2:n_xi] <-
    (lon[1:(n_eta-1), 1:(n_xi-1)] +
       lon[2:n_eta,     1:(n_xi-1)] +
       lon[1:(n_eta-1), 2:n_xi] +
       lon[2:n_eta,     2:n_xi]) / 4
  
  lat_b[2:n_eta, 2:n_xi] <-
    (lat[1:(n_eta-1), 1:(n_xi-1)] +
       lat[2:n_eta,     1:(n_xi-1)] +
       lat[1:(n_eta-1), 2:n_xi] +
       lat[2:n_eta,     2:n_xi]) / 4
  
  # Extrapolate left/right boundaries
  lon_b[2:n_eta, 1] <-
    2 * lon_b[2:n_eta, 2] - lon_b[2:n_eta, 3]
  
  lon_b[2:n_eta, n_xi + 1] <-
    2 * lon_b[2:n_eta, n_xi] - lon_b[2:n_eta, n_xi - 1]
  
  lat_b[2:n_eta, 1] <-
    2 * lat_b[2:n_eta, 2] - lat_b[2:n_eta, 3]
  
  lat_b[2:n_eta, n_xi + 1] <-
    2 * lat_b[2:n_eta, n_xi] - lat_b[2:n_eta, n_xi - 1]
  
  # Extrapolate top/bottom boundaries
  lon_b[1, 2:n_xi] <-
    2 * lon_b[2, 2:n_xi] - lon_b[3, 2:n_xi]
  
  lon_b[n_eta + 1, 2:n_xi] <-
    2 * lon_b[n_eta, 2:n_xi] - lon_b[n_eta - 1, 2:n_xi]
  
  lat_b[1, 2:n_xi] <-
    2 * lat_b[2, 2:n_xi] - lat_b[3, 2:n_xi]
  
  lat_b[n_eta + 1, 2:n_xi] <-
    2 * lat_b[n_eta, 2:n_xi] - lat_b[n_eta - 1, 2:n_xi]
  
  # Corners
  lon_b[1,1] <-
    2 * lon_b[2,2] - lon_b[3,3]
  
  lon_b[1,n_xi+1] <-
    2 * lon_b[2,n_xi] - lon_b[3,n_xi-1]
  
  lon_b[n_eta+1,1] <-
    2 * lon_b[n_eta,2] - lon_b[n_eta-1,3]
  
  lon_b[n_eta+1,n_xi+1] <-
    2 * lon_b[n_eta,n_xi] - lon_b[n_eta-1,n_xi-1]
  
  lat_b[1,1] <-
    2 * lat_b[2,2] - lat_b[3,3]
  
  lat_b[1,n_xi+1] <-
    2 * lat_b[2,n_xi] - lat_b[3,n_xi-1]
  
  lat_b[n_eta+1,1] <-
    2 * lat_b[n_eta,2] - lat_b[n_eta-1,3]
  
  lat_b[n_eta+1,n_xi+1] <-
    2 * lat_b[n_eta,n_xi] - lat_b[n_eta-1,n_xi-1]
  
  
  # Build polygons
  j_idx <- seq(1, n_eta, by = every_nth)
  i_idx <- seq(1, n_xi, by = every_nth)
  
  polys <- list()
  values <- c()
  
  counter <- 0
  
  for (j in j_idx) {
    for (i in i_idx) {
      
      if (!mask[j, i]) next
      if (!is.finite(mat[j, i])) next
      
      lons <- c(
        lon_b[j, i],
        lon_b[j + 1, i],
        lon_b[j + 1, i + 1],
        lon_b[j, i + 1],
        lon_b[j, i]
      )
      
      lats <- c(
        lat_b[j, i],
        lat_b[j + 1, i],
        lat_b[j + 1, i + 1],
        lat_b[j, i + 1],
        lat_b[j, i]
      )
      
      if (any(!is.finite(lons)) || any(!is.finite(lats))) next
      
      counter <- counter + 1
      
      polys[[counter]] <- sf::st_polygon(
        list(cbind(lons, lats))
      )
      
      values[counter] <- mat[j, i]
    }
  }
  
  sf::st_sf(
    value = values,
    geometry = sf::st_sfc(polys, crs = 4326)
  )
}


# =========================================================================
# Plot function
# =========================================================================

plot_smhw_map <- function(mat, rds_obj, title, legend_label,
                          every_nth = 1) {
  
  lon  <- rds_obj$lon
  lat  <- rds_obj$lat
  mask <- rds_obj$mask
  
  cat("Building spatial polygons...\n")
  
  sf_grid <- build_roms_cell_grid(
    mat = mat,
    mask = mask,
    lon = lon,
    lat = lat,
    every_nth = every_nth
  )
  
  cat("Number of plotted cells:", nrow(sf_grid), "\n")
  
  land <- rnaturalearth::ne_countries(
    scale = "medium",
    returnclass = "sf"
  )
  
  ggplot() +
    
    geom_sf(
      data = sf_grid,
      aes(fill = value),
      color = NA
    ) +
    
    geom_sf(
      data = land,
      fill = "grey70",
      color = "black",
      linewidth = 0.3
    ) +
    
    coord_sf(
      xlim = range(lon, na.rm = TRUE),
      ylim = range(lat, na.rm = TRUE),
      expand = FALSE
    ) +
    
    scale_fill_gradientn(
      colours = c(
        "white",
        "#9ecae1",
        "#3182bd",
        "#08306b"
      ),
      name = legend_label,
      na.value = "white"
    ) +
    
    labs(
      title = title,
      x = "Longitude",
      y = "Latitude"
    ) +
    
    theme_light()
}

plot_smhw_map(
  mat = res_gfdl_fixed$freq,
  rds_obj = gfdl_f_rds,
  title = "GFDL SMHW Frequency (fixed hindcast baseline)",
  legend_label = "Events/yr"
)

# =========================================================================
# SMHW SPATIAL MAPS — ALL RUNS
# RDS ONLY
# =========================================================================


# =========================================================================
# 1. HINDCAST
# =========================================================================

# Frequency
plot_smhw_map(
  mat = res_hindcast$freq,
  rds_obj = hindcast_rds,
  title = "ROMS Hindcast SMHW Frequency",
  legend_label = "Events/yr"
)

# Mean duration
plot_smhw_map(
  mat = res_hindcast$mean_duration,
  rds_obj = hindcast_rds,
  title = "ROMS Hindcast SMHW Mean Duration",
  legend_label = "Months"
)

# Mean intensity
plot_smhw_map(
  mat = res_hindcast$mean_intensity,
  rds_obj = hindcast_rds,
  title = "ROMS Hindcast SMHW Mean Intensity",
  legend_label = "Z-score"
)


# =========================================================================
# 2. GFDL — MOVING BASELINE
# =========================================================================

# Frequency
plot_smhw_map(
  mat = res_gfdl_moving$freq,
  rds_obj = gfdl_m_rds,
  title = "GFDL SMHW Frequency (moving baseline)",
  legend_label = "Events/yr"
)

# Mean duration
plot_smhw_map(
  mat = res_gfdl_moving$mean_duration,
  rds_obj = gfdl_m_rds,
  title = "GFDL SMHW Mean Duration (moving baseline)",
  legend_label = "Months"
)

# Mean intensity
plot_smhw_map(
  mat = res_gfdl_moving$mean_intensity,
  rds_obj = gfdl_m_rds,
  title = "GFDL SMHW Mean Intensity (moving baseline)",
  legend_label = "Z-score"
)


# =========================================================================
# 3. GFDL — FIXED HINDCAST BASELINE
# =========================================================================

# Frequency
plot_smhw_map(
  mat = res_gfdl_fixed$freq,
  rds_obj = gfdl_f_rds,
  title = "GFDL SMHW Frequency (fixed hindcast baseline)",
  legend_label = "Events/yr"
)

# Mean duration
plot_smhw_map(
  mat = res_gfdl_fixed$mean_duration,
  rds_obj = gfdl_f_rds,
  title = "GFDL SMHW Mean Duration (fixed hindcast baseline)",
  legend_label = "Months"
)

# Mean intensity
plot_smhw_map(
  mat = res_gfdl_fixed$mean_intensity,
  rds_obj = gfdl_f_rds,
  title = "GFDL SMHW Mean Intensity (fixed hindcast baseline)",
  legend_label = "Z-score"
)


# =========================================================================
# 4. UKESM — MOVING BASELINE
# =========================================================================

# Frequency
plot_smhw_map(
  mat = res_ukesm_moving$freq,
  rds_obj = ukesm_m_rds,
  title = "UKESM SMHW Frequency (moving baseline)",
  legend_label = "Events/yr"
)

# Mean duration
plot_smhw_map(
  mat = res_ukesm_moving$mean_duration,
  rds_obj = ukesm_m_rds,
  title = "UKESM SMHW Mean Duration (moving baseline)",
  legend_label = "Months"
)

# Mean intensity
plot_smhw_map(
  mat = res_ukesm_moving$mean_intensity,
  rds_obj = ukesm_m_rds,
  title = "UKESM SMHW Mean Intensity (moving baseline)",
  legend_label = "Z-score"
)


# =========================================================================
# 5. UKESM — FIXED HINDCAST BASELINE
# =========================================================================

# Frequency
plot_smhw_map(
  mat = res_ukesm_fixed$freq,
  rds_obj = ukesm_f_rds,
  title = "UKESM SMHW Frequency (fixed hindcast baseline)",
  legend_label = "Events/yr"
)

# Mean duration
plot_smhw_map(
  mat = res_ukesm_fixed$mean_duration,
  rds_obj = ukesm_f_rds,
  title = "UKESM SMHW Mean Duration (fixed hindcast baseline)",
  legend_label = "Months"
)

# Mean intensity
plot_smhw_map(
  mat = res_ukesm_fixed$mean_intensity,
  rds_obj = ukesm_f_rds,
  title = "UKESM SMHW Mean Intensity (fixed hindcast baseline)",
  legend_label = "Z-score"
)

# =========================================================================
# Step 6: spatial maps -- reuses grd$lon_psi/lat_psi from the O2 session,
# ONLY VALID IF THE GRID DIMENSIONS ACTUALLY MATCH -- check first
# =========================================================================
cat("SST grid dims:", dim(hind_stack$lon), "\n")
cat("O2 grd dims (lon_rho):", dim(grd$lon_rho), "\n")
# if these don't match, do NOT reuse grd$lon_psi/lat_psi below --
# build a fresh grid reader for this SST domain instead

plot_spatial_roms_sf(res_gfdl_fixed$freq, gfdl_stack$mask,
                     "GFDL SMHW Frequency (fixed hindcast baseline)", "Events/yr")
plot_spatial_roms_sf(res_gfdl_moving$freq, gfdl_stack$mask,
                     "GFDL SMHW Frequency (moving baseline)", "Events/yr")











# =========================================================================
# HISTORICAL vs PROJECTION TIME SERIES
# Uses ONLY the existing RDS results
# =========================================================================

# -------------------------------------------------------------------------
# Load everything from RDS
# -------------------------------------------------------------------------

hindcast_rds <- readRDS(file.path(out_dir, "smhw_hindcast.rds"))
gfdl_m_rds   <- readRDS(file.path(out_dir, "smhw_gfdl_moving.rds"))
gfdl_f_rds   <- readRDS(file.path(out_dir, "smhw_gfdl_fixed.rds"))
ukesm_m_rds  <- readRDS(file.path(out_dir, "smhw_ukesm_moving.rds"))
ukesm_f_rds  <- readRDS(file.path(out_dir, "smhw_ukesm_fixed.rds"))

res_hindcast     <- hindcast_rds$result
res_gfdl_moving  <- gfdl_m_rds$result
res_gfdl_fixed   <- gfdl_f_rds$result
res_ukesm_moving <- ukesm_m_rds$result
res_ukesm_fixed  <- ukesm_f_rds$result


# =========================================================================
# Function: calculate spatial extent through time
# =========================================================================

get_extent_df <- function(res, mask, model_name) {
  
  frac <- fraction_over_time(
    res$events_ts,
    mask
  ) * 100
  
  data.frame(
    time = res$time,
    extent = frac,
    model = model_name
  )
}


# =========================================================================
# Build time-series data
# =========================================================================

df_hindcast <- get_extent_df(
  res_hindcast,
  hindcast_rds$mask,
  "ROMS Hindcast"
)

df_gfdl_m <- get_extent_df(
  res_gfdl_moving,
  gfdl_m_rds$mask,
  "GFDL (moving)"
)

df_gfdl_f <- get_extent_df(
  res_gfdl_fixed,
  gfdl_f_rds$mask,
  "GFDL (fixed)"
)

df_ukesm_m <- get_extent_df(
  res_ukesm_moving,
  ukesm_m_rds$mask,
  "UKESM (moving)"
)

df_ukesm_f <- get_extent_df(
  res_ukesm_fixed,
  ukesm_f_rds$mask,
  "UKESM (fixed)"
)


# =========================================================================
# Define present-day cutoff
# =========================================================================

present <- as.POSIXct("2025-01-01", tz = "UTC")


# =========================================================================
# HISTORICAL: 1995-present
# =========================================================================

historical_df <- rbind(
  
  df_hindcast[
    df_hindcast$time >= as.POSIXct("1995-01-01", tz = "UTC") &
      df_hindcast$time < present,
  ],
  
  df_gfdl_m[
    df_gfdl_m$time >= as.POSIXct("1995-01-01", tz = "UTC") &
      df_gfdl_m$time < present,
  ],
  
  df_gfdl_f[
    df_gfdl_f$time >= as.POSIXct("1995-01-01", tz = "UTC") &
      df_gfdl_f$time < present,
  ],
  
  df_ukesm_m[
    df_ukesm_m$time >= as.POSIXct("1995-01-01", tz = "UTC") &
      df_ukesm_m$time < present,
  ],
  
  df_ukesm_f[
    df_ukesm_f$time >= as.POSIXct("1995-01-01", tz = "UTC") &
      df_ukesm_f$time < present,
  ]
)


# =========================================================================
# HISTORICAL PLOT
# =========================================================================

ggplot(
  historical_df,
  aes(x = time, y = extent, color = model)
) +
  geom_line(linewidth = 0.7) +
  geom_vline(
    xintercept = present,
    linetype = "dashed"
  ) +
  labs(
    title = "Historical SMHW Spatial Extent",
    subtitle = "1995–present",
    x = NULL,
    y = "% of domain experiencing SMHW",
    color = NULL
  ) +
  theme_light()


# =========================================================================
# PROJECTIONS: present-2100
# =========================================================================

projection_df <- rbind(
  
  df_gfdl_m[
    df_gfdl_m$time >= present &
      df_gfdl_m$time <= as.POSIXct("2100-12-31", tz = "UTC"),
  ],
  
  df_gfdl_f[
    df_gfdl_f$time >= present &
      df_gfdl_f$time <= as.POSIXct("2100-12-31", tz = "UTC"),
  ],
  
  df_ukesm_m[
    df_ukesm_m$time >= present &
      df_ukesm_m$time <= as.POSIXct("2100-12-31", tz = "UTC"),
  ],
  
  df_ukesm_f[
    df_ukesm_f$time >= present &
      df_ukesm_f$time <= as.POSIXct("2100-12-31", tz = "UTC"),
  ]
)



# =========================================================================
# HISTORICAL + PROJECTION FREQUENCY/DURATION MAPS
# Uses existing RDS event time series only
# =========================================================================

present_date <- as.POSIXct("2025-01-01", tz = "UTC")

calculate_period_metrics <- function(events_ts, time, start_date, end_date) {
  
  keep <- time >= start_date & time < end_date
  
  events_sub <- events_ts[, , keep, drop = FALSE]
  time_sub <- time[keep]
  
  n_eta <- dim(events_sub)[1]
  n_xi <- dim(events_sub)[2]
  
  freq <- matrix(NA_real_, n_eta, n_xi)
  duration <- matrix(NA_real_, n_eta, n_xi)
  
  n_years <- as.numeric(
    difftime(max(time_sub), min(time_sub), units = "days")
  ) / 365.25
  
  for (j in seq_len(n_eta)) {
    for (i in seq_len(n_xi)) {
      
      events <- events_sub[j, i, ]
      
      if (all(is.na(events))) next
      
      events[is.na(events)] <- 0
      
      r <- rle(events)
      event_lengths <- r$lengths[r$values == 1]
      
      if (length(event_lengths) == 0) {
        freq[j, i] <- 0
        duration[j, i] <- 0
      } else {
        freq[j, i] <- length(event_lengths) / n_years
        duration[j, i] <- mean(event_lengths)
      }
    }
  }
  
  list(freq = freq, duration = duration)
}


# =========================================================================
# HISTORICAL
# =========================================================================

hist_hindcast <- calculate_period_metrics(
  res_hindcast$events_ts,
  res_hindcast$time,
  as.POSIXct("1995-01-01", tz = "UTC"),
  present_date
)

hist_gfdl_m <- calculate_period_metrics(
  res_gfdl_moving$events_ts,
  res_gfdl_moving$time,
  as.POSIXct("1995-01-01", tz = "UTC"),
  present_date
)

hist_gfdl_f <- calculate_period_metrics(
  res_gfdl_fixed$events_ts,
  res_gfdl_fixed$time,
  as.POSIXct("1995-01-01", tz = "UTC"),
  present_date
)

hist_ukesm_m <- calculate_period_metrics(
  res_ukesm_moving$events_ts,
  res_ukesm_moving$time,
  as.POSIXct("2010-01-01", tz = "UTC"),
  present_date
)

hist_ukesm_f <- calculate_period_metrics(
  res_ukesm_fixed$events_ts,
  res_ukesm_fixed$time,
  as.POSIXct("2010-01-01", tz = "UTC"),
  present_date
)


# =========================================================================
# PROJECTIONS
# =========================================================================

proj_gfdl_m <- calculate_period_metrics(
  res_gfdl_moving$events_ts,
  res_gfdl_moving$time,
  present_date,
  as.POSIXct("2101-01-01", tz = "UTC")
)

proj_gfdl_f <- calculate_period_metrics(
  res_gfdl_fixed$events_ts,
  res_gfdl_fixed$time,
  present_date,
  as.POSIXct("2101-01-01", tz = "UTC")
)

proj_ukesm_m <- calculate_period_metrics(
  res_ukesm_moving$events_ts,
  res_ukesm_moving$time,
  present_date,
  as.POSIXct("2101-01-01", tz = "UTC")
)

proj_ukesm_f <- calculate_period_metrics(
  res_ukesm_fixed$events_ts,
  res_ukesm_fixed$time,
  present_date,
  as.POSIXct("2101-01-01", tz = "UTC")
)

plot_smhw_metric <- function(
    mat,
    rds_obj,
    title,
    legend_title,
    limits = NULL
) {
  
  grid <- build_map_sf(
    mat = mat,
    mask = rds_obj$mask,
    lon = rds_obj$lon,
    lat = rds_obj$lat
  )
  
  coast <- ne_countries(
    scale = "medium",
    returnclass = "sf"
  )
  
  p <- ggplot() +
    
    geom_sf(
      data = grid,
      aes(fill = value),
      color = NA
    ) +
    
    geom_sf(
      data = coast,
      fill = "grey70",
      color = "black",
      linewidth = 0.25
    ) +
    
    coord_sf(
      xlim = range(rds_obj$lon, na.rm = TRUE),
      ylim = range(rds_obj$lat, na.rm = TRUE),
      expand = FALSE
    ) +
    
    labs(
      title = title,
      x = "Longitude",
      y = "Latitude",
      fill = legend_title
    ) +
    
    theme_light()
  
  if (!is.null(limits)) {
    p <- p +
      scale_fill_gradient(
        low = "white",
        high = "red",
        limits = limits,
        oob = scales::squish,
        na.value = "transparent"
      )
  } else {
    p <- p +
      scale_fill_gradient(
        low = "white",
        high = "red",
        na.value = "transparent"
      )
  }
  
  p
}

freq_max <- max(
  c(
    hist_hindcast$freq,
    hist_gfdl_m$freq,
    hist_gfdl_f$freq,
    hist_ukesm_m$freq,
    hist_ukesm_f$freq,
    proj_gfdl_m$freq,
    proj_gfdl_f$freq,
    proj_ukesm_m$freq,
    proj_ukesm_f$freq
  ),
  na.rm = TRUE
)

duration_max <- max(
  c(
    hist_hindcast$duration,
    hist_gfdl_m$duration,
    hist_gfdl_f$duration,
    hist_ukesm_m$duration,
    hist_ukesm_f$duration,
    proj_gfdl_m$duration,
    proj_gfdl_f$duration,
    proj_ukesm_m$duration,
    proj_ukesm_f$duration
  ),
  na.rm = TRUE
)

extend_grid <- function(mat) {
  
  M <- nrow(mat)
  L <- ncol(mat)
  
  ext <- matrix(NA_real_, M + 2, L + 2)
  
  ext[2:(M + 1), 2:(L + 1)] <- mat
  
  ext[1, 2:(L + 1)] <-
    2 * ext[2, 2:(L + 1)] -
    ext[3, 2:(L + 1)]
  
  ext[M + 2, 2:(L + 1)] <-
    2 * ext[M + 1, 2:(L + 1)] -
    ext[M, 2:(L + 1)]
  
  ext[, 1] <-
    2 * ext[, 2] -
    ext[, 3]
  
  ext[, L + 2] <-
    2 * ext[, L + 1] -
    ext[, L]
  
  ext
}

build_map_sf <- function(mat, mask, lon, lat) {
  
  # Construct approximate cell boundaries from rho points
  lon_c <- extend_grid(lon)
  lat_c <- extend_grid(lat)
  
  n_eta <- nrow(mat)
  n_xi  <- ncol(mat)
  
  polygons <- vector("list", n_eta * n_xi)
  values <- numeric(n_eta * n_xi)
  
  counter <- 0
  
  for (j in seq_len(n_eta)) {
    for (i in seq_len(n_xi)) {
      
      if (!mask[j, i]) next
      if (!is.finite(mat[j, i])) next
      
      x <- c(
        lon_c[j, i],
        lon_c[j + 1, i],
        lon_c[j + 1, i + 1],
        lon_c[j, i + 1],
        lon_c[j, i]
      )
      
      y <- c(
        lat_c[j, i],
        lat_c[j + 1, i],
        lat_c[j + 1, i + 1],
        lat_c[j, i + 1],
        lat_c[j, i]
      )
      if (any(!is.finite(x)) || any(!is.finite(y))) next
      
      counter <- counter + 1
      
      polygons[[counter]] <-
        st_polygon(list(cbind(x, y)))
      
      values[counter] <- mat[j, i]
    }
  }
  
  polygons <- polygons[seq_len(counter)]
  
  st_sf(
    value = values[seq_len(counter)],
    geometry = st_sfc(
      polygons,
      crs = 4326
    )
  )
}


# =========================================================================
# PLOT THE NEW PERIOD-SPECIFIC MAPS
# =========================================================================

## HISTORICAL 


# Hindcast
plot_smhw_metric(
  hist_hindcast$freq,
  hindcast_rds,
  "Hindcast 1995–Present: SMHW Frequency",
  "Events / yr"
)

plot_smhw_metric(
  hist_hindcast$duration,
  hindcast_rds,
  "Hindcast 1995–Present: SMHW Mean Duration",
  "Months"
)


# GFDL historical

plot_smhw_metric(
  hist_gfdl_f$freq,
  gfdl_f_rds,
  "GFDL Historical 1995–Present: SMHW Frequency (Fixed)",
  "Events / yr"
)

plot_smhw_metric(
  hist_gfdl_f$duration,
  gfdl_f_rds,
  "GFDL Historical 1995–Present: SMHW Mean Duration (Fixed)",
  "Months"
)


# UKESM historical
plot_smhw_metric(
  hist_ukesm_f$freq,
  ukesm_f_rds,
  "UKESM Historical 2010–Present: SMHW Frequency (Fixed)",
  "Events / yr"
)

plot_smhw_metric(
  hist_ukesm_f$duration,
  ukesm_f_rds,
  "UKESM Historical 2010–Present: SMHW Mean Duration (Fixed)",
  "Months"
)

## PROJECTIONS!

# GFDL projection
plot_smhw_metric(
  proj_gfdl_m$freq,
  gfdl_m_rds,
  "GFDL Projection Present–2100: SMHW Frequency (Moving)",
  "Events / yr"
)

plot_smhw_metric(
  proj_gfdl_m$duration,
  gfdl_m_rds,
  "GFDL Projection Present–2100: SMHW Mean Duration (Moving)",
  "Months"
)

plot_smhw_metric(
  proj_gfdl_f$freq,
  gfdl_f_rds,
  "GFDL Projection Present–2100: SMHW Frequency (Fixed)",
  "Events / yr"
)

plot_smhw_metric(
  proj_gfdl_f$duration,
  gfdl_f_rds,
  "GFDL Projection Present–2100: SMHW Mean Duration (Fixed)",
  "Months"
)


# UKESM projection
plot_smhw_metric(
  proj_ukesm_m$freq,
  ukesm_m_rds,
  "UKESM Projection Present–2100: SMHW Frequency (Moving)",
  "Events / yr"
)

plot_smhw_metric(
  proj_ukesm_m$duration,
  ukesm_m_rds,
  "UKESM Projection Present–2100: SMHW Mean Duration (Moving)",
  "Months"
)

plot_smhw_metric(
  proj_ukesm_f$freq,
  ukesm_f_rds,
  "UKESM Projection Present–2100: SMHW Frequency (Fixed)",
  "Events / yr"
)

plot_smhw_metric(
  proj_ukesm_f$duration,
  ukesm_f_rds,
  "UKESM Projection Present–2100: SMHW Mean Duration (Fixed)",
  "Months"
)




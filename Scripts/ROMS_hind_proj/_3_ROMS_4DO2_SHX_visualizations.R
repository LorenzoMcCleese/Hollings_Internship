# =========================================================================
# ROMS SHX Detection — Hindcast
# =========================================================================

library(ncdf4)
library(ggplot2)
library(matrixStats)

o2_folder <- "D:/LorenzoRFM_ Hollings/Downloads/O2_4D"
hld_folder <- file.path(o2_folder, "HLD_results")

O2_threshold <- 62.5

# -------------------------------------------------------------------------
# Shared generic functions (unchanged from the MOM6 script)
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

characterize_events <- function(events_flag, anomaly, time_vec) {
  r <- rle(events_flag)
  ends <- cumsum(r$lengths)
  starts <- ends - r$lengths + 1
  out <- data.frame()
  for (i in seq_along(r$values)) {
    if (r$values[i] == 1) {
      idx <- starts[i]:ends[i]
      out <- rbind(out, data.frame(
        start = time_vec[starts[i]],
        end = time_vec[ends[i]],
        duration_months = length(idx),
        mean_intensity = round(mean(anomaly[idx], na.rm = TRUE), 3)
      ))
    }
  }
  n_years <- as.numeric(diff(range(time_vec))) / 365.25
  cat("Event frequency at this location:", round(nrow(out) / n_years, 2), "events/year\n")
  out
}

fraction_over_time <- function(events_array, mask) {
  apply(events_array, 3, function(x) mean(x[mask] == 1, na.rm = TRUE))
}

# -------------------------------------------------------------------------
# Real calendar time from a ROMS ocean_time variable
# -------------------------------------------------------------------------

roms_get_time_all <- function(file, tvarname = "ocean_time") {
  nc <- nc_open(file)
  on.exit(nc_close(nc))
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

# =========================================================================
# Step 1: Load and stitch hindcast HLD results
# =========================================================================

hind_files <- hld_metadata$file[hld_metadata$model == "hindcast"]
hind_years <- hld_metadata$year[hld_metadata$model == "hindcast"]
hind_files <- hind_files[order(hind_years)]

n_files <- length(hind_files)
first <- readRDS(file.path(hld_folder, hind_files[1]))
n_eta <- dim(first$HLD)[1]
n_xi  <- dim(first$HLD)[2]
lon <- first$lon; lat <- first$lat; mask <- first$mask; depth <- first$depth

n_months_each <- sapply(hind_files, function(f) readRDS(file.path(hld_folder, f))$n_time)
n_total <- sum(n_months_each)
cat("Hindcast: ", n_total, "total months across", n_files, "files\n")
# Hindcast:  312 total months across 26 files

HLD_for_SHX <- array(NA_real_, dim = c(n_eta, n_xi, n_total))
valid_extreme <- array(FALSE, dim = c(n_eta, n_xi, n_total))
time_vec <- as.POSIXct(character(0), tz = "UTC")

g <- 0
for (f in seq_len(n_files)) {
  z <- readRDS(file.path(hld_folder, hind_files[f]))
  nt <- dim(z$HLD)[3]
  
  HLD_for_SHX[, , (g + 1):(g + nt)] <- z$HLD_for_SHX
  valid_extreme[, , (g + 1):(g + nt)] <- z$valid_extreme
  
  orig_nc <- file.path(o2_folder, sub("_HLD\\.rds$", ".nc", hind_files[f]))
  time_vec <- c(time_vec, roms_get_time_all(orig_nc))
  
  g <- g + nt
}

months <- as.integer(format(time_vec, "%m"))
n_years <- as.numeric(difftime(max(time_vec), min(time_vec), units = "days")) / 365.25
ocean_mask <- mask == 1

# =========================================================================
# Step 2: Single test point
# =========================================================================

target_lon <- -122; target_lat <- 36.7
dist <- sqrt((lon - target_lon)^2 + (lat - target_lat)^2)
dist[!ocean_mask] <- NA
idx <- which(dist == min(dist, na.rm = TRUE), arr.ind = TRUE)[1, ]
ieta <- idx[1]; ixi <- idx[2]

cat("Test point: eta =", ieta, "xi =", ixi,
    "lon =", lon[ieta, ixi], "lat =", lat[ieta, ixi],
    "depth =", depth[ieta, ixi], "m\n")

HLD_ts <- HLD_for_SHX[ieta, ixi, ]
valid_ts <- valid_extreme[ieta, ixi, ]

thresh_10 <- compute_threshold(HLD_ts, months, percentile = 0.10, window = 1)
thresh_ts <- thresh_10[months]

exceeds <- ifelse(HLD_ts <= thresh_ts & valid_ts, 1, 0)
exceeds_merged <- merge_events(exceeds, max_gap = 1)
events <- remove_short_events(exceeds_merged, min_duration = 2)
anomaly <- compute_anomaly(HLD_ts, months)

point_events <- characterize_events(events, anomaly, time_vec)
print(point_events)

plot(time_vec, HLD_ts, type = "l", ylim = c(0, depth[ieta, ixi]),
     ylab = "HLD (m)", main = "ROMS Hindcast HLD at test point")
lines(time_vec, thresh_ts, lty = 2)
abline(h = depth[ieta, ixi], col = "gray", lty = 3)

# =========================================================================
# Step 3: Full grid — row-chunked, mirroring the MOM6 approach
# =========================================================================

shx_mask <- ocean_mask

out_n_events_shx <- matrix(NA_real_, n_eta, n_xi)
out_freq_shx <- matrix(NA_real_, n_eta, n_xi)
out_mean_duration_shx <- matrix(NA_real_, n_eta, n_xi)
out_mean_intensity_shx <- matrix(NA_real_, n_eta, n_xi)
out_events_ts_shx <- array(NA_integer_, dim = c(n_eta, n_xi, n_total))
out_thresh_shx <- array(NA_real_, dim = c(n_eta, n_xi, 12))
out_anomaly_shx <- array(NA_real_, dim = c(n_eta, n_xi, n_total))

start_time <- Sys.time()

for (j in seq_len(n_eta)) {
  
  if (j %% 50 == 0) {
    elapsed <- round(difftime(Sys.time(), start_time, units = "mins"), 1)
    cat("Row", j, "of", n_eta, "| Elapsed:", elapsed, "mins\n")
  }
  
  if (!any(shx_mask[j, ], na.rm = TRUE)) next
  
  HLD_row <- HLD_for_SHX[j, , ]
  valid_row <- valid_extreme[j, , ]
  
  thresh_row <- compute_threshold_matrix(HLD_row, months, percentile = 0.10, window = 1)
  thresh_ts_row <- thresh_row[, months]
  
  exceeds_row <- ifelse(HLD_row <= thresh_ts_row & valid_row, 1, 0)
  exceeds_row[is.na(exceeds_row)] <- 0
  exceeds_row[!shx_mask[j, ], ] <- 0
  
  out_thresh_shx[j, , ] <- thresh_row
  
  for (i in seq_len(n_xi)) {
    if (!shx_mask[j, i]) next
    
    exceeds_merged <- merge_events(exceeds_row[i, ], max_gap = 1)
    events <- remove_short_events(exceeds_merged, min_duration = 2)
    
    anomaly <- compute_anomaly(HLD_row[i, ], months)
    out_anomaly_shx[j, i, ] <- anomaly
    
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
    
    out_n_events_shx[j, i] <- length(durations)
    out_freq_shx[j, i] <- length(durations) / n_years
    out_mean_duration_shx[j, i] <- ifelse(length(durations) > 0, mean(durations), 0)
    out_mean_intensity_shx[j, i] <- ifelse(length(intensities) > 0, mean(intensities), 0)
    out_events_ts_shx[j, i, ] <- events
  }
}

cat("Done:", round(difftime(Sys.time(), start_time, units = "mins"), 1), "mins\n")

# =========================================================================
# Step 4: Validate full grid against the single test point
# =========================================================================

cat("Spatial freq at test point:", round(out_freq_shx[ieta, ixi], 2), "\n")
cat("N events at test point:", out_n_events_shx[ieta, ixi], "\n")

# =========================================================================
# Step 5: Save
# =========================================================================

saveRDS(list(
  n_events = out_n_events_shx, freq = out_freq_shx,
  mean_duration = out_mean_duration_shx, mean_intensity = out_mean_intensity_shx,
  lon = lon, lat = lat, mask = mask, shx_mask = shx_mask
), file.path(hld_folder, "hindcast_shx_summary.rds"))

saveRDS(list(events_ts = out_events_ts_shx, time_vec = time_vec, lon = lon, lat = lat),
        file.path(hld_folder, "hindcast_shx_events_ts.rds"))

saveRDS(out_thresh_shx, file.path(hld_folder, "hindcast_shx_thresh_map.rds"))
saveRDS(out_anomaly_shx, file.path(hld_folder, "hindcast_shx_anomaly_grid.rds"))

# =========================================================================
# Step 6: Domain-wide spatial extent over time
# =========================================================================

frac_shx <- fraction_over_time(out_events_ts_shx, shx_mask) * 100
df_frac <- data.frame(time = time_vec, shx = frac_shx)

ggplot(df_frac, aes(x = time, y = shx)) +
  geom_area(fill = "steelblue", alpha = 0.4) +
  geom_line(color = "steelblue4", linewidth = 0.75) +
  labs(title = "Spatial Extent of SHX | ROMS Hindcast", y = "% domain in SHX", x = NULL) +
  theme_light()

# =========================================================================
# Step 7: Spatial maps
# =========================================================================

library(sf)
library(ggplot2)
library(rnaturalearth)

# -------------------------------------------------------------------------
# ROMS psi points only cover the interior of the grid (one fewer row/col
# than rho on every side). To get true corner coordinates for boundary
# cells too, extend the psi grid by one row/column on each edge via
# linear extrapolation -- standard technique for plotting ROMS grids.
# -------------------------------------------------------------------------

extend_psi_grid <- function(psi_mat) {
  M <- nrow(psi_mat); L <- ncol(psi_mat)
  ext <- matrix(NA_real_, M + 2, L + 2)
  ext[2:(M + 1), 2:(L + 1)] <- psi_mat
  ext[1, 2:(L + 1)]     <- 2 * ext[2, 2:(L + 1)]     - ext[3, 2:(L + 1)]
  ext[M + 2, 2:(L + 1)] <- 2 * ext[M + 1, 2:(L + 1)] - ext[M, 2:(L + 1)]
  ext[, 1]     <- 2 * ext[, 2]     - ext[, 3]
  ext[, L + 2] <- 2 * ext[, L + 1] - ext[, L]
  ext
}

# -------------------------------------------------------------------------
# Build one polygon per rho cell using its four true corner points.
# Returns an sf object -- same role as build_sf_grid() in your MOM6 script.
# -------------------------------------------------------------------------

build_sf_grid_roms <- function(mat, mask, lon_rho, lat_rho, lon_psi, lat_psi, every_nth = 1) {
  
  lon_c <- extend_psi_grid(lon_psi)   # dims (n_eta+1, n_xi+1) -- corners
  lat_c <- extend_psi_grid(lat_psi)
  
  n_eta <- nrow(mat); n_xi <- ncol(mat)
  mat[mask == 0] <- NA
  
  j_idx <- seq(1, n_eta, by = every_nth)
  i_idx <- seq(1, n_xi, by = every_nth)
  
  polys <- vector("list", length(j_idx) * length(i_idx))
  values <- numeric(length(polys))
  cell_id <- 0
  
  for (j in j_idx) {
    for (i in i_idx) {
      if (is.na(mat[j, i])) next
      
      lons <- c(lon_c[j, i], lon_c[j + 1, i], lon_c[j + 1, i + 1], lon_c[j, i + 1], lon_c[j, i])
      lats <- c(lat_c[j, i], lat_c[j + 1, i], lat_c[j + 1, i + 1], lat_c[j, i + 1], lat_c[j, i])
      
      cell_id <- cell_id + 1
      polys[[cell_id]] <- st_polygon(list(cbind(lons, lats)))
      values[cell_id]  <- mat[j, i]
    }
  }
  
  polys <- polys[1:cell_id]
  values <- values[1:cell_id]
  st_sf(value = values, geometry = st_sfc(polys, crs = 4326))
}

# -------------------------------------------------------------------------
# Plot with a real coastline, same visual style as your MOM6 plot_spatial_sf()
# -------------------------------------------------------------------------

land <- ne_countries(scale = "medium", returnclass = "sf")

plot_spatial_roms_sf <- function(mat, mask, title, legend_label, every_nth = 1,
                                 mask_no_events = NULL, sqrt_scale = FALSE) {
  
  mat_display <- mat
  if (!is.null(mask_no_events)) {
    mat_display[mask_no_events == 0] <- NA  # exclude "no events" sentinel cells
  }
  
  sf_grid <- build_sf_grid_roms(mat_display, mask, lon, lat, grd$lon_psi, grd$lat_psi, every_nth)
  
  p <- ggplot() +
    geom_sf(data = sf_grid, aes(fill = value), color = NA) +
    geom_sf(data = land, fill = "grey70", color = "black", linewidth = 0.3) +
    coord_sf(xlim = range(lon, na.rm = TRUE), ylim = range(lat, na.rm = TRUE), expand = FALSE) +
    labs(title = title, x = "Longitude", y = "Latitude") +
    theme_light()
  
  if (sqrt_scale) {
    p + scale_fill_gradientn(colours = c("white", "#9ecae1", "#3182bd", "#08306b"),
                             trans = "sqrt", name = legend_label, na.value = "white")
  } else {
    p + scale_fill_gradientn(colours = c("white", "#9ecae1", "#3182bd", "#08306b"),
                             name = legend_label, na.value = "white")
  }
}


plot_spatial_roms_sf(out_freq_shx, shx_mask, "ROMS Hindcast SHX Frequency", "Events/yr")
plot_spatial_roms_sf(out_mean_duration_shx, shx_mask, "ROMS Hindcast SHX Mean Duration", "Months")
plot_spatial_roms_sf(out_mean_intensity_shx, shx_mask, "ROMS Hindcast SHX Mean Intensity", "Z-score")


# diagnose issue with duration plot, max is 312 months (whole time series)

cat("Duration summary (includes 0-event cells):\n")
print(summary(as.vector(out_mean_duration_shx)))

cat("\nFraction of ocean cells with zero SHX events:",
    round(mean(out_n_events_shx[shx_mask] == 0, na.rm = TRUE), 3), "\n")

chronic_cells <- which(out_mean_duration_shx == 312, arr.ind = TRUE)
cat("Number of chronic (always-SHX) cells:", nrow(chronic_cells), "\n")

# what does their bottom depth look like?
chronic_depths <- depth[chronic_cells]
cat("Depth range of chronic cells:", round(range(chronic_depths, na.rm = TRUE), 1), "m\n")
cat("Depth summary:\n")
print(summary(chronic_depths))

for (k in 1:nrow(chronic_cells)) {
  j <- chronic_cells[k, 1]; i <- chronic_cells[k, 2]
  ts <- HLD_for_SHX[j, i, ]
  cat("\nCell", k, "-- eta:", j, "xi:", i,
      "lon:", round(lon[j, i], 2), "lat:", round(lat[j, i], 2),
      "depth:", round(depth[j, i], 1), "m\n")
  cat("HLD_for_SHX summary:\n")
  print(summary(ts))
  cat("Number of distinct values:", length(unique(ts)), "\n")
  cat("First 10 values:", round(head(ts, 10), 2), "\n")
}

# Identify any grid cell with zero variance in its HLD time series --
# catches this exact degenerate pattern wherever it occurs, not just
# these 3 specific cells
hld_variance <- apply(HLD_for_SHX, c(1, 2), var, na.rm = TRUE)
degenerate_mask <- !is.na(hld_variance) & hld_variance == 0

cat("Degenerate (zero-variance) cells found:", sum(degenerate_mask & shx_mask), "\n")

# Build a cleaned ocean mask that excludes these
shx_mask_clean <- shx_mask & !degenerate_mask

# Re-mask the display arrays using the cleaned mask, not just the
# 0-event sentinel from before
duration_display <- out_mean_duration_shx
duration_display[out_n_events_shx == 0] <- NA
duration_display[!shx_mask_clean] <- NA

intensity_display <- -out_mean_intensity_shx
intensity_display[out_n_events_shx == 0] <- NA
intensity_display[!shx_mask_clean] <- NA

plot_spatial_roms_sf(duration_display, shx_mask_clean, "ROMS Hindcast SHX Mean Duration", "Months",
                     sqrt_scale = TRUE)
plot_spatial_roms_sf(intensity_display, shx_mask_clean, "ROMS Hindcast SHX Mean Intensity",
                     "Severity (−Z)")




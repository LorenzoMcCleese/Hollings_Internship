# ══════════════════════════════════════════════════════════════════════════════
# RELOAD SAVED RESULTS & REBUILD ALL SPATIAL MHW PLOTS
# No need to touch sst_file/bT_file/bO2_file/o2_3d_file or grid_file.
# Uses cell-center coords (lon2d/lat2d) from RDS + geom_point (grid is
# curvilinear, so geom_tile mis-renders tile widths -> invisible fill).
# ══════════════════════════════════════════════════════════════════════════════

library(ggplot2)
library(dplyr)
library(patchwork)
library(rnaturalearth)
library(sf)

output_dir <- 'C:/Users/mcclo/OneDrive/Documents/Hollings_Internship/Outputs'

## --- Summary stats (freq / duration / intensity) -----------------------------

sst_summary <- readRDS(file.path(output_dir, "sst_mhw_summary.rds"))
out_freq            <- sst_summary$freq
out_mean_duration   <- sst_summary$mean_duration
out_mean_intensity  <- sst_summary$mean_intensity
ocean_mask          <- sst_summary$ocean_mask
lon2d               <- sst_summary$lon2d
lat2d               <- sst_summary$lat2d

bT_summary <- readRDS(file.path(output_dir, "bT_mhw_summary.rds"))
out_freq_bT           <- bT_summary$freq
out_mean_duration_bT  <- bT_summary$mean_duration
out_mean_intensity_bT <- bT_summary$mean_intensity
bottom_mask           <- bT_summary$bottom_mask

shx_summary <- readRDS(file.path(output_dir, "shx_summary.rds"))
out_freq_shx           <- shx_summary$freq
out_mean_duration_shx  <- shx_summary$mean_duration
out_mean_intensity_shx <- shx_summary$mean_intensity
shx_mask               <- shx_summary$shx_mask

out_mean_intensity_shx <- -out_mean_intensity_shx   # sign flip, as before
shx_plot_mask <- ocean_mask & !is.na(out_freq_shx)

## --- Full event time series (needed for stacked extent plot) -----------------

sst_ts_data   <- readRDS(file.path(output_dir, "sst_mhw_events_ts.rds"))
out_events_ts <- sst_ts_data$events_ts
time_vec      <- sst_ts_data$time_vec

bT_ts_data       <- readRDS(file.path(output_dir, "bT_mhw_events_ts.rds"))
out_events_ts_bT <- bT_ts_data$events_ts

shx_ts_data       <- readRDS(file.path(output_dir, "shx_events_ts.rds"))
out_events_ts_shx <- shx_ts_data$events_ts

## --- Compound grid summaries (# events for all pairwise + triple) ------------

compound_summary <- readRDS(file.path(output_dir, "compound_grid_summary.rds"))
res_sst_bT  <- compound_summary$sst_bT
res_sst_shx <- compound_summary$sst_shx
res_bT_shx  <- compound_summary$bT_shx
res_triple  <- compound_summary$triple

n_ih <- 342; n_jh <- 816


# ══════════════════════════════════════════════════════════════════════════════
# PLOTTING FUNCTIONS (point-based — safe for curvilinear MOM6 grid)
# ══════════════════════════════════════════════════════════════════════════════

land <- ne_countries(scale = "medium", returnclass = "sf")  # needs internet once

## Continuous maps (freq, duration, intensity) ----------------------------------

plot_spatial_raster <- function(mat, mask, title, legend_label,
                                xlim = c(-180, -100), ylim = c(10, 80),
                                trans = "identity", point_size = 0.6,
                                colors = c("white", "#9ecae1", "#3182bd", "#08306b")) {
  df <- data.frame(
    lon   = ifelse(lon2d > 180, lon2d - 360, lon2d)[mask],
    lat   = lat2d[mask],
    value = mat[mask]
  )
  df <- df[!is.na(df$value), ]
  
  ggplot() +
    geom_point(data = df, aes(x = lon, y = lat, color = value),
               shape = 15, size = point_size) +
    geom_sf(data = land, fill = "grey70", color = "black", linewidth = 0.3) +
    scale_color_gradientn(
      colours = colors,
      name = legend_label, na.value = "white", trans = trans
    ) +
    coord_sf(xlim = xlim, ylim = ylim, expand = FALSE) +
    labs(title = title, subtitle = "MOM6 1993–2025 | Monthly",
         x = "Longitude", y = "Latitude") +
    theme_light()
}

## Discrete "# of events" maps ---------------------------------------------------

plot_spatial_raster_counts <- function(mat, mask, title, legend_label,
                                       breaks = c(0, 1, 2, 3, 5, Inf),
                                       labels = c("0", "1", "2", "3-4", "5+"),
                                       palette = "plasma",
                                       manual_colors = NULL,
                                       xlim = c(-180, -100), ylim = c(10, 80),
                                       point_size = 0.6) {
  df <- data.frame(
    lon   = ifelse(lon2d > 180, lon2d - 360, lon2d)[mask],
    lat   = lat2d[mask],
    value = mat[mask]
  )
  df$value[df$value == 0] <- NA
  df <- df[!is.na(df$value), ]
  df$bin <- cut(df$value, breaks = breaks, labels = labels,
                include.lowest = TRUE, right = FALSE)
  
  p <- ggplot() +
    geom_point(data = df, aes(x = lon, y = lat, color = bin),
               shape = 15, size = point_size) +
    geom_sf(data = land, fill = "grey70", color = "black", linewidth = 0.3)
  
  if (!is.null(manual_colors)) {
    p <- p + scale_color_manual(
      values = manual_colors, name = legend_label,
      drop = FALSE, na.translate = FALSE,
      guide = guide_legend(override.aes = list(size = 4), reverse = TRUE)
    )
  } else {
    p <- p + scale_color_viridis_d(
      option = palette, name = legend_label, na.translate = FALSE,
      guide = guide_legend(override.aes = list(size = 4), reverse = TRUE)
    )
  }
  
  p +
    coord_sf(xlim = xlim, ylim = ylim, expand = FALSE) +
    labs(title = title, subtitle = "MOM6 1993–2025 | Monthly",
         x = "Longitude", y = "Latitude") +
    theme_light()
}

## Fraction-of-domain-in-event helper (for stacked extent plot) -----------------

fraction_over_time <- function(events_array, mask) {
  apply(events_array, 3, function(x) mean(x[mask] == 1, na.rm = TRUE))
}


# ══════════════════════════════════════════════════════════════════════════════
# PLOT SET 1: Freq / Duration / Intensity — SST, bT, SHX (9 plots)
# Color schemes: SMHW = red, BMHW = blue (unspecified, kept as before), SHX = dark yellow/gold
# ══════════════════════════════════════════════════════════════════════════════

red_ramp  <- c("white", "#fee5d9", "#fcae91", "#fb6a4a", "#a50f15")
blue_ramp <- c("white", "#9ecae1", "#3182bd", "#08306b")
gold_ramp <- c("white", "#fff2b2", "#fed976", "#d4a017", "#7a5c00")

print(plot_spatial_raster(out_freq, ocean_mask, "SST MHW Frequency", "Events/yr", colors = red_ramp) + theme(panel.grid = element_blank()))
print(plot_spatial_raster(out_mean_duration, ocean_mask, "SST MHW Mean Duration", "Months", colors = red_ramp) + theme(panel.grid = element_blank()))
print(plot_spatial_raster(out_mean_intensity, ocean_mask, "SST MHW Mean Intensity", "Z-score", colors = red_ramp) + theme(panel.grid = element_blank()))

print(plot_spatial_raster(out_freq_bT, bottom_mask, "Bottom MHW Frequency", "Events/yr", colors = blue_ramp) + theme(panel.grid = element_blank()))
print(plot_spatial_raster(out_mean_duration_bT, bottom_mask, "Bottom MHW Mean Duration", "Months", trans = "sqrt", colors = blue_ramp) + theme(panel.grid = element_blank()))
print(plot_spatial_raster(out_mean_intensity_bT, bottom_mask, "Bottom MHW Mean Intensity", "Z-score", colors = blue_ramp) + theme(panel.grid = element_blank()))

print(plot_spatial_raster(out_freq_shx, shx_plot_mask, "SHX Frequency", "Events/yr", colors = gold_ramp) + theme(panel.grid = element_blank()))
print(plot_spatial_raster(out_mean_duration_shx, shx_plot_mask, "SHX Mean Duration", "Months", trans = "sqrt", colors = gold_ramp) + theme(panel.grid = element_blank()))
print(plot_spatial_raster(out_mean_intensity_shx, shx_plot_mask, "SHX Mean Intensity", "Z-score", colors = gold_ramp) + theme(panel.grid = element_blank()))


# ══════════════════════════════════════════════════════════════════════════════
# PLOT SET 2: Stacked spatial extent (% domain over time)
# ══════════════════════════════════════════════════════════════════════════════

compound_sst_bT  <- out_events_ts * out_events_ts_bT
compound_sst_shx <- out_events_ts * out_events_ts_shx
compound_bT_shx  <- out_events_ts_bT * out_events_ts_shx
compound_triple  <- out_events_ts * out_events_ts_bT * out_events_ts_shx

df_fractions <- data.frame(
  time             = time_vec,
  sst              = fraction_over_time(out_events_ts, ocean_mask) * 100,
  bT               = fraction_over_time(out_events_ts_bT, bottom_mask) * 100,
  shx              = fraction_over_time(out_events_ts_shx, shx_mask) * 100,
  compound_sst_bT  = fraction_over_time(compound_sst_bT, bottom_mask) * 100,
  compound_sst_shx = fraction_over_time(compound_sst_shx, ocean_mask) * 100,
  compound_bT_shx  = fraction_over_time(compound_bT_shx, bottom_mask) * 100,
  triple           = fraction_over_time(compound_triple, bottom_mask) * 100
)

p_sst <- ggplot(df_fractions, aes(x = time, y = sst)) +
  geom_area(fill = "red", alpha = 0.4) + geom_line(color = "darkred", linewidth = 0.75) +
  labs(title = "Spatial Extent of Surface MHWs", y = "% domain in SMHW", x = NULL) +
  coord_cartesian(ylim = c(0, 45)) + theme_light()

p_bT <- ggplot(df_fractions, aes(x = time, y = bT)) +
  geom_area(fill = "blue", alpha = 0.4) + geom_line(color = "darkblue", linewidth = 0.75) +
  labs(title = "Spatial Extent of Bottom MHWs", y = "% domain in BMHW", x = NULL) +
  coord_cartesian(ylim = c(0, 45)) + theme_light()

p_shx <- ggplot(df_fractions, aes(x = time, y = shx)) +
  geom_area(fill = "gold", alpha = 0.4) + geom_line(color = "steelblue4", linewidth = 0.75) +
  labs(title = "Spatial Extent of SHX", y = "% domain in SHX", x = NULL) +
  coord_cartesian(ylim = c(0, 45)) + theme_light()

p_compound <- ggplot(df_fractions, aes(x = time, y = compound_sst_bT)) +
  geom_area(fill = "purple", alpha = 0.4) + geom_line(color = "purple4", linewidth = 0.75) +
  labs(title = "Spatial Extent of Compound SMHW + BMHW", y = "% domain in compound", x = NULL) +
  theme_light()

p_triple <- ggplot(df_fractions, aes(x = time, y = triple)) +
  geom_area(fill = "black", alpha = 0.4) + geom_line(color = "black", linewidth = 0.75) +
  labs(title = "Spatial Extent of Triple Compound (SMHW+BMHW+SHX)", y = "% domain", x = NULL) +
  theme_light()

print(
  p_sst / p_bT / p_shx / p_compound / p_triple +
    plot_annotation(title = "Marine Extreme Spatial Extent | MOM6 Northeast Pacific Hindcast 1993-2025")
)

print(
  p_sst / p_bT / p_shx +
    plot_annotation(title = "Marine Extreme Spatial Extent | MOM6 Hindcast 1993-2025")
)


# ══════════════════════════════════════════════════════════════════════════════
# PLOT SET 3: Compound # of events — pairwise + triple, with zoom crops
# ══════════════════════════════════════════════════════════════════════════════

## Full domain -------------------------------------------------------------------

purple_bins <- c("1" = "#dadaeb", "2" = "#9e9ac8", "3-4" = "#6a51a3", "5+" = "#3f007d")
orange_bins <- c("1" = "#fed8b1", "2" = "#fd8d3c", "3-4" = "#d94801", "5+" = "#7f2704")
green_bins  <- c("1" = "#c7e9c0", "2" = "#74c476", "3-4" = "#238b45", "5+" = "#00441b")

print(plot_spatial_raster_counts(res_sst_bT$n_events, bottom_mask,
                                 "SMHW x BMHW Number of Events", "Events", manual_colors = purple_bins) + theme(panel.grid = element_blank()))

print(plot_spatial_raster_counts(res_sst_shx$n_events, ocean_mask,
                                 "SMHW x SHX Number of Events", "Events", manual_colors = orange_bins) + theme(panel.grid = element_blank()))

print(plot_spatial_raster_counts(res_bT_shx$n_events, bottom_mask,
                                 "BMHW x SHX Number of Events", "Events", manual_colors = green_bins) + theme(panel.grid = element_blank()))

# Triple compound — left as default (viridis), not touched
print(plot_spatial_raster_counts(res_triple$n_events, bottom_mask,
                                 "Triple Compound Number of Events", "Events"))

## BMHW x SHX hotspots (>=5 events), circled ------------------------------------

bT_shx_hotspots <- which(res_bT_shx$n_events >= 5 & bottom_mask, arr.ind = TRUE)
bT_shx_hotspot_df <- data.frame(
  lon = ifelse(lon2d[bT_shx_hotspots] > 180, lon2d[bT_shx_hotspots] - 360, lon2d[bT_shx_hotspots]),
  lat = lat2d[bT_shx_hotspots],
  n_events = res_bT_shx$n_events[bT_shx_hotspots]
)

print(
  plot_spatial_raster_counts(res_bT_shx$n_events, bottom_mask,
                             "BMHW x SHX Number of Events", "Events", manual_colors = green_bins) +
    geom_point(data = bT_shx_hotspot_df, aes(x = lon, y = lat),
               shape = 21, size = 6, stroke = 1.8, color = "black", fill = NA) + theme(panel.grid = element_blank())
)

## Triple compound hotspots (any event), circled --------------------------------

triple_hotspots <- which(res_triple$n_events > 0 & bottom_mask, arr.ind = TRUE)
hotspot_df <- data.frame(
  lon = ifelse(lon2d[triple_hotspots] > 180, lon2d[triple_hotspots] - 360, lon2d[triple_hotspots]),
  lat = lat2d[triple_hotspots],
  n_events = res_triple$n_events[triple_hotspots]
) 

print(
  plot_spatial_raster(res_triple$n_events, bottom_mask,
                      "Triple Compound Number of Events", "Events") +
    geom_point(data = hotspot_df, aes(x = lon, y = lat),
               shape = 21, size = 6, stroke = 1.8, color = "blue", fill = NA) + theme(panel.grid = element_blank())
)

## Zoom crop 1: Northern (48-75°N, -180 to -120) --------------------------------

print(
  plot_spatial_raster_counts(
    res_triple$n_events, bottom_mask,
    "Triple Compound - Northern Zoom", "Events",
    xlim = c(-180, -120), ylim = c(48, 75)
  ) +
    scale_color_manual(values = c("1" = "#4FC3F7", "2" = "#FFD54F"), drop = FALSE, name = "Events",
                       guide = guide_legend(override.aes = list(size = 4), reverse = TRUE)) +
    theme(panel.grid = element_blank()) +
    geom_point(data = hotspot_df, aes(x = lon, y = lat, fill = factor(n_events)),
               shape = 21, size = 6, stroke = 2, color = "black", show.legend = FALSE) +
    scale_fill_manual(values = c("1" = "#4FC3F7", "2" = "#FFD54F"))
)

## Zoom crop 2: Southern (15-35°N, -122 to -100) --------------------------------

print(
  plot_spatial_raster_counts(
    res_triple$n_events, bottom_mask,
    "Triple Compound - Southern Zoom", "Events",
    xlim = c(-122, -100), ylim = c(15, 35)
  ) +
    scale_color_manual(values = c("1" = "#4FC3F7", "2" = "#FFD54F"), drop = FALSE, name = "Events",
                       guide = guide_legend(override.aes = list(size = 4), reverse = TRUE)) +
    theme(panel.grid = element_blank()) +
    geom_point(data = hotspot_df, aes(x = lon, y = lat, fill = factor(n_events)),
               shape = 21, size = 6, stroke = 2, color = "black", show.legend = FALSE) +
    scale_fill_manual(values = c("1" = "#4FC3F7", "2" = "#FFD54F"))
)





n_triple_cells <- sum(res_triple$n_events > 0 & bottom_mask, na.rm = TRUE)
total_cells    <- sum(bottom_mask, na.rm = TRUE)

cat("Cells with >=1 triple compound event:", n_triple_cells, "\n")
cat("Total valid (bottom_mask) cells:", total_cells, "\n")
cat("Percent of domain:", round(100 * n_triple_cells / total_cells, 3), "%\n")


get_event_periods <- function(events_vec, time_vec) {
  r      <- rle(events_vec)
  ends   <- cumsum(r$lengths)
  starts <- ends - r$lengths + 1
  
  periods <- list()
  for (i in seq_along(r$values)) {
    if (r$values[i] == 1) {
      periods[[length(periods) + 1]] <- data.frame(
        start = time_vec[starts[i]],
        end   = time_vec[ends[i]]
      )
    }
  }
  if (length(periods) == 0) return(NA)
  do.call(rbind, periods)
}

hotspot_df$timeframe <- sapply(seq_len(nrow(triple_hotspots)), function(k) {
  i <- triple_hotspots[k, 1]
  j <- triple_hotspots[k, 2]
  periods <- get_event_periods(compound_triple[i, j, ], time_vec)
  if (all(is.na(periods))) return(NA)
  paste(paste0(format(periods$start, "%Y-%m"), " to ", format(periods$end, "%Y-%m")),
        collapse = "; ")
})

print(hotspot_df)

library(ggrepel)

print(
  plot_spatial_raster_counts(
    res_triple$n_events, bottom_mask,
    "Triple Compound - Northern Zoom", "Events",
    xlim = c(-180, -120), ylim = c(48, 75)
  ) +
    scale_color_manual(values = c("1" = "#4FC3F7", "2" = "#FFD54F"), drop = FALSE, name = "Events",
                       guide = guide_legend(override.aes = list(size = 4), reverse = TRUE)) +
    theme(panel.grid = element_blank()) +
    geom_point(data = hotspot_df, aes(x = lon, y = lat, fill = factor(n_events)),
               shape = 21, size = 8, stroke = 2, color = "black", show.legend = FALSE) +
    scale_fill_manual(values = c("1" = "#4FC3F7", "2" = "#FFD54F")) +
    geom_label_repel(data = hotspot_df, aes(x = lon, y = lat, label = timeframe),
                     size = 3, fill = "white", label.size = 0.2, max.overlaps = Inf)
)


hotspot_df$id <- seq_len(nrow(hotspot_df))

hotspot_df$timeframe <- sapply(seq_len(nrow(triple_hotspots)), function(k) {
  i <- triple_hotspots[k, 1]
  j <- triple_hotspots[k, 2]
  periods <- get_event_periods(compound_triple[i, j, ], time_vec)
  if (all(is.na(periods))) return(NA)
  paste(paste0(format(periods$start, "%Y-%m"), " to ", format(periods$end, "%Y-%m")),
        collapse = "; ")
})

# Reference list: number -> timeframe (and location, for convenience)
hotspot_lookup <- hotspot_df[, c("id", "lon", "lat", "n_events", "timeframe")]
print(hotspot_lookup)

print(
  plot_spatial_raster_counts(
    res_triple$n_events, bottom_mask,
    "Triple Compound - Northern Zoom", "Events",
    xlim = c(-180, -120), ylim = c(48, 75)
  ) +
    scale_color_manual(values = c("1" = "#4FC3F7", "2" = "#FFD54F"), drop = FALSE, name = "Events",
                       guide = guide_legend(override.aes = list(size = 4), reverse = TRUE)) +
    theme(panel.grid = element_blank()) +
    geom_point(data = hotspot_df, aes(x = lon, y = lat, fill = factor(n_events)),
               shape = 21, size = 8, stroke = 2, color = "black", show.legend = FALSE) +
    scale_fill_manual(values = c("1" = "#4FC3F7", "2" = "#FFD54F")) +
    geom_text(data = hotspot_df, aes(x = lon, y = lat, label = id),
              color = "black", size = 3, fontface = "bold")
)

print(
  plot_spatial_raster_counts(
    res_triple$n_events, bottom_mask,
    "Triple Compound - Northern Zoom", "Events",
    xlim = c(-122, -100), ylim = c(15, 35)
  ) +
    scale_color_manual(values = c("1" = "#4FC3F7", "2" = "#FFD54F"), drop = FALSE, name = "Events",
                       guide = guide_legend(override.aes = list(size = 4), reverse = TRUE)) +
    theme(panel.grid = element_blank()) +
    geom_point(data = hotspot_df, aes(x = lon, y = lat, fill = factor(n_events)),
               shape = 21, size = 8, stroke = 2, color = "black", show.legend = FALSE) +
    scale_fill_manual(values = c("1" = "#4FC3F7", "2" = "#FFD54F")) +
    geom_text(data = hotspot_df, aes(x = lon, y = lat, label = id),
              color = "black", size = 3, fontface = "bold")
)
print(hotspot_lookup)

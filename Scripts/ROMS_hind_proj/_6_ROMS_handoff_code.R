# ══════════════════════════════════════════════════════════════════════════════
# ROMS MARINE EXTREMES
# SINGLE + COMPOUND (SMHW, BMHW, SHX)
# Hindcast + Historical + Projections (fixed / moving baseline, early/mid/late)
#
#   PART 3: single extremes (SMHW, BMHW, SHX) for hindcast, 3 models x
#           (historical, projection fixed, projection moving) + period splits
#   PART 4: compounds (SMHW+BMHW, SMHW+SHX, BMHW+SHX, triple)
#   PART 5: QA/QC checks, summary table, maps + extent time series
#
# EVENT DEFINITION (same for all three variables and all compounds)
#   - Monthly data. Threshold = seasonally-varying percentile, 3-month window
#     centered on each calendar month (pooled across baseline years)
#   - SMHW / BMHW: > P90
#   - SHX: HLD < P10 (shallower the hypoxic layer = worse)
#   - NO gap merging. Minimum event duration = 1 month.
#   - Compound event = all extremes flagged in the same month at same cell
#     (so triple <= double <= single holds by construction)
#   - Intensity = z-score vs monthly climatology (sd-scaled).
#     SHX sign is FLIPPED so positive = more severe for every variable.
#   - Compound intensity = product of member z-scores, then standardized
#     per cell over the whole run (Freeman)
#   - No-event cells: mean duration / intensity = NA 
#   - Frequency = events / (n_months / 12)
#
# BASELINES
#   historical / hindcast : threshold + climatology from the run's own period
#   fixed                 : threshold + climatology from the HINDCAST (1995-2020)
#   moving                : threshold from a 30-yr centered window around each
#                           year (window drawn from the model's FULL record,
#                           so early projection years reach back into history;
#                           window is truncated, not shifted, after ~2085 —
#                           same as the existing SMHW/BMHW runs).
#                           Intensity is z-scored against the HINDCAST climatology.
#   Compounds pair fixed with fixed, moving with moving only.
#
# ASSUMED (confirm when files are available)
#   1. Bottom grid (bT, bO2, HLD, h) is one grid: 176 x 364 (xi x eta)
#   2. SST grid (176 x 536) contains that grid as an eta sub-window, same xi.
#      The offset is found automatically in Part 2 and must be ~0 coord diff.
#   3. HLD files exist for every model/year, named
#      nep_O2_zeta_<tag>_monavg_<YYYY>_HLD.rds  (tags: hindcast, gfld, ukesm, ipsl)
#   4. Every file has 12 months/year on a standard calendar
#   5. Existing SMHW_results_v2 / BMHW_results_v2 folders were made by the earlier
#      scripts (no merge, min duration 1) and still contain events_ts + anomaly_ts.
#      Their saved results are REUSED (skipped) unless overwrite = TRUE.
#      BMHW there has no depth mask; the 1000 m mask is applied in Part 4.
#      Copy hindcast_bT_climatology.rds -> hindcast_climatology.rds in BMHW_results_v2.
#
# RUNTIME / MEMORY (approx, per variable)
#   - Full SST record (1995-2100) = 536 x 176 x 1272 doubles ~ 1 GB per array,
#     with 4-5 copies alive at once. Use a machine with >= 32 GB RAM.
#   - Each detect_extreme() call ~ 15-20 min. 10 calls per variable.
# ══════════════════════════════════════════════════════════════════════════════

library(ncdf4)
library(matrixStats)
library(ggplot2)
library(sf)
library(rnaturalearth)

# ══════════════════════════════════════════════════════════════════════════════
# PART 0: EDIT THIS SECTION ---------------------------------
# ══════════════════════════════════════════════════════════════════════════════

sst_folder <- ""   # SST + bT .nc files
o2_folder  <- ""          # raw O2 .nc files
hld_folder <- file.path(o2_folder, "")                 # *_HLD.rds files

models <- c("gfdl", "ukesm", "ipsl")

present_date <- as.POSIXct("2021-01-01", tz = "UTC")  # historical < present <= projection
period_bounds <- list(                                  # projection sub-periods (early, mid, late)
  early = c(as.POSIXct("2021-01-01", tz = "UTC"), as.POSIXct("2051-01-01", tz = "UTC")),
  mid   = c(as.POSIXct("2051-01-01", tz = "UTC"), as.POSIXct("2076-01-01", tz = "UTC")),
  late  = c(as.POSIXct("2076-01-01", tz = "UTC"), as.POSIXct("2101-01-01", tz = "UTC"))
)

depth_cutoff   <- 1000    # BMHW mask: bottom depth < 1000 m (Freeman)
window_years_n <- 30      # moving baseline window width (years)
overwrite      <- FALSE   # FALSE = skip any result that already exists on disk

# Per-variable settings. Folder names match the existing result folders.
# model file tags differ by variable (SST "GFDL", bT "gfdl", HLD "gfld").
cfg <- list(
  smhw = list(tag = "smhw", label = "SMHW", direction = "high", percentile = 0.90,
              folder = sst_folder, out = file.path(sst_folder, "SMHW_results_v2"),
              hind   = "^sst_HINDCAST.*\\.nc$",
              models = c(gfdl = "^sst_GFDL.*\\.nc$", ukesm = "^sst_UKESM.*\\.nc$",
                         ipsl = "^sst_IPSL.*\\.nc$")),
  bmhw = list(tag = "bmhw", label = "BMHW", direction = "high", percentile = 0.90,
              folder = sst_folder, out = file.path(sst_folder, "BMHW_results_v2"),
              hind   = "^bT_atl_hind_monavg_.*\\.nc$",
              models = c(gfdl = "^bT_atl_gfdl_monavg_.*\\.nc$", ukesm = "^bT_atl_ukesm_monavg_.*\\.nc$",
                         ipsl = "^bT_atl_ipsl_monavg_.*\\.nc$")),
  shx  = list(tag = "shx",  label = "SHX",  direction = "low",  percentile = 0.10,
              folder = hld_folder, out = file.path(sst_folder, "SHX_results_v2"),
              hind   = "^nep_O2_zeta_hindcast_monavg_[0-9]{4}_HLD\\.rds$",
              models = c(gfdl = "^nep_O2_zeta_gfld_monavg_[0-9]{4}_HLD\\.rds$",
                         ukesm = "^nep_O2_zeta_ukesm_monavg_[0-9]{4}_HLD\\.rds$",
                         ipsl = "^nep_O2_zeta_ipsl_monavg_[0-9]{4}_HLD\\.rds$"))
)
for (cv in cfg) if (!dir.exists(cv$out)) dir.create(cv$out, recursive = TRUE)

compound_defs <- list(
  smhw_bmhw = c("smhw", "bmhw"),
  smhw_shx  = c("smhw", "shx"),
  bmhw_shx  = c("bmhw", "shx"),
  triple    = c("smhw", "bmhw", "shx")
)
compound_dir <- file.path(sst_folder, "Compound_results_v2")
if (!dir.exists(compound_dir)) dir.create(compound_dir, recursive = TRUE)

# ══════════════════════════════════════════════════════════════════════════════
# PART 1: Functions ----------------------------------------------------
# All arrays are (eta, xi, time). NetCDF reads come in (xi, eta, time) and are
# permuted on load. Do not mix the two orientations.
# ══════════════════════════════════════════════════════════════════════════════

## Time parsing (ROMS: seconds since 1900; dimension is "time" in SST files,
## "ocean_time" in bT / O2 files) ---------------------------------------------
get_roms_time <- function(file) {
  nc <- nc_open(file); on.exit(nc_close(nc))
  tvar <- if ("ocean_time" %in% c(names(nc$var), names(nc$dim))) "ocean_time" else "time"
  raw <- as.numeric(ncvar_get(nc, tvar))
  units <- ncatt_get(nc, tvar, "units")$value
  fac <- switch(tolower(substr(units, 1, 4)),
                "mill" = 86400e3, "seco" = 86400, "minu" = 1440,
                "hour" = 24, "days" = 1, stop("unrecognized units: ", units))
  tsince <- trimws(substr(units, regexpr("since", units) + 5, nchar(units)))
  tsince <- gsub("UTC|Z", "", tsince); tsince <- gsub("T", " ", tsince)
  as.POSIXct(trimws(tsince), tz = "UTC") + (raw / fac) * 86400
}

## Threshold: seasonally-varying percentile, 3-month window pooled over years --
compute_threshold_matrix <- function(ts_mat, months, percentile = 0.90, window = 1) {
  thresh_mat <- matrix(NA_real_, nrow(ts_mat), 12)
  for (m in 1:12) {
    window_months <- ((m - 1 - window):(m - 1 + window)) %% 12 + 1
    idx <- which(months %in% window_months)
    thresh_mat[, m] <- rowQuantiles(ts_mat[, idx, drop = FALSE], probs = percentile, na.rm = TRUE)
  }
  thresh_mat
}

## Monthly climatology (mean, sd) for z-score intensity. Returns two [cells x 12]
compute_climatology_matrix <- function(ts_mat, months) {
  mean_mat <- matrix(NA_real_, nrow(ts_mat), 12); sd_mat <- mean_mat
  for (m in 1:12) {
    idx <- which(months == m)
    mean_mat[, m] <- rowMeans2(ts_mat[, idx, drop = FALSE], na.rm = TRUE)
    sd_mat[, m]   <- rowSds(ts_mat[, idx, drop = FALSE], na.rm = TRUE)
  }
  list(mean = mean_mat, sd = sd_mat)
}

## Event statistics for ONE cell: events = runs of consecutive 1s -------------
## Returns n events, mean duration (months), mean intensity (NA if no events)
event_stats <- function(ev, an) {
  r <- rle(as.integer(ev))
  k <- which(r$values == 1L)
  if (length(k) == 0) return(c(n = 0, dur = NA_real_, int = NA_real_))
  ends <- cumsum(r$lengths); starts <- ends - r$lengths + 1
  ints <- vapply(k, function(q) mean(an[starts[q]:ends[q]], na.rm = TRUE), numeric(1))
  c(n = length(k), dur = mean(r$lengths[k]), int = mean(ints))
}

fraction_over_time <- function(events_array, mask) {
  apply(events_array, 3, function(x) mean(x[mask] == 1, na.rm = TRUE))
}

## Core detector (one function for all 3 variables) ---------------------------
#   x_arr       : (eta, xi, time) data. SHX: HLD_for_SHX (undefined HLD already
#                 replaced by bottom depth)
#   valid_arr   : optional logical (eta, xi, time). SHX: TRUE only where a
#                 hypoxic crossing exists, a fully oxygenated column is never SHX
#   direction   : "high" (x > thresh) or "low" (x < thresh; intensity sign flipped)
#   threshold_mode:
#       "own"           threshold + climatology from this array's own period
#       "external"      threshold supplied (hindcast) -> fixed baseline
#       "moving_window" per-year centered window from source_arr/source_time
#   intensity_clim : list(mean, sd) each (eta, xi, 12); if given, z-scores are
#                    relative to it (hindcast climatology for all projections)
detect_extreme <- function(x_arr, time_vec, ocean_mask, valid_arr = NULL,
                           direction = c("high", "low"),
                           threshold_mode = c("own", "external", "moving_window"),
                           external_thresh = NULL, intensity_clim = NULL,
                           source_arr = NULL, source_time = NULL,
                           window_years_n = 30, percentile = 0.90, window = 1) {
  direction <- match.arg(direction); threshold_mode <- match.arg(threshold_mode)
  n_eta <- dim(x_arr)[1]; n_xi <- dim(x_arr)[2]; n_t <- dim(x_arr)[3]
  months <- as.integer(format(time_vec, "%m")); years <- as.integer(format(time_vec, "%Y"))
  n_months <- n_t
  sign_flip <- if (direction == "low") -1 else 1
  half_before <- floor((window_years_n - 1) / 2); half_after <- ceiling((window_years_n - 1) / 2)
  
  if (threshold_mode == "moving_window") {
    stopifnot(!is.null(source_arr), !is.null(source_time))
    years_src <- as.integer(format(source_time, "%Y")); months_src <- as.integer(format(source_time, "%m"))
  }
  
  out_n <- matrix(NA_real_, n_eta, n_xi); out_freq <- out_n; out_dur <- out_n; out_int <- out_n
  out_ev <- array(NA_integer_, dim = c(n_eta, n_xi, n_t))
  out_an <- array(NA_real_, dim = c(n_eta, n_xi, n_t))
  out_thresh <- if (threshold_mode == "moving_window") NULL else array(NA_real_, c(n_eta, n_xi, 12))
  out_clim <- if (is.null(intensity_clim)) list(mean = array(NA_real_, c(n_eta, n_xi, 12)),
                                                sd   = array(NA_real_, c(n_eta, n_xi, 12))) else NULL
  t0 <- Sys.time()
  
  for (j in seq_len(n_eta)) {
    if (j %% 50 == 0) cat("Row", j, "of", n_eta, "| Elapsed:",
                          round(difftime(Sys.time(), t0, units = "mins"), 1), "mins\n")
    if (!any(ocean_mask[j, ], na.rm = TRUE)) next
    x_row <- x_arr[j, , ]
    
    ### Step 1: threshold time series for this row [xi x time] ---------------
    if (threshold_mode == "own") {
      th <- compute_threshold_matrix(x_row, months, percentile, window)
      out_thresh[j, , ] <- th; thr_row <- th[, months]
    } else if (threshold_mode == "external") {
      th <- external_thresh[j, , ]
      out_thresh[j, , ] <- th; thr_row <- th[, months]
    } else {
      src_row <- source_arr[j, , ]
      thr_row <- matrix(NA_real_, n_xi, n_t)
      for (y in sort(unique(years))) {
        idx_w <- which(years_src %in% (y - half_before):(y + half_after))
        idx_t <- which(years == y)
        if (length(idx_w) == 0 || length(idx_t) == 0) next
        th <- compute_threshold_matrix(src_row[, idx_w, drop = FALSE], months_src[idx_w], percentile, window)
        thr_row[, idx_t] <- th[, months[idx_t]]
      }
    }
    
    ### Step 2: flag exceedances (no merging, min duration 1) -----------------
    exc <- if (direction == "high") x_row > thr_row else x_row < thr_row
    exc[is.na(exc)] <- FALSE
    if (!is.null(valid_arr)) exc <- exc & valid_arr[j, , ]
    exc[!ocean_mask[j, ], ] <- FALSE
    ev_row <- exc * 1L
    
    ### Step 3: z-score anomaly (own or hindcast climatology), sign-flipped for low
    if (is.null(intensity_clim)) {
      cl <- compute_climatology_matrix(x_row, months)
      out_clim$mean[j, , ] <- cl$mean; out_clim$sd[j, , ] <- cl$sd
      an_row <- sign_flip * (x_row - cl$mean[, months]) / cl$sd[, months]
    } else {
      an_row <- sign_flip * (x_row - intensity_clim$mean[j, , ][, months]) / intensity_clim$sd[j, , ][, months]
    }
    out_an[j, , ] <- an_row
    out_ev[j, , ] <- ev_row
    
    ### Step 4: per-cell event statistics ------------------------------------
    for (i in which(ocean_mask[j, ])) {
      s <- if (any(ev_row[i, ] == 1L)) event_stats(ev_row[i, ], an_row[i, ]) else c(n = 0, dur = NA, int = NA)
      out_n[j, i] <- s["n"]; out_dur[j, i] <- s["dur"]; out_int[j, i] <- s["int"]
      out_freq[j, i] <- s["n"] / (n_months / 12)
    }
  }
  cat("Done:", round(difftime(Sys.time(), t0, units = "mins"), 1), "mins\n")
  
  list(n_events = out_n, freq = out_freq, mean_duration = out_dur, mean_intensity = out_int,
       events_ts = out_ev, anomaly_ts = out_an, thresh = out_thresh, clim = out_clim,
       frac_ts = fraction_over_time(out_ev, ocean_mask), time = time_vec, n_months = n_months,
       threshold_mode = threshold_mode, direction = direction)
}

## Re-derive stats for a sub-period from saved events_ts + anomaly_ts ----------
## (events spanning a boundary are split, one piece per period)
period_stats <- function(events_ts, anomaly_ts, time_vec, ocean_mask, start_date, end_date) {
  keep <- time_vec >= start_date & time_vec < end_date
  ev <- events_ts[, , keep, drop = FALSE]; an <- anomaly_ts[, , keep, drop = FALSE]
  n_months <- sum(keep)
  n <- matrix(NA_real_, dim(ev)[1], dim(ev)[2]); fr <- n; du <- n; it <- n
  for (j in seq_len(dim(ev)[1])) {
    if (!any(ocean_mask[j, ], na.rm = TRUE)) next
    for (i in which(ocean_mask[j, ])) {
      e <- ev[j, i, ]; e[is.na(e)] <- 0L
      s <- if (any(e == 1L)) event_stats(e, an[j, i, ]) else c(n = 0, dur = NA, int = NA)
      n[j, i] <- s["n"]; du[j, i] <- s["dur"]; it[j, i] <- s["int"]; fr[j, i] <- s["n"] / (n_months / 12)
    }
  }
  list(n_events = n, freq = fr, mean_duration = du, mean_intensity = it,
       n_months = n_months, start_date = start_date, end_date = end_date)
}

# ══════════════════════════════════════════════════════════════════════════════
# PART 2: Loaders, grid alignment, file checks ---------------------------------
# ══════════════════════════════════════════════════════════════════════════════

## yearly slices -> one (eta, xi, time) stack --------------------
stack_slices <- function(slices) {
  time_vec <- do.call(c, lapply(slices, `[[`, "time"))
  stopifnot(!is.unsorted(time_vec))   # files must be in chronological order
  d <- dim(slices[[1]]$x)
  x <- array(NA_real_, c(d[1], d[2], length(time_vec)))
  has_valid <- !is.null(slices[[1]]$valid)
  v <- if (has_valid) array(FALSE, c(d[1], d[2], length(time_vec))) else NULL
  g <- 0
  for (s in slices) {
    nt <- dim(s$x)[3]
    x[, , (g + 1):(g + nt)] <- s$x
    if (has_valid) v[, , (g + 1):(g + nt)] <- s$valid
    g <- g + nt
  }
  list(x = x, valid = v, time = time_vec)
}

## Bottom-grid depth (h) comes from the first HLD file (same grid as bT/bO2) ---
first_hld <- readRDS(sort(list.files(hld_folder, pattern = "_HLD\\.rds$", full.names = TRUE))[1])
bottom_h   <- first_hld$depth                 # (eta, xi) meters
bottom_lon <- first_hld$lon; bottom_lat <- first_hld$lat
rm(first_hld); gc()

load_stack <- function(v, files) {
  cat("Loading", length(files), "files for", v, "\n")
  slices <- vector("list", length(files))
  if (v == "smhw") {
    nc1 <- nc_open(files[1])
    lon <- t(ncvar_get(nc1, "longitude")); lat <- t(ncvar_get(nc1, "latitude"))
    mask <- t(ncvar_get(nc1, "mask")) == 1
    nc_close(nc1)
    for (f in seq_along(files)) {
      nc <- nc_open(files[f]); raw <- ncvar_get(nc, "sst"); nc_close(nc)
      slices[[f]] <- list(x = aperm(raw, c(2, 1, 3)), time = get_roms_time(files[f]))
    }
    st <- stack_slices(slices); st$lon <- lon; st$lat <- lat; st$mask <- mask
  } else if (v == "bmhw") {
    nc1 <- nc_open(files[1])
    lon <- t(ncvar_get(nc1, "lon_rho")); lat <- t(ncvar_get(nc1, "lat_rho"))
    nc_close(nc1)
    for (f in seq_along(files)) {
      nc <- nc_open(files[f]); raw <- drop(ncvar_get(nc, "temp")); nc_close(nc)  # s_rho singleton
      slices[[f]] <- list(x = aperm(raw, c(2, 1, 3)), time = get_roms_time(files[f]))
    }
    st <- stack_slices(slices); st$lon <- lon; st$lat <- lat
    
    # ocean = valid at any timestep (land is fill value -> NA); BMHW only where h < 1000 m
    st$mask <- apply(!is.na(st$x), c(1, 2), any) & (bottom_h < depth_cutoff)
  } else if (v == "shx") {
    for (f in seq_along(files)) {
      z <- readRDS(files[f])
      orig_nc <- file.path(o2_folder, sub("_HLD\\.rds$", ".nc", basename(files[f])))
      slices[[f]] <- list(x = z$HLD_for_SHX, valid = z$valid_extreme, time = get_roms_time(orig_nc))
      if (f == 1) { lon <- z$lon; lat <- z$lat; mask <- z$mask == 1 }
    }
    st <- stack_slices(slices); st$lon <- lon; st$lat <- lat; st$mask <- mask
  }
  st
}

split_by_present <- function(st, present = present_date) {
  h <- st$time < present; p <- !h
  mk <- function(idx) list(x = st$x[, , idx, drop = FALSE],
                           valid = if (is.null(st$valid)) NULL else st$valid[, , idx, drop = FALSE],
                           time = st$time[idx], lon = st$lon, lat = st$lat, mask = st$mask)
  list(hist = mk(h), proj = mk(p))
}

get_files <- function(cv, pattern) sort(list.files(cv$folder, pattern = pattern, full.names = TRUE, ignore.case = TRUE))

## Step 1: file availability check  -----------------
check_files <- function() {
  for (v in names(cfg)) {
    cv <- cfg[[v]]
    pats <- c(hindcast = cv$hind, cv$models)
    for (nm in names(pats)) {
      f <- get_files(cv, pats[[nm]])
      yrs <- as.integer(regmatches(basename(f), regexpr("[0-9]{4}", basename(f))))
      cat(sprintf("%-5s %-9s files: %3d  years: %s\n", cv$label, nm, length(f),
                  if (length(yrs)) paste(range(yrs), collapse = "-") else "NONE  <-- CHECK PATTERN"))
      if (length(yrs) && any(diff(sort(yrs)) != 1)) cat("   MISSING YEARS:", setdiff(min(yrs):max(yrs), yrs), "\n")
    }
  }
}

## Step 2: grid alignment (SST grid vs bottom grid) ---------------------------
## Slides the bottom grid along the SST eta axis (xi assumed aligned, both 176)
## and returns the eta offset. Stops if coordinates don't match.
find_eta_offset <- function() {
  f <- get_files(cfg$smhw, cfg$smhw$models[["gfdl"]])[1]
  nc <- nc_open(f); sl <- t(ncvar_get(nc, "longitude")); sa <- t(ncvar_get(nc, "latitude")); nc_close(nc)
  stopifnot(ncol(sl) == ncol(bottom_lon))
  nb <- nrow(bottom_lon); best <- c(Inf, NA)
  for (o in 0:(nrow(sl) - nb)) {
    d <- max(abs(sl[o + 1:nb, ] - bottom_lon), abs(sa[o + 1:nb, ] - bottom_lat), na.rm = TRUE)
    if (d < best[1]) best <- c(d, o)
  }
  cat("Best eta offset:", best[2], "| max coord diff (deg):", signif(best[1], 3), "\n")
  if (best[1] > 1e-3) stop("SST and bottom grids do not align as a sub-window — ",
                           "use nearest-neighbor mapping instead of an index offset")
  as.integer(best[2])
}

## Step 3: calendar check (12 distinct months per year, no gaps/duplicates) ----
check_time <- function(time_vec, label = "") {
  ym <- format(time_vec, "%Y-%m")
  ok <- !anyDuplicated(ym) && all(table(format(time_vec, "%Y")) == 12)
  cat(label, "calendar OK (12 months/yr, no duplicates):", ok, "\n")
  if (!ok) warning(label, ": calendar problem — compounds are joined on year-month keys")
}

# ══════════════════════════════════════════════════════════════════════════════
# PART 3: Single extremes — hindcast, historical, fixed, moving ------------------
# Output per variable (folder cfg$out), same naming as the existing SMHW/BMHW runs:
#   <tag>_hindcast.rds                 list(result, lon, lat, mask)
#   hindcast_climatology.rds           list(mean, sd)  (eta, xi, 12)
#   <tag>_<model>_historical.rds
#   <tag>_<model>_projection_fixed.rds
#   <tag>_<model>_projection_moving.rds
#   <tag>_<model>_period_splits.rds    list(fixed_early ... moving_late)
# ══════════════════════════════════════════════════════════════════════════════

run_variable <- function(v) {
  cv <- cfg[[v]]
  p <- function(name) file.path(cv$out, name)
  save_run <- function(res, st, name) saveRDS(list(result = res, lon = st$lon, lat = st$lat, mask = st$mask), p(name))
  
  ## Step 1: HINDCAST (own threshold) + its climatology -------------------------
  if (file.exists(p(paste0(cv$tag, "_hindcast.rds"))) && file.exists(p("hindcast_climatology.rds")) && !overwrite) {
    cat(cv$label, "hindcast exists — loading threshold + climatology\n")
    hind_thresh <- readRDS(p(paste0(cv$tag, "_hindcast.rds")))$result$thresh
    hind_clim   <- readRDS(p("hindcast_climatology.rds"))
  } else {
    st <- load_stack(v, get_files(cv, cv$hind)); check_time(st$time, paste(cv$label, "hindcast"))
    res <- detect_extreme(st$x, st$time, st$mask, st$valid, cv$direction, "own", percentile = cv$percentile)
    save_run(res, st, paste0(cv$tag, "_hindcast.rds"))
    saveRDS(res$clim, p("hindcast_climatology.rds"))
    hind_thresh <- res$thresh; hind_clim <- res$clim
    rm(st, res); gc()
  }
  
  ## Step 2: each model — historical, fixed, moving, period splits --------------
  for (model_name in names(cv$models)) {
    paths <- c(hist = p(sprintf("%s_%s_historical.rds", cv$tag, model_name)),
               fixed = p(sprintf("%s_%s_projection_fixed.rds", cv$tag, model_name)),
               moving = p(sprintf("%s_%s_projection_moving.rds", cv$tag, model_name)),
               splits = p(sprintf("%s_%s_period_splits.rds", cv$tag, model_name)))
    if (all(file.exists(paths)) && !overwrite) { cat(cv$label, model_name, "complete — skipping\n"); next }
    files <- get_files(cv, cv$models[[model_name]])
    if (length(files) == 0) { cat("No files for", cv$label, model_name, "— skipping\n"); next }
    cat("\n=====", cv$label, toupper(model_name), "(", length(files), "files ) =====\n")
    
    st <- load_stack(v, files); check_time(st$time, paste(cv$label, model_name))
    sp <- split_by_present(st)
    
    # historical: own threshold, own climatology
    if (overwrite || !file.exists(paths["hist"])) {
      res <- detect_extreme(sp$hist$x, sp$hist$time, sp$hist$mask, sp$hist$valid, cv$direction, "own",
                            percentile = cv$percentile)
      save_run(res, st, basename(paths["hist"])); rm(res); gc()
    }
    # fixed baseline: hindcast threshold + hindcast intensity reference
    if (overwrite || !file.exists(paths["fixed"])) {
      res <- detect_extreme(sp$proj$x, sp$proj$time, sp$proj$mask, sp$proj$valid, cv$direction, "external",
                            external_thresh = hind_thresh, intensity_clim = hind_clim, percentile = cv$percentile)
      save_run(res, st, basename(paths["fixed"])); rm(res); gc()
    }
    # moving baseline: per-year 30-yr centered window from the FULL model record
    if (overwrite || !file.exists(paths["moving"])) {
      res <- detect_extreme(sp$proj$x, sp$proj$time, sp$proj$mask, sp$proj$valid, cv$direction, "moving_window",
                            intensity_clim = hind_clim, source_arr = st$x, source_time = st$time,
                            window_years_n = window_years_n, percentile = cv$percentile)
      save_run(res, st, basename(paths["moving"])); rm(res); gc()
    }
    
    # century sub-periods for fixed + moving
    splits <- list()
    for (baseline in c("fixed", "moving")) {
      r <- readRDS(paths[baseline])$result
      for (pn in names(period_bounds))
        splits[[paste(baseline, pn, sep = "_")]] <-
          period_stats(r$events_ts, r$anomaly_ts, r$time, st$mask, period_bounds[[pn]][1], period_bounds[[pn]][2])
      rm(r); gc()
    }
    saveRDS(splits, paths["splits"])
    rm(st, sp); gc()
  }
}

# ══════════════════════════════════════════════════════════════════════════════
# PART 4: Compound extremes -----------------------------------------------------
# All compounds are computed on the BOTTOM grid (176 x 364): SST is cropped by
# the eta offset from Part 2. Domain for each compound = intersection of the
# masks of its member variables, plus h < 1000 m whenever BMHW is a member:
#     SMHW x SHX   : ocean (SST mask & HLD mask)
#     SMHW x BMHW  : ocean & h < 1000
#     BMHW x SHX   : ocean & h < 1000
#     Triple       : ocean & h < 1000
# Time axes are joined on a year-month key. Fixed is paired with fixed, moving with moving.
# Compound intensity = product of member z-scores, standardized per cell over
# the whole run (so periods stay comparable).
# ══════════════════════════════════════════════════════════════════════════════

run_file <- function(v, model, run) {
  nm <- if (run == "hindcast") sprintf("%s_hindcast.rds", cfg[[v]]$tag)
  else sprintf("%s_%s_%s.rds", cfg[[v]]$tag, model, run)
  file.path(cfg[[v]]$out, nm)
}

## Load a saved single-extreme run on the bottom grid -------------------------
load_run_bottom <- function(v, model, run, eta_off) {
  o <- readRDS(run_file(v, model, run)); r <- o$result
  eta_idx <- if (v == "smhw") eta_off + seq_len(nrow(bottom_lon)) else seq_len(nrow(bottom_lon))
  list(ev = r$events_ts[eta_idx, , , drop = FALSE], an = r$anomaly_ts[eta_idx, , , drop = FALSE],
       mask = o$mask[eta_idx, , drop = FALSE] & !(v == "bmhw" & bottom_h >= depth_cutoff),
       time = r$time)
}

compute_compound <- function(parts, domain, time_vec, periods) {
  n_eta <- dim(domain)[1]; n_xi <- dim(domain)[2]; n_t <- length(time_vec)
  blank <- function() list(n_events = matrix(NA_real_, n_eta, n_xi), freq = matrix(NA_real_, n_eta, n_xi),
                           mean_duration = matrix(NA_real_, n_eta, n_xi), mean_intensity = matrix(NA_real_, n_eta, n_xi))
  stats <- lapply(periods, function(pb) blank())
  keeps <- lapply(periods, function(pb) which(time_vec >= pb[1] & time_vec < pb[2]))
  frac_sum <- numeric(n_t)
  
  for (j in seq_len(n_eta)) {
    if (!any(domain[j, ])) next
    ev <- Reduce(`*`, lapply(parts, function(q) q$ev[j, , ]))         
    ev[is.na(ev)] <- 0L; ev[!domain[j, ], ] <- 0L
    frac_sum <- frac_sum + colSums(ev[domain[j, ], , drop = FALSE])
    
    # raw intensity = product of member z-scores, standardized per cell
    cells <- which(domain[j, ])
    an <- Reduce(`*`, lapply(parts, function(q) q$an[j, , ]))
    z <- (an - rowMeans2(an, na.rm = TRUE)) / rowSds(an, na.rm = TRUE)
    
    for (pn in names(periods)) {
      k <- keeps[[pn]]; nm <- length(k)
      for (i in cells) {
        s <- if (any(ev[i, k] == 1L)) event_stats(ev[i, k], z[i, k]) else c(n = 0, dur = NA, int = NA)
        stats[[pn]]$n_events[j, i] <- s["n"]; stats[[pn]]$mean_duration[j, i] <- s["dur"]
        stats[[pn]]$mean_intensity[j, i] <- s["int"]; stats[[pn]]$freq[j, i] <- s["n"] / (nm / 12)
      }
    }
  }
  list(stats = stats, frac_ts = frac_sum / sum(domain), time = time_vec)
}

run_compounds <- function(eta_off) {
  all_periods <- list(all = c(as.POSIXct("1900-01-01", tz = "UTC"), as.POSIXct("2200-01-01", tz = "UTC")))
  run_types <- list(hindcast = all_periods, historical = all_periods,
                    projection_fixed = period_bounds, projection_moving = period_bounds)
  
  for (cname in names(compound_defs)) {
    vars <- compound_defs[[cname]]
    for (model_name in c("hindcast", models)) {
      for (run in names(run_types)) {
        if ((model_name == "hindcast") != (run == "hindcast")) next
        out_path <- file.path(compound_dir, sprintf("%s_%s_%s.rds", cname, model_name, run))
        if (file.exists(out_path) && !overwrite) next
        cat("Compound", cname, model_name, run, "\n")
        
        parts <- lapply(vars, function(v) load_run_bottom(v, model_name, run, eta_off))
        
        # time alignment on year-month key
        keys <- lapply(parts, function(q) format(q$time, "%Y-%m"))
        common <- Reduce(intersect, keys)
        if (length(common) == 0) { cat("  no common months — skipping\n"); next }
        for (k in seq_along(parts)) {
          idx <- match(common, keys[[k]])
          parts[[k]]$ev <- parts[[k]]$ev[, , idx, drop = FALSE]
          parts[[k]]$an <- parts[[k]]$an[, , idx, drop = FALSE]
        }
        time_common <- parts[[1]]$time[match(common, keys[[1]])]
        domain <- Reduce(`&`, lapply(parts, `[[`, "mask"))
        
        res <- compute_compound(parts, domain, time_common, run_types[[run]])
        res$lon <- bottom_lon; res$lat <- bottom_lat; res$domain <- domain; res$vars <- vars
        saveRDS(res, out_path)
        rm(parts, res); gc()
      }
    }
  }
}

# ══════════════════════════════════════════════════════════════════════════════
# PART 5: QC, summary table, basic visuals ------------------------------------
# ══════════════════════════════════════════════════════════════════════════════

## Stats accessor: "all" for hindcast/historical, else a period split ----------
get_single_stats <- function(v, model, run, period = "all") {
  o <- readRDS(run_file(v, model, run))
  if (period == "all") return(c(o$result[c("n_events", "freq", "mean_duration", "mean_intensity")],
                                list(mask = o$mask, lon = o$lon, lat = o$lat)))
  sp <- readRDS(file.path(cfg[[v]]$out, sprintf("%s_%s_period_splits.rds", cfg[[v]]$tag, model)))
  key <- paste(sub("projection_", "", run), period, sep = "_")
  c(sp[[key]], list(mask = o$mask, lon = o$lon, lat = o$lat))
}

## Summary table: domain-mean freq / duration / intensity per extreme ---------
summarize_all <- function() {
  rows <- list()
  add <- function(label, model, run, period, s, mask) {
    rows[[length(rows) + 1]] <<- data.frame(extreme = label, model = model, run = run, period = period,
                                            mean_freq = mean(s$freq[mask], na.rm = TRUE),
                                            mean_duration = mean(s$mean_duration[mask], na.rm = TRUE),
                                            mean_intensity = mean(s$mean_intensity[mask], na.rm = TRUE))
  }
  for (model_name in c("hindcast", models)) {
    runs <- if (model_name == "hindcast") "hindcast" else c("historical", "projection_fixed", "projection_moving")
    for (run in runs) for (period in if (grepl("projection", run)) names(period_bounds) else "all") {
      for (v in names(cfg)) {
        f <- run_file(v, model_name, run); if (!file.exists(f)) next
        s <- get_single_stats(v, model_name, run, period)
        add(cfg[[v]]$label, model_name, run, period, s, s$mask)
      }
      for (cname in names(compound_defs)) {
        f <- file.path(compound_dir, sprintf("%s_%s_%s.rds", cname, model_name, run)); if (!file.exists(f)) next
        o <- readRDS(f); add(cname, model_name, run, period, o$stats[[period]], o$domain)
      }
    }
  }
  do.call(rbind, rows)
}

## QC: compound can never occupy more of its domain than its rarest member ----
## (checked on domain-fraction time series, per run)
qc_compound_vs_single <- function(model_name = "gfdl", run = "historical") {
  for (cname in names(compound_defs)) {
    o <- readRDS(file.path(compound_dir, sprintf("%s_%s_%s.rds", cname, model_name, run)))
    cat(cname, "max % domain in compound:", round(100 * max(o$frac_ts), 2), "\n")
  }
  t <- readRDS(file.path(compound_dir, sprintf("triple_%s_%s.rds", model_name, run)))$frac_ts
  d <- readRDS(file.path(compound_dir, sprintf("smhw_bmhw_%s_%s.rds", model_name, run)))$frac_ts
  cat("Triple <= SMHWxBMHW at every month (same domain):", all(t <= d + 1e-9), "\n")
}

## Map: point-based (safe for curvilinear ROMS grid) ---------------------------
land <- ne_countries(scale = "medium", returnclass = "sf")

plot_map <- function(mat, mask, lon, lat, title, legend_label,
                     colors = c("white", "#fc9272", "#de2d26", "#67000d"), point_size = 0.7) {
  df <- data.frame(lon = lon[mask], lat = lat[mask], value = mat[mask])
  df <- df[!is.na(df$value), ]          # no-event cells (NA) are left blank
  ggplot() +
    geom_point(data = df, aes(lon, lat, color = value), shape = 15, size = point_size) +
    geom_sf(data = land, fill = "grey70", color = "black", linewidth = 0.3) +
    scale_color_gradientn(colours = colors, name = legend_label) +
    coord_sf(xlim = range(lon, na.rm = TRUE), ylim = range(lat, na.rm = TRUE), expand = FALSE) +
    labs(title = title, x = "Longitude", y = "Latitude") + theme_light()
}

ramps <- list(smhw = c("white", "#fee5d9", "#fcae91", "#fb6a4a", "#a50f15"),
              bmhw = c("white", "#9ecae1", "#3182bd", "#08306b"),
              shx  = c("white", "#fff2b2", "#fed976", "#d4a017", "#7a5c00"),
              compound = c("white", "#dadaeb", "#9e9ac8", "#6a51a3", "#3f007d"))

## Freq / duration / intensity maps for one single extreme ---------------------
plot_single <- function(v, model, run, period = "all") {
  s <- get_single_stats(v, model, run, period)
  ttl <- paste(cfg[[v]]$label, toupper(model), run, period)
  list(freq = plot_map(s$freq, s$mask, s$lon, s$lat, paste(ttl, "Frequency"), "Events/yr", ramps[[v]]),
       dur  = plot_map(s$mean_duration, s$mask, s$lon, s$lat, paste(ttl, "Duration"), "Months", ramps[[v]]),
       int  = plot_map(s$mean_intensity, s$mask, s$lon, s$lat, paste(ttl, "Intensity"), "Z-score", ramps[[v]]))
}

## Freq / duration / intensity maps for one compound ---------------------------
plot_compound <- function(cname, model, run, period = "all") {
  o <- readRDS(file.path(compound_dir, sprintf("%s_%s_%s.rds", cname, model, run)))
  s <- o$stats[[period]]; ttl <- paste(cname, toupper(model), run, period)
  list(freq = plot_map(s$freq, o$domain, o$lon, o$lat, paste(ttl, "Frequency"), "Events/yr", ramps$compound),
       dur  = plot_map(s$mean_duration, o$domain, o$lon, o$lat, paste(ttl, "Duration"), "Months", ramps$compound),
       int  = plot_map(s$mean_intensity, o$domain, o$lon, o$lat, paste(ttl, "Intensity"), "Z-score", ramps$compound))
}

## Spatial extent over time: % of domain in each extreme / compound ------------
plot_extent <- function(model, run) {
  rows <- list()
  for (v in names(cfg)) {
    r <- readRDS(run_file(v, model, run))$result
    rows[[length(rows) + 1]] <- data.frame(time = as.Date(r$time), pct = 100 * r$frac_ts, extreme = cfg[[v]]$label)
  }
  for (cname in names(compound_defs)) {
    o <- readRDS(file.path(compound_dir, sprintf("%s_%s_%s.rds", cname, model, run)))
    rows[[length(rows) + 1]] <- data.frame(time = as.Date(o$time), pct = 100 * o$frac_ts, extreme = cname)
  }
  ggplot(do.call(rbind, rows), aes(time, pct)) + geom_line(linewidth = 0.5) +
    facet_wrap(~extreme, ncol = 1, scales = "free_y") +
    labs(title = paste("Spatial extent |", toupper(model), run), y = "% of domain", x = NULL) + theme_light()
}

# ══════════════════════════════════════════════════════════════════════════════
# RUN ORDER ---------------------------------------------------------------------
# ══════════════════════════════════════════════════════════════════════════════
# 
# ## Step 1: confirm every file / year range is present
# check_files()
# 
# ## Step 2: grid alignment (must print ~0 coord diff)
# eta_off <- find_eta_offset()
# 
# ## Step 3: single extremes (skips anything already on disk; overwrite = TRUE to redo)
# for (v in c("smhw", "bmhw", "shx")) run_variable(v)
# 
# ## Step 4: compounds (fast — logical ANDs on saved event arrays)
# run_compounds(eta_off)
# 
# ## Step 5: QC + summary
# qc_compound_vs_single("gfdl", "historical")
# summary_table <- summarize_all()
# print(summary_table)
# write.csv(summary_table, file.path(compound_dir, "summary_table.csv"), row.names = FALSE)
# 
# ## Step 6: basic visuals (examples — change model / run / period)
# print(plot_single("smhw", "gfdl", "projection_fixed", "late")$freq)
# print(plot_single("bmhw", "gfdl", "projection_moving", "mid")$int)
# print(plot_single("shx",  "ukesm", "historical")$dur)
# print(plot_compound("triple", "gfdl", "projection_fixed", "late")$freq)
# print(plot_compound("bmhw_shx", "ipsl", "projection_moving", "early")$int)
# print(plot_extent("gfdl", "historical"))
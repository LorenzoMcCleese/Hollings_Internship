# ══════════════════════════════════════════════════════════════════════════════
# MOM6 MARINE EXTREMES — SINGLE + COMPOUND (SMHW, BMHW, SHX)
# DATA: MOM6 Northeast Pacific Hindcast 1993-01 to 2025-06 (390 monthly steps)
#
# WHAT THIS SCRIPT PRODUCES
#   PART 3: single extremes (SMHW, BMHW, SHX), full grid, row-chunked
#   PART 4: compounds (SMHW+BMHW, SMHW+SHX, BMHW+SHX, triple) + LMF
#   PART 5: QA/QC checks, summary table, maps + extent time series
#
# EVENT DEFINITION (identical for all three variables and all compounds)
#   - Monthly data. Threshold = seasonally-varying percentile, 3-month window
#     centered on each calendar month (pooled across baseline years)
#   - SMHW / BMHW: > P90      SHX: HLD < P10 (shallower hypoxic layer = worse)
#   - Gap merging (max_gap) and minimum duration (min_duration) are set in
#     PART 0. DEFAULT = no merging, min 1 month (matches the ROMS pipeline).
#     ORIGINAL MOM6 RESULTS used max_gap = 1, min_duration = 2.
#   - Compound event = all member extremes flagged in the same month
#   - Intensity = z-score vs monthly climatology (sd-scaled).
#     SHX sign is FLIPPED here, so positive = more severe for every variable.
#   - Compound intensity = product of member z-scores, standardized per cell
#     over the whole run (Freeman 2.4)
#   - No-event cells: mean duration / intensity = NA (not 0)
#   - Frequency = events / (n_months / 12)
#
# HLD / SHX (Freeman 2.3)
#   - O2 (mol/kg) -> mmol/m3 with rho = 1025; hypoxic threshold 62.5 mmol/m3
#   - HLD = shallowest depth where linearly-interpolated O2 crosses threshold
#     (0 if the surface level is already hypoxic; NA if never hypoxic)
#   - HLD_for_SHX = HLD with NA replaced by bottom depth (used for threshold +
#     anomaly), HLD capped at bottom depth
#   - Events are only flagged where HLD was actually defined (valid_extreme)
#
# DOMAINS
#   SMHW: ocean | BMHW: ocean & depth < 1000 m | SHX: ocean
#   SMHW x SHX: ocean | all compounds containing BMHW: ocean & depth < 1000 m
#
# RUNTIME / MEMORY
#   - Each full-grid variable ~ 15-20 min (SHX longest: reads 3D O2 every row)
#   - events_ts (integer) ~ 0.45 GB and anomaly_ts (double) ~ 0.9 GB per variable;
# ══════════════════════════════════════════════════════════════════════════════

library(ncdf4)
library(matrixStats)
library(ggplot2)
library(patchwork)
library(sf)
library(rnaturalearth)

# ══════════════════════════════════════════════════════════════════════════════
# PART 0: Configuration — EDIT THIS SECTION  ---------------------------------
# ══════════════════════════════════════════════════════════════════════════════

data_dir   <- ""
out_dir    <- ""
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

grid_file  <- file.path(data_dir, "ocean_static.nc")
sst_file   <- file.path(data_dir, "tos.nep.full.hcast.monthly.raw.r20250912.199301-202506.nc")
bT_file    <- file.path(data_dir, "tob.nep.full.hcast.monthly.raw.r20250912.199301-202506.nc")
o2_3d_file <- file.path(data_dir, "o2.nep.full.hcast.monthly.raw.r20250912.199301-202506.nc")

# Event definition. Original MOM6 run: max_gap = 1, min_duration = 2
max_gap      <- 0       # months; 0 = no merging
min_duration <- 1       # months
window       <- 1       # +/- months in the threshold window (1 = 3-month window)

# Baseline: NULL = entire record (as in the original MOM6 run), or e.g. 1993:2020
baseline_years <- NULL

depth_cutoff <- 1000    # BMHW mask (Freeman)
rho_sw       <- 1025    # kg/m3, O2 mol/kg -> mmol/m3
O2_threshold <- 62.5    # mmol/m3 (2 mg/L)
overwrite    <- FALSE   # FALSE = skip any result that already exists on disk

# Test point for the single-point validation (same as the original MOM6 script)
target_lon_180 <- -122
target_lat     <- 36.7

cfg <- list(
  smhw = list(tag = "smhw", label = "SMHW", direction = "high", percentile = 0.90,
              file = sst_file, var = "tos"),
  bmhw = list(tag = "bmhw", label = "BMHW", direction = "high", percentile = 0.90,
              file = bT_file,  var = "tob"),
  shx  = list(tag = "shx",  label = "SHX",  direction = "low",  percentile = 0.10,
              file = o2_3d_file, var = "o2")
)

compound_defs <- list(
  smhw_bmhw = c("smhw", "bmhw"),
  smhw_shx  = c("smhw", "shx"),
  bmhw_shx  = c("bmhw", "shx"),
  triple    = c("smhw", "bmhw", "shx")
)

# ══════════════════════════════════════════════════════════════════════════════
# PART 1: Functions ----------------------------------------------------
# All arrays are (ih, jh, time) in native MOM6 orientation. Row loops run over jh;
# a "row" is a [ih x time] matrix.
# ══════════════════════════════════════════════════════════════════════════════

read_nc <- function(file, var, start, count, tries = 3) {
  for (a in seq_len(tries)) {
    nc <- tryCatch(nc_open(file), error = function(e) NULL)
    if (!is.null(nc)) {
      out <- tryCatch(ncvar_get(nc, var, start = start, count = count), error = function(e) NULL)
      nc_close(nc)
      if (!is.null(out)) return(out)
    }
    cat("Read failed (", basename(file), var, ") attempt", a, "\n"); Sys.sleep(5)
  }
  stop("Read failed after ", tries, " attempts: ", basename(file))
}

## Time: "days since 1993-01-01" ------------------------------------------------
parse_time_mom6 <- function(file, timevar = "time") {
  nc <- nc_open(file); on.exit(nc_close(nc))
  raw <- ncvar_get(nc, timevar)
  origin <- as.Date(sub("days since ", "", nc$dim[[timevar]]$units))
  origin + as.numeric(raw)
}

## Threshold: seasonally-varying percentile, 3-month window pooled over years --
## ts_mat: [cells x time]. Returns [cells x 12].
compute_threshold_matrix <- function(ts_mat, months, percentile = 0.90, window = 1) {
  thresh_mat <- matrix(NA_real_, nrow(ts_mat), 12)
  for (m in 1:12) {
    window_months <- ((m - 1 - window):(m - 1 + window)) %% 12 + 1
    idx <- which(months %in% window_months)
    thresh_mat[, m] <- rowQuantiles(ts_mat[, idx, drop = FALSE], probs = percentile, na.rm = TRUE)
  }
  thresh_mat
}

## Monthly climatology (mean, sd) for z-score intensity. Two [cells x 12] ------
compute_climatology_matrix <- function(ts_mat, months) {
  mean_mat <- matrix(NA_real_, nrow(ts_mat), 12); sd_mat <- mean_mat
  for (m in 1:12) {
    idx <- which(months == m)
    mean_mat[, m] <- rowMeans2(ts_mat[, idx, drop = FALSE], na.rm = TRUE)
    sd_mat[, m]   <- rowSds(ts_mat[, idx, drop = FALSE], na.rm = TRUE)
  }
  list(mean = mean_mat, sd = sd_mat)
}

## Merge events separated by <= max_gap timesteps (only used if max_gap > 0) ---
merge_events <- function(exceeds, max_gap = 1) {
  if (max_gap < 1) return(exceeds)
  extreme_idx <- which(exceeds == 1)
  if (length(extreme_idx) == 0) return(exceeds)
  gaps <- diff(extreme_idx)
  for (pos in which(gaps > 1 & gaps <= max_gap + 1)) {
    start_fill <- extreme_idx[pos] + 1; end_fill <- extreme_idx[pos + 1] - 1
    if (start_fill <= end_fill) exceeds[start_fill:end_fill] <- 1
  }
  exceeds
}

## Remove events shorter than min_duration (no-op when min_duration = 1) --------
remove_short_events <- function(exceeds, min_duration = 2) {
  if (min_duration <= 1) return(exceeds)
  r <- rle(exceeds)
  r$values[r$values == 1 & r$lengths < min_duration] <- 0
  inverse.rle(r)
}

## Event statistics for ONE cell: events = runs of consecutive 1s ---------------
## Returns n events, mean duration (months), mean intensity (NA if no events)
event_stats <- function(ev, an) {
  r <- rle(as.integer(ev))
  k <- which(r$values == 1L)
  if (length(k) == 0) return(c(n = 0, dur = NA_real_, int = NA_real_))
  ends <- cumsum(r$lengths); starts <- ends - r$lengths + 1
  ints <- vapply(k, function(q) mean(an[starts[q]:ends[q]], na.rm = TRUE), numeric(1))
  c(n = length(k), dur = mean(r$lengths[k]), int = mean(ints))
}

## Core detector on a ROW (or any [cells x time] matrix) -----------------------
#   x         : [cells x time] data (SHX: HLD_for_SHX)
#   valid     : optional logical [cells x time] (SHX: hypoxic crossing existed)
#   mask      : logical vector, one per cell
#   direction : "high" (x > thresh) or "low" (x < thresh; intensity sign flipped)
#   base_idx  : logical vector over time = baseline years for threshold + climatology
detect_core <- function(x, valid, mask, months, direction, percentile, base_idx,
                        window = 1, max_gap = 0, min_duration = 1) {
  sign_flip <- if (direction == "low") -1 else 1
  
  ### Step 1: threshold + climatology from the baseline period ----------------
  xb <- x[, base_idx, drop = FALSE]; mb <- months[base_idx]
  th <- compute_threshold_matrix(xb, mb, percentile, window)
  cl <- compute_climatology_matrix(xb, mb)
  
  ### Step 2: flag exceedances ------------------------------------------------
  thr <- th[, months, drop = FALSE]
  exc <- if (direction == "high") x > thr else x < thr
  exc[is.na(exc)] <- FALSE
  if (!is.null(valid)) exc <- exc & valid
  exc[!mask, ] <- FALSE
  ev <- exc * 1L
  
  ### Step 3: merge / minimum duration (only cells that have events) ----------
  for (i in which(rowSums(ev) > 0)) {
    e <- ev[i, ]
    e <- merge_events(e, max_gap)
    e <- remove_short_events(e, min_duration)
    ev[i, ] <- as.integer(e)
  }
  
  ### Step 4: z-score anomaly (sign-flipped for low) --------------------------
  an <- sign_flip * (x - cl$mean[, months, drop = FALSE]) / cl$sd[, months, drop = FALSE]
  an[!is.finite(an)] <- NA_real_
  
  list(ev = ev, an = an, thresh = th, clim_mean = cl$mean, clim_sd = cl$sd)
}

## HLD for a [depth x columns] matrix (z_levels ascending, surface -> bottom) ---
## Returns HLD per column: 0 if surface hypoxic, interpolated depth, NA if never hypoxic
compute_HLD_matrix <- function(o2_mat, z_levels, threshold = 62.5) {
  below <- o2_mat < threshold; below[is.na(below)] <- FALSE
  has <- colSums(below) > 0
  first_idx <- max.col(t(below) * 1, ties.method = "first")   # first TRUE per column
  HLD <- rep(NA_real_, ncol(o2_mat))
  HLD[has & first_idx == 1] <- 0
  interior <- has & first_idx > 1
  idx2 <- first_idx[interior]; idx1 <- idx2 - 1; cols <- which(interior)
  o1  <- o2_mat[cbind(idx1, cols)]
  o2v <- o2_mat[cbind(idx2, cols)]
  HLD[interior] <- z_levels[idx1] + (threshold - o1) * (z_levels[idx2] - z_levels[idx1]) / (o2v - o1)
  HLD
}

fraction_over_time <- function(events_array, mask) {
  apply(events_array, 3, function(x) mean(x[mask] == 1, na.rm = TRUE))
}

# ══════════════════════════════════════════════════════════════════════════════
# PART 2: Grid, masks, time, file checks ---------------------------------------
# ══════════════════════════════════════════════════════════════════════════════

## Grid + bathymetry -----------------------------------------------------------
nc <- nc_open(grid_file)
lon2d <- ncvar_get(nc, "geolon"); lat2d <- ncvar_get(nc, "geolat"); depth <- ncvar_get(nc, "deptho")
nc_close(nc)
lon180 <- ifelse(lon2d > 180, lon2d - 360, lon2d)   
n_ih <- dim(lon2d)[1]; n_jh <- dim(lon2d)[2]

ocean_mask  <- !is.na(depth) & depth > 0
bottom_mask <- ocean_mask & depth < depth_cutoff
masks <- list(smhw = ocean_mask, bmhw = bottom_mask, shx = ocean_mask)

## Time axis (same for every file) ------------------------------
time_vec <- parse_time_mom6(sst_file)
n_times  <- length(time_vec)
months   <- as.integer(format(time_vec, "%m"))
years    <- as.integer(format(time_vec, "%Y"))
base_idx <- if (is.null(baseline_years)) rep(TRUE, n_times) else years %in% baseline_years

## O2 vertical levels (ascending, surface -> bottom) -----------------------------
nc <- nc_open(o2_3d_file); z_levels <- nc$dim$z_l$vals; nc_close(nc)
stopifnot(!is.unsorted(z_levels))
n_depths <- length(z_levels)

## Step 1: file / grid / calendar checks --------------
check_inputs <- function() {
  for (v in names(cfg)) {
    f <- cfg[[v]]$file
    cat(sprintf("%-5s exists: %s | time identical to SST: %s\n", cfg[[v]]$label, file.exists(f),
                identical(parse_time_mom6(f), time_vec)))
  }
  cat("Grid ih x jh:", n_ih, "x", n_jh, "| months:", n_times,
      "| range:", as.character(range(time_vec)), "\n")
  ym <- format(time_vec, "%Y-%m")
  cat("Calendar OK (no duplicates, consecutive months):",
      !anyDuplicated(ym) && all(diff(as.integer(format(time_vec, "%Y")) * 12 + months) == 1), "\n")
  cat("Ocean cells:", sum(ocean_mask), "| bottom (<", depth_cutoff, "m) cells:", sum(bottom_mask), "\n")
  cat("O2 levels:", n_depths, "| range:", range(z_levels), "m\n")
}

## Test point (nearest ocean cell) ---------------------------------------------
dist <- sqrt((lon180 - target_lon_180)^2 + (lat2d - target_lat)^2); dist[!ocean_mask] <- NA
tp <- which(dist == min(dist, na.rm = TRUE), arr.ind = TRUE)[1, ]
ilon <- as.integer(tp[1]); ilat <- as.integer(tp[2])

# ══════════════════════════════════════════════════════════════════════════════
# PART 3: Single extremes — full grid -------------------------------------------
# Output per variable (out_dir):
#   <tag>_summary.rds    n_events, freq, mean_duration, mean_intensity, thresh
#                        [ih,jh,12], clim_mean, clim_sd, frac_ts, mask, lon/lat,
#                        time, params
#   <tag>_events_ts.rds  events_ts [ih,jh,time] (0/1, NA outside mask),
#                        anomaly_ts [ih,jh,time] (sign-flipped for SHX), time
# ══════════════════════════════════════════════════════════════════════════════

## Row loader: returns list(x [ih x time], valid or NULL) ----------------------
get_row <- function(v, j) {
  cv <- cfg[[v]]
  if (v %in% c("smhw", "bmhw")) {
    return(list(x = read_nc(cv$file, cv$var, c(1, j, 1), c(-1, 1, -1)), valid = NULL))
  }
  # SHX: all depths for this row -> HLD -> HLD_for_SHX
  o2 <- read_nc(cv$file, cv$var, c(1, j, 1, 1), c(-1, 1, -1, -1)) * rho_sw * 1000  # [ih x z x time]
  o2 <- aperm(o2, c(2, 1, 3)); dim(o2) <- c(n_depths, n_ih * n_times)              # [z x (ih*time)]
  hld <- matrix(compute_HLD_matrix(o2, z_levels, O2_threshold), n_ih, n_times)
  valid <- !is.na(hld)
  bd <- matrix(depth[, j], n_ih, n_times)                       # bottom depth per cell
  hld_shx <- hld
  na <- is.na(hld); hld_shx[na] <- bd[na]                       # fully oxygenated -> bottom depth
  hld_shx[] <- pmin(hld_shx, bd)                                # cap at bottom depth
  hld_shx[!ocean_mask[, j], ] <- NA
  valid[!ocean_mask[, j], ] <- FALSE
  list(x = hld_shx, valid = valid)
}

run_single <- function(v) {
  cv <- cfg[[v]]; mask <- masks[[v]]
  f_sum <- file.path(out_dir, paste0(cv$tag, "_summary.rds"))
  f_ts  <- file.path(out_dir, paste0(cv$tag, "_events_ts.rds"))
  if (!overwrite && file.exists(f_sum) && file.exists(f_ts)) {
    cat(cv$label, "complete — skipping\n"); return(invisible(NULL))
  }
  cat("\n=====", cv$label, "=====\n")
  
  ## Step 1: output arrays -----------------------------------------------------
  out_n <- matrix(NA_real_, n_ih, n_jh); out_freq <- out_n; out_dur <- out_n; out_int <- out_n
  out_ev <- array(NA_integer_, c(n_ih, n_jh, n_times))
  out_an <- array(NA_real_,    c(n_ih, n_jh, n_times))
  out_th <- array(NA_real_,    c(n_ih, n_jh, 12))
  out_cm <- out_th; out_cs <- out_th
  t0 <- Sys.time()
  
  ## Step 2: row loop -----------------------------------------------------------
  for (j in seq_len(n_jh)) {
    if (j %% 50 == 0) cat("Row", j, "of", n_jh, "| Elapsed:",
                          round(difftime(Sys.time(), t0, units = "mins"), 1), "mins\n")
    if (!any(mask[, j])) next
    rw <- get_row(v, j)
    r  <- detect_core(rw$x, rw$valid, mask[, j], months, cv$direction, cv$percentile,
                      base_idx, window, max_gap, min_duration)
    out_ev[, j, ] <- r$ev; out_an[, j, ] <- r$an
    out_th[, j, ] <- r$thresh; out_cm[, j, ] <- r$clim_mean; out_cs[, j, ] <- r$clim_sd
    
    ### Step 3: per-cell event statistics -----------------------------------------
    for (i in which(mask[, j])) {
      s <- event_stats(r$ev[i, ], r$an[i, ])
      out_n[i, j] <- s["n"]; out_dur[i, j] <- s["dur"]; out_int[i, j] <- s["int"]
      out_freq[i, j] <- s["n"] / (n_times / 12)
    }
  }
  cat("Done:", round(difftime(Sys.time(), t0, units = "mins"), 1), "mins\n")
  
  ## Step 4: save -----------------------------------------------------------------
  saveRDS(list(n_events = out_n, freq = out_freq, mean_duration = out_dur, mean_intensity = out_int,
               thresh = out_th, clim_mean = out_cm, clim_sd = out_cs,
               frac_ts = fraction_over_time(out_ev, mask), mask = mask,
               lon2d = lon2d, lat2d = lat2d, lon180 = lon180, time = time_vec,
               params = list(max_gap = max_gap, min_duration = min_duration, window = window,
                             baseline_years = baseline_years, percentile = cv$percentile,
                             direction = cv$direction, depth_cutoff = depth_cutoff)),
          f_sum)
  saveRDS(list(events_ts = out_ev, anomaly_ts = out_an, time = time_vec), f_ts)
}

load_summary <- function(v) readRDS(file.path(out_dir, paste0(cfg[[v]]$tag, "_summary.rds")))
load_ts      <- function(v) readRDS(file.path(out_dir, paste0(cfg[[v]]$tag, "_events_ts.rds")))

## Step 5: single-point validation (SMHW / BMHW) ---------------------------------
## Re-runs the detector on one independently-read time series and compares it
## to the saved full-grid events at the same cell.
validate_point <- function(v) {
  cv <- cfg[[v]]
  x <- matrix(read_nc(cv$file, cv$var, c(ilon, ilat, 1), c(1, 1, -1)), nrow = 1)
  r <- detect_core(x, NULL, TRUE, months, cv$direction, cv$percentile, base_idx, window, max_gap, min_duration)
  saved <- load_ts(v)$events_ts[ilon, ilat, ]
  cat(cv$label, "| point events identical to full-grid run:", identical(as.integer(r$ev[1, ]), as.integer(saved)),
      "| n events:", event_stats(r$ev[1, ], r$an[1, ])["n"], "\n")
}

# ══════════════════════════════════════════════════════════════════════════════
# PART 4: Compound extremes -----------------------------------------------------
# All variables share one grid and one time axis, so a compound is the
# element-wise product of the member event arrays (all members flagged in the
# same month). Domain = intersection of member masks.
# Compound intensity = product of member z-scores (SHX already sign-flipped),
# standardized per cell over the whole run.
# Output: <compound>.rds  (n_events, freq, mean_duration, mean_intensity,
#         p_joint = fraction of months in compound, frac_ts, domain)
# ══════════════════════════════════════════════════════════════════════════════

run_compounds <- function() {
  ts <- lapply(setNames(names(cfg), names(cfg)), load_ts)    
  for (cname in names(compound_defs)) {
    out_path <- file.path(out_dir, paste0("compound_", cname, ".rds"))
    if (!overwrite && file.exists(out_path)) { cat("Compound", cname, "exists — skipping\n"); next }
    vars <- compound_defs[[cname]]
    cat("Compound", cname, "\n")
    domain <- Reduce(`&`, masks[vars])
    
    out_n <- matrix(NA_real_, n_ih, n_jh); out_freq <- out_n; out_dur <- out_n; out_int <- out_n
    p_joint <- out_n
    frac_sum <- numeric(n_times)
    
    for (j in seq_len(n_jh)) {
      if (!any(domain[, j])) next
      ev <- Reduce(`*`, lapply(vars, function(v) ts[[v]]$events_ts[, j, ]))        # [ih x time]
      ev[is.na(ev)] <- 0L; ev[!domain[, j], ] <- 0L
      for (i in which(rowSums(ev) > 0)) ev[i, ] <- as.integer(remove_short_events(ev[i, ], min_duration))
      
      an <- Reduce(`*`, lapply(vars, function(v) ts[[v]]$anomaly_ts[, j, ]))       # product of z-scores
      z  <- (an - rowMeans2(an, na.rm = TRUE)) / rowSds(an, na.rm = TRUE)          # standardize per cell
      
      frac_sum <- frac_sum + colSums(ev[domain[, j], , drop = FALSE])
      p_joint[domain[, j], j] <- rowMeans(ev[domain[, j], , drop = FALSE])
      
      for (i in which(domain[, j])) {
        s <- event_stats(ev[i, ], z[i, ])
        out_n[i, j] <- s["n"]; out_dur[i, j] <- s["dur"]; out_int[i, j] <- s["int"]
        out_freq[i, j] <- s["n"] / (n_times / 12)
      }
    }
    saveRDS(list(n_events = out_n, freq = out_freq, mean_duration = out_dur, mean_intensity = out_int,
                 p_joint = p_joint, frac_ts = frac_sum / sum(domain), domain = domain, vars = vars,
                 time = time_vec, lon180 = lon180, lat2d = lat2d), out_path)
  }
  invisible(NULL)
}

load_compound <- function(cname) readRDS(file.path(out_dir, paste0("compound_", cname, ".rds")))

## Likelihood Multiplication Factor (Freeman), month-based -------------------
## LMF = P(all members in extreme) / product of marginal P(member in extreme)
## P = fraction of months flagged. NA where any marginal is 0.
compute_LMF <- function(cname) {
  cp <- load_compound(cname)
  p <- lapply(cp$vars, function(v) {
    e <- load_ts(v)$events_ts
    out <- rowMeans(e, dims = 2, na.rm = TRUE); out[is.nan(out)] <- NA; out
  })
  expected <- Reduce(`*`, p)
  lmf <- ifelse(expected > 0, cp$p_joint / expected, NA)
  lmf[!cp$domain] <- NA
  lmf
}

# ══════════════════════════════════════════════════════════════════════════════
# PART 5: QC, summary table, basic visuals ------------------------------------
# ══════════════════════════════════════════════════════════════════════════════

## QC: a compound can never be in more months than its rarest member ------------
qc_compounds <- function() {
  p <- lapply(setNames(names(cfg), names(cfg)), function(v) {
    out <- rowMeans(load_ts(v)$events_ts, dims = 2, na.rm = TRUE); out[is.nan(out)] <- NA; out
  })
  cps <- lapply(setNames(names(compound_defs), names(compound_defs)), load_compound)
  for (cname in names(cps)) {
    vars <- compound_defs[[cname]]
    lim <- Reduce(pmin, p[vars])
    cat(sprintf("%-10s P(joint) <= min(P(member)) everywhere: %s | max %% domain in compound: %.2f\n",
                cname, all(cps[[cname]]$p_joint <= lim + 1e-12, na.rm = TRUE),
                100 * max(cps[[cname]]$frac_ts)))
  }
  for (d in c("smhw_bmhw", "smhw_shx", "bmhw_shx"))
    cat("triple <= ", d, " (same cells):",
        all(cps$triple$p_joint <= cps[[d]]$p_joint + 1e-12, na.rm = TRUE), "\n")
}

## Summary table: domain-mean freq / duration / intensity per extreme ----------
summarize_all <- function() {
  rows <- list()
  for (v in names(cfg)) {
    s <- load_summary(v)
    rows[[length(rows) + 1]] <- data.frame(extreme = cfg[[v]]$label,
                                           mean_freq = mean(s$freq[s$mask], na.rm = TRUE),
                                           mean_duration = mean(s$mean_duration[s$mask], na.rm = TRUE),
                                           mean_intensity = mean(s$mean_intensity[s$mask], na.rm = TRUE),
                                           max_pct_domain = 100 * max(s$frac_ts))
  }
  for (cname in names(compound_defs)) {
    cp <- load_compound(cname)
    rows[[length(rows) + 1]] <- data.frame(extreme = cname,
                                           mean_freq = mean(cp$freq[cp$domain], na.rm = TRUE),
                                           mean_duration = mean(cp$mean_duration[cp$domain], na.rm = TRUE),
                                           mean_intensity = mean(cp$mean_intensity[cp$domain], na.rm = TRUE),
                                           max_pct_domain = 100 * max(cp$frac_ts))
  }
  do.call(rbind, rows)
}

## Map: point-based (safe for the curvilinear MOM6 grid) -------------------------
## Widen xlim and wrap longitudes if you need the full domain.
land <- ne_countries(scale = "medium", returnclass = "sf")

plot_map <- function(mat, mask, title, legend_label, colors, trans = "identity",
                     xlim = c(-180, -100), ylim = c(10, 80), point_size = 0.6) {
  df <- data.frame(lon = lon180[mask], lat = lat2d[mask], value = mat[mask])
  df <- df[!is.na(df$value), ]          # no-event cells (NA) are left blank
  ggplot() +
    geom_point(data = df, aes(lon, lat, color = value), shape = 15, size = point_size) +
    geom_sf(data = land, fill = "grey70", color = "black", linewidth = 0.3) +
    scale_color_gradientn(colours = colors, name = legend_label, trans = trans) +
    coord_sf(xlim = xlim, ylim = ylim, expand = FALSE) +
    labs(title = title, subtitle = "MOM6 1993-2025 | Monthly", x = "Longitude", y = "Latitude") +
    theme_light()
}

ramps <- list(smhw = c("white", "#fee5d9", "#fcae91", "#fb6a4a", "#a50f15"),
              bmhw = c("white", "#9ecae1", "#3182bd", "#08306b"),
              shx  = c("white", "#fff2b2", "#fed976", "#d4a017", "#7a5c00"),
              compound = c("white", "#dadaeb", "#9e9ac8", "#6a51a3", "#3f007d"))

## Freq / duration / intensity maps for one single extreme ---------------------
plot_single <- function(v, ...) {
  s <- load_summary(v); ttl <- cfg[[v]]$label
  list(freq = plot_map(s$freq, s$mask, paste(ttl, "Frequency"), "Events/yr", ramps[[v]], ...),
       dur  = plot_map(s$mean_duration, s$mask, paste(ttl, "Mean Duration"), "Months", ramps[[v]], trans = "sqrt", ...),
       int  = plot_map(s$mean_intensity, s$mask, paste(ttl, "Mean Intensity (positive = more severe)"), "Z-score", ramps[[v]], ...))
}

## Freq / duration / intensity maps for one compound ---------------------------
plot_compound <- function(cname, ...) {
  cp <- load_compound(cname)
  list(freq = plot_map(cp$freq, cp$domain, paste(cname, "Frequency"), "Events/yr", ramps$compound, ...),
       dur  = plot_map(cp$mean_duration, cp$domain, paste(cname, "Mean Duration"), "Months", ramps$compound, ...),
       int  = plot_map(cp$mean_intensity, cp$domain, paste(cname, "Mean Intensity"), "Z-score", ramps$compound, ...))
}

## Discrete number-of-events map ------------
plot_counts <- function(cname, palette = "plasma", breaks = c(0, 1, 2, 3, 5, Inf),
                        labels = c("0", "1", "2", "3-4", "5+"), xlim = c(-180, -100), ylim = c(10, 80)) {
  cp <- load_compound(cname)
  v <- cp$n_events; v[v == 0] <- NA
  df <- data.frame(lon = lon180[cp$domain], lat = lat2d[cp$domain], value = v[cp$domain])
  df <- df[!is.na(df$value), ]
  df$bin <- cut(df$value, breaks = breaks, labels = labels, include.lowest = TRUE, right = FALSE)
  ggplot() +
    geom_sf(data = land, fill = "grey70", color = "black", linewidth = 0.3) +
    geom_point(data = df, aes(lon, lat, color = bin), shape = 15, size = 0.9) +
    scale_color_viridis_d(option = palette, name = "Events", guide = guide_legend(override.aes = list(size = 4))) +
    coord_sf(xlim = xlim, ylim = ylim, expand = FALSE) +
    labs(title = paste(cname, "Number of Events"), subtitle = "MOM6 1993-2025 | Monthly",
         x = "Longitude", y = "Latitude") + theme_light()
}

## Spatial extent over time: % of domain in each extreme / compound -------------
plot_extent <- function() {
  rows <- list()
  for (v in names(cfg)) rows[[length(rows) + 1]] <-
      data.frame(time = time_vec, pct = 100 * load_summary(v)$frac_ts, extreme = cfg[[v]]$label)
  for (cname in names(compound_defs)) rows[[length(rows) + 1]] <-
      data.frame(time = time_vec, pct = 100 * load_compound(cname)$frac_ts, extreme = cname)
  ggplot(do.call(rbind, rows), aes(time, pct)) + geom_area(alpha = 0.4) + geom_line(linewidth = 0.4) +
    facet_wrap(~extreme, ncol = 1, scales = "free_y") +
    labs(title = "Spatial extent | MOM6 Hindcast 1993-2025", y = "% of domain", x = NULL) + theme_light()
}

## Single-cell time series for one variable (point check plot) -------------------
## Shows the series, threshold and flagged months at the test point.
plot_point <- function(v) {
  cv <- cfg[[v]]
  s <- load_summary(v); e <- load_ts(v)$events_ts[ilon, ilat, ]
  x <- if (v == "shx") get_row("shx", ilat)$x[ilon, ] else read_nc(cv$file, cv$var, c(ilon, ilat, 1), c(1, 1, -1))
  df <- data.frame(time = time_vec, x = x, thr = s$thresh[ilon, ilat, months], ev = e)
  ggplot(df, aes(time)) +
    geom_rect(data = df[df$ev == 1, ], aes(xmin = time - 15, xmax = time + 15, ymin = -Inf, ymax = Inf),
              fill = "red", alpha = 0.4) +
    geom_line(aes(y = x), linewidth = 0.6) + geom_line(aes(y = thr), linetype = "dashed") +
    labs(title = paste(cv$label, "| lon:", round(lon180[ilon, ilat], 2), "lat:", round(lat2d[ilon, ilat], 2)),
         subtitle = "Dashed = threshold | Red = extreme", y = if (v == "shx") "HLD (m)" else "Temperature (°C)", x = NULL) +
    (if (v == "shx") scale_y_reverse() else NULL) + theme_light()
}

# # ══════════════════════════════════════════════════════════════════════════════
# # RUN ORDER ---------------------------------------------------------------------
# # ══════════════════════════════════════════════════════════════════════════════
# 
# ## Step 1: confirm files, grid, calendar
# check_inputs()
# 
# ## Step 2: single extremes (skips anything already on disk; overwrite = TRUE to redo)
# for (v in c("smhw", "bmhw", "shx")) run_single(v)
# 
# ## Step 3: validate against an independently-read point time series
# validate_point("smhw"); validate_point("bmhw")
# 
# ## Step 4: compounds (fast — logical ANDs on saved event arrays)
# run_compounds()
# 
# ## Step 5: QC + summary + LMF
# qc_compounds()
# summary_table <- summarize_all()
# print(summary_table)
# write.csv(summary_table, file.path(out_dir, "summary_table.csv"), row.names = FALSE)
# 
# LMF <- lapply(setNames(names(compound_defs), names(compound_defs)), compute_LMF)
# saveRDS(LMF, file.path(out_dir, "LMF_grid.rds"))
# 
# ## Step 6: basic visuals (examples)
# print(plot_single("smhw")$freq)
# print(plot_single("bmhw")$dur)
# print(plot_single("shx")$int)
# print(plot_compound("smhw_bmhw")$freq)
# print(plot_counts("triple"))
# print(plot_map(LMF$bmhw_shx, load_compound("bmhw_shx")$domain, "BMHW x SHX LMF", "LMF",
#                c("white", "#c7e9c0", "#74c476", "#00441b"), trans = "sqrt"))
# print(plot_extent())
# print(plot_point("smhw") / plot_point("bmhw") / plot_point("shx"))
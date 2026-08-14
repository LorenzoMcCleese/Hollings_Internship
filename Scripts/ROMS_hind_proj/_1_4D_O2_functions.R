# =========================================================================
# ROMS Hypoxic Layer Depth (HLD) -- multi-file batch version
# =========================================================================

# Point this at your roms_get_grid.R file
source("Scripts/ROMS_hind_proj/_2_ROMS_get_grid.R")

suppressPackageStartupMessages(library(ncdf4))

# -------------------------------------------------------------------------
# Determines whether a variable is defined on the rho, u, v, or psi grid
# by comparing array dimensions against the grid's lon fields
# -------------------------------------------------------------------------

roms_cgridpos <- function(s, grd) {
  sr <- dim(grd$lon_rho)
  sp <- if (!is.null(grd$lon_psi)) dim(grd$lon_psi) else NULL
  if (sr[1] == sr[2]) {
    warning("The grid is square so the result of roms_cgridpos may be unreliable")
  }
  s2 <- tail(s, 2)
  if (all(s2 == sr)) {
    "rho"
  } else if (all(s2 == dim(grd$lon_u))) {
    "u"
  } else if (all(s2 == dim(grd$lon_v))) {
    "v"
  } else if (!is.null(sp) && all(s2 == sp)) {
    "psi"
  } else {
    stop("Could not determine C-grid location")
  }
}

# -------------------------------------------------------------------------
# Computes hypoxic layer depth for one time step across the whole grid.
#
#   o2_arr : array (k, eta, xi), one time step, unit-converted
#   z_pos  : array (k, eta, xi), positive-down depths, k=1 bottom, k=N surface
#   mask   : matrix (eta, xi), 1 = ocean, 0 = land
#   threshold : O2 threshold, same units as o2_arr
#
# Returns a matrix (eta, xi) of HLD in meters, positive down.
# NA where the column never crosses threshold (fully oxygenated) or is land.
# If the surface level itself is already below threshold, HLD = 0.
# -------------------------------------------------------------------------

compute_HLD_roms_snapshot <- function(o2_arr, z_pos, mask, threshold) {
  
  dims <- dim(o2_arr)
  n_depths <- dims[1]; n_eta <- dims[2]; n_xi <- dims[3]
  HLD <- matrix(NA_real_, n_eta, n_xi)
  
  for (j in seq_len(n_eta)) {
    for (i in seq_len(n_xi)) {
      
      if (!is.na(mask[j, i]) && mask[j, i] == 0) next
      
      dcol <- o2_arr[, j, i]
      zcol <- z_pos[, j, i]
      if (any(is.na(dcol)) || any(is.na(zcol))) next
      
      # surface already hypoxic
      if (dcol[n_depths] < threshold) {
        HLD[j, i] <- 0
        next
      }
      
      # scan downward from the surface for the first crossing
      for (k in n_depths:2) {
        if (dcol[k] >= threshold && dcol[k - 1] < threshold) {
          frac <- (threshold - dcol[k]) / (dcol[k - 1] - dcol[k])
          HLD[j, i] <- zcol[k] + frac * (zcol[k - 1] - zcol[k])
          break
        }
      }
    }
  }
  
  HLD
}

# -------------------------------------------------------------------------
# Batch driver for many O2 files. Builds the grid once (fixed z_r, zeta=0),
# then loops over every file and every time step within it, stitching the
# results into one continuous time series.
#
#   grid_file : ROMS grid file (can be one of the o2_files)
#   o2_files  : character vector of file paths, in chronological order
#   var_name  : name of the O2 variable
#   threshold : O2 threshold in mmol/m3
#   unit_convert : function applied to raw O2 values to get mmol/m3
#   time_dim_name : unused placeholder, time length is auto-detected per file
#
# Returns list(HLD, HLD_for_SHX, valid_extreme, lon, lat, mask, depth, grd,
#              time_index)
#   HLD, HLD_for_SHX, valid_extreme : arrays (eta, xi, time)
#   time_index : data frame mapping each time slot back to its source file
# -------------------------------------------------------------------------

roms_hld_timeseries_multifile <- function(grid_file, o2_files, var_name,
                                          threshold = 62.5,
                                          unit_convert = identity,
                                          output_folder = "HLD_results") {
  
  # ---------------------------------------------------------------
  # Build horizontal grid once
  # ---------------------------------------------------------------
  
  grd <- roms_get_grid(
    grid_file,
    tindex = 0,
    no_zuv = TRUE
  )
  
  # Use independently verified MATLAB vertical grid
  grd$z_r <- z_r_matlab
  
  z_pos <- -grd$z_r
  mask  <- grd$mask_rho
  lon   <- grd$lon_rho
  lat   <- grd$lat_rho
  depth <- grd$h
  
  n_eta <- dim(mask)[1]
  n_xi  <- dim(mask)[2]
  
  # ---------------------------------------------------------------
  # Create output directory
  # ---------------------------------------------------------------
  
  if (!dir.exists(output_folder)) {
    dir.create(output_folder, recursive = TRUE)
  }
  
  # ---------------------------------------------------------------
  # Check files and determine number of time steps
  # ---------------------------------------------------------------
  
  n_times_per_file <- integer(length(o2_files))
  
  for (f in seq_along(o2_files)) {
    
    nc <- nc_open(o2_files[f])
    
    if (!var_name %in% names(nc$var)) {
      nc_close(nc)
      stop(
        "Variable '", var_name, "' not found in: ",
        basename(o2_files[f])
      )
    }
    
    vinfo <- nc$var[[var_name]]
    
    # oxygen dimensions are xi, eta, s_rho, time
    time_dim <- which(
      sapply(vinfo$dim, function(d) d$name) == "ocean_time"
    )
    
    if (length(time_dim) != 1) {
      nc_close(nc)
      stop(
        "Could not identify ocean_time dimension in: ",
        basename(o2_files[f])
      )
    }
    
    n_times_per_file[f] <- vinfo$dim[[time_dim]]$len
    
    nc_close(nc)
  }
  
  cat(
    "Found", sum(n_times_per_file),
    "total time steps across", length(o2_files), "files\n"
  )
  
  # ---------------------------------------------------------------
  # Process ONE FILE at a time
  # ---------------------------------------------------------------
  
  for (f in seq_along(o2_files)) {
    
    file_name <- basename(o2_files[f])
    
    cat(
      "\nFile", f, "of", length(o2_files), ":",
      file_name,
      "(", n_times_per_file[f], "time steps )\n"
    )
    
    nc <- nc_open(o2_files[f])
    
    n_time <- n_times_per_file[f]
    
    # Allocate memory ONLY for this file
    HLD_file <- array(
      NA_real_,
      dim = c(n_eta, n_xi, n_time)
    )
    
    HLD_for_SHX_file <- array(
      NA_real_,
      dim = c(n_eta, n_xi, n_time)
    )
    
    valid_extreme_file <- array(
      FALSE,
      dim = c(n_eta, n_xi, n_time)
    )
    
    # -------------------------------------------------------------
    # Loop through time steps within this file
    # -------------------------------------------------------------
    
    for (t in seq_len(n_time)) {
      
      if (t %% 10 == 0 || t == 1 || t == n_time) {
        cat("  time", t, "of", n_time, "\n")
      }
      
      # Read one time step
      raw <- ncvar_get(
        nc,
        var_name,
        start = c(1, 1, 1, t),
        count = c(-1, -1, -1, 1),
        collapse_degen = TRUE
      )
      
      # NetCDF: xi, eta, s
      # HLD function: k, eta, xi
      o2_arr <- aperm(raw, c(3, 2, 1))
      
      # O2 is already mmol/m3
      o2_arr <- unit_convert(o2_arr)
      
      # Calculate HLD
      HLD_t <- compute_HLD_roms_snapshot(
        o2_arr,
        z_pos,
        mask,
        threshold
      )
      
      # Valid extreme = column has an HLD crossing
      valid_t <- !is.na(HLD_t)
      
      # For SHX:
      # if no hypoxic crossing, use total water-column depth
      HLD_for_SHX_t <- HLD_t
      HLD_for_SHX_t[!valid_t] <- depth[!valid_t]
      HLD_for_SHX_t[mask == 0] <- NA
      
      HLD_file[, , t] <- HLD_t
      HLD_for_SHX_file[, , t] <- HLD_for_SHX_t
      valid_extreme_file[, , t] <- valid_t & (mask == 1)
    }
    
    nc_close(nc)
    
    # -------------------------------------------------------------
    # Save THIS FILE and then move on
    # -------------------------------------------------------------
    
    output_file <- file.path(
      output_folder,
      paste0(tools::file_path_sans_ext(file_name), "_HLD.rds")
    )
    
    result_file <- list(
      HLD = HLD_file,
      HLD_for_SHX = HLD_for_SHX_file,
      valid_extreme = valid_extreme_file,
      lon = lon,
      lat = lat,
      mask = mask,
      depth = depth,
      grd = grd,
      source_file = file_name,
      n_time = n_time
    )
    
    saveRDS(result_file, output_file)
    
    cat("  Saved:", output_file, "\n")
    
    # Explicitly release this file's large arrays
    rm(
      HLD_file,
      HLD_for_SHX_file,
      valid_extreme_file,
      result_file
    )
    
    gc()
  }
  
  cat("\nFinished processing all", length(o2_files), "files.\n")
  
  invisible(
    list(
      output_folder = output_folder,
      n_files = length(o2_files),
      n_times = sum(n_times_per_file),
      n_times_per_file = n_times_per_file,
      lon = lon,
      lat = lat,
      mask = mask,
      depth = depth,
      grd = grd
    )
  )
}

# =========================================================================
# DEMO
# =========================================================================
# nc <- nc_open("D:/LorenzoRFM_ Hollings/Downloads/O2_4D/nep_O2_zeta_gfld_monavg_1995.nc")
# names(nc$var)
#"lon_rho" "lat_rho" "zeta"    "oxygen" 
# nc_close(nc)

# nc_grid <- nc_open("D:/LorenzoRFM_ Hollings/Downloads/O2_4D/nep_grid_10k_sponge.nc")
# names(nc_grid$var)
# [1] "JLTS"        "JPRJ"        "P1"          "P2"          "P3"          "P4"         
# [7] "PLAT"        "PLONG"       "ROTA"        "XOFF"        "YOFF"        "angle"      
# [13] "depthmax"    "depthmin"    "dfdy"        "dmde"        "dndx"        "el"         
# [19] "f"           "f0"          "horig"       "hraw"        "lat_psi"     "lat_rho"    
# [25] "lat_u"       "lat_v"       "lon_psi"     "lon_rho"     "lon_u"       "lon_v"      
# [31] "mask_psi"    "mask_rho"    "mask_u"      "mask_v"      "pm"          "pn"         
# [37] "spherical"   "wtype_grid"  "x_psi"       "x_rho"       "x_u"         "x_v"        
# [43] "xl"          "y_psi"       "y_rho"       "y_u"         "y_v"         "h"          
# [49] "diff_factor" "visc_factor"
# nc_close(nc_grid)


# NC testing

# nc <- nc_open("D:/LorenzoRFM_ Hollings/Downloads/O2_4D/nep_O2_zeta_gfld_monavg_1995.nc")
# 
# names(nc$dim)                     # "ocean_time" "xi_rho"     "eta_rho"    "s_rho"
# sapply(nc$var$oxygen$dim, \(d) d$name)   # "xi_rho"     "eta_rho"    "s_rho"      "ocean_time"
# nc$var$oxygen$units                # millimole_oxygen meter-3

# check for any global attributes that might hold s-coordinate info
# ncatt_get(nc, 0)
# 
# nc_close(nc)
# 
# nc_grid <- nc_open("D:/LorenzoRFM_ Hollings/Downloads/O2_4D/nep_grid_10k_sponge.nc")
# names(nc_grid$dim)                 # "two"     "eta_rho" "xi_rho"  "bath"    "eta_psi" "xi_psi"  "eta_u"   "xi_u"    "eta_v"  "xi_v" 
# ncatt_get(nc_grid, 0)              # global attributes on the grid file
# nc_close(nc_grid)
# 
# nc_grid <- nc_open("D:/LorenzoRFM_ Hollings/Downloads/O2_4D/nep_grid_10k_sponge.nc")
# 
# search_terms <- c("theta_s", "theta_b", "Tcline", "hc", "Vtransform", "Vstretching",
#                   "s_rho", "s_coord", "sc_r", "Cs_r")

# check variable names
# cat("Matching variable names:\n")
# print(names(nc_grid$var)[tolower(names(nc_grid$var)) %in% tolower(search_terms)])

# check dimension names (does it even have an s_rho dimension?)
# cat("\nDimension names in this file:\n")
# print(names(nc_grid$dim))

# check global attributes
# cat("\nGlobal attributes:\n")
# print(names(ncatt_get(nc_grid, 0)))

# check every variable's own attributes too, in case it's tucked into one
# for (v in names(nc_grid$var)) {
#   atts <- names(ncatt_get(nc_grid, v))
#   hits <- atts[tolower(atts) %in% tolower(search_terms)]
#   if (length(hits) > 0) cat("Found in var", v, ":", hits, "\n")
# }
# 
# nc_close(nc_grid)
# 
# files_to_check <- c(
#   "D:/LorenzoRFM_ Hollings/Downloads/O2_4D/nep_O2_zeta_gfld_monavg_1995.nc",
#   "D:/LorenzoRFM_ Hollings/Downloads/O2_4D/nep_O2_zeta_ukesm_monavg_2080.nc",
#   "D:/LorenzoRFM_ Hollings/Downloads/O2_4D/nep_O2_zeta_ipsl_monavg_2018.nc"
# )
# 
# for (f in files_to_check) {
#   nc <- nc_open(f)
#   cat(basename(f), "-> s_rho length:", nc$dim$s_rho$len, "\n")
#   nc_close(nc)
# }

if (!require("R.matlab", quietly = TRUE)) install.packages("R.matlab")
library(R.matlab)

mat_path <- "D:/LorenzoRFM_ Hollings/Downloads/O2_4D/nep_10k_vertgrid.mat"

vertgrid <- tryCatch(
  readMat(mat_path),
  error = function(e) {
    message("readMat() failed (likely a -v7.3/HDF5 file): ", conditionMessage(e))
    NULL
  }
)

if (!is.null(vertgrid)) {
  print(names(vertgrid))
}

str(vertgrid$grd)
names(vertgrid$grd)
dimnames(vertgrid$grd)[[1]]

Vtransform  <- vertgrid$grd[["Vtransform", 1, 1]][1,1]
Vstretching <- vertgrid$grd[["Vstretching", 1, 1]][1,1]
theta_s     <- vertgrid$grd[["theta.s", 1, 1]][1,1]
theta_b     <- vertgrid$grd[["theta.b", 1, 1]][1,1]
Tcline      <- vertgrid$grd[["Tcline", 1, 1]][1,1]
hc          <- vertgrid$grd[["hc", 1, 1]][1,1]
N           <- vertgrid$grd[["N", 1, 1]][1,1]

cat("Vtransform:", Vtransform, "\n") # 2
cat("Vstretching:", Vstretching, "\n") # 4 
cat("theta_s:", theta_s, "\n") # 7
cat("theta_b:", theta_b, "\n") # 2 
cat("Tcline:", Tcline, "\n") #250
cat("hc:", hc, "\n") # 250
cat("N:", N, "\n") # 50

grd <- roms_get_grid(
  "D:/LorenzoRFM_ Hollings/Downloads/O2_4D/nep_grid_10k_sponge.nc",
  scoord = c(theta_s, theta_b, Tcline, N, Vtransform, Vstretching),
  tindex = 0,
  no_zuv = TRUE
)

dim(grd$z_r)

get_field <- function(field) {
  i <- match(field, dimnames(vertgrid$grd)[[1]])
  if (is.na(i)) stop("Field not found: ", field)
  vertgrid$grd[[i]]
}
z_r_matlab <- get_field("z.r")
dim(z_r_matlab)

# overall range comparison
range(grd$z_r) # [1] -5.309242e+03 -9.615783e-02
range(z_r_matlab) # [1] -5.309242e+03 -9.615783e-02

# spot-check a few individual points
grd$z_r[25, 300, 100] # [1] -290.2126
z_r_matlab[25, 300, 100] #[1] -290.2126

grd$z_r[50, 1, 1]      # surface level, corner point [1] -2.39714
z_r_matlab[50, 1, 1] # [1] -2.39714

grd$z_r[1, 300, 100]   # bottom level  -2690.754
z_r_matlab[1, 300, 100] # -2690.754

# full array comparison -- max absolute difference across every point
max(abs(grd$z_r - z_r_matlab), na.rm = TRUE) # 2.728484e-12m=, effectively zero
# ^^ confirms that grd$z_r is correctly reproducing the MATLAB z.r field


{
  
  o2_folder <- 'D:\\LorenzoRFM_ Hollings\\Downloads\\O2_4D'
  
  o2_files <- sort(list.files(
    o2_folder,
    pattern = "^nep_O2_.*\\.nc$",
    full.names = TRUE
  ))
  
  grid_file <- file.path(
    o2_folder,
    "nep_grid_10k_sponge.nc"
  )
  
  cat("Found", length(o2_files), "O2 files\n")
  
  res <- roms_hld_timeseries_multifile(
    grid_file = grid_file,
    o2_files = o2_files,
    var_name = "oxygen",
    threshold = 62.5,
    unit_convert = identity,
    output_folder = file.path(o2_folder, "HLD_results")
  )
}

hld_folder <- "D:/LorenzoRFM_ Hollings/Downloads/O2_4D/HLD_results"

hld_files <- sort(list.files(
  hld_folder,
  pattern = "_HLD\\.rds$",
  full.names = TRUE
))

cat("Number of HLD files:", length(hld_files), "\n")
cat("First file:", basename(hld_files[1]), "\n\n")

x <- readRDS(hld_files[1])

names(x)

cat("\nDimensions:\n")
cat("HLD:", dim(x$HLD), "\n")
cat("HLD_for_SHX:", dim(x$HLD_for_SHX), "\n")
cat("valid_extreme:", dim(x$valid_extreme), "\n")

cat("\nHLD range:\n")
print(range(x$HLD, na.rm = TRUE))

cat("\nHLD_for_SHX range:\n")
print(range(x$HLD_for_SHX, na.rm = TRUE))

cat("\nNumber of valid hypoxic cells:\n")
print(sum(x$valid_extreme, na.rm = TRUE))

cat("\nFraction of ocean cells with hypoxia at each timestep:\n")
hypoxia_fraction <- sapply(
  seq_len(dim(x$valid_extreme)[3]),
  function(t) {
    mean(x$valid_extreme[, , t][x$mask == 1], na.rm = TRUE)
  }
)

print(summary(hypoxia_fraction))

cat("\nFirst 10 timestep fractions:\n")
print(hypoxia_fraction[1:min(10, length(hypoxia_fraction))])






par(mfrow = c(1, 2))

image(
  x$lon[1, ],
  x$lat[, 1],
  t(x$valid_extreme[, , 1]),
  xlab = "Longitude",
  ylab = "Latitude",
  main = "Hypoxic layer: timestep 1"
)

image(
  x$lon[1, ],
  x$lat[, 1],
  t(x$HLD[, , 1]),
  xlab = "Longitude",
  ylab = "Latitude",
  main = "HLD (m): timestep 1"
)

par(mfrow = c(1, 1))


# HLD distribution by month
hld_summary <- data.frame(
  month = 1:dim(x$HLD)[3],
  mean_HLD = sapply(1:dim(x$HLD)[3], function(t)
    mean(x$HLD[, , t], na.rm = TRUE)),
  median_HLD = sapply(1:dim(x$HLD)[3], function(t)
    median(x$HLD[, , t], na.rm = TRUE)),
  hypoxia_fraction = sapply(1:dim(x$valid_extreme)[3], function(t)
    mean(x$valid_extreme[, , t][x$mask == 1], na.rm = TRUE))
)

print(hld_summary)

hld_folder <- "D:/LorenzoRFM_ Hollings/Downloads/O2_4D/HLD_results"

hld_files <- sort(list.files(
  hld_folder,
  pattern = "_HLD\\.rds$",
  full.names = TRUE
))

hld_metadata <- data.frame(
  file = basename(hld_files),
  stringsAsFactors = FALSE
)

# Extract model/source and year from filenames
hld_metadata$model <- sub(
  "^nep_O2_zeta_([^_]+)_monavg_([0-9]{4})_HLD\\.rds$",
  "\\1",
  hld_metadata$file
)

hld_metadata$year <- as.integer(sub(
  "^nep_O2_zeta_[^_]+_monavg_([0-9]{4})_HLD\\.rds$",
  "\\1",
  hld_metadata$file
))

# Historical/hindcast through 2026; projections 2027 onward
hld_metadata$period <- ifelse(
  hld_metadata$year <= 2026,
  "hindcast",
  "projection"
)

# Number of monthly timesteps in each saved result
hld_metadata$n_months <- sapply(
  hld_files,
  function(f) readRDS(f)$n_time
)

# Put columns in useful order
hld_metadata <- hld_metadata[
  order(hld_metadata$model, hld_metadata$year),
  c("file", "model", "year", "period", "n_months")
]

cat("Total HLD files:", nrow(hld_metadata), "\n\n")

cat("Files by model:\n")
print(table(hld_metadata$model))

cat("\nFiles by period:\n")
print(table(hld_metadata$period))

cat("\nFiles by model and period:\n")
print(table(hld_metadata$model, hld_metadata$period))

cat("\nYear range by model:\n")
print(
  aggregate(
    year ~ model,
    data = hld_metadata,
    FUN = function(x) c(min = min(x), max = max(x), n = length(x))
  )
)

cat("\nFiles with anything other than 12 months:\n")
print(hld_metadata[hld_metadata$n_months != 12, ])

cat("\nFirst 20 files:\n")
print(head(hld_metadata, 20))

cat("\nLast 20 files:\n")
print(tail(hld_metadata, 20))




models <- c("gfld", "ipsl", "ukesm")

model_summary <- do.call(rbind, lapply(models, function(m) {
  
  files_m <- hld_metadata$file[
    hld_metadata$model == m &
      hld_metadata$year <= 2026
  ]
  
  vals <- numeric(0)
  
  for (f in files_m) {
    z <- readRDS(file.path(hld_folder, f))
    vals <- c(vals, z$HLD[!is.na(z$HLD)])
  }
  
  data.frame(
    model = m,
    n = length(vals),
    mean_HLD = mean(vals),
    median_HLD = median(vals),
    sd_HLD = sd(vals),
    min_HLD = min(vals),
    max_HLD = max(vals)
  )
}))

print(model_summary)

comparison_models <- c("hindcast", "gfld", "ipsl", "ukesm")

mean_hld_maps <- list()

for (m in comparison_models) {
  
  files_m <- hld_metadata$file[
    hld_metadata$model == m &
      hld_metadata$year >= 1995 &
      hld_metadata$year <= 2020
  ]
  

hld_sum <- NULL
hld_n <- NULL

for (f in files_m) {
  
  z <- readRDS(file.path(hld_folder, f))
  
  for (t in seq_len(dim(z$HLD)[3])) {
    
    h <- z$HLD[, , t]
    
    if (is.null(hld_sum)) {
      hld_sum <- matrix(0, nrow(h), ncol(h))
      hld_n <- matrix(0, nrow(h), ncol(h))
    }
    
    valid <- !is.na(h)
    hld_sum[valid] <- hld_sum[valid] + h[valid]
    hld_n[valid] <- hld_n[valid] + 1
  }
}

mean_hld_maps[[m]] <- hld_sum / hld_n
}

# Quick numerical comparison
for (m in comparison_models) {
  cat(
    m,
    "mean =", mean(mean_hld_maps[[m]], na.rm = TRUE),
    "median =", median(mean_hld_maps[[m]], na.rm = TRUE),
    "\n"
  )
}





# Pairwise mean HLD differences across the common 1995-2020 period

diff_gfld_ipsl  <- mean_hld_maps$gfld  - mean_hld_maps$ipsl
diff_gfld_ukesm <- mean_hld_maps$gfld  - mean_hld_maps$ukesm
diff_ipsl_ukesm <- mean_hld_maps$ipsl  - mean_hld_maps$ukesm
diff_hind_gfld  <- mean_hld_maps$hindcast - mean_hld_maps$gfld

cat("GFLD - IPSL:\n")
print(summary(as.vector(diff_gfld_ipsl)))

cat("\nGFLD - UKESM:\n")
print(summary(as.vector(diff_gfld_ukesm)))

cat("\nIPSL - UKESM:\n")
print(summary(as.vector(diff_ipsl_ukesm)))

cat("\nHindcast - GFLD:\n")
print(summary(as.vector(diff_hind_gfld)))

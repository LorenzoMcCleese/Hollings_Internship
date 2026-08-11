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
                                          unit_convert = function(x) x * 1025 * 1000) {
  
  # build the grid once, using the first file for s-coordinate parameters
  grd <- roms_get_grid(grid_file, scoord = o2_files[1], tindex = 0, no_zuv = TRUE)
  
  pos <- roms_cgridpos(dim(grd$z_r), grd)
  if (pos != "rho") {
    warning("O2 does not appear to be on the rho grid (found: ", pos,
            ") -- double check var_name")
  }
  
  z_pos <- -grd$z_r
  mask  <- grd$mask_rho
  lon   <- grd$lon_rho
  lat   <- grd$lat_rho
  depth <- grd$h
  n_eta <- dim(mask)[1]; n_xi <- dim(mask)[2]
  
  # find out how many time steps are in each file
  n_times_per_file <- integer(length(o2_files))
  for (f in seq_along(o2_files)) {
    nc <- nc_open(o2_files[f])
    vinfo <- nc$var[[var_name]]
    ndims <- vinfo$ndims
    n_times_per_file[f] <- vinfo$dim[[ndims]]$len
    nc_close(nc)
  }
  n_times_total <- sum(n_times_per_file)
  cat("Found", n_times_total, "total time steps across", length(o2_files), "files\n")
  
  # pre-allocate the combined output arrays
  HLD           <- array(NA_real_, dim = c(n_eta, n_xi, n_times_total))
  HLD_for_SHX   <- array(NA_real_, dim = c(n_eta, n_xi, n_times_total))
  valid_extreme <- array(FALSE,    dim = c(n_eta, n_xi, n_times_total))
  
  time_index <- data.frame(
    global_t = integer(n_times_total),
    file     = character(n_times_total),
    file_t   = integer(n_times_total),
    stringsAsFactors = FALSE
  )
  
  # loop over files, then time steps within each file
  g <- 0
  for (f in seq_along(o2_files)) {
    
    cat("File", f, "of", length(o2_files), ":", basename(o2_files[f]),
        "(", n_times_per_file[f], "time steps )\n")
    
    nc <- nc_open(o2_files[f])
    
    for (t in seq_len(n_times_per_file[f])) {
      g <- g + 1
      
      vinfo <- nc$var[[var_name]]
      ndims <- vinfo$ndims
      start <- rep(1, ndims); start[ndims] <- t
      count <- rep(-1, ndims); count[ndims] <- 1
      raw <- ncvar_get(nc, var_name, start = start, count = count, collapse_degen = TRUE)
      o2_arr <- aperm(raw, c(3, 2, 1))
      o2_arr <- unit_convert(o2_arr)
      
      HLD_t <- compute_HLD_roms_snapshot(o2_arr, z_pos, mask, threshold)
      
      valid_t <- !is.na(HLD_t)
      HLD_for_SHX_t <- HLD_t
      HLD_for_SHX_t[!valid_t] <- depth[!valid_t]
      HLD_for_SHX_t[mask == 0] <- NA
      
      HLD[, , g]           <- HLD_t
      HLD_for_SHX[, , g]   <- HLD_for_SHX_t
      valid_extreme[, , g] <- valid_t & (mask == 1)
      
      time_index$global_t[g] <- g
      time_index$file[g]     <- basename(o2_files[f])
      time_index$file_t[g]   <- t
    }
    
    nc_close(nc)
  }
  
  list(HLD = HLD, HLD_for_SHX = HLD_for_SHX, valid_extreme = valid_extreme,
       lon = lon, lat = lat, mask = mask, depth = depth, grd = grd,
       time_index = time_index)
}

# =========================================================================
# DEMO -- edit and run this section
# =========================================================================
nc <- nc_open("D:/LorenzoRFM_ Hollings/Downloads/O2_4D/nep_O2_zeta_gfld_monavg_1995.nc")
names(nc$var)
#"lon_rho" "lat_rho" "zeta"    "oxygen" 
nc_close(nc)

nc_grid <- nc_open("D:/LorenzoRFM_ Hollings/Downloads/O2_4D/nep_grid_10k_sponge.nc")
names(nc_grid$var)
# [1] "JLTS"        "JPRJ"        "P1"          "P2"          "P3"          "P4"         
# [7] "PLAT"        "PLONG"       "ROTA"        "XOFF"        "YOFF"        "angle"      
# [13] "depthmax"    "depthmin"    "dfdy"        "dmde"        "dndx"        "el"         
# [19] "f"           "f0"          "horig"       "hraw"        "lat_psi"     "lat_rho"    
# [25] "lat_u"       "lat_v"       "lon_psi"     "lon_rho"     "lon_u"       "lon_v"      
# [31] "mask_psi"    "mask_rho"    "mask_u"      "mask_v"      "pm"          "pn"         
# [37] "spherical"   "wtype_grid"  "x_psi"       "x_rho"       "x_u"         "x_v"        
# [43] "xl"          "y_psi"       "y_rho"       "y_u"         "y_v"         "h"          
# [49] "diff_factor" "visc_factor"
nc_close(nc_grid)


# NC testing

nc <- nc_open("D:/LorenzoRFM_ Hollings/Downloads/O2_4D/nep_O2_zeta_gfld_monavg_1995.nc")

names(nc$dim)                     # "ocean_time" "xi_rho"     "eta_rho"    "s_rho"
sapply(nc$var$oxygen$dim, \(d) d$name)   # "xi_rho"     "eta_rho"    "s_rho"      "ocean_time"
nc$var$oxygen$units                # millimole_oxygen meter-3

# check for any global attributes that might hold s-coordinate info
ncatt_get(nc, 0)

nc_close(nc)

nc_grid <- nc_open("D:/LorenzoRFM_ Hollings/Downloads/O2_4D/nep_grid_10k_sponge.nc")
names(nc_grid$dim)                 # "two"     "eta_rho" "xi_rho"  "bath"    "eta_psi" "xi_psi"  "eta_u"   "xi_u"    "eta_v"  "xi_v" 
ncatt_get(nc_grid, 0)              # global attributes on the grid file
nc_close(nc_grid)

nc_grid <- nc_open("D:/LorenzoRFM_ Hollings/Downloads/O2_4D/nep_grid_10k_sponge.nc")

search_terms <- c("theta_s", "theta_b", "Tcline", "hc", "Vtransform", "Vstretching",
                  "s_rho", "s_coord", "sc_r", "Cs_r")

# check variable names
cat("Matching variable names:\n")
print(names(nc_grid$var)[tolower(names(nc_grid$var)) %in% tolower(search_terms)])

# check dimension names (does it even have an s_rho dimension?)
cat("\nDimension names in this file:\n")
print(names(nc_grid$dim))

# check global attributes
cat("\nGlobal attributes:\n")
print(names(ncatt_get(nc_grid, 0)))

# check every variable's own attributes too, in case it's tucked into one
for (v in names(nc_grid$var)) {
  atts <- names(ncatt_get(nc_grid, v))
  hits <- atts[tolower(atts) %in% tolower(search_terms)]
  if (length(hits) > 0) cat("Found in var", v, ":", hits, "\n")
}

nc_close(nc_grid)

files_to_check <- c(
  "D:/LorenzoRFM_ Hollings/Downloads/O2_4D/nep_O2_zeta_gfld_monavg_1995.nc",
  "D:/LorenzoRFM_ Hollings/Downloads/O2_4D/nep_O2_zeta_ukesm_monavg_2080.nc",
  "D:/LorenzoRFM_ Hollings/Downloads/O2_4D/nep_O2_zeta_ipsl_monavg_2018.nc"
)

for (f in files_to_check) {
  nc <- nc_open(f)
  cat(basename(f), "-> s_rho length:", nc$dim$s_rho$len, "\n")
  nc_close(nc)
}

if (FALSE) {
  
  o2_folder <- 'D:\\LorenzoRFM_ Hollings\\Downloads\\O2_4D'
  o2_files <- sort(list.files(o2_folder, pattern = "\\.nc$", full.names = TRUE))
  cat("Found", length(o2_files), "O2 files\n")
  
  grid_file <- o2_files[1]
  var_name  <- "O2"
  O2_threshold <- 62.5
  
  res <- roms_hld_timeseries_multifile(grid_file, o2_files, var_name,
                                       threshold = O2_threshold)
  
  head(res$time_index)
  
  cat("Grid points with any hypoxia across the run:",
      sum(apply(res$valid_extreme, c(1, 2), any), na.rm = TRUE), "\n")
  
  image(res$lon[1, ], res$lat[, 1], t(res$HLD_for_SHX[, , 1]),
        xlab = "lon", ylab = "lat", main = paste(var_name, "HLD, t=1"))
}


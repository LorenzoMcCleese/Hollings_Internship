#' Validate roms_get_grid.R depth output across a folder of ROMS NetCDF files
#'
#' Runs 4 sanity checks per file:
#'   1. Bottom z_w matches -h (seafloor)
#'   2. Top z_w matches zeta (sea surface)
#'   3. Depths are monotonically increasing (less negative) from k=1 to k=N
#'   4. Layer thicknesses (dz) sum to h + zeta, and are all positive
#'
#' -----------------------------------------------------------------------
#' EDIT THESE TWO LINES ONLY:
#' -----------------------------------------------------------------------

source("/path/to/roms_get_grid.R")      # <-- point this at the file I gave you
nc_folder <- "/path/to/your/nc/files"   # <-- your folder of .nc files

# -----------------------------------------------------------------------
# everything below runs as-is
# -----------------------------------------------------------------------

library(ncdf4)

TOL <- 1e-2   # tolerance in meters for the equality checks (1 and 2 and 4)

validate_one_file <- function(fpath) {
  
  result <- list(
    file = basename(fpath),
    status = "ERROR",
    Vstretching = NA, Vtransform = NA,
    check1_bottom = NA, check1_maxdiff = NA,
    check2_surface = NA, check2_maxdiff = NA,
    check3_monotonic = NA,
    check4_thickness_sum = NA, check4_maxdiff = NA,
    check4_all_positive = NA,
    note = ""
  )
  
  nc <- tryCatch(nc_open(fpath), error = function(e) NULL)
  if (is.null(nc)) {
    result$note <- "could not open file"
    return(result)
  }
  has_s_rho <- "s_rho" %in% names(nc$dim)
  nc_close(nc)
  
  if (!has_s_rho) {
    result$status <- "SKIPPED"
    result$note <- "no s_rho dimension -- not a vertically-resolved ROMS file (likely a plain grid file with no s-coordinate info)"
    return(result)
  }
  
  # try using the file itself as both grid and scoord source
  # tindex = 1 reads zeta at the first time record; falls back to zeta = 0
  # if the file has no time-varying zeta (e.g. a climatology/init file
  # without a zeta record at index 1)
  grd <- tryCatch(
    roms_get_grid(fpath, scoord = fpath, tindex = 1, no_zuv = TRUE),
    error = function(e) {
      tryCatch(
        roms_get_grid(fpath, scoord = fpath, tindex = 0, no_zuv = TRUE),
        error = function(e2) NULL
      )
    }
  )
  
  if (is.null(grd)) {
    result$note <- "roms_get_grid() failed on this file"
    return(result)
  }
  
  result$Vstretching <- grd$Vstretching
  result$Vtransform  <- grd$Vtransform
  
  h    <- grd$h
  zeta <- grd$zeta
  z_w  <- grd$z_w     # dims (k, lat, lon), k = 1..N+1
  dz   <- grd$dz      # dims (k, lat, lon), k = 1..N
  
  # restrict checks to ocean points if a mask is available
  if (!is.null(grd$mask_rho)) {
    ocean <- grd$mask_rho == 1
  } else {
    ocean <- matrix(TRUE, nrow(h), ncol(h))
  }
  
  Nw <- dim(z_w)[1]
  
  # ---- check 1: bottom z_w == -h -----------------------------------------
  bottom <- z_w[1, , ]
  diff1 <- abs(bottom[ocean] - (-h[ocean]))
  result$check1_maxdiff <- max(diff1, na.rm = TRUE)
  result$check1_bottom  <- result$check1_maxdiff < TOL
  
  # ---- check 2: top z_w == zeta -------------------------------------------
  top <- z_w[Nw, , ]
  diff2 <- abs(top[ocean] - zeta[ocean])
  result$check2_maxdiff <- max(diff2, na.rm = TRUE)
  result$check2_surface <- result$check2_maxdiff < TOL
  
  # ---- check 3: monotonic increase with k ---------------------------------
  mono_ok <- TRUE
  for (k in 1:(Nw - 1)) {
    step <- z_w[k + 1, , ][ocean] - z_w[k, , ][ocean]
    if (any(step <= 0, na.rm = TRUE)) {
      mono_ok <- FALSE
      break
    }
  }
  result$check3_monotonic <- mono_ok
  
  # ---- check 4: sum(dz) == h + zeta, all dz > 0 ---------------------------
  dz_sum <- apply(dz, c(2, 3), sum)
  target <- h + zeta
  diff4 <- abs(dz_sum[ocean] - target[ocean])
  result$check4_maxdiff <- max(diff4, na.rm = TRUE)
  result$check4_thickness_sum <- result$check4_maxdiff < TOL
  result$check4_all_positive <- all(dz[, , ][rep(ocean, dim(dz)[1])] > 0, na.rm = TRUE)
  
  all_pass <- isTRUE(result$check1_bottom) && isTRUE(result$check2_surface) &&
    isTRUE(result$check3_monotonic) && isTRUE(result$check4_thickness_sum) &&
    isTRUE(result$check4_all_positive)
  
  result$status <- if (all_pass) "PASS" else "FAIL"
  result
}

# -----------------------------------------------------------------------
# run over every .nc file in the folder
# -----------------------------------------------------------------------

files <- list.files(nc_folder, pattern = "\\.nc$", full.names = TRUE)
cat("Found", length(files), "NetCDF files in", nc_folder, "\n\n")

results <- lapply(files, function(f) {
  cat("Checking:", basename(f), "... ")
  r <- validate_one_file(f)
  cat(r$status, "\n")
  r
})

summary_df <- do.call(rbind, lapply(results, function(r) {
  data.frame(
    file = r$file,
    status = r$status,
    Vstretching = r$Vstretching,
    Vtransform = r$Vtransform,
    bottom_maxdiff_m = r$check1_maxdiff,
    surface_maxdiff_m = r$check2_maxdiff,
    monotonic = r$check3_monotonic,
    thickness_maxdiff_m = r$check4_maxdiff,
    all_dz_positive = r$check4_all_positive,
    note = r$note,
    stringsAsFactors = FALSE
  )
}))

cat("\n===================== SUMMARY =====================\n")
print(summary_df, row.names = FALSE)

n_pass <- sum(summary_df$status == "PASS")
n_fail <- sum(summary_df$status == "FAIL")
n_skip <- sum(summary_df$status == "SKIPPED")
n_err  <- sum(summary_df$status == "ERROR")

cat(sprintf("\n%d PASS, %d FAIL, %d SKIPPED, %d ERROR (of %d files)\n",
            n_pass, n_fail, n_skip, n_err, nrow(summary_df)))

if (n_fail > 0) {
  cat("\nFiles that FAILED (inspect these first):\n")
  print(summary_df[summary_df$status == "FAIL", c("file", "Vstretching", "Vtransform",
                                                  "bottom_maxdiff_m", "surface_maxdiff_m",
                                                  "monotonic", "thickness_maxdiff_m")],
        row.names = FALSE)
}

# optionally save the summary to a csv
write.csv(summary_df, file.path(nc_folder, "roms_depth_validation_summary.csv"), row.names = FALSE)
cat("\nFull summary saved to:", file.path(nc_folder, "roms_depth_validation_summary.csv"), "\n")
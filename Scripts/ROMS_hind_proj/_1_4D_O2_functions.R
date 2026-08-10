#'
#' - source("roms_get_grid.R")
#'     -> ultimately from roms_get_grid.m: gives h (bottom depth), mask_rho,
#'        and z_r (via the ported stretching()/set_depth(), themselves
#'        reconstructions of the external MATLAB toolbox functions).
#'        Called ONCE below with zeta = 0 to build a FIXED z_r field
#' - roms_cgridpos()
#'     -> direct port of roms_cgridpos.m. Used  to confirm O2
#'        lives on the rho grid before pulling lon_rho/lat_rho/mask_rho/z_r.
#' - the "read one time step, reorder to (k, eta, xi)" block
#'     -> the same ncvar_get(start=c(1,1,1,t), count=c(-1,-1,-1,1)) +
#'        aperm(...,c(3,2,1)) pattern used in roms_zslice.R, which itself
#'        traces to roms_zslice.m's ncread([1 1 1 time],[Inf Inf Inf 1])
#'        + permute() step. Only that mechanical read/reorder step is
#'        reused -- none of roms_zslice_var.m's depth-interpolation logic
#'        applies here, since that solves the opposite problem (value at
#'        a fixed depth, not depth at a fixed value).
#' - the per-column threshold-crossing search
#'     -> conceptually descended from roms_isosurface.m (find where a
#'        3-D field crosses a value), but NOT its isosurface()/patch()/
#'        camlight() 3-D mesh-and-rendering machinery -- none of that
#'        applies to a single-valued-per-column depth field. Structurally
#'        it's your compute_HLD_matrix()'s logic, generalized to a z
#'        profile that varies per grid column (ROMS) instead of a shared
#'        z_levels vector (MOM6) -- see the "why not vectorized like
#'        MOM6" note in the code.
#' - the surface-already-hypoxic special case
#'     -> ported directly from your compute_HLD_matrix()'s
#'        surf_hypoxic <- has_hypoxia & (first_idx == 1) branch. This was
#'        MISSING from the roms_isosurface_depth.R draft I gave you
#'        earlier -- that's the bug fix referenced in the previous message.
#'
#' NOT used at all, and why:
#' -----------------------------------------------------------------------
#' - roms_zslice.m / roms_zslice_var.m (beyond the read/reorder step above)
#'     -> they solve "value at a given depth"; you need "depth at a given
#'        value." Different problem, only the file-reading mechanics
#'        overlap.
#' - roms_get_time.m
#'     -> not needed. Like your MOM6 loop, this steps through raw time
#'        indices (1:n_times) rather than parsing dates.
#' - roms_isosurface.m's isosurface()/patch()/camlight()/view() code
#'     -> that machinery builds and renders a 3-D triangulated mesh in
#'        MATLAB. You want one number (a depth) per grid column, which is
#'        a much simpler calculation that doesn't touch 3-D graphics at
#'        all -- carrying that code over would have been pure overhead.
#' - per-timestep zeta in set_depth()
#'     -> roms_get_grid.R's set_depth() CAN recompute z_r for a
#'        time-varying free surface, but doing that every timestep would
#'        make ROMS more expensive than your MOM6 loop for no real
#'        benefit here: zeta perturbations are centimeter-scale, your O2
#'        threshold and monthly-resolution HLD analysis operate at a
#'        scale where that's noise. Using a single fixed z_r (zeta = 0)
#'        keeps the ROMS grid geometry static across time, same as
#'        MOM6's fixed z_levels vector, and keeps this loop cheap.
#'
#' -----------------------------------------------------------------------
#' EDIT THIS LINE to point at roms_get_grid.R:
source("/path/to/roms_get_grid.R")
#' -----------------------------------------------------------------------

suppressPackageStartupMessages(library(ncdf4))

# =========================================================================
# roms_cgridpos()  [ported from roms_cgridpos.m -- see roms_zslice.R]
# =========================================================================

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

# =========================================================================
# compute_HLD_roms_snapshot(): the ROMS analogue of compute_HLD_matrix(),
# for ONE time step across the whole grid
# =========================================================================
#
#   o2_arr : array (k, eta, xi) -- one time step, already unit-converted
#   z_pos  : array (k, eta, xi) -- POSITIVE-DOWN depths (bottom -> surface
#            ordering along k, i.e. k=1 is the seafloor, k=N is the
#            surface -- this is roms_get_grid.R's native ordering, just
#            sign-flipped from its usual negative-down convention so it
#            matches your MOM6 depth[] convention downstream)
#   mask   : matrix (eta, xi) -- 1 = ocean, 0 = land
#   threshold : O2 threshold, same units as o2_arr
#
# Returns a matrix (eta, xi) of HLD in meters, positive down, NA where
# the column is fully oxygenated (never crosses threshold) or is land.
#
# WHY NOT VECTORIZED THE WAY compute_HLD_matrix() IS:
#   Your MOM6 version can do `below <- o2_mat < threshold` and
#   `apply(below, 2, which...)` across ALL columns at once because every
#   column shares the exact same z_levels vector. In ROMS, z_r is a
#   different profile at every (eta,xi) point -- shallower over the
#   shelf, deeper offshore -- so there's no single shared depth axis to
#   vectorize a `which()` call across. This has to loop over grid
#   points. For a full domain x full time series this loop is the
#   expensive part -- see the batch section below for how to structure
#   that the same way your MOM6 row-chunked loop does.

compute_HLD_roms_snapshot <- function(o2_arr, z_pos, mask, threshold) {
  
  dims <- dim(o2_arr)
  n_depths <- dims[1]; n_eta <- dims[2]; n_xi <- dims[3]
  HLD <- matrix(NA_real_, n_eta, n_xi)
  
  for (j in seq_len(n_eta)) {
    for (i in seq_len(n_xi)) {
      
      if (!is.na(mask[j, i]) && mask[j, i] == 0) next  # land
      
      dcol <- o2_arr[, j, i]
      zcol <- z_pos[, j, i]
      if (any(is.na(dcol)) || any(is.na(zcol))) next
      
      # ---- surface-already-hypoxic special case -----------------------
      # [PORTED FROM: MOM6 compute_HLD_matrix()'s surf_hypoxic branch --
      #  this exact case was the bug missing from the earlier
      #  roms_isosurface_depth.R draft]
      if (dcol[n_depths] < threshold) {   # k = n_depths is the surface level
        HLD[j, i] <- 0
        next
      }
      
      # ---- scan downward from the surface for the first crossing ------
      # [conceptually descended from roms_isosurface.m's threshold-
      #  crossing idea; structurally your compute_HLD_matrix()'s
      #  linear-interpolation logic, applied per column because the
      #  depth axis isn't shared across columns here]
      for (k in n_depths:2) {
        if (dcol[k] >= threshold && dcol[k - 1] < threshold) {
          frac <- (threshold - dcol[k]) / (dcol[k - 1] - dcol[k])
          HLD[j, i] <- zcol[k] + frac * (zcol[k - 1] - zcol[k])
          break
        }
      }
      # if no crossing found, HLD[j,i] stays NA -- fully oxygenated column,
      # same meaning as your raw HLD_ts == NA case
    }
  }
  
  HLD
}

# =========================================================================
# roms_hld_timeseries(): batch driver -- ROMS analogue of your Part 4b
# chunk loop. Builds the grid once (fixed z_r, zeta = 0), then loops over
# time steps reading the full 3-D O2 field and computing one HLD snapshot
# per step.
# =========================================================================
#
#   grid_or_file : ROMS grid file, or an output file that also contains
#                  grid variables (h, mask_rho, lon_rho, lat_rho)
#   o2_file      : ROMS output file containing the O2 variable and
#                  s-coordinate parameters (theta_s, theta_b, etc.) --
#                  can be the same file as grid_or_file
#   var_name     : name of the oxygen variable in o2_file
#   n_times      : number of time steps to process (reads 1:n_times)
#   threshold    : O2 threshold in mmol/m3 (matching your Freeman value
#                  of 62.5)
#   unit_convert : function applied to the raw variable to get mmol/m3
#                  (default matches your mol/kg -> mmol/m3 conversion,
#                  rho_sw * 1000)
#
# Returns list(HLD, HLD_for_SHX, valid_extreme, lon, lat, mask, depth, grd)
#   HLD, HLD_for_SHX, valid_extreme : arrays (eta, xi, time)
#   depth : matrix (eta, xi) -- bottom depth, positive down (from grd$h),
#           used for the HLD_for_SHX NA-replacement, same role as
#           `depth[ilon,ilat]` / `bottom_depth_row` in your MOM6 code

roms_hld_timeseries <- function(grid_or_file, o2_file, var_name, n_times,
                                threshold = 62.5,
                                unit_convert = function(x) x * 1025 * 1000) {
  
  # ---- build the grid ONCE, zeta = 0 (fixed z_r) ---------------------------
  # [TRANSLATED FROM roms_get_grid.m -- tindex = 0 forces zeta = 0 inside
  #  roms_get_grid.R, same as MOM6's static z_levels]
  grd <- roms_get_grid(grid_or_file, scoord = o2_file, tindex = 0, no_zuv = TRUE)
  
  # ---- confirm/obtain rho-grid fields ---------------------------------------
  # [PORTED FROM roms_cgridpos.m]
  pos <- roms_cgridpos(dim(grd$z_r), grd)
  if (pos != "rho") {
    warning("O2 does not appear to be on the rho grid (found: ", pos,
            ") -- double check var_name")
  }
  
  z_pos <- -grd$z_r          # flip to positive-down, matches MOM6 convention
  mask  <- grd$mask_rho
  lon   <- grd$lon_rho
  lat   <- grd$lat_rho
  depth <- grd$h             # already positive-down bottom depth
  
  n_eta <- dim(mask)[1]; n_xi <- dim(mask)[2]
  
  HLD           <- array(NA_real_, dim = c(n_eta, n_xi, n_times))
  HLD_for_SHX   <- array(NA_real_, dim = c(n_eta, n_xi, n_times))
  valid_extreme <- array(FALSE,    dim = c(n_eta, n_xi, n_times))
  
  nc <- nc_open(o2_file)
  on.exit(nc_close(nc), add = TRUE)
  
  for (t in seq_len(n_times)) {
    
    if (t %% 20 == 0) cat("time step", t, "of", n_times, "\n")
    
    # ---- read one time step, reorder to (k, eta, xi) -----------------------
    # [mechanically the same block used in roms_zslice.R / roms_isosurface_depth.R,
    #  itself traced to roms_zslice.m's ncread(...) + permute() step]
    vinfo <- nc$var[[var_name]]
    ndims <- vinfo$ndims
    start <- rep(1, ndims); start[ndims] <- t
    count <- rep(-1, ndims); count[ndims] <- 1
    raw <- ncvar_get(nc, var_name, start = start, count = count, collapse_degen = TRUE)
    o2_arr <- aperm(raw, c(3, 2, 1))          # -> (k, eta, xi)
    o2_arr <- unit_convert(o2_arr)             # mol/kg -> mmol/m3, same as your Step 4
    
    HLD_t <- compute_HLD_roms_snapshot(o2_arr, z_pos, mask, threshold)
    
    valid_t <- !is.na(HLD_t)
    HLD_for_SHX_t <- HLD_t
    HLD_for_SHX_t[!valid_t] <- depth[!valid_t]   # [PORTED FROM: MOM6 Step 6 NA -> bottom_depth]
    HLD_for_SHX_t[mask == 0] <- NA               # keep land out of downstream stats
    
    HLD[, , t]           <- HLD_t
    HLD_for_SHX[, , t]   <- HLD_for_SHX_t
    valid_extreme[, , t] <- valid_t & (mask == 1)
  }
  
  list(HLD = HLD, HLD_for_SHX = HLD_for_SHX, valid_extreme = valid_extreme,
       lon = lon, lat = lat, mask = mask, depth = depth, grd = grd)
}

# =========================================================================
# DEMO -- edit and run this section
# =========================================================================

if (FALSE) {   # <-- flip to TRUE, or run manually
  
  grid_file <- "/path/to/roms_grid_or_output_file.nc"  # <-- edit
  o2_file   <- "/path/to/roms_output_with_O2.nc"        # <-- edit (can be same file)
  var_name  <- "O2"                                      # <-- edit to your variable name
  n_times   <- 390                                        # <-- edit: number of time steps
  O2_threshold <- 62.5                                     # Freeman 2 mg/L threshold, mmol/m3
  
  res <- roms_hld_timeseries(grid_file, o2_file, var_name, n_times,
                             threshold = O2_threshold)
  
  # From here on, everything is the same generic time-series logic you
  # already have for MOM6 -- compute_threshold_matrix(), merge_events(),
  # remove_short_events(), compute_anomaly(), characterize_events(),
  # fraction_over_time() -- none of that is ROMS- or MOM6-specific, so it
  # should drop straight in against res$HLD_for_SHX / res$valid_extreme
  # the same way it currently consumes HLD_for_SHX_mat / valid_extreme_mat.
  
  cat("Grid points with any hypoxia across the run:",
      sum(apply(res$valid_extreme, c(1, 2), any), na.rm = TRUE), "\n")
  
  # quick single-timestep map
  image(res$lon[1, ], res$lat[, 1], t(res$HLD_for_SHX[, , 1]),
        xlab = "lon", ylab = "lat", main = paste(var_name, "HLD, t=1"))
}
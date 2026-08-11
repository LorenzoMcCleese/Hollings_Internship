#' ROMS grid loader — R translation of roms_get_grid.m
#'
#' Loads horizontal (and optionally vertical) grid information from a ROMS
#' NetCDF grid/history/average/restart file, or updates an existing grid
#' list with vertical coordinates.

library('ncdf4')

# ---------------------------------------------------------------------------
# small NetCDF helpers
# ---------------------------------------------------------------------------

.nc_has_var <- function(nc, name) name %in% names(nc$var)
.nc_has_dim <- function(nc, name) name %in% names(nc$dim)

.nc_has_att <- function(nc, name, varid = 0) {
  res <- tryCatch(ncatt_get(nc, varid, name), error = function(e) list(hasatt = FALSE))
  isTRUE(res$hasatt)
}

.nc_get_att <- function(nc, name, varid = 0) {
  ncatt_get(nc, varid, name)$value
}

#' Read a 2-D field and transpose to (lat, lon) 
#' Returns NULL (with a message) if the variable is not present.
.read2d <- function(nc, varname, warn = TRUE) {
  if (!.nc_has_var(nc, varname)) {
    if (warn) message("Variable not found: ", varname)
    return(NULL)
  }
  v <- ncvar_get(nc, varname)
  if (is.null(dim(v))) v <- matrix(v, nrow = 1)
  t(v)
}

#' Read a possibly time-dependent 2-D field at a given time index (1-based),
.read2d_at_time <- function(nc, varname, tindex, warn = TRUE) {
  if (!.nc_has_var(nc, varname)) {
    if (warn) message("Variable not found: ", varname)
    return(NULL)
  }
  vinfo <- nc$var[[varname]]
  ndims <- vinfo$ndims
  start <- rep(1, ndims)
  count <- rep(-1, ndims)
  # assume the time (unlimited / last-listed-in-ncdump) dimension is the
  # LAST R dimension, matching ncdf4's default reversed ordering
  start[ndims] <- tindex
  count[ndims] <- 1
  v <- ncvar_get(nc, varname, start = start, count = count, collapse_degen = TRUE)
  if (is.null(dim(v))) v <- matrix(v, nrow = 1)
  t(v)
}

# ---------------------------------------------------------------------------
# uvp_masks: derive u/v/psi masks from mask_rho (CROCO-style grid files)
# mask_rho supplied in (lat, lon) = (j, i) order; returns list in same order
# ---------------------------------------------------------------------------

uvp_masks <- function(mask_rho) {
  Mp <- nrow(mask_rho); Lp <- ncol(mask_rho)
  M <- Mp - 1; L <- Lp - 1
  umask  <- mask_rho[, 1:L,  drop = FALSE] * mask_rho[, 2:Lp, drop = FALSE]
  vmask  <- mask_rho[1:M, , drop = FALSE] * mask_rho[2:Mp, , drop = FALSE]
  pmask  <- mask_rho[1:M, 1:L, drop = FALSE] * mask_rho[1:M, 2:Lp, drop = FALSE] *
    mask_rho[2:Mp, 1:L, drop = FALSE] * mask_rho[2:Mp, 2:Lp, drop = FALSE]
  list(umask = umask, vmask = vmask, pmask = pmask)
}

# ---------------------------------------------------------------------------
# stretching(): port of ROMS stretching.m
#   Vstretching: 1=Song&Haidvogel94, 2=Shchepetkin05, 3=Geyer, 4=Shchepetkin10,
#                5=Souza et al. 2015
#   kgrid: 0 = rho points (N levels), 1 = w points (N+1 levels)
# Returns list(s = s-coordinate, C = stretching curve)
# ---------------------------------------------------------------------------

stretching <- function(Vstretching, theta_s, theta_b, hc, N, kgrid, report = FALSE) {
  
  Np <- N + 1
  ds <- 1.0 / N
  
  if (kgrid == 1) {
    lev <- 0:N
    s <- (lev - N) * ds
  } else {
    lev <- (1:N) - 0.5
    s <- (lev - N) * ds
  }
  
  if (Vstretching == 1) {
    if (theta_s > 0) {
      Ptheta <- sinh(theta_s * s) / sinh(theta_s)
      Rtheta <- tanh(theta_s * (s + 0.5)) / (2.0 * tanh(0.5 * theta_s)) - 0.5
      C <- (1.0 - theta_b) * Ptheta + theta_b * Rtheta
    } else {
      C <- s
    }
    
  } else if (Vstretching == 2) {
    alfa <- 1.0; beta <- 1.0
    if (theta_s > 0) {
      Csur <- (1.0 - cosh(theta_s * s)) / (cosh(theta_s) - 1.0)
      if (theta_b > 0) {
        Cbot <- -1.0 + sinh(theta_b * (s + 1.0)) / sinh(theta_b)
        weight <- (s + 1.0)^alfa * (1.0 + (alfa / beta) * (1.0 - (s + 1.0)^beta))
        C <- weight * Csur + (1.0 - weight) * Cbot
      } else {
        C <- Csur
      }
    } else {
      C <- s
    }
    
  } else if (Vstretching == 3) {
    # R. Geyer BBL-refinement stretching (reconstructed from published
    # formula; verify against source if precision near the bed matters)
    alpha <- 3.0; beta <- 2.0
    Cbot <- log(cosh(alpha * (s + 1.0)^beta)) / log(cosh(alpha)) - 1.0
    Csur <- -log(cosh(alpha * abs(s)^beta)) / log(cosh(alpha))
    weight <- (1.0 - tanh(alpha * (s + 0.5))) / 2.0
    C <- weight * Cbot + (1.0 - weight) * Csur
    
  } else if (Vstretching == 4) {
    if (theta_s > 0) {
      Csur <- (1.0 - cosh(theta_s * s)) / (cosh(theta_s) - 1.0)
    } else {
      Csur <- -s^2
    }
    if (theta_b > 0) {
      Cbot <- (exp(theta_b * Csur) - 1.0) / (1.0 - exp(-theta_b))
      C <- Cbot
    } else {
      C <- Csur
    }
    
  } else if (Vstretching == 5) {
    # Souza et al. (2015)
    if (kgrid == 1) {
      lev <- 0:N
      s <- -(lev * lev - 2 * lev * N + lev + N * N - N) / (N * N - N) -
        0.01 * (lev * lev - lev * N) / (1 - N)
      s[1] <- -1.0
    } else {
      lev <- (1:N) - 0.5
      s <- -(lev * lev - 2 * lev * N + lev + N * N - N) / (N * N - N) -
        0.01 * (lev * lev - lev * N) / (1 - N)
    }
    if (theta_s > 0) {
      Csur <- (1.0 - cosh(theta_s * s)) / (cosh(theta_s) - 1.0)
    } else {
      Csur <- -s^2
    }
    if (theta_b > 0) {
      Cbot <- (exp(theta_b * Csur) - 1.0) / (1.0 - exp(-theta_b))
      C <- Cbot
    } else {
      C <- Csur
    }
    
  } else {
    stop("Unknown Vstretching = ", Vstretching)
  }
  
  if (report) {
    message(sprintf("stretching: Vstretching=%d theta_s=%g theta_b=%g N=%d kgrid=%d",
                    Vstretching, theta_s, theta_b, N, kgrid))
  }
  
  list(s = s, C = C)
}

# ---------------------------------------------------------------------------
# set_depth(): port of ROMS set_depth.m
#   igrid: 1=RHO, 2=PSI, 3=U, 4=V, 5=W
#   h, zeta supplied as 2-D matrices in (xi, eta) order (i.e. matching the
#   MATLAB convention of passing h' into set_depth -- see roms_get_grid()
#   below for how this is arranged)
# Returns a 3-D array z[xi, eta, k]
# ---------------------------------------------------------------------------

set_depth <- function(Vtransform, Vstretching, theta_s, theta_b, hc, N,
                      igrid, h, zeta, report = FALSE) {
  
  Lp <- nrow(h); Mp <- ncol(h)
  L <- Lp - 1; M <- Mp - 1
  
  if (igrid == 1) {
    hgrid <- h; zetagrid <- zeta
  } else if (igrid == 2) {
    hgrid <- 0.25 * (h[1:L, 1:M] + h[2:Lp, 1:M] + h[1:L, 2:Mp] + h[2:Lp, 2:Mp])
    zetagrid <- 0.25 * (zeta[1:L, 1:M] + zeta[2:Lp, 1:M] + zeta[1:L, 2:Mp] + zeta[2:Lp, 2:Mp])
  } else if (igrid == 3) {
    hgrid <- 0.5 * (h[1:L, 1:Mp] + h[2:Lp, 1:Mp])
    zetagrid <- 0.5 * (zeta[1:L, 1:Mp] + zeta[2:Lp, 1:Mp])
  } else if (igrid == 4) {
    hgrid <- 0.5 * (h[1:Lp, 1:M] + h[1:Lp, 2:Mp])
    zetagrid <- 0.5 * (zeta[1:Lp, 1:M] + zeta[1:Lp, 2:Mp])
  } else if (igrid == 5) {
    hgrid <- h; zetagrid <- zeta
  } else {
    stop("Unknown igrid = ", igrid)
  }
  
  kgrid <- if (igrid == 5) 1 else 0
  sc <- stretching(Vstretching, theta_s, theta_b, hc, N, kgrid, report)
  s <- sc$s; C <- sc$C
  
  Nout <- if (igrid == 5) N + 1 else N
  
  Lr <- nrow(hgrid); Mr <- ncol(hgrid)
  z <- array(0, dim = c(Lr, Mr, Nout))
  
  if (Vtransform == 1) {
    for (k in seq_len(Nout)) {
      z0 <- hc * (s[k] - C[k]) + C[k] * hgrid
      z[, , k] <- z0 + zetagrid * (1.0 + z0 / hgrid)
    }
  } else if (Vtransform == 2) {
    for (k in seq_len(Nout)) {
      z0 <- (hc * s[k] + C[k] * hgrid) / (hc + hgrid)
      z[, , k] <- zetagrid + (zetagrid + hgrid) * z0
    }
  } else {
    stop("Unknown Vtransform = ", Vtransform)
  }
  
  z
}

# ---------------------------------------------------------------------------
# roms_get_scoord: resolve s-coordinate parameters from a file, a numeric
# vector, or a previously-built grd list
# ---------------------------------------------------------------------------

roms_get_scoord <- function(scoord) {
  
  if (is.character(scoord)) {
    
    nc <- nc_open(scoord)
    on.exit(nc_close(nc))
    
    iscroco <- !.nc_has_var(nc, "theta_s")
    
    if (!iscroco) {
      theta_s <- ncvar_get(nc, "theta_s")
      theta_b <- ncvar_get(nc, "theta_b")
      hc <- ncvar_get(nc, "hc")
      Tcline <- if (.nc_has_var(nc, "Tcline")) ncvar_get(nc, "Tcline") else hc
      N <- nc$dim[["s_rho"]]$len
      Vtransform  <- if (.nc_has_var(nc, "Vtransform"))  ncvar_get(nc, "Vtransform")  else 1
      Vstretching <- if (.nc_has_var(nc, "Vstretching")) ncvar_get(nc, "Vstretching") else 1
    } else {
      Vtransform <- 2
      Vstretching <- 4
      theta_s <- .nc_get_att(nc, "theta_s")
      theta_b <- .nc_get_att(nc, "theta_b")
      Tcline  <- .nc_get_att(nc, "Tcline")
      N <- nc$dim[["s_rho"]]$len
    }
    
  } else if (is.list(scoord)) {
    
    # previously loaded grd structure
    theta_s <- scoord$theta_s
    theta_b <- scoord$theta_b
    Tcline  <- scoord$Tcline
    N       <- scoord$N
    Vtransform  <- scoord$Vtransform
    Vstretching <- scoord$Vstretching
    
  } else {
    
    # numeric vector of parameters
    theta_s <- scoord[1]
    theta_b <- scoord[2]
    Tcline  <- scoord[3]
    N       <- scoord[4]
    if (length(scoord) < 5) {
      Vtransform  <- 1
      Vstretching <- 1
    } else {
      Vtransform  <- scoord[5]
      Vstretching <- scoord[6]
    }
  }
  
  list(theta_s = theta_s, theta_b = theta_b, Tcline = Tcline, N = N,
       Vtransform = Vtransform, Vstretching = Vstretching)
}

# ---------------------------------------------------------------------------
# roms_get_grid: main entry point
#
#   grd_file : path to ROMS grid/output NetCDF file, OR an existing grd list
#   scoord   : NULL, a file path, a numeric vector (4 or 6 elements), or a
#              grd/scoord list -- see roms_get_scoord()
#   tindex   : NULL / 0 -> zeta = 0
#              positive integer -> read zeta (and optionally wet/dry masks)
#                                  at that time index (1-based) from the
#                                  output file
#              matrix matching dim(h) -> used directly as zeta
#   no_zuv   : if TRUE, skip computing z_u / z_v (cell-centre and edge)
#   use_wetdry_mask : if TRUE and tindex is set, read wet/dry masks when
#                      present (replaces MATLAB's getpref() switch)
#
# Returns a list (grd) with the same field names as the MATLAB version.
# All 2-D fields are (lat, lon) = (j, i); z_r/z_w/z_u/z_v are (k, lat, lon).
# ---------------------------------------------------------------------------

roms_get_grid <- function(grd_file, scoord = NULL, tindex = NULL, no_zuv = FALSE,
                          use_wetdry_mask = FALSE) {
  
  if (is.list(grd_file)) {
    grd <- grd_file
    grd_file_path <- grd$grd_file
  } else {
    
    grd <- list(grd_file = grd_file)
    grd_file_path <- grd_file
    nc <- nc_open(grd_file)
    on.exit(nc_close(nc), add = TRUE)
    
    # ---- basic 2-D fields --------------------------------------------
    varlist <- c("mask_rho", "mask_psi", "mask_u", "mask_v", "h", "pm", "pn",
                 "f", "angle", "dmde", "dndx", "visc_factor", "diff_factor")
    for (vname in varlist) {
      val <- .read2d(nc, vname, warn = TRUE)
      if (!is.null(val)) {
        grd[[vname]] <- val
      } else if (vname == "angle" && !is.null(grd$h)) {
        grd$angle <- matrix(0, nrow(grd$h), ncol(grd$h))
      } else if (vname == "h") {
        message("Using initial bath for h")
        bath <- ncvar_get(nc, "bath", start = c(1, 1, 1), count = c(-1, -1, 1))
        grd$h <- t(bath)
      }
    }
    
    # ---- CROCO-style: derive u/v/psi masks from mask_rho --------------
    if (!is.null(grd$mask_rho) && is.null(grd$mask_u)) {
      um <- uvp_masks(grd$mask_rho)
      grd$mask_u   <- um$umask
      grd$mask_v   <- um$vmask
      grd$mask_psi <- um$pmask
    }
    
    # ---- x/y coordinates (if present) ----------------------------------
    if (.nc_has_var(nc, "x_rho")) {
      for (vname in c("x_rho", "y_rho", "x_u", "y_u", "x_v", "y_v", "x_psi", "y_psi")) {
        val <- .read2d(nc, vname, warn = TRUE)
        if (!is.null(val)) grd[[vname]] <- val
      }
    }
    
    # ---- lon/lat coordinates, with x/y fallback -------------------------
    latlon_vars <- c("lon_rho", "lat_rho", "lon_psi", "lat_psi",
                     "lon_v", "lat_v", "lon_u", "lat_u")
    got_nolatlon <- FALSE
    for (vname in latlon_vars) {
      val <- .read2d(nc, vname, warn = FALSE)
      if (!is.null(val)) {
        grd[[vname]] <- val
      } else {
        usevname <- if (startsWith(vname, "lon")) sub("lon", "x", vname) else sub("lat", "y", vname)
        if (!is.null(grd[[usevname]])) {
          grd[[vname]] <- grd[[usevname]]
        }
        got_nolatlon <- TRUE
      }
    }
    if (got_nolatlon) {
      grd$nolatlon <- TRUE
      grd$merc <- FALSE
    }
    
    # ---- CROCO-style: derive u/v/psi lon/lat from lon_rho/lat_rho -------
    if (!is.null(grd$lon_rho) && is.null(grd$lon_u)) {
      Mp <- nrow(grd$lon_rho); Lp <- ncol(grd$lon_rho)
      M <- Mp - 1; L <- Lp - 1
      xi_u    <- matrix(rep(seq(0.5, L - 0.5, by = 1), each = Mp),   nrow = Mp)
      eta_u   <- matrix(rep(0:M, times = L),                        nrow = Mp)
      xi_v    <- matrix(rep(0:L, each = M),                         nrow = M)
      eta_v   <- matrix(rep(seq(0.5, M - 0.5, by = 1), times = Lp),  nrow = M)
      xi_psi  <- matrix(rep(seq(0.5, L - 0.5, by = 1), each = M),    nrow = M)
      eta_psi <- matrix(rep(seq(0.5, M - 0.5, by = 1), times = L),   nrow = M)
      
      bilinear_interp <- function(field, xi_t, eta_t) {
        # field defined on integer xi=0:L (cols), eta=0:M (rows)
        xi_idx  <- xi_t + 1
        eta_idx <- eta_t + 1
        x0 <- floor(xi_idx); x1 <- pmin(x0 + 1, ncol(field))
        y0 <- floor(eta_idx); y1 <- pmin(y0 + 1, nrow(field))
        fx <- xi_idx - x0; fy <- eta_idx - y0
        x0 <- pmax(x0, 1); y0 <- pmax(y0, 1)
        out <- matrix(NA_real_, nrow(xi_t), ncol(xi_t))
        for (i in seq_len(nrow(xi_t))) {
          for (j in seq_len(ncol(xi_t))) {
            v00 <- field[y0[i, j], x0[i, j]]
            v10 <- field[y0[i, j], x1[i, j]]
            v01 <- field[y1[i, j], x0[i, j]]
            v11 <- field[y1[i, j], x1[i, j]]
            out[i, j] <- v00 * (1 - fx[i, j]) * (1 - fy[i, j]) +
              v10 * fx[i, j] * (1 - fy[i, j]) +
              v01 * (1 - fx[i, j]) * fy[i, j] +
              v11 * fx[i, j] * fy[i, j]
          }
        }
        out
      }
      
      grd$lon_u   <- bilinear_interp(grd$lon_rho, xi_u,   eta_u)
      grd$lat_u   <- bilinear_interp(grd$lat_rho, xi_u,   eta_u)
      grd$lon_v   <- bilinear_interp(grd$lon_rho, xi_v,   eta_v)
      grd$lat_v   <- bilinear_interp(grd$lat_rho, xi_v,   eta_v)
      grd$lon_psi <- bilinear_interp(grd$lon_rho, xi_psi, eta_psi)
      grd$lat_psi <- bilinear_interp(grd$lat_rho, xi_psi, eta_psi)
    }
    
    # ---- bounding box / perimeter / corners ------------------------------
    if (!is.null(grd$lon_psi)) {
      grd$bounding_box <- c(min(grd$lon_psi), max(grd$lon_psi),
                            min(grd$lat_psi), max(grd$lat_psi))
      lon_psi <- grd$lon_psi; lat_psi <- grd$lat_psi
      grd$perimeter <- cbind(
        lon = c(lon_psi[1, ], lon_psi[, ncol(lon_psi)],
                rev(lon_psi[nrow(lon_psi), ]), rev(lon_psi[, 1])),
        lat = c(lat_psi[1, ], lat_psi[, ncol(lat_psi)],
                rev(lat_psi[nrow(lat_psi), ]), rev(lat_psi[, 1]))
      )
    }
    if (!is.null(grd$lon_rho)) {
      lr <- grd$lon_rho; la <- grd$lat_rho
      grd$corners <- rbind(
        c(lr[nrow(lr), 1],       la[nrow(la), 1]),
        c(lr[1, 1],               la[1, 1]),
        c(lr[1, ncol(lr)],        la[1, ncol(la)]),
        c(lr[nrow(lr), ncol(lr)], la[nrow(la), ncol(la)])
      )
    }
    
    # ---- misc optional variables ------------------------------------------
    for (vname in c("rdrag", "rdrag2", "ZoBot", "wtype_grid", "diff_factor", "visc_factor")) {
      if (.nc_has_var(nc, vname)) {
        grd[[vname]] <- .read2d(nc, vname, warn = FALSE)
      }
    }
    
    # ---- masks ---------------------------------------------------------
    if (!is.null(grd$mask_rho)) {
      grd$mask_rho_nan <- grd$mask_rho
      grd$mask_rho_nan[grd$mask_rho_nan == 0] <- NA
    } else {
      grd$mask_rho <- matrix(1, nrow(grd$h), ncol(grd$h))
      grd$mask_rho_nan <- grd$mask_rho
      grd$mask_u   <- matrix(1, nrow(grd$h), ncol(grd$h) - 1)
      grd$mask_v   <- matrix(1, nrow(grd$h) - 1, ncol(grd$h))
      grd$mask_psi <- matrix(1, nrow(grd$h) - 1, ncol(grd$h) - 1)
      grd$nomask <- 1
    }
    
    # ---- coastline data, if present ----------------------------------------
    if (.nc_has_var(nc, "lon_coast")) {
      grd$lon_coast <- ncvar_get(nc, "lon_coast")
      grd$lat_coast <- ncvar_get(nc, "lat_coast")
    }
    
    # ---- wet/dry masks -------------------------------------------------
    if (!is.null(tindex) && length(tindex) == 1 && tindex != 0) {
      haswetdry <- .nc_has_var(nc, "wetdry_mask_rho")
      if (haswetdry && use_wetdry_mask) {
        for (vname in c("wetdry_mask_rho", "wetdry_mask_psi",
                        "wetdry_mask_u", "wetdry_mask_v")) {
          grd[[vname]] <- .read2d_at_time(nc, vname, tindex, warn = TRUE)
        }
      }
    }
    
    # ---- refinement grid metadata ---------------------------------------
    if (.nc_has_att(nc, "refine_factor")) {
      grd$refine_factor <- .nc_get_att(nc, "refine_factor")
      for (vname in c("parent_Imin", "parent_Imax", "parent_Jmin", "parent_Jmax")) {
        if (.nc_has_att(nc, vname)) grd[[vname]] <- .nc_get_att(nc, vname)
      }
    }
    
  } # end loading 2-D fields
  
  # ==========================================================================
  # vertical coordinates
  # ==========================================================================
  
  if (!is.null(scoord)) {
    
    h <- grd$h
    Mp <- nrow(h); Lp <- ncol(h)
    L <- Lp - 1; M <- Mp - 1
    
    sc <- roms_get_scoord(scoord)
    theta_s <- as.numeric(sc$theta_s)
    theta_b <- as.numeric(sc$theta_b)
    Tcline  <- as.numeric(sc$Tcline)
    N       <- as.integer(sc$N)
    Vtransform  <- as.numeric(sc$Vtransform)
    Vstretching <- as.numeric(sc$Vstretching)
    
    hc <- Tcline
    if (Vtransform == 1) hc <- min(Tcline, min(h))
    
    sc_rho_c <- stretching(Vstretching, theta_s, theta_b, hc, N, 0, FALSE)
    sc_w_c   <- stretching(Vstretching, theta_s, theta_b, hc, N, 1, FALSE)
    s_rho <- sc_rho_c$s; Cs_r <- sc_rho_c$C
    s_w   <- sc_w_c$s;   Cs_w <- sc_w_c$C
    
    # ---- zeta -----------------------------------------------------------
    zeta <- matrix(0, Mp, Lp)  # default, in (lat, lon) order like grd$h
    
    if (!is.null(tindex)) {
      if (length(tindex) == 1) {
        if (tindex == 0) {
          # zeta stays zero
        } else {
          if (is.character(scoord)) {
            zeta <- .read2d_at_time(nc_open(scoord), "zeta", tindex, warn = TRUE)
            if (is.null(zeta)) {
              warning("zeta not found in ", scoord, ". Assuming zeta=0.")
              zeta <- matrix(0, Mp, Lp)
            }
          } else {
            warning("Cannot process zeta from file(2) when scoord parameters ",
                    "are input as a vector or list")
            message("Reading zeta from ", grd_file_path, " for record ", tindex)
            nc2 <- nc_open(grd_file_path)
            zeta <- .read2d_at_time(nc2, "zeta", tindex, warn = TRUE)
            nc_close(nc2)
            if (is.null(zeta)) zeta <- matrix(0, Mp, Lp)
          }
        }
      } else {
        # tindex is a 2-D field of zeta values, must match dim(h)
        if (!all(dim(tindex) == dim(h))) {
          stop("input tindex as zeta does not match grid dimensions")
        }
        zeta <- tindex
      }
    }
    grd$zeta <- zeta
    
    # ---- rho points -------------------------------------------------------
    # transpose h/zeta to (xi, eta) order to match the orientation the
    # original code passes into set_depth (h', zeta')
    ht    <- t(h)
    zetat <- t(zeta)
    
    z_r <- set_depth(Vtransform, Vstretching, theta_s, theta_b, hc, N,
                     1, ht, zetat, FALSE)
    grd$z_r <- aperm(z_r, c(3, 2, 1))   # -> (k, eta, xi) == (k, lat, lon)
    
    # ---- w points -----------------------------------------------------
    z_w <- set_depth(Vtransform, Vstretching, theta_s, theta_b, hc, N,
                     5, ht, zetat, FALSE)
    grd$z_w <- aperm(z_w, c(3, 2, 1))
    
    # ---- cell thickness -------------------------------------------------
    dz <- array(0, dim(grd$z_r))
    for (k in seq_len(N)) dz[k, , ] <- grd$z_w[k + 1, , ] - grd$z_w[k, , ]
    grd$dz <- dz
    
    # ---- cell area / volume -----------------------------------------------
    if (!is.null(grd$pm) && !is.null(grd$pn)) {
      grd$dA <- 1 / (grd$pm * grd$pn)
      dV <- array(0, dim(grd$dz))
      for (k in seq_len(N)) dV[k, , ] <- grd$dA * grd$dz[k, , ]
      grd$dV <- dV
    }
    
    if (!isTRUE(no_zuv)) {
      # u-points (cell centres in vertical)
      z_u <- set_depth(Vtransform, Vstretching, theta_s, theta_b, hc, N,
                       3, ht, zetat, FALSE)
      grd$z_u <- aperm(z_u, c(3, 2, 1))
      
      # u-points (cell edges in vertical): average adjacent w-level depths
      # z_w is (xi, eta, Nw) here (pre-permute); recompute from z_w array
      z_w_xiEta <- aperm(grd$z_w, c(3, 2, 1))  # back to (xi, eta, Nw)
      z_uw <- 0.5 * (z_w_xiEta[1:L, 1:Mp, ] + z_w_xiEta[2:Lp, 1:Mp, ])
      grd$z_uw <- aperm(z_uw, c(3, 2, 1))
      
      # v-points (cell centres in vertical)
      z_v <- set_depth(Vtransform, Vstretching, theta_s, theta_b, hc, N,
                       4, ht, zetat, FALSE)
      grd$z_v <- aperm(z_v, c(3, 2, 1))
      
      # v-points (cell edges in vertical)
      z_vw <- 0.5 * (z_w_xiEta[1:Lp, 1:M, ] + z_w_xiEta[1:Lp, 2:Mp, ])
      grd$z_vw <- aperm(z_vw, c(3, 2, 1))
    }
    
    grd$Vtransform  <- Vtransform
    grd$Vstretching <- Vstretching
    grd$theta_s <- theta_s
    grd$theta_b <- theta_b
    grd$Tcline  <- Tcline
    grd$N  <- N
    grd$hc <- hc
    grd$sc_w <- s_w
    grd$Cs_w <- Cs_w
    grd$sc_r <- s_rho
    grd$Cs_r <- Cs_r
    grd$s_w  <- s_w
    grd$s_rho <- s_rho
  }
  
  grd
}


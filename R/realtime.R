#' Spatially interpolate gauge readings onto a grid
#'
#' Takes point observations (e.g. current gauge readings or recent rainfall
#' totals) and interpolates them onto a spatial grid using either inverse
#' distance weighting (IDW) or ordinary kriging.
#'
#' IDW is implemented internally.  Kriging requires the \pkg{gstat} package;
#' a helpful error is raised if it is not installed.
#'
#' @param readings_sf  An sf POINT object with a numeric column containing
#'   the value to interpolate.  The column is identified by the `value_col`
#'   argument.
#' @param grid  An sf POINT object, sf POLYGON grid, or terra SpatRaster
#'   defining the output locations.  If a SpatRaster is provided, its cell
#'   centroids are used as interpolation targets.
#' @param method  Character. `"idw"` (default) or `"kriging"`.
#' @param value_col  Character. Name of the column in `readings_sf` containing
#'   the values to interpolate.  Default `"value"`. Gauges with no value are left out.
#' @param idw_power  Numeric. Power parameter for IDW (default 2).
#'
#' @return An sf POINT object (matching `grid` locations) with an added
#'   `interpolated` column containing the interpolated values.
#'
#' @seealso [assign_flood_warning_areas()]
#'
#' @examples
#' \dontrun{
#' readings <- sf::st_as_sf(
#'   data.frame(easting = c(350000, 360000), northing = c(280000, 285000),
#'              value = c(4.2, 6.1)),
#'   coords = c("easting", "northing"), crs = 27700
#' )
#' grid_pts <- sf::st_as_sf(
#'   expand.grid(easting = seq(345000, 365000, 1000),
#'               northing = seq(275000, 290000, 1000)),
#'   coords = c("easting", "northing"), crs = 27700
#' )
#' spatial_interpolate_readings(readings, grid_pts, method = "idw")
#' }
#'
#' @export
spatial_interpolate_readings <- function(readings_sf,
                                         grid,
                                         method    = "idw",
                                         value_col = "value",
                                         idw_power = 2) {
  method <- match.arg(method, c("idw", "kriging"))

  if (!inherits(readings_sf, "sf")) {
    stop("readings_sf must be an sf object.", call. = FALSE)
  }
  if (!value_col %in% names(readings_sf)) {
    stop("readings_sf does not contain column '", value_col, "'.", call. = FALSE)
  }

  # Resolve grid to sf POINT targets
  if (inherits(grid, "SpatRaster")) {
    grid_pts <- sf::st_as_sf(
      as.data.frame(terra::xyFromCell(grid, seq_len(terra::ncell(grid)))),
      coords = c("x", "y"),
      crs    = terra::crs(grid)
    )
  } else {
    grid_pts <- sf::st_centroid(grid)
  }

  # Align CRS
  grid_pts <- sf::st_transform(grid_pts, crs = sf::st_crs(readings_sf))

  # A gauge with no reading has nothing to say about the points round it.
  readings_sf <- readings_sf[is.finite(readings_sf[[value_col]]), ]
  if (nrow(readings_sf) == 0L) {
    stop("readings_sf has no readings in '", value_col, "'.", call. = FALSE)
  }
  values <- readings_sf[[value_col]]

  if (method == "idw") {
    interp_vals <- .idw_interpolate(readings_sf, grid_pts, values, idw_power)
  } else {
    if (!requireNamespace("gstat", quietly = TRUE)) {
      stop(
        "Package 'gstat' is required for kriging interpolation.\n",
        "Install it with: install.packages('gstat')",
        call. = FALSE
      )
    }
    interp_vals <- .kriging_interpolate(readings_sf, grid_pts, value_col)
  }

  grid_pts$interpolated <- interp_vals
  grid_pts
}


#' @keywords internal
#' @noRd
.idw_interpolate <- function(pts, targets, values, power) {
  obs_coords  <- sf::st_coordinates(pts)
  targ_coords <- sf::st_coordinates(targets)

  vapply(seq_len(nrow(targ_coords)), function(i) {
    dx   <- obs_coords[, "X"] - targ_coords[i, "X"]
    dy   <- obs_coords[, "Y"] - targ_coords[i, "Y"]
    dist <- sqrt(dx^2 + dy^2)

    # If target coincides with an observation, return exact value
    exact <- which(dist == 0)
    if (length(exact)) return(values[exact[1L]])

    w <- 1 / dist^power
    sum(w * values) / sum(w)
  }, numeric(1L))
}


#' @keywords internal
#' @noRd
.kriging_interpolate <- function(pts, targets, value_col) {
  # Convert to sp for gstat compatibility
  pts_sp  <- methods::as(pts, "Spatial")
  targ_sp <- methods::as(targets, "Spatial")

  formula_str <- stats::as.formula(paste(value_col, "~ 1"))
  vgm   <- gstat::fit.variogram(gstat::variogram(formula_str, pts_sp),
                                  gstat::vgm("Sph"))
  krige_out <- gstat::krige(formula_str, pts_sp, targ_sp, model = vgm,
                             debug.level = 0)
  krige_out$var1.pred
}


#' Distances between gauges along a river network
#'
#' Snaps each gauge to the nearest point on the network, then finds the shortest path along the
#' network between every pair. It takes no account of the direction of flow, so two gauges on
#' different tributaries are joined through the confluence.
#'
#' Reaches join where they share a vertex: a tributary that stops short of the main river, or that
#' meets it between two of its vertices, is not joined to it.
#'
#' These are lengths, not travel times. To turn them into times, divide by a flow velocity for each
#' reach.
#'
#' Needs the \pkg{igraph} package.
#'
#' @param gauges  An sf POINT object or data.frame with coordinate columns.
#' @param network  An sf LINESTRING or MULTILINESTRING object representing the river network, in a
#'   projected CRS such as British National Grid.
#'
#' @return A symmetric matrix of path lengths in the network's units (metres on British National
#'   Grid). Row and column names are the gauges' `notation`, or their numbers. The diagonal is 0,
#'   and a pair with no path between them is `Inf`.
#'
#' @export
travel_time_matrix <- function(gauges, network) {
  if (!inherits(network, "sf")) {
    stop("network must be an sf LINESTRING object.", call. = FALSE)
  }
  if (isTRUE(sf::st_is_longlat(network))) {
    stop("network must be in a projected CRS, such as EPSG:27700, so its lengths are in metres.",
         call. = FALSE)
  }
  if (!requireNamespace("igraph", quietly = TRUE)) {
    stop("Package 'igraph' is required for travel_time_matrix().\n",
         "Install it with: install.packages('igraph')", call. = FALSE)
  }

  pts <- as_sf_points(gauges, crs = sf::st_crs(network))
  ids <- .gauge_names(pts)
  graph <- .network_with_gauges(sf::st_coordinates(pts), .network_segments(network))
  out <- igraph::distances(graph, v = paste0("gauge", seq_along(ids)),
                           to = paste0("gauge", seq_along(ids)), mode = "all",
                           weights = igraph::E(graph)$length)
  dimnames(out) <- list(ids, ids)
  out
}

# The network's straight segments: one row each, with the coordinates of both ends.
.network_segments <- function(network) {
  # Through MULTILINESTRING, so that a mixed or multi-part network keeps every part.
  lines <- sf::st_cast(sf::st_cast(sf::st_geometry(network), "MULTILINESTRING"), "LINESTRING")
  xy    <- sf::st_coordinates(lines)
  n     <- nrow(xy)
  same  <- xy[-1L, "L1"] == xy[-n, "L1"]
  seg   <- cbind(x0 = xy[-n, "X"], y0 = xy[-n, "Y"], x1 = xy[-1L, "X"], y1 = xy[-1L, "Y"])
  seg   <- seg[same, , drop = FALSE]
  seg[seg[, "x0"] != seg[, "x1"] | seg[, "y0"] != seg[, "y1"], , drop = FALSE]
}

# The network as a graph whose nodes are its vertices, to the nearest millimetre, and the gauges,
# each put in the segment it is nearest to.
.network_with_gauges <- function(xy, seg) {
  dx   <- seg[, "x1"] - seg[, "x0"]
  dy   <- seg[, "y1"] - seg[, "y0"]
  size <- sqrt(dx^2 + dy^2)
  key  <- function(x, y) sprintf("%.3f %.3f", x, y)
  from <- key(seg[, "x0"], seg[, "y0"])
  to   <- key(seg[, "x1"], seg[, "y1"])

  on    <- integer(nrow(xy))
  along <- numeric(nrow(xy))
  for (i in seq_len(nrow(xy))) {
    share <- ((xy[i, "X"] - seg[, "x0"]) * dx + (xy[i, "Y"] - seg[, "y0"]) * dy) / size^2
    share <- pmin(pmax(share, 0), 1)
    away  <- (seg[, "x0"] + share * dx - xy[i, "X"])^2 + (seg[, "y0"] + share * dy - xy[i, "Y"])^2
    on[i]    <- which.min(away)
    along[i] <- share[on[i]] * size[on[i]]
  }

  # A segment that holds gauges becomes a chain: its start, its gauges in order, its end.
  held <- unique(on)
  chains <- lapply(held, function(k) {
    g <- which(on == k)
    g <- g[order(along[g])]
    data.frame(from = c(from[k], paste0("gauge", g)), to = c(paste0("gauge", g), to[k]),
               length = diff(c(0, along[g], size[k])))
  })
  whole <- setdiff(seq_along(size), held)
  edges <- rbind(data.frame(from = from[whole], to = to[whole], length = size[whole]),
                 do.call(rbind, chains))
  igraph::graph_from_data_frame(edges, directed = FALSE)
}


#' Link gauges to downstream Flood Warning Areas via spatial join
#'
#' Performs a spatial join between gauge locations and Flood Warning Area (FWA)
#' polygons.  Each gauge is assigned to the FWA(s) it falls within.  Gauges
#' that do not fall within any FWA are retained with `NA` in the FWA columns.
#'
#' @param gauges  An sf POINT object or data.frame with coordinate columns.
#' @param fwa_polygons  An sf POLYGON object containing Flood Warning Areas.
#'   Must contain at minimum an identifier column (auto-detected as `fwa_id`,
#'   `notation`, or `id`).
#'
#' @return A data.frame with one row per (gauge, FWA) match.  Columns include
#'   all columns from `gauges` (minus geometry) and from `fwa_polygons` (minus
#'   geometry).  A `notation` column is included if present in `gauges`.
#'
#' @export
assign_flood_warning_areas <- function(gauges, fwa_polygons) {
  if (!inherits(fwa_polygons, "sf")) {
    stop("fwa_polygons must be an sf object.", call. = FALSE)
  }

  pts <- as_sf_points(gauges, crs = sf::st_crs(fwa_polygons))

  joined <- sf::st_join(pts, fwa_polygons, join = sf::st_within, left = TRUE)

  # Drop geometry column and return plain data.frame
  sf::st_drop_geometry(joined)
}

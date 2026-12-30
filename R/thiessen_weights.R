#' Compute Thiessen (Voronoi) areal weights for rain gauges within a catchment
#'
#' Each gauge's weight is the share of the catchment that lies nearer to it than to
#' any other gauge. The shares are exact: Voronoi polygons are drawn around the
#' gauges and clipped to the catchment.
#'
#' A gauge outside the catchment counts, because it can still be the nearest one to
#' part of it. A gauge that is never the nearest gets a weight of 0, with a message
#' that names it: check its coordinates if that is a surprise.
#'
#' To redraw the polygons over only some of the gauges, such as those reporting in a
#' storm, pass only those gauges.
#'
#' @param coords  An sf POINT object, or a data.frame / data.table with
#'   coordinate columns (`easting`/`northing` in EPSG:27700, or `long`/`lat`
#'   in EPSG:4326).  Typically the output of `reach.io::find_stations()`.
#'   A `notation` column (station SUID) names the gauges; if absent, they are
#'   numbered in order.
#' @param catchment  An sf polygon object, e.g. from [load_catchment()], or a
#'   data.frame with columns `x` and `y`: the corners of the boundary in order, in
#'   metres on British National Grid, as `reach.forcing::read_boundary()` gives.
#'
#' @return A [FlodeGaugeWeights] object: a numeric vector named by gauge, in the order
#'   given, summing to 1. Its `gauges` hold `notation`, `label` if present, and
#'   `easting` and `northing` in EPSG:27700.
#'
#' @seealso [thiessen_polygons()] for the areas themselves, [saar_adjusted_weights()], [gauge_to_catchment_weights()].
#'   `reach.forcing::areal_rainfall()` applies the weights.
#'
#' @examples
#' # A catchment 10 km square. The gauges' halfway line is at x = 2000, so they take
#' # 0.2 and 0.8 of it.
#' square <- data.frame(x = c(0, 10000, 10000, 0), y = c(0, 0, 10000, 10000))
#' gauges <- data.frame(notation = c("A", "B"), easting = c(0, 4000), northing = 5000)
#' thiessen_weights(gauges, square)
#'
#' @export
thiessen_weights <- function(coords, catchment) {
  # Metres on British National Grid, so that nearest means nearest.
  area <- sf::st_union(sf::st_geometry(sf::st_transform(as_catchment_sf(catchment), 27700)))
  pts  <- as_sf_points(coords, crs = 27700)
  if (!nrow(pts)) stop("coords has no gauges.", call. = FALSE)
  xy   <- sf::st_coordinates(pts)
  if (any(!is.finite(xy))) stop("Every gauge needs finite coordinates.", call. = FALSE)

  weight <- if (nrow(pts) == 1L) 1 else .voronoi_shares(sf::st_geometry(pts), area)

  gauges <- data.frame(notation = .gauge_names(pts), stringsAsFactors = FALSE)
  if ("label" %in% names(pts)) gauges$label <- pts$label
  gauges$easting  <- unname(xy[, "X"])
  gauges$northing <- unname(xy[, "Y"])

  none <- gauges$notation[weight == 0]
  if (length(none)) {
    message("No weight for ", paste(none, collapse = ", "),
            ": another gauge is nearer to every part of the catchment.")
  }
  FlodeGaugeWeights(stats::setNames(weight, gauges$notation), method = "thiessen",
                    gauges = gauges)
}

#' The areas behind Thiessen weights, to map or save
#'
#' The part of the catchment nearer to each gauge than to any other, as polygons. Their areas
#' give the weights [thiessen_weights()] returns.
#'
#' @inheritParams thiessen_weights
#' @return An sf object on British National Grid (EPSG:27700) with a row for each gauge that has
#'   any of the catchment: `notation`, `label` if the gauges have one, `weight`, `area_km2` and
#'   the polygon. Save it with `sf::st_write()`.
#' @seealso [thiessen_weights()]
#' @examples
#' square <- data.frame(x = c(0, 10000, 10000, 0), y = c(0, 0, 10000, 10000))
#' gauges <- data.frame(notation = c("A", "B"), easting = c(0, 4000), northing = 5000)
#' polygons <- thiessen_polygons(gauges, square)
#' polygons
#' file <- tempfile(fileext = ".shp")
#' sf::st_write(polygons, file, quiet = TRUE)
#' @export
thiessen_polygons <- function(coords, catchment) {
  weights <- thiessen_weights(coords, catchment)
  area <- sf::st_union(sf::st_geometry(sf::st_transform(as_catchment_sf(catchment), 27700)))
  pts <- sf::st_geometry(as_sf_points(coords, crs = 27700))
  pieces <- if (length(pts) == 1L) {
    list(owner = 1L, geometry = area)
  } else {
    .voronoi_pieces(pts, area)
  }
  turn <- order(pieces$owner)
  owner <- pieces$owner[turn]
  # Where a tile only touches the boundary, a stray line or point can come with the polygon.
  shape <- do.call(c, lapply(turn, function(k) {
    piece <- pieces$geometry[k]
    if (sf::st_is(piece, "GEOMETRYCOLLECTION")) {
      piece <- sf::st_union(sf::st_collection_extract(piece, "POLYGON"))
    }
    sf::st_cast(piece, "MULTIPOLYGON")
  }))
  about <- weights@gauges[owner, intersect(c("notation", "label"), names(weights@gauges)),
                          drop = FALSE]
  about$weight <- as.numeric(weights)[owner]
  about$area_km2 <- as.numeric(sf::st_area(shape)) / 1e6
  rownames(about) <- NULL
  sf::st_sf(about, geometry = shape)
}

# Each point's share of `area` by its Voronoi tile.
.voronoi_shares <- function(pts, area) {
  pieces <- .voronoi_pieces(pts, area)
  share <- numeric(length(pts))
  # A tile that misses the catchment drops out, so its gauge keeps 0.
  share[pieces$owner] <- as.numeric(sf::st_area(pieces$geometry))
  share / sum(share)
}

# The part of `area` nearest to each of two or more points: `geometry`, and `owner`, the
# point each piece belongs to.
.voronoi_pieces <- function(pts, area) {
  # The tiles must cover the catchment, however the gauges sit around it.
  box <- sf::st_bbox(c(pts, area))
  env <- sf::st_buffer(sf::st_as_sfc(box), dist = max(box["xmax"] - box["xmin"],
                                                      box["ymax"] - box["ymin"]))
  tiles <- sf::st_collection_extract(sf::st_voronoi(sf::st_combine(pts), envelope = env),
                                     "POLYGON")
  # GEOS returns the tiles in no particular order, so each is matched to its gauge by
  # location: a gauge is always the nearest point to the inside of its own tile.
  owner <- sf::st_nearest_feature(sf::st_point_on_surface(tiles), pts)
  clipped <- sf::st_intersection(tiles, area)
  list(owner = owner[attr(clipped, "idx")[, 1L]], geometry = clipped)
}

#' Valid SAAR dataset keys
#' @keywords internal
#' @noRd
SAAR_DATASETS <- c("HadUK_1991_2020", "HadUK_1961_1990", "FEH_1961_1990")


#' Extract spatially averaged SAAR at gauge locations
#'
#' For each gauge a 1 km² bounding box is constructed around the gauge point
#' and intersected with a gridded SAAR (Standard Average Annual Rainfall)
#' shapefile.  The area-weighted mean SAAR within that box is returned.
#'
#' Three gridded SAAR datasets are referenced in current EA operational
#' workflows.  The `dataset` argument documents which period the caller is
#' using; the function itself does not fetch the data — you must supply the
#' pre-loaded `saar_sf` object.
#'
#' @param coords  An sf POINT object or data.frame with `easting`/`northing`
#'   (EPSG:27700) or `long`/`lat` (EPSG:4326) columns.  Typically the output
#'   of `reach.io::find_stations()`.
#' @param saar_sf  An sf polygon object with a `saar` column containing the
#'   gridded SAAR values (mm/year).
#' @param dataset  Character. One of `"HadUK_1991_2020"` (default),
#'   `"HadUK_1961_1990"`, or `"FEH_1961_1990"`.  Used only for validation and
#'   to annotate the output; does not change the computation.
#'
#' @return A data.frame with columns `notation`, `easting`, `northing`, and
#'   `saar` (area-weighted mean SAAR in mm/year).
#'
#' @seealso [saar_at_areas()], [saar_adjusted_weights()]
#'
#' @examples
#' \dontrun{
#' saar_grid <- sf::st_read("data/haduk_saar_1991_2020.gpkg")
#' gauges    <- reach.io::find_stations(names = "wye")
#' gauge_saar <- saar_at_gauges(gauges, saar_grid, dataset = "HadUK_1991_2020")
#' }
#'
#' @export
saar_at_gauges <- function(coords, saar_sf, dataset = "HadUK_1991_2020") {
  dataset <- match.arg(dataset, choices = SAAR_DATASETS)

  if (!"saar" %in% names(saar_sf)) {
    stop(
      "saar_sf must contain a column named 'saar' with SAAR values (mm/year).",
      call. = FALSE
    )
  }

  # Work in BNG
  pts     <- as_sf_points(coords, crs = 27700)
  saar_bng <- sf::st_transform(saar_sf, crs = 27700)

  xy <- sf::st_coordinates(pts)

  saar_vals <- vapply(seq_len(nrow(pts)), function(i) {
    # 1 km² box centred on the gauge (500 m each side)
    box <- sf::st_as_sf(data.frame(x = xy[i, "X"], y = xy[i, "Y"]),
                        coords = c("x", "y"), crs = 27700)
    box <- sf::st_buffer(box, dist = 500, endCapStyle = "SQUARE",
                         joinStyle = "MITRE")

    clipped <- suppressWarnings(sf::st_intersection(saar_bng, box))

    # Cells with no value, such as the sea, are left out of the mean.
    clipped <- clipped[is.finite(clipped$saar), ]

    if (nrow(clipped) == 0L) {
      warning(
        sprintf("No SAAR grid cells with a value found within 1 km\u00b2 of gauge %d.", i),
        call. = FALSE
      )
      return(NA_real_)
    }

    # Area-weighted mean
    areas <- as.numeric(sf::st_area(clipped))
    sum(clipped$saar * areas) / sum(areas)
  }, numeric(1L))

  data.frame(
    notation  = if ("notation" %in% names(pts)) pts$notation
                else seq_len(nrow(pts)),
    easting   = xy[, "X"],
    northing  = xy[, "Y"],
    saar      = saar_vals,
    dataset   = dataset,
    stringsAsFactors = FALSE
  )
}


#' SAAR over the area each gauge stands for
#'
#' The area-weighted mean SAAR of each gauge's Thiessen area: the part of the catchment
#' nearer to it than to any other gauge. [saar_adjusted_weights()] compares it with the SAAR
#' at the gauge itself.
#'
#' @param thiessen_w  A [FlodeGaugeWeights] object from [thiessen_weights()].
#' @param catchment  The catchment the weights were made for, as [thiessen_weights()] takes it.
#' @inheritParams saar_at_gauges
#'
#' @return A data.frame with one row per gauge: `notation`, `saar` (mm/year; `NA` for a gauge
#'   with no weight, which has no area) and `dataset`.
#'
#' @seealso [saar_at_gauges()], [saar_adjusted_weights()]
#'
#' @examples
#' # A catchment 10 km square, twice as wet in the east as in the west.
#' square <- data.frame(x = c(0, 10000, 10000, 0), y = c(0, 0, 10000, 10000))
#' half <- function(x) sf::st_polygon(list(cbind(x + c(0, 5000, 5000, 0, 0),
#'                                               c(0, 0, 10000, 10000, 0))))
#' grid <- sf::st_sf(saar = c(800, 1600), geometry = sf::st_sfc(half(0), half(5000), crs = 27700))
#' gauges <- data.frame(notation = c("A", "B"), easting = c(0, 4000), northing = 5000)
#' w <- thiessen_weights(gauges, square)
#' saar_at_areas(w, square, grid)    # A 800, B 1300
#'
#' @export
saar_at_areas <- function(thiessen_w, catchment, saar_sf, dataset = "HadUK_1991_2020") {
  dataset <- match.arg(dataset, choices = SAAR_DATASETS)
  .check_thiessen(thiessen_w)
  if (!all(c("easting", "northing") %in% names(thiessen_w@gauges))) {
    stop("thiessen_w does not hold its gauges' coordinates: use thiessen_weights().",
         call. = FALSE)
  }
  if (!"saar" %in% names(saar_sf)) {
    stop("saar_sf must contain a column named 'saar' with SAAR values (mm/year).", call. = FALSE)
  }

  area <- sf::st_union(sf::st_geometry(sf::st_transform(as_catchment_sf(catchment), 27700)))
  pts  <- sf::st_geometry(as_sf_points(thiessen_w@gauges, crs = 27700))
  pieces <- if (length(pts) == 1L) {
    list(owner = 1L, geometry = area)
  } else {
    .voronoi_pieces(pts, area)
  }
  size  <- as.numeric(sf::st_area(pieces$geometry))
  share <- numeric(length(pts))
  share[pieces$owner] <- size / sum(size)
  if (max(abs(share - as.numeric(thiessen_w))) > 1e-6) {
    stop("thiessen_w are not the Thiessen weights of this catchment.", call. = FALSE)
  }

  # Cells with no value, such as the sea, are left out of the mean.
  cells <- sf::st_transform(saar_sf, 27700)
  cells <- cells[is.finite(cells$saar), ]
  mean_saar <- rep(NA_real_, length(pts))
  for (k in seq_along(pieces$owner)) {
    clipped <- suppressWarnings(sf::st_intersection(cells["saar"], pieces$geometry[k]))
    covered <- as.numeric(sf::st_area(clipped))
    gauge   <- names(thiessen_w)[pieces$owner[k]]
    if (sum(covered) == 0) {
      stop("The SAAR grid does not reach the area of ", gauge, ".", call. = FALSE)
    }
    if (sum(covered) < 0.95 * size[k]) {
      warning(sprintf("The SAAR grid covers %.0f%% of the area of %s.",
                      100 * sum(covered) / size[k], gauge), call. = FALSE)
    }
    mean_saar[pieces$owner[k]] <- sum(clipped$saar * covered) / sum(covered)
  }
  data.frame(notation = names(thiessen_w), saar = mean_saar, dataset = dataset,
             stringsAsFactors = FALSE)
}

#' Adjust gauge weights by SAAR
#'
#' A gauge that is drier, over the long term, than the area it stands for reads low for that
#' area. This works out a factor for each gauge that puts it right: the SAAR of its area over
#' the SAAR at the gauge. The factor multiplies the gauge's rain, and the Thiessen weights stay
#' as they are.
#'
#' With every gauge reporting, this is the method of Cole and others (2004, section 4.3.1),
#' who multiply the weight by the same factor. Their weights need not sum to 1, and should
#' not: when every gauge is drier than its area, the catchment's rain should rise. Keeping the
#' factor apart from the weight also lets the weights be shared out when a gauge is missing,
#' without losing the correction.
#'
#' `as.data.frame()` on the result sets it all out: `weight`, `saar` at the gauge,
#' `area_saar`, and `factor`.
#'
#' @param thiessen_w  A [FlodeGaugeWeights] object from [thiessen_weights()].
#' @param gauge_saar  data.frame from [saar_at_gauges()]; must contain
#'   `notation` and `saar` columns.  Every gauge with a weight needs a value.
#' @param area_saar  data.frame from [saar_at_areas()], with the same columns. Or, with no
#'   grid to hand, one number: the mean SAAR (mm/year) of the whole catchment, taken for every
#'   gauge's area. Either gives the same long-term total; storms differ.
#'
#' @return A [FlodeGaugeWeights] object with the weights of `thiessen_w`, and the factors in
#'   its `factors`. `reach.forcing::areal_rainfall()` applies both. A gauge with no weight has
#'   a factor of 1.
#'
#' @references Cole, S.J., Bell, V.A., Robson, A.J. and Moore, R.J. (2004). Use of Nimrod in
#'   Flood Forecasting. CEH Wallingford. <https://nora.nerc.ac.uk/id/eprint/541924/>
#'
#' @seealso [thiessen_weights()], [saar_at_gauges()], [saar_at_areas()]
#'
#' @examples
#' w <- FlodeGaugeWeights(c(A = 0.5, B = 0.5), method = "thiessen")
#' at_gauge <- data.frame(notation = c("A", "B"), saar = c(800, 1000))
#' over_area <- data.frame(notation = c("A", "B"), saar = c(1000, 900))
#' saar_adjusted_weights(w, at_gauge, over_area)   # factors 1.25 and 0.9
#' saar_adjusted_weights(w, at_gauge, 950)         # factors 1.1875 and 0.95
#'
#' @export
saar_adjusted_weights <- function(thiessen_w, gauge_saar, area_saar) {
  .check_thiessen(thiessen_w)
  if (length(thiessen_w@factors)) stop("thiessen_w already has factors.", call. = FALSE)
  id   <- names(thiessen_w)
  used <- as.numeric(thiessen_w) > 0
  at_gauge <- .saar_values(gauge_saar, id, used, "gauge_saar")
  if (is.data.frame(area_saar)) {
    over_area <- .saar_values(area_saar, id, used, "area_saar")
    from <- unique(c(gauge_saar$dataset, area_saar$dataset))
    if (!is.null(gauge_saar$dataset) && !is.null(area_saar$dataset) && length(from) > 1L) {
      stop("gauge_saar and area_saar come from different datasets: ",
           paste(from, collapse = ", "), ".", call. = FALSE)
    }
  } else {
    if (!is.numeric(area_saar) || length(area_saar) != 1L || !is.finite(area_saar) ||
          area_saar <= 0) {
      stop("area_saar must be the table saar_at_areas() gives, or one number above 0 (mm/year).",
           call. = FALSE)
    }
    over_area <- rep(area_saar, length(id))
  }
  FlodeGaugeWeights(
    stats::setNames(as.numeric(thiessen_w), id),
    method  = paste0(thiessen_w@method, ", SAAR-adjusted"),
    gauges  = cbind(thiessen_w@gauges, saar = at_gauge, area_saar = over_area),
    factors = stats::setNames(ifelse(used, over_area / at_gauge, 1), id)
  )
}

.check_thiessen <- function(thiessen_w) {
  if (!S7::S7_inherits(thiessen_w, FlodeGaugeWeights)) {
    stop("thiessen_w must be the weights thiessen_weights() gives.", call. = FALSE)
  }
}

# The `saar` of each gauge in `id`, from a table keyed by `notation`. Those in use need a value.
.saar_values <- function(x, id, used, name) {
  lacks <- setdiff(c("notation", "saar"), names(x))
  if (length(lacks)) {
    stop(name, " is missing columns: ", paste(lacks, collapse = ", "), call. = FALSE)
  }
  saar <- as.numeric(x$saar[match(id, as.character(x$notation))])
  lost <- id[used & !(is.finite(saar) & saar > 0)]
  if (length(lost)) {
    stop("No SAAR value above 0 in ", name, " for: ", paste(lost, collapse = ", "), ".",
         call. = FALSE)
  }
  saar
}

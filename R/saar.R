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
#' @seealso [saar_adjusted_weights()], [thiessen_weights()]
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

    if (nrow(clipped) == 0L) {
      warning(
        sprintf("No SAAR grid cells found within 1 km\u00b2 of gauge %d.", i),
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


#' Adjust gauge weights by SAAR
#'
#' Multiplies each gauge's weight by its long-term average rainfall (SAAR) and scales
#' the result to sum to 1.
#'
#' `as.data.frame()` on the result sets the methods side by side: `thiessen_weight` is
#' the weight going in, `saar` the gauge's average, and `weight` the adjusted weight.
#'
#' @param thiessen_w  A [FlodeGaugeWeights] object from [thiessen_weights()].
#' @param gauge_saar  data.frame from [saar_at_gauges()]; must contain
#'   `notation` and `saar` columns.  Every gauge with a weight needs a value.
#' @param catchment_saar  Numeric.  Mean SAAR (mm/year) for the whole
#'   catchment.  Checked but not used in the calculation: it is kept for parity
#'   with the operational script's interface.
#'
#' @return A [FlodeGaugeWeights] object, in the order of `thiessen_w`.
#'
#' @seealso [thiessen_weights()], [saar_at_gauges()]
#'
#' @examples
#' w <- FlodeGaugeWeights(c(A = 0.5, B = 0.5), method = "thiessen")
#' saar <- data.frame(notation = c("A", "B"), saar = c(900, 1100))
#' saar_adjusted_weights(w, saar, catchment_saar = 1000)   # A 0.45, B 0.55
#'
#' @export
saar_adjusted_weights <- function(thiessen_w, gauge_saar, catchment_saar) {
  if (!is.numeric(catchment_saar) || length(catchment_saar) != 1L) {
    stop("catchment_saar must be a single numeric value (mm/year).", call. = FALSE)
  }
  if (!S7::S7_inherits(thiessen_w, FlodeGaugeWeights)) {
    stop("thiessen_w must be the weights thiessen_weights() gives.", call. = FALSE)
  }
  miss_s <- setdiff(c("notation", "saar"), names(gauge_saar))
  if (length(miss_s)) {
    stop("gauge_saar is missing columns: ", paste(miss_s, collapse = ", "), call. = FALSE)
  }

  w    <- as.numeric(thiessen_w)
  id   <- names(thiessen_w)
  saar <- as.numeric(gauge_saar$saar[match(id, as.character(gauge_saar$notation))])
  # A missing value would take the gauge out and hand its share to the others.
  lost <- id[w > 0 & !is.finite(saar)]
  if (length(lost)) {
    stop("No SAAR value for: ", paste(lost, collapse = ", "), ".", call. = FALSE)
  }

  raw <- ifelse(w > 0, w * saar, 0)
  if (sum(raw) == 0) {
    stop("Sum of (weight * saar) is zero; cannot compute SAAR-adjusted weights.", call. = FALSE)
  }
  FlodeGaugeWeights(
    stats::setNames(raw / sum(raw), id),
    method = paste0(thiessen_w@method, ", SAAR-adjusted"),
    gauges = cbind(thiessen_w@gauges, thiessen_weight = w, saar = saar)
  )
}

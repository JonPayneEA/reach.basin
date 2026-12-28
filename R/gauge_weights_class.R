#' A set of gauge weights over a catchment
#'
#' What [thiessen_weights()], [elevation_weights()], [saar_adjusted_weights()] and
#' [gauge_to_catchment_weights()] return. It is a named numeric vector, so anything
#' that takes named weights takes it as it is, such as
#' `reach.forcing::areal_rainfall()` and `reach.forcing::operational_rain()`. It also
#' carries how the weights were made and the gauges they belong to.
#'
#' The weights are checked when the object is made: every gauge is named once, no
#' weight is missing or negative, and they sum to 1.
#'
#' Taking part of it, as in `w[w > 0]` or `w["A"]`, gives a plain named vector,
#' because part of a set need not sum to 1. It leaves any factors behind.
#' `as.data.frame()` gives one row a gauge, for writing to a file.
#'
#' @param weights Numeric vector of weights, named by gauge, summing to 1.
#' @param method Character. How the weights were made, such as `"thiessen"`.
#' @param gauges A data.frame with one row per weight, in the same order. Its
#'   `notation` column holds the names; other columns, such as `label`, `easting` and
#'   `northing`, are kept. By default the names alone.
#' @param factors Numeric vector named by gauge, or `NULL` for none: what each gauge's rain is
#'   multiplied by before it is averaged, as [saar_adjusted_weights()] works out.
#'   `reach.forcing::areal_rainfall()` and `operational_rain()` apply them.
#'
#' @return A `FlodeGaugeWeights` object.
#'
#' @seealso [thiessen_weights()]
#'
#' @examples
#' w <- FlodeGaugeWeights(c(A = 0.6, B = 0.4), method = "given")
#' w
#' w["A"]
#' as.data.frame(w)
#'
#' @export
FlodeGaugeWeights <- S7::new_class(
  "FlodeGaugeWeights",
  package = "reach.basin",
  parent = S7::class_double,
  properties = list(method = S7::class_character, gauges = S7::class_data.frame,
                    factors = S7::class_double),
  constructor = function(weights, method, gauges = NULL, factors = NULL) {
    if (is.null(gauges)) {
      gauges <- data.frame(notation = as.character(names(weights)), stringsAsFactors = FALSE)
    }
    S7::new_object(stats::setNames(as.double(weights), names(weights)),
                   method = method, gauges = as.data.frame(gauges),
                   factors = if (is.null(factors)) numeric(0) else factors + 0)
  },
  validator = function(self) {
    w <- as.numeric(self)
    id <- names(self)
    if (!length(w)) return("needs at least one gauge")
    if (is.null(id) || anyNA(id) || any(!nzchar(id))) return("every weight needs a gauge's name")
    if (anyDuplicated(id)) {
      return(paste("each gauge may appear once; repeated:",
                   paste(unique(id[duplicated(id)]), collapse = ", ")))
    }
    if (any(!is.finite(w)) || any(w < 0)) {
      return(paste("weights must be numbers of 0 or more; check:",
                   paste(id[!is.finite(w) | w < 0], collapse = ", ")))
    }
    if (abs(sum(w) - 1) > 1e-6) return(sprintf("weights must sum to 1, not %s", format(sum(w))))
    if (length(self@method) != 1L || is.na(self@method)) return("@method must be one string")
    if (!identical(as.character(self@gauges$notation), id)) {
      return("@gauges$notation must match the weights' names, in the same order")
    }
    f <- self@factors
    if (length(f) && (!identical(names(f), id) || any(!is.finite(f)) || any(f <= 0))) {
      return("@factors must be numbers above 0, named as the weights, in the same order")
    }
    NULL
  }
)

# Handles for generics this package does not own. Methods are registered against these, never
# against the generics themselves: that would leave altered copies of them in the package.
.s7_print <- S7::new_external_generic("base", "print", "x")
.s7_as_data_frame <- S7::new_external_generic("base", "as.data.frame", "x")
.s7_subset <- S7::new_external_generic("base", "[", "x")
.s7_subset2 <- S7::new_external_generic("base", "[[", "x")

# A plain named vector: part of a set of weights is not itself a set.
S7::method(.s7_subset, FlodeGaugeWeights) <- function(x, i, ...) {
  plain <- stats::setNames(as.numeric(x), names(x))
  if (missing(i)) plain else plain[i]
}

S7::method(.s7_subset2, FlodeGaugeWeights) <- function(x, i, ...) {
  stats::setNames(as.numeric(x), names(x))[[i]]
}

S7::method(.s7_as_data_frame, FlodeGaugeWeights) <- function(x, row.names = NULL,
                                                             optional = FALSE, ...) {
  out <- cbind(x@gauges, weight = as.numeric(x))
  if (length(x@factors)) out$factor <- as.numeric(x@factors)
  rownames(out) <- row.names
  out
}

S7::method(.s7_print, FlodeGaugeWeights) <- function(x, ...) {
  none <- names(x)[as.numeric(x) == 0]
  cat(sprintf("Gauge weights (%s), %d %s\n", x@method, length(x),
              if (length(x) == 1L) "gauge" else "gauges"))
  shown <- as.data.frame(x)
  shown$weight <- round(shown$weight, 4)
  if (length(x@factors)) shown$factor <- round(shown$factor, 4)
  print(shown, row.names = FALSE)
  if (length(none)) cat("No weight:", paste(none, collapse = ", "), "\n")
  invisible(x)
}

.onLoad <- function(libname, pkgname) {
  S7::methods_register()
}

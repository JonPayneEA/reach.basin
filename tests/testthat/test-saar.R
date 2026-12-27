saar_table <- function(id, saar, ...) data.frame(notation = id, saar = saar, ...)
two <- FlodeGaugeWeights(c(A = 0.6, B = 0.4), method = "thiessen")

# Two bands of SAAR, 5 km wide each, over a 10 km square.
square <- data.frame(x = c(0, 10000, 10000, 0), y = c(0, 0, 10000, 10000))
band <- function(x, width = 5000) {
  sf::st_polygon(list(cbind(x + c(0, width, width, 0, 0), c(0, 0, 10000, 10000, 0))))
}
bands <- sf::st_sf(saar = c(800, 1600), geometry = sf::st_sfc(band(0), band(5000), crs = 27700))

# Guards: the factor the wrong way up, and weights scaled to sum to 1
test_that("the factor is the area's SAAR over the gauge's, and the weights stay", {
  # 1000 / 800 = 1.25 and 900 / 1000 = 0.9. The tables' order does not matter.
  out <- saar_adjusted_weights(two, saar_table(c("B", "A"), c(1000, 800)),
                               saar_table(c("A", "B"), c(1000, 900)))
  expect_equal(out[], c(A = 0.6, B = 0.4))
  expect_equal(out@factors, c(A = 1.25, B = 0.9))
  expect_identical(out@method, "thiessen, SAAR-adjusted")
  expect_equal(as.data.frame(out), data.frame(notation = c("A", "B"), saar = c(800, 1000),
                                              area_saar = c(1000, 900), weight = c(0.6, 0.4),
                                              factor = c(1.25, 0.9)))
  expect_match(capture.output(print(out)), "factor", all = FALSE)
})

test_that("the gauges' own SAAR comes out as the catchment's", {
  # Over the areas: 0.6 x 1000 + 0.4 x 900 = 960.
  gauge <- c(A = 800, B = 1000)
  out <- saar_adjusted_weights(two, saar_table(names(gauge), gauge),
                               saar_table(c("A", "B"), c(1000, 900)))
  expect_equal(sum(as.numeric(out) * out@factors * gauge), 960)
  # With one number for the whole catchment, that number.
  whole <- saar_adjusted_weights(two, saar_table(names(gauge), gauge), 960)
  expect_equal(whole@factors, c(A = 1.2, B = 0.96))
  expect_equal(sum(as.numeric(whole) * whole@factors * gauge), 960)
})

test_that("a gauge with a weight needs a SAAR value, one without does not", {
  w <- FlodeGaugeWeights(c(A = 0.5, B = 0.5, C = 0), method = "thiessen")
  expect_error(saar_adjusted_weights(w, saar_table("A", 900), 1000), "in gauge_saar for: B")
  expect_error(saar_adjusted_weights(w, saar_table(c("A", "B"), 900), saar_table("B", 900)),
               "in area_saar for: A")
  expect_error(saar_adjusted_weights(w, saar_table(c("A", "B"), c(900, 0)), 1000), "for: B")
  out <- saar_adjusted_weights(w, saar_table(c("A", "B"), 900), 900)
  expect_equal(out@factors, c(A = 1, B = 1, C = 1))
})

test_that("saar_adjusted_weights refuses the wrong inputs", {
  at <- saar_table(c("A", "B"), 900, dataset = "HadUK_1991_2020")
  expect_error(saar_adjusted_weights(data.frame(notation = "A"), at, 1), "thiessen_weights\\(\\)")
  expect_error(saar_adjusted_weights(two, data.frame(notation = "A"), 1), "missing columns: saar")
  expect_error(saar_adjusted_weights(two, at, c(1, 2)), "one number above 0")
  expect_error(saar_adjusted_weights(two, at, saar_table(c("A", "B"), 900,
                                                         dataset = "FEH_1961_1990")),
               "different datasets")
  expect_error(saar_adjusted_weights(saar_adjusted_weights(two, at, 900), at, 900),
               "already has factors")
})

test_that("saar_at_areas averages the grid over each gauge's area", {
  gauges <- data.frame(notation = c("A", "B"), easting = c(0, 4000), northing = 5000)
  w <- thiessen_weights(gauges, square)
  # A has x under 2000, all at 800. B has 3 km at 800 and 5 km at 1600: 10400 / 8 = 1300.
  out <- saar_at_areas(w, square, bands)
  expect_equal(out$saar, c(800, 1300))
  # Weighted, that is the catchment's: 0.2 x 800 + 0.8 x 1300 = 1200, the mean of the bands.
  expect_equal(sum(as.numeric(w) * out$saar), 1200)
  # One gauge has it all, and one that is never nearest has none.
  expect_equal(saar_at_areas(thiessen_weights(gauges[1, ], square), square, bands)$saar, 1200)
  far <- rbind(gauges, data.frame(notation = "C", easting = -50000, northing = 5000))
  expect_equal(suppressMessages(saar_at_areas(thiessen_weights(far, square), square, bands))$saar,
               c(800, 1300, NA))
})

test_that("saar_at_areas says when the grid or the weights do not fit", {
  gauges <- data.frame(notation = c("A", "B"), easting = c(0, 4000), northing = 5000)
  w <- thiessen_weights(gauges, square)
  # The western band covers A, and 3 km of B's 8: 37.5 per cent, printed as 38.
  expect_warning(out <- saar_at_areas(w, square, bands[1, ]), "covers 38% of the area of B")
  expect_equal(out$saar, c(800, 800))
  sea <- bands
  sea$saar[1] <- NA
  expect_error(suppressWarnings(saar_at_areas(w, square, sea)), "does not reach the area of A")
  expect_error(saar_at_areas(two, square, bands), "coordinates")
  half <- data.frame(x = c(0, 5000, 5000, 0), y = square$y)
  expect_error(saar_at_areas(w, half, bands), "not the Thiessen weights of this catchment")
})

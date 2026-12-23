test_that("thiessen_weights returns one row per gauge", {
  catchment <- make_test_catchment()
  gauges    <- make_test_gauges()

  result <- thiessen_weights(gauges, catchment)

  expect_s3_class(result, "data.frame")
  expect_equal(nrow(result), nrow(gauges))
})

test_that("thiessen_weights sums to 1 (within floating-point tolerance)", {
  catchment <- make_test_catchment()
  gauges    <- make_test_gauges()

  result <- thiessen_weights(gauges, catchment)

  expect_equal(sum(result$thiessen_weight), 1, tolerance = 1e-6)
})

test_that("thiessen_weights errors when gauge is outside catchment bbox", {
  catchment <- make_test_catchment()

  gauges_outside <- data.frame(
    notation = c("G1", "G_OUT"),
    easting  = c(347000, 999999),   # G_OUT is far outside
    northing = c(277000, 999999),
    stringsAsFactors = FALSE
  )

  expect_error(
    thiessen_weights(gauges_outside, catchment),
    "outside the catchment bounding box"
  )
})

test_that("thiessen_weights accepts sf POINT input", {
  catchment <- make_test_catchment()
  gauges    <- make_test_gauges()

  pts <- sf::st_as_sf(gauges, coords = c("easting", "northing"), crs = 27700)
  result <- thiessen_weights(pts, catchment)

  expect_equal(nrow(result), 3L)
  expect_equal(sum(result$thiessen_weight), 1, tolerance = 1e-6)
})

test_that("thiessen_weights accepts long/lat input and reprojects", {
  catchment <- make_test_catchment()
  gauges_ll <- make_test_gauges()

  # Convert BNG to WGS84
  pts_bng <- sf::st_as_sf(gauges_ll, coords = c("easting", "northing"), crs = 27700)
  pts_wgs <- sf::st_transform(pts_bng, crs = 4326)
  coords_wgs <- sf::st_coordinates(pts_wgs)

  gauges_latlong <- data.frame(
    notation = gauges_ll$notation,
    long     = coords_wgs[, "X"],
    lat      = coords_wgs[, "Y"],
    stringsAsFactors = FALSE
  )

  result <- thiessen_weights(gauges_latlong, catchment)
  expect_equal(sum(result$thiessen_weight), 1, tolerance = 1e-6)
})

test_that("each weight belongs to its own gauge", {
  # The share of a fine grid nearest to each gauge, which is what a Thiessen weight is.
  # Gauges run against the order the tiles come back in, so a mix-up shows.
  catchment <- make_test_catchment()
  gauges <- data.frame(
    notation = c("NE", "SW", "Centre", "NW", "S"),
    easting  = c(354000, 346000, 350500, 347000, 351000),
    northing = c(284000, 276000, 280500, 283500, 275500)
  )
  grid <- expand.grid(x = seq(345025, 354975, 50), y = seq(275025, 284975, 50))
  distance <- sapply(seq_len(nrow(gauges)), function(i) {
    (grid$x - gauges$easting[i])^2 + (grid$y - gauges$northing[i])^2
  })
  expected <- tabulate(max.col(-distance), nrow(gauges)) / nrow(grid)

  result <- thiessen_weights(gauges, catchment)
  expect_equal(result$notation, gauges$notation)
  expect_equal(result$thiessen_weight, expected, tolerance = 0.005)
})

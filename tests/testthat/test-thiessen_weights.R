test_that("thiessen_weights returns one weight per gauge, with its details", {
  catchment <- make_test_catchment()
  gauges    <- make_test_gauges()

  result <- thiessen_weights(gauges, catchment)

  expect_true(S7::S7_inherits(result, FlodeGaugeWeights))
  expect_named(result, gauges$notation)
  expect_equal(as.data.frame(result)$easting, gauges$easting)
  expect_equal(as.data.frame(result)$label, gauges$label)
})

test_that("thiessen_weights sums to 1 (within floating-point tolerance)", {
  catchment <- make_test_catchment()
  gauges    <- make_test_gauges()

  result <- thiessen_weights(gauges, catchment)

  expect_equal(sum(result), 1, tolerance = 1e-6)
})

# A 10 km square from 0 to 10,000 m, given as its corners. Each expected weight below comes
# from where the halfway lines between gauges cut it.
square <- data.frame(x = c(0, 10000, 10000, 0), y = c(0, 0, 10000, 10000))
at <- function(id, x, y = 5000) data.frame(notation = id, easting = x, northing = y)

test_that("the shares are exact, whatever the gauges' arrangement", {
  # Halfway at x = 2000.
  expect_equal(thiessen_weights(at(c("A", "B"), c(0, 4000)), square)[], c(A = 0.2, B = 0.8))
  # The quarter centres.
  four <- at(1:4, c(2500, 7500, 2500, 7500), c(2500, 2500, 7500, 7500))
  expect_equal(as.numeric(thiessen_weights(four, square)), rep(0.25, 4))
  # y = 5000 cuts this closed triangle into 3/4 and 1/4 of its area.
  triangle <- data.frame(x = c(0, 10000, 0, 0), y = c(0, 0, 10000, 0))
  w <- thiessen_weights(at(c("A", "B"), 2500, c(2500, 7500)), triangle)
  expect_equal(w[], c(A = 0.75, B = 0.25))
  # One gauge has it all.
  expect_equal(thiessen_weights(at("A", 1), square)[], c(A = 1))
})

test_that("a gauge outside the catchment counts when it is the nearest", {
  # Halfway at x = 1000, though the gauge is 2 km outside.
  expect_equal(thiessen_weights(at(c("out", "in"), c(-2000, 4000)), square)[],
               c(out = 0.1, "in" = 0.9))
  # Halfway at x = -1000: never the nearest, so no weight, and it says so.
  expect_message(w <- thiessen_weights(at(c("far", "in"), c(-6000, 4000)), square),
                 "No weight for far")
  expect_equal(w[], c(far = 0, "in" = 1))
})

test_that("passing only the gauges reporting redraws the polygons", {
  g <- at(c("A", "B", "C"), c(2000, 5000, 8000))
  # All three: halfway at 3500 and 6500. Without B, A and C meet at 5000.
  expect_equal(as.numeric(thiessen_weights(g, square)), c(0.35, 0.3, 0.35))
  expect_equal(thiessen_weights(g[c(1, 3), ], square)[], c(A = 0.5, C = 0.5))
})

test_that("bad inputs are refused", {
  expect_error(thiessen_weights(at(c("A", "A"), c(1, 2)), square), "repeated: A")
  expect_error(thiessen_weights(at("A", 1), square[1:2, ]), "three corners")
  expect_error(thiessen_weights(at("A", 1), list(1)), "sf polygon")
})

test_that("thiessen_weights accepts sf POINT input", {
  catchment <- make_test_catchment()
  gauges    <- make_test_gauges()

  pts <- sf::st_as_sf(gauges, coords = c("easting", "northing"), crs = 27700)
  result <- thiessen_weights(pts, catchment)

  expect_length(result, 3L)
  expect_equal(sum(result), 1, tolerance = 1e-6)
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
  expect_equal(sum(result), 1, tolerance = 1e-6)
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
  expect_named(result, gauges$notation)
  expect_equal(as.numeric(result), expected, tolerance = 0.005)
})

test_that("thiessen_polygons gives the areas behind the weights, and they save as a shapefile", {
  # Halfway at x = 2000: 2 km by 10 km, and 8 km by 10 km. C is nearest to nowhere.
  gauges <- at(c("B", "C", "A"), c(4000, 90000, 0))
  p <- suppressMessages(thiessen_polygons(gauges, square))
  expect_identical(p$notation, c("B", "A"))
  expect_equal(p$area_km2, c(80, 20))
  expect_equal(p$weight, c(0.8, 0.2))
  expect_equal(unname(sf::st_bbox(p[2, ])[c("xmin", "xmax")]), c(0, 2000))
  expect_equal(sf::st_crs(p)$epsg, 27700L)

  folder <- tempfile("thiessen-")
  dir.create(folder)
  on.exit(unlink(folder, recursive = TRUE), add = TRUE)
  file <- file.path(folder, "thiessen.shp")
  sf::st_write(p, file, quiet = TRUE)
  expect_equal(sf::st_read(file, quiet = TRUE)$area_km2, c(80, 20))

  expect_equal(thiessen_polygons(at("A", 0), square)$area_km2, 100)
})

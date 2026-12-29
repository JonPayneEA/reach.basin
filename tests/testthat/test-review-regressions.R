line <- function(...) sf::st_linestring(matrix(c(...), ncol = 2, byrow = TRUE))
box  <- function(x0, x1, y0, y1) {
  sf::st_polygon(list(cbind(c(x0, x1, x1, x0, x0), c(y0, y0, y1, y1, y0))))
}

# Guard: straight lines between the middles of reaches in place of river lengths
test_that("travel_time_matrix() follows the river", {
  skip_if_not_installed("igraph")
  # Two tributaries, 5000 m each, meet at (5000, 0); the main river runs 10000 m on from there.
  net <- sf::st_sf(geometry = sf::st_sfc(
    line(2000, 4000, 5000, 0), line(8000, 4000, 5000, 0), line(5000, 0, 5000, -10000), crs = 27700))
  g <- data.frame(notation = c("a", "b", "c", "d"),
                  easting = c(2000, 8000, 5100, 4900), northing = c(4000, 4000, -3000, -7000))
  want <- matrix(c(0, 10000, 8000, 12000, 10000, 0, 8000, 12000, 8000, 8000, 0, 4000,
                   12000, 12000, 4000, 0), 4, dimnames = list(g$notation, g$notation))
  expect_equal(travel_time_matrix(g, net), want)
  # The same river drawn as one multi-part line
  expect_equal(travel_time_matrix(g, sf::st_sf(geometry = sf::st_union(net))), want)
})

test_that("travel_time_matrix() gives Inf between rivers that do not meet", {
  skip_if_not_installed("igraph")
  net <- sf::st_sf(geometry = sf::st_sfc(line(0, 0, 0, 1000), line(5000, 0, 5000, 1000),
                                         crs = 27700))
  g <- data.frame(easting = c(0, 5000), northing = c(500, 500))
  expect_equal(unname(travel_time_matrix(g, net)), matrix(c(0, Inf, Inf, 0), 2))
  expect_error(travel_time_matrix(g, sf::st_transform(net, 4326)), "projected")
})

# Guard: areas with no BFIHOST counted as zero, which gave 0.2
test_that("soils with no BFIHOST are left out of the mean", {
  catchment <- sf::st_sf(geometry = sf::st_sfc(box(0, 1000, 0, 1000), crs = 27700))
  host <- sf::st_sf(bfihost = c(0.4, NA), geometry = sf::st_sfc(
    box(0, 500, 0, 1000), box(500, 1000, 0, 1000), crs = 27700))
  expect_warning(out <- extract_catchment_attrs(catchment, host_sf = host), "only 50%")
  expect_equal(out$bfihost, 0.4)
  host$bfihost <- NA_real_
  expect_identical(suppressWarnings(extract_catchment_attrs(catchment, host_sf = host))$bfihost,
                   NA_real_)
})

# Guard: the parts after the first ignored, and a raster of one layer refused
test_that("rain is averaged over every part of the catchment, for one layer or several", {
  skip_if_not_installed("exactextractr")
  r <- terra::rast(nrows = 1, ncols = 2, xmin = 0, xmax = 2000, ymin = 0, ymax = 1000,
                   crs = "EPSG:27700", vals = c(1, 3))
  parts <- sf::st_sf(geometry = sf::st_sfc(box(0, 1000, 0, 1000), box(1000, 2000, 0, 1000),
                                           crs = 27700))
  # Half at 1 mm and half at 3 mm
  expect_equal(extract_radar_rainfall(parts, r)$areal_rainfall_mm, 2)
  expect_equal(extract_radar_rainfall(parts, c(r, 2 * r))$areal_rainfall_mm, c(2, 4))
  expect_equal(extract_radar_rainfall(parts[1, ], r)$areal_rainfall_mm, 1)
})

# Guard: one gauge with no reading made every point missing
test_that("a gauge with no reading is left out of the interpolation", {
  readings <- sf::st_as_sf(data.frame(x = c(0, 1000, 500), y = 0, value = c(2, 4, NA)),
                           coords = c("x", "y"), crs = 27700)
  target <- sf::st_as_sf(data.frame(x = 500, y = 0), coords = c("x", "y"), crs = 27700)
  # Halfway between 2 and 4
  expect_equal(spatial_interpolate_readings(readings, target)$interpolated, 3)
  readings$value <- NA_real_
  expect_error(spatial_interpolate_readings(readings, target), "no readings")
})

# Guard: a cell of sea made a coastal gauge's SAAR missing
test_that("a cell with no SAAR is left out of a gauge's mean", {
  grid <- sf::st_sf(saar = c(900, NA), geometry = sf::st_sfc(
    box(0, 1000, 0, 1000), box(1000, 2000, 0, 1000), crs = 27700))
  expect_equal(saar_at_gauges(data.frame(easting = 1000, northing = 500), grid)$saar, 900)
})

# Guard: 0.25 and 0.75 for two gauges at one elevation
test_that("gauges at the same elevation have the same weight", {
  hyps <- data.frame(elevation = c(100, 300), area_fraction = c(1, 0))
  g <- data.frame(notation = c("a", "b"), elevation = c(150, 150))
  expect_equal(elevation_weights(g, hyps)[], c(a = 0.5, b = 0.5))
  # A third at 250: its band is above 200, half the area; the other two share the lower half.
  g3 <- rbind(g, data.frame(notation = "c", elevation = 250))
  expect_equal(elevation_weights(g3, hyps)[], c(a = 0.25, b = 0.25, c = 0.5))
  g$elevation[2] <- NA
  expect_error(elevation_weights(g, hyps), "no elevation: b")
})

# Guard: an unreadable file dropped without a word, and files with different columns refused
test_that("the local archive says what it cannot read and joins files with different columns", {
  dir <- tempfile("archive")
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE))
  aoi <- sf::st_sf(geometry = sf::st_sfc(box(0, 1000, 0, 1000), crs = 27700))
  one <- sf::st_sf(date = "2024-01-02", source = "x", geometry = sf::st_geometry(aoi))
  sf::st_write(one, file.path(dir, "a.gpkg"), quiet = TRUE)
  sf::st_write(one["date"], file.path(dir, "b.gpkg"), quiet = TRUE)
  writeLines("not a map", file.path(dir, "c.geojson"))
  expect_warning(out <- .fetch_from_local_archive(aoi, c("2024-01-01", "2024-01-03"), dir),
                 "c.geojson")
  expect_equal(nrow(out), 2)
})

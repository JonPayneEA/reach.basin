# ---- Helpers for NetCDF-based tests -----------------------------------------

# Create a tiny 3×3 SpatRaster with n_layers layers in EPSG:27700 and write it
# to a temporary NetCDF file.  Returns the file path.
make_test_nc <- function(n_layers, var_name = "rainfall_amount",
                          xmin = 345000, xmax = 355000,
                          ymin = 275000, ymax = 285000,
                          seed = 42L) {
  skip_if_not_installed("terra")

  r <- terra::rast(
    xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax,
    resolution = 5000, crs = "EPSG:27700",
    nlyrs = n_layers
  )

  set.seed(seed)
  terra::values(r) <- runif(terra::ncell(r) * n_layers, 0, 5)

  # Assign simple time metadata (hourly from a fixed origin)
  origin <- as.POSIXct("2024-01-01 00:00:00", tz = "UTC")
  terra::time(r) <- origin + (seq_len(n_layers) - 1L) * 3600

  tmp <- tempfile(fileext = ".nc")
  terra::writeCDF(r, tmp, varname = var_name, overwrite = TRUE)
  tmp
}


# ---- extract_radar_rainfall tests -------------------------------------------

test_that("extract_radar_rainfall: backward-compatible SpatRaster input", {
  skip_if_not_installed("terra")
  skip_if_not_installed("exactextractr")

  catchment <- make_test_catchment()
  r <- terra::rast(
    xmin = 345000, xmax = 355000, ymin = 275000, ymax = 285000,
    resolution = 5000, crs = "EPSG:27700", nlyrs = 4L
  )
  terra::values(r) <- 1
  terra::time(r) <- as.POSIXct("2024-01-01", tz = "UTC") + (0:3) * 900

  result <- extract_radar_rainfall(catchment, r)

  expect_s3_class(result, "data.frame")
  expect_equal(nrow(result), 4L)
  expect_true(all(c("timestep", "datetime", "areal_rainfall_mm") %in% names(result)))
})

test_that("extract_radar_rainfall: single NetCDF file path", {
  skip_if_not_installed("terra")
  skip_if_not_installed("exactextractr")

  catchment <- make_test_catchment()
  f <- make_test_nc(n_layers = 4L)
  on.exit(unlink(f))

  result <- extract_radar_rainfall(catchment, f)

  expect_equal(nrow(result), 4L)
  expect_true(all(c("timestep", "datetime", "areal_rainfall_mm") %in% names(result)))
  expect_true(all(!is.na(result$areal_rainfall_mm)))
})

test_that("extract_radar_rainfall: vector of two files concatenated correctly", {
  skip_if_not_installed("terra")
  skip_if_not_installed("exactextractr")

  catchment <- make_test_catchment()
  f1 <- make_test_nc(n_layers = 4L, seed = 1L)
  f2 <- make_test_nc(n_layers = 4L, seed = 2L)
  on.exit({ unlink(f1); unlink(f2) })

  result <- extract_radar_rainfall(catchment, c(f1, f2))

  expect_equal(nrow(result), 8L)
  expect_equal(result$timestep, 1:8)
})

test_that("extract_radar_rainfall: directory path loads all .nc files", {
  skip_if_not_installed("terra")
  skip_if_not_installed("exactextractr")

  catchment <- make_test_catchment()
  tmp_dir <- tempfile()
  dir.create(tmp_dir)
  on.exit(unlink(tmp_dir, recursive = TRUE))

  # Write two nc files with date-based names so lex sort = chronological
  f1 <- make_test_nc(n_layers = 3L, seed = 1L)
  f2 <- make_test_nc(n_layers = 3L, seed = 2L)
  file.copy(f1, file.path(tmp_dir, "h19_20240101.nc"))
  file.copy(f2, file.path(tmp_dir, "h19_20240102.nc"))
  unlink(f1); unlink(f2)

  result <- extract_radar_rainfall(catchment, tmp_dir)
  expect_equal(nrow(result), 6L)
})

test_that("extract_radar_rainfall: errors clearly on empty directory", {
  tmp_dir <- tempfile()
  dir.create(tmp_dir)
  on.exit(unlink(tmp_dir, recursive = TRUE))

  expect_error(
    extract_radar_rainfall(make_test_catchment(), tmp_dir),
    "No .nc files found"
  )
})

test_that("extract_radar_rainfall: warns when file layer count not multiple of 96", {
  skip_if_not_installed("terra")
  skip_if_not_installed("exactextractr")

  catchment <- make_test_catchment()
  # 5 layers is not a multiple of 96
  f <- make_test_nc(n_layers = 5L)
  on.exit(unlink(f))

  expect_warning(
    extract_radar_rainfall(catchment, f),
    "multiple of 96"
  )
})


# ---- extract_moses_pe tests -------------------------------------------------

test_that("extract_moses_pe: single NetCDF file returns correct structure", {
  skip_if_not_installed("terra")
  skip_if_not_installed("exactextractr")

  catchment <- make_test_catchment()
  f <- make_test_nc(n_layers = 4L, var_name = "peti")
  on.exit(unlink(f))

  result <- extract_moses_pe(catchment, f, var_name = "peti")

  expect_s3_class(result, "data.frame")
  expect_true(all(c("timestep", "datetime", "areal_pe_mm") %in% names(result)))
  expect_equal(nrow(result), 4L)
  expect_true(all(!is.na(result$areal_pe_mm)))
})

test_that("extract_moses_pe: two files stacked correctly", {
  skip_if_not_installed("terra")
  skip_if_not_installed("exactextractr")

  catchment <- make_test_catchment()
  f1 <- make_test_nc(n_layers = 3L, var_name = "peti", seed = 10L)
  f2 <- make_test_nc(n_layers = 3L, var_name = "peti", seed = 11L)
  on.exit({ unlink(f1); unlink(f2) })

  result <- extract_moses_pe(catchment, c(f1, f2), var_name = "peti")
  expect_equal(nrow(result), 6L)
})

test_that("extract_moses_pe: directory path works", {
  skip_if_not_installed("terra")
  skip_if_not_installed("exactextractr")

  catchment <- make_test_catchment()
  tmp_dir   <- tempfile()
  dir.create(tmp_dir)
  on.exit(unlink(tmp_dir, recursive = TRUE))

  f1 <- make_test_nc(n_layers = 2L, var_name = "peti", seed = 20L)
  f2 <- make_test_nc(n_layers = 2L, var_name = "peti", seed = 21L)
  file.copy(f1, file.path(tmp_dir, "moses_pe_20240101.nc"))
  file.copy(f2, file.path(tmp_dir, "moses_pe_20240102.nc"))
  unlink(f1); unlink(f2)

  result <- extract_moses_pe(catchment, tmp_dir, var_name = "peti")
  expect_equal(nrow(result), 4L)
})

test_that("extract_moses_pe: warns when file layer count != 24", {
  skip_if_not_installed("terra")
  skip_if_not_installed("exactextractr")

  catchment <- make_test_catchment()
  # 5 layers is not 24
  f <- make_test_nc(n_layers = 5L, var_name = "peti")
  on.exit(unlink(f))

  expect_warning(
    extract_moses_pe(catchment, f, var_name = "peti"),
    "24"
  )
})

test_that("extract_moses_pe: accepts pre-loaded SpatRaster", {
  skip_if_not_installed("terra")
  skip_if_not_installed("exactextractr")

  catchment <- make_test_catchment()
  r <- terra::rast(
    xmin = 345000, xmax = 355000, ymin = 275000, ymax = 285000,
    resolution = 5000, crs = "EPSG:27700", nlyrs = 3L
  )
  terra::values(r) <- 0.5
  result <- extract_moses_pe(catchment, r)

  expect_equal(nrow(result), 3L)
  expect_true("areal_pe_mm" %in% names(result))
})

test_that("extract_radar_rainfall: two files keep their values in file order", {
  skip_if_not_installed("terra")
  skip_if_not_installed("exactextractr")

  catchment <- make_test_catchment()
  # Files are read in name order, so they are given names that sort by date.
  f1 <- file.path(tempdir(), "h19_20240101.nc")
  f2 <- file.path(tempdir(), "h19_20240102.nc")
  file.rename(make_test_nc(n_layers = 2L, seed = 1L), f1)
  file.rename(make_test_nc(n_layers = 2L, seed = 2L), f2)
  on.exit(unlink(c(f1, f2)))
  # The grid's four cells cover the catchment exactly, so its mean is the layer's mean.
  expected <- c(colMeans(terra::values(terra::rast(f1))), colMeans(terra::values(terra::rast(f2))))
  result <- suppressWarnings(extract_radar_rainfall(catchment, c(f2, f1)))
  expect_equal(result$areal_rainfall_mm, unname(expected), tolerance = 1e-5)
})

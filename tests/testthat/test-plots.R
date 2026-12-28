# ============================================================ #
# Tool:         test_plots
# Description:  The chart style: colours from reach.viz only, and charts that draw what they are given
# Flode Module: reach.basin
# Author:       Jonathan Payne
# Created:      2026-12-28
# Tier:         TBC
# Inputs:       Small made-up data
# Outputs:      testthat expectations
# Dependencies: testthat, reach.viz
# ============================================================ #

test_that("no colour is written outside the style file", {
  folder <- testthat::test_path("..", "..", "R")
  skip_if_not(file.exists(file.path(folder, "style.R")), "the source is not here")
  files <- setdiff(list.files(folder, "[.]R$"), "style.R")
  code <- unlist(lapply(file.path(folder, files), readLines, encoding = "UTF-8"))
  found <- grep("#[0-9A-Fa-f]{6}\\b|[\"']gr[ea]y[0-9]*[\"']|steelblue|darkred|theme_(bw|minimal|void)",
                code, value = TRUE)
  expect_equal(found, character(0))
})

test_that("a gauge is drawn on the hypsometric curve at its own elevation", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("reach.viz")
  # Half way from 100 m (0.8) to 200 m (0.4) the curve is at 0.6. Below the lowest it stays at 1.
  curve <- data.frame(elevation = c(50, 100, 200, 300), area_fraction = c(1, 0.8, 0.4, 0))
  p <- plot_hypsometric_curve(curve, data.frame(notation = c("A", "B"), elevation = c(150, 20)))
  expect_equal(ggplot2::layer_data(p, 2)$y, c(0.6, 1))
  expect_equal(unique(ggplot2::layer_data(p, 1)$colour),
               unname(reach.viz::flood_colours("simulated")))
  expect_error(plot_hypsometric_curve(data.frame(elevation = 1)), "area_fraction")
})

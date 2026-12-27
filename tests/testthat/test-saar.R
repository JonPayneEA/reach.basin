saar_table <- function(id, saar) data.frame(notation = id, saar = saar)

test_that("each weight is scaled by its gauge's SAAR, and the set sums to 1", {
  w <- FlodeGaugeWeights(c(A = 0.6, B = 0.4), method = "thiessen")
  # 0.6 x 900 = 540 and 0.4 x 1100 = 440, of 980. The table's order does not matter.
  out <- saar_adjusted_weights(w, saar_table(c("B", "A"), c(1100, 900)), catchment_saar = 1000)
  expect_equal(out[], c(A = 540, B = 440) / 980)
  expect_identical(out@method, "thiessen, SAAR-adjusted")
  side_by_side <- as.data.frame(out)
  expect_equal(side_by_side$thiessen_weight, c(0.6, 0.4))
  expect_equal(side_by_side$saar, c(900, 1100))
})

test_that("a gauge with a weight needs a SAAR value, one without does not", {
  w <- FlodeGaugeWeights(c(A = 0.5, B = 0.5, C = 0), method = "thiessen")
  expect_error(saar_adjusted_weights(w, saar_table("A", 900), 1000), "No SAAR value for: B")
  out <- saar_adjusted_weights(w, saar_table(c("A", "B"), 900), 1000)
  expect_equal(out[], c(A = 0.5, B = 0.5, C = 0))
})

test_that("saar_adjusted_weights refuses the wrong inputs", {
  w <- FlodeGaugeWeights(c(A = 1), method = "thiessen")
  expect_error(saar_adjusted_weights(data.frame(notation = "A"), saar_table("A", 1), 1),
               "thiessen_weights\\(\\)")
  expect_error(saar_adjusted_weights(w, data.frame(notation = "A"), 1), "missing columns: saar")
})

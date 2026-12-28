test_that("a set of weights acts as a named numeric vector", {
  w <- FlodeGaugeWeights(c(A = 0.6, B = 0.4, C = 0), method = "given")
  expect_true(is.numeric(w))
  expect_named(w, c("A", "B", "C"))
  expect_identical(w["A"], c(A = 0.6))
  expect_identical(w[w > 0], c(A = 0.6, B = 0.4))     # part of a set is a plain vector
  expect_identical(w[["B"]], 0.4)
  expect_equal(as.data.frame(w), data.frame(notation = c("A", "B", "C"),
                                            weight = c(0.6, 0.4, 0)))
})

test_that("printing says how the weights were made and which gauges have none", {
  w <- FlodeGaugeWeights(c(A = 1, B = 0), method = "thiessen")
  out <- capture.output(print(w))
  expect_match(out[1], "Gauge weights (thiessen), 2 gauges", fixed = TRUE)
  expect_match(out[length(out)], "No weight: B")
})

test_that("a set that could not be right is refused", {
  make <- function(w, ...) FlodeGaugeWeights(w, method = "given", ...)
  expect_error(make(c(0.6, 0.4)), "needs a gauge's name")
  expect_error(make(c(A = 0.5, A = 0.5)), "repeated: A")
  expect_error(make(c(A = 0.6, B = 0.3)), "sum to 1, not 0.9")
  expect_error(make(c(A = 1.2, B = -0.2)), "check: B")
  expect_error(make(c(A = NA, B = 1)), "check: A")
  expect_error(make(c(A = 1), gauges = data.frame(notation = "B")), "must match")
  expect_error(make(stats::setNames(numeric(0), character(0))), "at least one gauge")
})

test_that("factors are named as the weights, and above 0", {
  make <- function(f) FlodeGaugeWeights(c(A = 0.6, B = 0.4), method = "given", factors = f)
  expect_equal(make(c(A = 1.1, B = 0.9))@factors, c(A = 1.1, B = 0.9))
  expect_length(make(NULL)@factors, 0L)
  expect_error(make(c(B = 1, A = 1)), "in the same order")
  expect_error(make(c(A = 1, B = 0)), "above 0")
})

test_that("the package holds no altered copy of the generics it adds methods to", {
  space <- asNamespace("reach.basin")
  for (f in c("print", "as.data.frame", "[", "[[")) {
    expect_false(exists(f, space, inherits = FALSE))
  }
})

# reach.basin 0.2.0

* **Gauge weights are a class of their own, `FlodeGaugeWeights`.** `thiessen_weights()`,
  `elevation_weights()`, `saar_adjusted_weights()` and `gauge_to_catchment_weights()` all return
  it. It is a numeric vector named by gauge, so it goes straight into
  `reach.forcing::areal_rainfall()` or `operational_rain()`. It is checked when made, and
  carries the method and the gauges' details. `as.data.frame()` gives the table that
  `thiessen_weights()` used to return, with the weights in `weight`.
* **`thiessen_weights()` takes gauges outside the catchment.** It used to refuse any beyond the
  catchment's bounding box, though such a gauge can be the nearest to part of it. A gauge that
  is never the nearest gets 0, with a message naming it.
* `thiessen_weights()` takes the catchment as a table of corners as well as an sf polygon. It
  replaces `gauge_weights()` in reach.forcing, which sampled the catchment on a grid.
* `saar_adjusted_weights()` stops when a gauge with a weight has no SAAR value. It used to warn
  and leave that gauge out of the total.

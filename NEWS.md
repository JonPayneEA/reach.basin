# reach.basin 0.4.1

* The methods of the gauge weights are registered as the class rules ask, so the package no longer
  holds altered copies of `print()`, `as.data.frame()`, `[` and `[[`. Results are unchanged.

# reach.basin 0.4.0

* `plot_hypsometric_curve()` is drawn in the `reach.viz` style, and needs that package.

# reach.basin 0.3.0

* **`saar_adjusted_weights()` was upside down, and is mended.** It gave a gauge more weight the
  wetter its own site was. It now compares each gauge with the area it stands for, as Cole and
  others (CEH, 2004) do: the factor is the SAAR of the area over the SAAR at the gauge. Results
  change. Nothing else in the packages called it.
* **The adjustment is a factor on each gauge's rain, held in `factors`.** The weights stay the
  Thiessen weights. `reach.forcing` 0.6.0 applies the factors; an earlier version ignores them.
* The third argument is now `area_saar`: the table from the new `saar_at_areas()`, or the whole
  catchment's SAAR where there is no grid. `catchment_saar`, which was never used, is gone.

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

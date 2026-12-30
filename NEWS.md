# reach.basin 0.6.0

* `thiessen_polygons()` gives the areas behind the Thiessen weights, to map or save as a shapefile.

# reach.basin 0.5.0

* **`estimate_qmed()` and `areal_reduction_factor()` are gone: use `qmed_cds()` and `feh_arf()` in
  `reach.hydro`.** `estimate_qmed()` had its rainfall term upside down, SAAR/1000 where the
  published equation has 1000/SAAR. It was right only at a SAAR of 1000 mm: for a 100 km2
  catchment it gave 7 times too much at 600 mm and a sixteenth at 2000 mm. **Work out again
  anything it was used for.** `areal_reduction_factor()` was too high for short storms: 0.73
  where the FEH gives 0.64, for an hour over 1000 km2.
* `travel_time_matrix()` measures along the river network, as its help said. It measured straight
  lines between the middles of the gauges' reaches. It needs `igraph`.
* `extract_catchment_attrs()` leaves soils with no BFIHOST out of the mean, and warns when they are
  more than 5% of the area. They counted as zero.
* `extract_radar_rainfall()` and `extract_moses_pe()` take several polygons as the parts of one
  catchment. They used the first and ignored the rest. A raster of one layer no longer fails.
* `spatial_interpolate_readings()` leaves out gauges with no reading. One of them made every point
  missing.
* `saar_at_gauges()` leaves out cells with no value, such as the sea, as `saar_at_areas()` does. One
  of them made a coastal gauge's SAAR missing.
* `elevation_weights()` gives gauges at the same elevation the same weight, and names any gauge with
  no elevation.
* `fetch_sentinel_extent()` warns about a file in the local archive that it cannot read, and takes
  files whose columns differ.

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

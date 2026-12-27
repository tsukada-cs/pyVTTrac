# Changelog

## 3.0.0

Tracking is several times faster, and wrong results that came with `Status.OK` are
fixed. The API is that of 2.x with additions, but `score` has another meaning, and
results change in the cases below.

### Upgrading from 2.x

- **Thresholds for `score`** are a little stricter now, because it is no longer
  the height of a fitted peak. The defaults are the same numbers as before. Lower
  yours by 0.01 to 0.03 if you want to keep about as many vectors. The scores in
  files written by 2.x are of the old kind: do not compare them with new ones.
- **Positions and velocities** change by a fraction of a pixel, because the peak of
  the scores may be tilted now. `subgrid="paraboloid5"` finds it as 2.x did.
- **With a `mask`**, a quarter of the template must be visible by default. Set
  `min_samples` to change this.
- **Where images have constant areas**, some seeds that used to be `OK` now end
  with `PEAK_NOT_FOUND` or `LOW_CONTRAST`. Their displacements were arbitrary.
- **Input that was accepted silently** may raise a `ValueError`, such as fractions
  for numbers of pixels, or `time` that is not strictly increasing or decreasing.
- `templates` and `score_grids` are `NaN` where nothing was computed.
- `Status` has a new value, `SCORE_MARGIN_TOO_SMALL` (10).

### Added

- **`min_score_margin`** (`track()` / `Tracker`): ridge screening on the
  cross-correlation surface. On quasi-1-D texture (streaks, wave striations)
  the score surface is a ridge running to the edge of the search window, so
  the along-ridge displacement is ill-determined even though the peak score
  is high -- `min_score` cannot catch this (the tracker's score is high
  precisely because the whole ridge correlates). A step is now rejected with
  the new `Status.SCORE_MARGIN_TOO_SMALL` (10) when the interior score peak
  does not exceed the best score on the search-window boundary by the given
  margin (score units; the raw grid surface, independent of subgrid
  refinement; a fully masked boundary cannot veto an interior peak).
  Default `None` keeps behavior bit-identical to 2.2.0.

### Changed

- **`score` is the score of the best window**, and `min_score` is compared with
  it. With `method="xcor"`, it is the correlation coefficient of the template and
  this window. Before, `score` was the height of the peak that `subgrid` fits to
  the scores. This is no correlation: it could exceed 1, and a step passed
  `min_score` although no window correlated that well. The same `min_score` is a
  little stricter now. For images of clouds, lowering it by 0.01 to 0.03 accepts
  about as many steps as before; for finer textures and `subgrid="gaussian"`, it
  takes more. Do not mix scores from before and after this change. (With
  `subgrid=None`, nothing changes.)
- **The peak between pixels** is that of a paraboloid whose axes may be tilted: the
  fit also uses the scores at the four corners. Before, x and y were fitted one by
  one, which misses the peak if the pattern is longer in a direction that is
  neither x nor y. Positions and velocities change by a fraction of a pixel.
  `subgrid="paraboloid5"` and `"gaussian5"` find the peak as before. See "The peak
  between pixels" in `docs/api.md`.
- **`min_samples`** is a quarter of the template's pixels by default, instead of 1.
  It matters only with a `mask`. A few visible pixels often correlate by chance,
  so fewer of the accepted steps are wrong now. Large templates are given up
  sooner where much of them is masked, and a lower number tracks more of them.
  `min_samples=1` accepts as few pixels as possible (now 3).
- **Faster tracking, same results up to rounding errors** (apart from the other
  changes listed here).
  - Windows are scored eight at a time with SIMD instructions. This alone makes
    tracking about 2 to 6 times faster; larger templates and masks gain the most. On
    x86-64, the results of seeds that are not dense remain identical to those of
    the previous version to the last bit.
  - Dense seeds take their scores from sums of products that they share with
    their neighbors. For a 13×13 template and a seed at every pixel, tracking is
    now about 15, 30 and 50 times faster than before for a search radius of 3, 8
    and 30. (This does not apply to `method="ncov"`, nor to seeds with missing or
    masked pixels in reach. `diagnostics="score_grids"` takes additional time.)
    These sums are in double precision, which makes the scores and subpixel
    positions of dense seeds more accurate: the previous ones, in single
    precision, were typically off by less than 1e-6 in score and 1e-4 pixels,
    and by up to about 1e-3 where the contrast is low compared to the values
    themselves. If two windows are so close in score that rounding decides, the
    previous method is used. In rare cases a tiny difference in position still
    leads to another track or status in a later step, just as if the seed had
    been moved by as little.
  - `track()` no longer scans all of `z` on every call, and it no longer copies
    `z` if there is a `NaN` in it, nor `mask`. Input that needs a conversion is
    converted only for the frames that tracking can reach. There is no need to
    cut `z` to these frames beforehand.
  - No more threads are started than there are seeds, which makes calls for a
    few seeds much faster on machines with many cores.
  - The GIL is released while the core is running, so other Python threads,
    including other `track()` calls, can run at the same time.
  - `TrackResult.to_dataframe()` is several times faster for many seeds.
- `templates` and `score_grids` are `NaN` where nothing was computed, instead of
  0 and -999.
- `search_radius` must be at least 1, a template must have at least 3 pixels,
  and numbers of pixels and steps as well as `t0` must be whole numbers;
  anything else is a `ValueError` now. Before, fractions were cut off, and
  smaller radii and templates gave no or meaningless results.

### Fixed

Wrong results that came with `Status.OK`. Results change where images have
constant areas or are masked, and in the special cases below.

- **Constant areas and masks**: a window without a score had a score of -999,
  which took part in the subpixel fit of a peak next to it. This gave scores of
  up to 250 and wrong displacements at the edges of clouds over a uniform
  background. A peak next to a window without a score is now rejected
  (`PEAK_NOT_FOUND`).
- **Constant templates** and windows, such as saturated ones, were recognized
  only if the rounding errors of their variance happened to cancel. Else,
  arbitrary displacements were accepted. Such templates are now rejected
  (`LOW_CONTRAST`), and such windows have no correlation.
- **Masked pixels of a template** entered the score if none was masked in the
  search region, the template itself if it was between pixels (as in every step
  but the first), and the checks of `min_contrast` and `min_peak_prominence`.
  With a mask, more templates may therefore fail a given `min_contrast` than
  before: the difference between a cloud and the masked pixels around it does
  not count any more.
- **Few visible pixels**: any 2 pixels correlate perfectly, which was accepted
  with `min_samples=1`, the previous default. At least 3 are now required.
- **Missing pixels**: `missing_value=nan` turned off the check for `NaN`.
  Infinite values were not missing. The hidden elements of NumPy masked arrays
  (`z`, `mask`, `x0`, `y0`, `t0`, `first_guess`, `time`), which netCDF4 returns
  for fill values, were used as if they were valid. (Those in `z` that `mask`
  covers, too, are ignored, as before.) A template between pixels
  could contain a missing pixel, while other seeds failed because of one that
  they did not use; and for even template sizes, a column and a row at the edge
  of the image could not be used.
- **Magnitude**: with values above about 1e9 or below 1e-10 (if there is a
  mask; else 1e18 and 1e-20), sums left the range of single precision, and peaks
  were lost or wrong. The unit of the images now matters only for
  `min_contrast`.
- **Time**: with unevenly spaced `time`, `search_velocity` was converted to a
  search radius with the mean interval, so that a search over a longer one did
  not go as far as it should. Each step now has its own radius. `time` that is
  not strictly increasing or decreasing (e.g. hours that start over at midnight,
  or a date that is `NaT`) gave infinite or wrong velocities and is now a
  `ValueError`. Nanoseconds since 1970 were rounded to multiples of 256.
- **Seeds that are nowhere**: `NaN` in `t0` meant frame 0, and very large
  numbers for `t0` or `first_guess` could wrap around to a valid frame or place.
- **Grid**: `grid="auto"` and `Grid.from_coords()` took the spacing from the
  first two coordinates only. In single precision, this misplaced seeds by up to
  0.2 pixels at the far end of a large image, or the coordinates were rejected
  as not equally spaced. `Grid` accepted `NaN`, infinity and `unit_factor=0`, and
  a `grid` of another type was ignored.
- `to_xarray()`: `step_v` was wrong for `step` other than 1 and -1, and seeds
  close to, but not exactly on a regular grid were moved onto it.
- `to_dataframe()`: `step` of a `concat_bidirectional()` result now counts from
  the origin.
- `concat_bidirectional()` joined legs that started from different positions.
  This is now a `ValueError`.
- A position or velocity of exactly -999, and pixels of exactly -3.4028235e38,
  are no longer taken for missing.
- Documentation: `max_velocity_change` rejects a step if *either* component
  changes by more than the limit, not both; `Grid.unit_factor` for velocities
  in m/s is the inverse of the time between frames in seconds, not the time
  itself; the quickstart document now shows the same numbers as
  `examples/quickstart.py`.

## 2.2.0

Practical ergonomics from real usage: less boilerplate wiring physical units
and seed coordinates through to `to_xarray()`, and a helper for the common
forward+backward tracking pattern. All additions; nothing removed or
renamed.

### Fixed

- **Out-of-bounds template read at the low edge of the domain**: the
  Fortran core's array-bounds check for a seed's subgrid-interpolation
  stencil assumed the stencil always extended in the `+x`/`+y` direction,
  missing the case where it extends in the `-x`/`-y` direction instead
  (a seed whose position rounds down, i.e. a negative fractional offset).
  In a debug build this aborted with a Fortran runtime error; in a release
  build it silently read one element before the start of `z`'s row —
  which, due to Fortran's column-major layout, wraps to the end of the
  previous row rather than crashing — corrupting the affected template
  (and everything downstream: contrast/peak-prominence screening, score,
  and reported velocity) with unrelated data instead of failing with
  `Status.TEMPLATE_READ_FAILED` as intended.
- **OpenMP thread count no longer sticky across `track()` calls**: thread
  count was previously set via `omp_set_num_threads()`, which mutates
  process-wide OpenMP state. Calling `track(..., workers=2)` and then later
  `track(..., workers=None)` silently kept using 2 threads instead of
  returning to the OpenMP default. `workers` is now resolved into a
  per-call `num_threads()` clause on the parallel region instead, so it no
  longer leaks between calls (or into other OpenMP-using libraries in the
  same process).

### Added

- `Grid` gains optional `x_units`/`y_units`/`velocity_units` string fields
  (e.g. `"m"`, `"degrees_east"`, `"m s-1"`). Pure metadata — never affect any
  conversion — used by `to_xarray()` as the default `units` for `x`/`y` and
  `vx`/`vy` when tracking used that `Grid`. `Grid.from_coords()` accepts the
  same keywords.
- `TrackResult` now records how it was produced: `grid` (the `Grid` used, or
  `None`), `seed_x`/`seed_y` (the seed positions as passed to `track()`,
  in whatever units `x0`/`y0` were given), and `search_radius` (the actual
  `(iy, ix)` pixel radius used, whether given directly or derived from
  `search_velocity`).
- `TrackResult.to_xarray()` uses the above automatically: `x`/`y`/`vx`/`vy`
  default to the `Grid`'s units instead of always `"1"`, and `seed_x`/
  `seed_y` are added as coordinates (a 1-D axis per dimension for a
  separable `seed_grid()`-style grid, otherwise a full auxiliary
  coordinate). An explicit `units=` entry still overrides.
- `velocity_from_search_radius(search_radius, dt, grid=None)`: recovers an
  equivalent search velocity magnitude from a pixel search radius (the v1
  `set_ixyhw_directly` convention: `(radius - 1) / abs(dt)`), for logging/
  diagnostics that want to report a velocity scale.
- `concat_bidirectional(forward, backward, *, drop_shared_origin=True)`:
  combines a forward- and backward-tracked `TrackResult` sharing the same
  origin (`t0`/`x0`/`y0`) into one trajectory. Velocities are **not**
  sign-flipped when reversing the backward leg (`vx = (xw - xcur) / dt` is
  already correctly signed when `dt < 0`) — only previously-hand-rolled
  stitching code needed to get this right. `TrackResult` gains
  `status_forward`/`status_backward` (each leg's own status; `None` unless
  produced this way) and `step_offset` (the position-axis index of the
  origin, `0` on an ordinary result, feeding `to_xarray()`'s `step`/
  `step_v` coordinates so a combined result's axes come out correctly
  centered at `0`).

## 2.1.0

Driven by openTCAMV's migration to the v2 API (see openTCAMV's own
CHANGELOG for the consumer-side details).

### Fixed

- **`Grid.dx`/`Grid.dy` sign**: previously silently coerced to `abs(dx)`/
  `abs(dy)`, which flipped `to_index_x`/`to_index_y` for a descending
  coordinate axis (e.g. latitude/`y` in many satellite products —
  `Grid.from_coords([10, 9, 8, 7], ...).to_index_x(9.0)` returned `-1.0`
  instead of `+1.0`). `dx`/`dy` are now kept signed; only zero is rejected.
  **If you were relying on the old silent-`abs()` behavior with an
  explicitly negative `dx`/`dy`, your index/physical mapping will now come
  out with the opposite sign** (the previously-correct case — positive
  `dx`/`dy`, or a `Grid` built via `from_coords`/`grid="auto"` from an
  ascending coordinate — is unaffected).
- **`max_velocity_change` silently disabled by a negative `Grid.dy`/`dx`**:
  the physical-to-index conversion of a positive `max_velocity_change` came
  out negative whenever `Grid.dy`/`dx` was negative, and the `dvy > 0 and
  dvx > 0` gate then silently treated the check as unset. Now compared by
  magnitude (`abs()`), as intended.

### Added

- `Tracker.track(..., step=...)`: per-call override of the `Tracker`'s
  configured `step`, without needing a second `Tracker` for the opposite
  direction (e.g. one `Tracker` for both forward and backward tracking).
- `search_radius_from_velocity(search_velocity, dt, grid=None)`: the
  `ceil(abs(v_index * dt)) + 1` pixel-radius formula `track()` uses
  internally when `search_radius` isn't given, exposed for callers that need
  it ahead of time (e.g. to size a buffer, or to derive a radius from a
  reference `dt` other than the data's own mean spacing).
- `diagnostics` now also accepts `"templates"` or `"score_grids"` (or a
  tuple of the two) to populate only one of `TrackResult.templates` /
  `.score_grids`, avoiding the other (often large) allocation. `True`/
  `False` behave as before (both / neither).
- `TrackResult.step`: the `step` a result was tracked with. `to_xarray()`'s
  `step`/`step_v` coordinates are now scaled (and sign-flipped for backward
  tracking) by it, instead of always assuming `step=1` — a backward-tracked
  result's `to_xarray()` axes now carry the correct sign/magnitude.
- `TrackResult.to_xarray()` now annotates the returned `Dataset` with
  **CF-1.13 / ACDD-1.3** metadata: `Conventions`, `long_name`/`units`
  (dimensionless by default) on every variable, `status`'s `flag_values`/
  `flag_meanings` (from the `Status` enum), `_FillValue` set via `.encoding`
  so `NaN`/`-1` round-trip through `to_netcdf()` correctly, and
  generic-but-accurate `title`/`summary`/`keywords`/`source`/`history`/
  `date_created`. New optional keyword arguments `units=` and
  `global_attrs=` let you supply what the library can't infer on its own
  (physical units when tracking used a `Grid`; deployment-specific ACDD
  discovery attributes like `institution`/`creator_name`/`license`).
  Dimensional layout is unchanged, so this is non-breaking.

## 2.0.0

### Breaking changes

- **Backend rewrite**: the Julia backend (`juliacall` + the `VTTrac.jl` git
  submodule) has been replaced with a native Fortran computational core
  (built via meson-python + f2py). Julia is no longer a runtime or build
  dependency of pyVTTrac; it remains only as the reference implementation
  used to generate this package's golden test data (`tools/gen_golden.jl`,
  developer-only, not run in CI).
- **API rewrite**: the `VTTrac.VTT` / `.setup()` / `.trac()` object API is
  removed. Use `pyvttrac.track()` (one call) or `pyvttrac.Tracker` (reusable
  config). Import name changes from `pyVTTrac` (mixed case) to `pyvttrac`
  (lowercase); the PyPI distribution name is unchanged (`pyVTTrac`).
- **`(x, y)` axis order**: `nsx`/`nsy`, `vxhw`/`vyhw`, `ixhw`/`iyhw`, and
  `vxg0`/`vyg0` are replaced by `(ny, nx)`-ordered tuples: `template`,
  `search_velocity`, `search_radius`, `first_guess`.
- **Missing-value convention**: invalid float outputs are now `NaN` (was
  `-999.0`); invalid `t_index` entries are `-1` (was `-999`). `NaN` in `z` is
  now always treated as missing data, in addition to (and equivalent to) an
  explicit `missing_value`.
- **Return type**: `track()` returns a `TrackResult` dataclass (attribute
  access) instead of a 10-element tuple. `to_xarray()` produces the closest
  equivalent to v1's `asxarray=True` `Dataset`; `xarray` is now an optional
  dependency (`pip install "pyVTTrac[xarray]"`).
- **Windows is not supported.** Linux and macOS only.
- **Python >= 3.10** is now required.

See `docs/migration-v1-to-v2.md` for the full parameter mapping and
before/after examples.

### New

- `pyvttrac.Grid`: unifies v1's `set_grid_par()` / `setup_eq_grid()` /
  `trac_eq_grid()` / `calc_ixyhw_from_v_eq_grid()` into a single object for
  physical-coordinate tracking.
- `pyvttrac.seed_grid()`: convenience helper to generate a regular grid of
  seed points.
- `TrackResult.to_dataframe()`: long-format table (one row per seed × step),
  convenient for AMV-style analysis. Requires the optional `pandas`
  dependency (`pip install "pyVTTrac[pandas]"`).
- `workers` parameter: controls the number of OpenMP threads parallelizing
  across seed points (`None` = OpenMP default, `-1` = all cores, or a
  specific count).
- Explicit input validation with clear exceptions in place of v1 inputs that
  used to crash or silently misbehave.
- First-call latency drops from ~12 s (Julia cold start) to effectively zero,
  since there is no longer a Julia runtime to initialize. Sequential
  tracking throughput is also faster than the Julia backend it replaces
  (measured ~40% faster under the benchmark), and
  scales close to linearly with `workers` via OpenMP.

### Fixed (inherited from VTTrac.jl v2.0.0 — results can differ from v1)

1. `method="ncov"` with a mask: normalization corrected from `cov/std(x)` to
   `cov/var(x)`, matching the unmasked case. Scores, and therefore
   `min_score` accept/reject decisions, can change.
2. `max_velocity_change` rejection: v1 incorrectly invalidated the *initial*
   tracking point on rejection; only the derived point is invalidated now.
3. `diagnostics` (v1 `out_subimage`): the final sub-image is now read from
   the correct final time index (was read from the wrong one in v1).
4. `xcor`/`ncov` variance computation: numerically stabilized. v1's
   incremental variance update could go spuriously negative for data with a
   large mean offset relative to its variance, silently corrupting
   subsequent scores (measured up to 13% error in that scenario).
5. `fixed_template` (v1 `use_init_temp`) combined with a mask: raised a
   runtime error in v1; works correctly now.

### Removed

- `VTTrac.VTT`, `.setup()`, `.trac()`, `.set_grid_par()`, `.setup_eq_grid()`,
  `.trac_eq_grid()`, `.calc_ixyhw_from_v()`, `.calc_ixyhw_from_v_eq_grid()`.
- The `VTTrac.jl` git submodule and the `juliacall` runtime dependency.
- `setup.py` / `setup.cfg` (replaced by `pyproject.toml` + meson-python).

---

## 1.0.0 and earlier

See git history prior to the v2.0.0 rewrite.

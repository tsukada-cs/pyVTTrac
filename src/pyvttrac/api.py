from __future__ import annotations

import math
from typing import Optional

import numpy as np

from . import _core
from .config import TrackingConfig, _whole_number
from .grid import Grid
from .result import TrackResult

_METHOD_CODE = {"xcor": 0, "ncov": 1}


class Tracker:
    """A reusable set of tracking parameters; call `.track()` with different data."""

    def __init__(
        self,
        template,
        *,
        search_velocity=None,
        search_radius=None,
        nsteps=2,
        method="xcor",
        subgrid="paraboloid",
        step=1,
        min_score=(0.8, 0.7),
        max_velocity_change=None,
        min_contrast=None,
        min_peak_prominence=None,
        min_score_margin=None,
        fixed_template=False,
        min_samples=None,
        workers=None,
    ):
        self.config = TrackingConfig(
            template=template,
            search_velocity=search_velocity,
            search_radius=search_radius,
            nsteps=nsteps,
            method=method,
            subgrid=subgrid,
            step=step,
            min_score=min_score,
            max_velocity_change=max_velocity_change,
            min_contrast=min_contrast,
            min_peak_prominence=min_peak_prominence,
            min_score_margin=min_score_margin,
            fixed_template=fixed_template,
            min_samples=min_samples,
            workers=workers,
        )

    def track(
        self,
        z,
        x0,
        y0,
        t0=0,
        *,
        step=None,
        time=None,
        mask=None,
        first_guess=None,
        missing_value=None,
        grid=None,
        diagnostics=False,
    ) -> TrackResult:
        """`step=None` (default) uses the `step` this `Tracker` was configured
        with; passing `step` here overrides it for this call only, without
        mutating `self.config`. Useful for running forward (`step=+1`) and
        backward (`step=-1`) tracking from a single `Tracker`."""
        return _track_impl(
            self.config,
            z,
            x0,
            y0,
            t0,
            step=step,
            time=time,
            mask=mask,
            first_guess=first_guess,
            missing_value=missing_value,
            grid=grid,
            diagnostics=diagnostics,
        )


def track(
    z,
    x0,
    y0,
    t0=0,
    *,
    template,
    search_velocity=None,
    search_radius=None,
    nsteps=2,
    time=None,
    mask=None,
    method="xcor",
    subgrid="paraboloid",
    step=1,
    min_score=(0.8, 0.7),
    max_velocity_change=None,
    min_contrast=None,
    min_peak_prominence=None,
    min_score_margin=None,
    fixed_template=False,
    min_samples=None,
    first_guess=None,
    missing_value=None,
    grid=None,
    diagnostics=False,
    workers=None,
) -> TrackResult:
    """Track template patches through a `(nt, ny, nx)` image sequence.

    See docs/api.md for the full parameter reference; docs/migration-v1-to-v2.md
    for the mapping from the removed v1 `VTT`/`setup`/`trac` API.
    """
    config = TrackingConfig(
        template=template,
        search_velocity=search_velocity,
        search_radius=search_radius,
        nsteps=nsteps,
        method=method,
        subgrid=subgrid,
        step=step,
        min_score=min_score,
        max_velocity_change=max_velocity_change,
        min_contrast=min_contrast,
        min_peak_prominence=min_peak_prominence,
        min_score_margin=min_score_margin,
        fixed_template=fixed_template,
        min_samples=min_samples,
        workers=workers,
    )
    return _track_impl(
        config,
        z,
        x0,
        y0,
        t0,
        step=None,
        time=time,
        mask=mask,
        first_guess=first_guess,
        missing_value=missing_value,
        grid=grid,
        diagnostics=diagnostics,
    )


def search_radius_from_velocity(search_velocity, dt, grid=None) -> "tuple[int, int]":
    """Pixel search radius `(iy, ix)` from a `(vy, vx)` search velocity and a
    reference time interval `dt`.

    If `grid` is given, `search_velocity` is in physical units; otherwise
    it's in index units. Same formula `track()` uses internally when
    `search_radius` isn't given explicitly: `ceil(abs(v_index * dt)) + 1`.
    """
    vy, vx = search_velocity
    if grid is not None:
        vy = grid.velocity_to_index_y(vy)
        vx = grid.velocity_to_index_x(vx)
    iy = math.ceil(abs(float(vy) * dt)) + 1
    ix = math.ceil(abs(float(vx) * dt)) + 1
    return iy, ix


def velocity_from_search_radius(search_radius, dt, grid=None) -> "tuple[float, float]":
    """`(vy, vx)` search velocity magnitude that a given pixel search radius
    `(iy, ix)` is guaranteed to cover, for a reference time interval `dt`.

    Not an exact inverse of `search_radius_from_velocity()` -- its `ceil()`
    loses information -- so this returns `(radius - 1) / abs(dt)`: the
    largest index velocity magnitude that would have produced a radius no
    bigger than the one given (same `(ixhw - 1) / dtmean` convention v1
    pyVTTrac used in `set_ixyhw_directly`). Always non-negative: a search
    radius alone carries no direction, only a magnitude bound. `dt`'s sign
    doesn't matter either, for the same reason.

    If `grid` is given, the returned velocity is converted to physical
    units; otherwise it's in index units.
    """
    iy, ix = search_radius
    dt = abs(float(dt))
    vy = (iy - 1) / dt
    vx = (ix - 1) / dt
    if grid is not None:
        vy = abs(float(grid.velocity_to_phys_y(vy)))
        vx = abs(float(grid.velocity_to_phys_x(vx)))
    return vy, vx


def _parse_diagnostics(diagnostics) -> "tuple[bool, bool]":
    """Returns `(want_templates, want_score_grids)`.

    `diagnostics` accepts: `False` (neither, default), `True` (both),
    `"templates"`, `"score_grids"`, or a tuple/list containing either or
    both of those two strings.
    """
    if diagnostics is False:
        return False, False
    if diagnostics is True:
        return True, True
    if isinstance(diagnostics, str):
        names = (diagnostics,)
    else:
        names = tuple(diagnostics)
    valid = {"templates", "score_grids"}
    unknown = set(names) - valid
    if unknown:
        raise ValueError(
            f"`diagnostics` contains unknown value(s) {sorted(unknown)!r}; "
            f"expected a subset of {sorted(valid)!r}, True, or False"
        )
    return "templates" in names, "score_grids" in names


def _resolve_auto_grid(z, grid):
    if grid is None or isinstance(grid, Grid):
        return grid
    if not (isinstance(grid, str) and grid == "auto"):
        raise ValueError(f'`grid` must be a `Grid`, "auto", or None (got {grid!r})')
    try:
        import xarray as xr
    except ImportError as e:
        raise ImportError('grid="auto" requires the optional "xarray" dependency') from e
    if not isinstance(z, xr.DataArray):
        raise ValueError('grid="auto" requires `z` to be an xarray.DataArray')
    if z.ndim != 3:
        raise ValueError("`z` must be 3-dimensional (time, y, x)")
    y_dim, x_dim = z.dims[-2], z.dims[-1]
    return Grid.from_coords(z.coords[x_dim].values, z.coords[y_dim].values)


def _split_masked(a) -> "tuple[np.ndarray, np.ndarray]":
    """The data of `a`, and which elements a NumPy masked array hides (`np.ma.nomask` if none).

    netCDF4 returns masked arrays for data with a fill value. `np.asarray()`
    would silently turn the hidden elements into ordinary ones.
    """
    a = np.ma.asarray(a if isinstance(a, (list, tuple)) else np.asanyarray(a))
    return np.ma.getdata(a), np.ma.getmask(a)


def _as_float(a) -> np.ndarray:
    """`a` as float64, with NaN for the hidden elements of a masked array."""
    a, hidden = _split_masked(a)
    a = np.asarray(a, dtype=np.float64)
    return a if hidden is np.ma.nomask else np.where(hidden, np.nan, a)


def _as_frame(t0) -> np.ndarray:
    """Frame numbers as int64; -1, which is out of range, for what is no number."""
    t0, hidden = _split_masked(t0)
    t0 = t0.astype(np.float64 if t0.dtype.kind == "f" else np.int64)
    t0 = np.where(hidden | ~np.isfinite(t0), -1, t0)
    if (t0 != np.rint(t0)).any():
        raise ValueError("`t0` must be whole numbers")
    # Far out of range stays out of range: it must not wrap around in the core's 32-bit integers.
    return np.clip(t0, -(2**30), 2**30).astype(np.int64)


def _as_time(time, nt) -> np.ndarray:
    """Times as float64. Only their differences matter: integers and dates begin at 0,
    because nanoseconds since 1970 have more digits than a float64."""
    if time is None:
        return np.arange(nt, dtype=np.float64)
    t, hidden = _split_masked(time)
    if t.shape != (nt,):
        raise ValueError("`time` must have shape (nt,)")
    if t.dtype.kind in "mM":
        hidden = hidden | np.isnat(t)
    if t.dtype.kind in "mMiu":
        t = t.astype(np.int64)
        t = t - t[0]
    t = np.where(hidden, np.nan, t.astype(np.float64))
    dt = np.diff(t)
    if not (np.isfinite(t).all() and ((dt > 0).all() or (dt < 0).all())):
        raise ValueError("`time` must be finite and strictly increasing (or strictly decreasing)")
    return t


def _reachable_frames(tid0, span, nt) -> "tuple[int, int]":
    """First and last frame that tracking from `tid0` over `span` frames can read."""
    if tid0.size == 0:
        return 0, nt - 1
    ends = (tid0.min(), tid0.max(), tid0.min() + span, tid0.max() + span)
    first, last = max(0, int(min(ends))), min(nt - 1, int(max(ends)))
    return (first, last) if first <= last else (0, 0)  # every seed starts outside


def _radii_from_velocity(search_velocity, t, step, first, last) -> "tuple[np.ndarray, slice]":
    """Pixel search radii `(iy, ix)` for a step from each of the frames first..last,
    and for which of them there is a step within these frames.

    Every step has the radius that its own time interval asks for. With one for
    all, the search after a longer interval would not reach `search_velocity`.
    """
    dt_mean = step * (t[-1] - t[0]) / (t.size - 1)
    radii = np.tile(search_radius_from_velocity(search_velocity, dt_mean), (last - first + 1, 1))
    begin, end = max(first, first - step), min(last, last - step) + 1
    for i in range(begin, end):
        dt = t[i + step] - t[i]
        if abs(dt - dt_mean) > 1e-6 * abs(dt_mean):  # not evenly spaced
            radii[i - first] = search_radius_from_velocity(search_velocity, dt)
    return radii, slice(begin - first, max(begin, end) - first)


def _track_impl(
    config: TrackingConfig,
    z,
    x0,
    y0,
    t0,
    *,
    step,
    time,
    mask,
    first_guess,
    missing_value,
    grid,
    diagnostics: bool,
) -> TrackResult:
    effective_step = config.step if step is None else _whole_number(step, "step")
    if effective_step == 0:
        raise ValueError("`step` must not be 0")

    grid = _resolve_auto_grid(z, grid)

    z, z_hidden = _split_masked(z)
    if z.ndim != 3:
        raise ValueError("`z` must be 3-dimensional (nt, ny, nx)")
    nt, ny, nx = z.shape
    if nt < 2:
        raise ValueError("`z` must have at least 2 time steps (z.shape[0] >= 2)")

    if mask is not None:
        mask, mask_hidden = _split_masked(mask)
        if mask.shape != z.shape:
            raise ValueError("`mask` must have the same shape as `z`")
        mask = mask.astype(bool, copy=False)
        if mask_hidden is not np.ma.nomask:
            mask = mask | mask_hidden

    x0 = _as_float(x0)
    y0 = _as_float(y0)
    if x0.shape != y0.shape:
        raise ValueError("`x0` and `y0` must have the same shape")
    seed_shape = x0.shape
    n = x0.size

    tid0 = _as_frame(t0)
    if tid0.ndim == 0:
        tid0 = np.full(seed_shape, tid0)
    elif tid0.shape != seed_shape:
        raise ValueError("`t0` must be a scalar or match the shape of `x0`/`y0`")

    if first_guess is None:
        vyg = np.zeros(seed_shape, dtype=np.float64)
        vxg = np.zeros(seed_shape, dtype=np.float64)
    else:
        vyg0, vxg0 = first_guess
        vyg = np.broadcast_to(_as_float(vyg0), seed_shape).copy()
        vxg = np.broadcast_to(_as_float(vxg0), seed_shape).copy()

    # Frames outside first..last are never read.
    first, last = _reachable_frames(tid0, effective_step * config.nsteps, nt)
    frames = slice(first, last + 1)

    t = _as_time(time, nt)

    use_grid = isinstance(grid, Grid)
    if use_grid:
        x0_idx = grid.to_index_x(x0)
        y0_idx = grid.to_index_y(y0)
        vyg = grid.velocity_to_index_y(vyg)
        vxg = grid.velocity_to_index_x(vxg)
        svy, svx = (
            (grid.velocity_to_index_y(config.search_velocity[0]),
             grid.velocity_to_index_x(config.search_velocity[1]))
            if config.search_velocity is not None
            else (None, None)
        )
        dvy, dvx = (
            (float(grid.velocity_to_index_y(config.max_velocity_change[0])),
             float(grid.velocity_to_index_x(config.max_velocity_change[1])))
            if config.max_velocity_change is not None
            else (None, None)
        )
    else:
        x0_idx, y0_idx = x0, y0
        svy, svx = config.search_velocity if config.search_velocity is not None else (None, None)
        dvy, dvx = (
            config.max_velocity_change if config.max_velocity_change is not None else (None, None)
        )

    nsy, nsx = config.template

    if config.search_radius is not None:
        iyhw, ixhw = config.search_radius
        radii = np.tile(config.search_radius, (last - first + 1, 1))
    else:
        radii, stepped = _radii_from_velocity((svy, svx), t, effective_step, first, last)
        # The largest one that is searched with: the others do not fit into the image.
        used = radii[stepped] if len(radii[stepped]) else radii
        fits = (2 * used + [nsy, nsx] <= [ny, nx]).all(axis=1)
        iyhw, ixhw = map(int, (used[fits] if fits.any() else used[:1]).max(axis=0))
    radii = np.minimum(radii, max(ny, nx)).astype(np.int32)  # too large is too large

    # NaN and infinity are always treated as missing, in addition to
    # `missing_value`. The core looks for them as it reads each window, so there
    # is no need to scan `z` here.
    zmiss = np.float32(np.nan if missing_value is None else missing_value)

    use_mask = mask is not None and bool(mask.any())

    # There is no need to convert the frames that are never read. C-contiguous
    # float32 (and bool, for the mask) is used without a copy.
    zf = np.ascontiguousarray(z[frames], dtype=np.float32)
    if z_hidden is not np.ma.nomask and z_hidden[frames].any():
        # Hidden pixels are missing, but if `mask` covers them, too, they are ignored
        # like all pixels under it, whatever they hold (0, unless that means missing).
        hidden = z_hidden[frames]
        zf = zf.copy()
        zf[hidden] = np.nan
        if use_mask:
            zf[hidden & mask[frames]] = float(zmiss == 0)
    zf = zf.transpose(2, 1, 0)  # (nx,ny,nt), F-contiguous
    if use_mask:
        masked_f = np.ascontiguousarray(mask[frames]).view(np.int8).transpose(2, 1, 0)
    else:
        masked_f = np.zeros((1, 1, 1), dtype=np.int8, order="F")  # not looked at

    tid0_f = tid0.reshape(-1) - first + 1  # 0-based -> Fortran 1-based
    x0_f = x0_idx.reshape(-1) + 1.0
    y0_f = y0_idx.reshape(-1) + 1.0
    vxg_f = np.ascontiguousarray(vxg.reshape(-1), dtype=np.float64)
    vyg_f = np.ascontiguousarray(vyg.reshape(-1), dtype=np.float64)

    method_code = _METHOD_CODE[config.method]
    # `max_velocity_change` is a magnitude; take abs() here rather than
    # requiring dvy/dvx > 0, since a Grid with negative dy/dx (a descending
    # coordinate axis) flips the sign of the physical->index conversion
    # above even though the physical value was validated positive.
    use_vch = dvy is not None and dvx is not None
    vxch = abs(dvx) if dvx is not None else -999.0
    vych = abs(dvy) if dvy is not None else -999.0
    use_peak_th = config.min_peak_prominence is not None and config.min_peak_prominence > 0
    peak_th = np.float32(config.min_peak_prominence) if use_peak_th else np.float32(-1.0)
    use_cth = config.min_contrast is not None and config.min_contrast > 0
    cth = np.float32(config.min_contrast) if use_cth else np.float32(-1.0)
    use_mth = config.min_score_margin is not None and config.min_score_margin > 0
    mth = np.float32(config.min_score_margin) if use_mth else np.float32(-1.0)

    sth0, sth1 = config.min_score
    nsteps = config.nsteps

    want_templates, want_score_grids = _parse_diagnostics(diagnostics)
    # What is not reached, or has no score, stays NaN. Fortran always expects 4-D
    # arrays; those that are not wanted are never looked at.
    zss_shape = (nsx, nsy, nsteps + 1, n) if want_templates else (1, 1, 1, 1)
    scr_shape = (2 * ixhw + 1, 2 * iyhw + 1, nsteps, n) if want_score_grids else (1, 1, 1, 1)
    zss_buf = np.full(zss_shape, np.nan, dtype=np.float32, order="F")
    scr_buf = np.full(scr_shape, np.nan, dtype=np.float32, order="F")

    nthreads = 0 if config.workers is None else int(config.workers)

    cnt, status, tid, xo, yo, vxo, vyo, score = _core.pyvttrac_core.track(
        zf, t[frames], zmiss, use_mask, masked_f, config.samples_needed,
        nsx, nsy, radii[:, 1], radii[:, 0], effective_step, nsteps,
        tid0_f, x0_f, y0_f, vxg_f, vyg_f,
        method_code, config.use_subgrid, config.use_gaussian_subgrid, config.use_subgrid_corners,
        sth0, sth1, use_vch, vxch, vych, use_peak_th, peak_th, use_cth, cth,
        use_mth, mth,
        config.fixed_template, nthreads,
        want_templates, zss_buf, want_score_grids, scr_buf,
    )

    # Records that were not reached are 0 in `tid` and NaN in the others. The
    # core returns (n, nsteps+1) in Fortran order, i.e. (nsteps+1, n) in C order.
    t_index = tid.T.astype(np.int64)
    np.add(t_index, first, out=t_index, where=t_index != 0)
    t_index -= 1
    x_out, y_out = xo.T, yo.T
    x_out -= 1.0
    y_out -= 1.0
    vx_out, vy_out, score_out = vxo.T, vyo.T, score.T

    if use_grid:
        x_out = grid.to_phys_x(x_out)
        y_out = grid.to_phys_y(y_out)
        vx_out = grid.velocity_to_phys_x(vx_out)
        vy_out = grid.velocity_to_phys_y(vy_out)

    count_out = cnt.reshape(seed_shape)
    status_out = status.reshape(seed_shape)
    t_index = t_index.reshape(nsteps + 1, *seed_shape)
    x_out = x_out.reshape(nsteps + 1, *seed_shape)
    y_out = y_out.reshape(nsteps + 1, *seed_shape)
    vx_out = vx_out.reshape(nsteps, *seed_shape)
    vy_out = vy_out.reshape(nsteps, *seed_shape)
    score_out = score_out.reshape(nsteps, *seed_shape)

    templates = None
    score_grids = None
    if want_templates:
        templates = np.ascontiguousarray(zss_buf.transpose(2, 1, 0, 3)).reshape(
            nsteps + 1, nsy, nsx, *seed_shape
        )
    if want_score_grids:
        score_grids = np.ascontiguousarray(scr_buf.transpose(2, 1, 0, 3)).reshape(
            nsteps, 2 * iyhw + 1, 2 * ixhw + 1, *seed_shape
        )

    return TrackResult(
        count=count_out,
        status=status_out,
        t_index=t_index,
        x=x_out,
        y=y_out,
        vx=vx_out,
        vy=vy_out,
        score=score_out,
        templates=templates,
        score_grids=score_grids,
        step=effective_step,
        grid=grid if use_grid else None,
        seed_x=x0,
        seed_y=y0,
        search_radius=(iyhw, ixhw),
    )

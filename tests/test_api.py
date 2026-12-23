"""Python API behavior: thread-safety/determinism, diagnostics not perturbing primary outputs, 
NaN<->missing_value equivalence, arbitrary seed shapes, Tracker vs track() parity, and to_xarray()/to_dataframe().
"""

import numpy as np
import pytest

import pyvttrac as vt
from pyvttrac.status import Status


def _wave_field(nt=10, ny=60, nx=60, k=2 * np.pi / 12, cx=1.2, cy=1.2):
    t = np.arange(nt, dtype=np.float64)
    tg, yg, xg = np.meshgrid(t, np.arange(ny), np.arange(nx), indexing="ij")
    z = np.sin(k * (xg - cx * tg)) * np.cos(k * (yg - cy * tg))
    return z.astype(np.float32)


def _common_kwargs():
    return dict(template=(7, 7), search_velocity=(2.0, 2.0), nsteps=4, min_score=(0.3, 0.3))


def test_workers_1_vs_8_bit_identical():
    z = _wave_field()
    x0, y0 = vt.seed_grid(z.shape, spacing=3, margin=8)
    res1 = vt.track(z, x0, y0, t0=0, workers=1, **_common_kwargs())
    res8 = vt.track(z, x0, y0, t0=0, workers=8, **_common_kwargs())

    np.testing.assert_array_equal(res1.count, res8.count)
    np.testing.assert_array_equal(res1.status, res8.status)
    np.testing.assert_array_equal(res1.t_index, res8.t_index)
    for name in ("x", "y", "vx", "vy", "score"):
        a, b = getattr(res1, name), getattr(res8, name)
        assert np.array_equal(a, b, equal_nan=True), f"{name} differs between workers=1 and workers=8"


@pytest.mark.parametrize("method", ["xcor", "ncov"])
@pytest.mark.parametrize("spacing", [1, 5])
def test_score_is_that_of_the_best_window(spacing, method):
    """It is not the height of the fitted peak, which is often above 1. `min_score` is compared with it."""
    z = _wave_field(nt=3)
    x0, y0 = vt.seed_grid(z.shape, spacing, margin=10)
    kwargs = dict(template=7, search_radius=4, nsteps=2, method=method)
    first = []
    for subgrid in ("paraboloid", "gaussian", None):
        res = vt.track(z, x0, y0, subgrid=subgrid, min_score=-9.0, diagnostics="score_grids", **kwargs)
        first.append(res.score[0])
        limits = np.nanmedian(res.score, axis=(1, 2))
        low = vt.track(z, x0, y0, subgrid=subgrid, min_score=limits, **kwargs)
        clear = res.ok & (np.abs(res.score[1] - limits[1]) > 1e-5)  # the seeds that are left affect the rounding
        assert clear.mean() > 0.7
        np.testing.assert_allclose(res.score[:, res.ok], res.score_grids.max(axis=(1, 2))[:, res.ok], rtol=0, atol=1e-5)
        count = np.where(res.score[0] < limits[0], 0, np.where(res.score[1] < limits[1], 2, 3))[clear]
        assert set(count) == {0, 2, 3}
        np.testing.assert_array_equal(low.count[clear], count)
        np.testing.assert_array_equal(low.status[clear], np.where(count == 3, Status.OK, Status.SCORE_BELOW_THRESHOLD))
    np.testing.assert_array_equal(first[0], first[1])
    np.testing.assert_array_equal(first[0], first[2])


@pytest.mark.parametrize("spacing", [1, 5])
def test_no_correlation_is_above_1(spacing):
    """Not even by a rounding error, for identical images."""
    z = np.broadcast_to(_wave_field(nt=1) + 5.0, (2, 60, 60))
    x0, y0 = vt.seed_grid(z.shape, spacing, margin=8)
    res = vt.track(z, x0, y0, template=5, search_radius=3, nsteps=1, diagnostics="score_grids")
    assert res.ok.all() and res.score.min() > 0.9999
    assert res.score.max() == 1.0 < res.score_grids.max()


def test_diagnostics_does_not_change_primary_outputs():
    z = _wave_field()
    x0, y0 = vt.seed_grid(z.shape, spacing=5, margin=8)
    res_plain = vt.track(z, x0, y0, t0=0, diagnostics=False, **_common_kwargs())
    res_diag = vt.track(z, x0, y0, t0=0, diagnostics=True, **_common_kwargs())

    np.testing.assert_array_equal(res_plain.count, res_diag.count)
    np.testing.assert_array_equal(res_plain.status, res_diag.status)
    np.testing.assert_array_equal(res_plain.t_index, res_diag.t_index)
    for name in ("x", "y", "vx", "vy", "score"):
        np.testing.assert_array_equal(getattr(res_plain, name), getattr(res_diag, name))

    assert res_plain.templates is None
    assert res_plain.score_grids is None
    assert res_diag.templates is not None
    assert res_diag.score_grids is not None


def test_nan_and_missing_value_are_equivalent():
    z = _wave_field(nt=6, ny=30, nx=30)
    # A 7x7 template centered on the seed will read this point on the first step.
    z_sentinel = z.copy()
    z_sentinel[0, 15, 15] = -999.0
    z_nan = z.copy()
    z_nan[0, 15, 15] = np.nan

    kwargs = dict(template=(7, 7), search_velocity=(2.0, 2.0), nsteps=2)
    res_sentinel = vt.track(
        z_sentinel, np.array([15.0]), np.array([15.0]), t0=0, missing_value=-999.0, **kwargs
    )
    res_nan = vt.track(z_nan, np.array([15.0]), np.array([15.0]), t0=0, **kwargs)

    assert res_sentinel.status[0] == Status.TEMPLATE_READ_FAILED
    assert res_nan.status[0] == Status.TEMPLATE_READ_FAILED
    np.testing.assert_array_equal(res_sentinel.count, res_nan.count)
    np.testing.assert_array_equal(res_sentinel.status, res_nan.status)


def test_missing_pixels_matter_only_where_they_are_used():
    z = _wave_field()
    x0, y0 = vt.seed_grid(z.shape, spacing=5, margin=8)
    whole = vt.track(z, x0, y0, t0=0, **_common_kwargs())
    z[:, :12, :12] = np.nan
    res = vt.track(z, x0, y0, t0=0, **_common_kwargs())

    far = (x0 > 30) | (y0 > 30)
    assert whole.ok[far].all()
    np.testing.assert_array_equal(res.status[far], whole.status[far])
    for name in ("x", "y", "vx", "vy", "score"):
        np.testing.assert_allclose(getattr(res, name)[..., far], getattr(whole, name)[..., far], rtol=0, atol=1e-9)
    assert (res.status[(x0 < 12) & (y0 < 12)] == Status.TEMPLATE_READ_FAILED).all()


def test_frames_out_of_reach_do_not_matter():
    z = _wave_field(nt=12)
    x0, y0 = vt.seed_grid(z.shape, spacing=6, margin=12)
    t0 = np.where(x0 > 30, 5, 4)
    kwargs = dict(template=7, search_radius=4, nsteps=2, step=2, min_score=0.3)  # reads frames 4 to 9
    whole = vt.track(z, x0, y0, t0, **kwargs)
    z[:4] = np.nan
    z[10:] = 1.0e30
    res = vt.track(z, x0, y0, t0, **kwargs)

    assert res.ok.all()
    np.testing.assert_array_equal(res.t_index, t0 + 2 * np.arange(3)[:, None, None])
    for name in ("t_index", "x", "y", "vx", "vy", "score"):
        np.testing.assert_array_equal(getattr(res, name), getattr(whole, name))


@pytest.mark.parametrize("step, expected", [
    (1, "TID_START_OUT_OF_RANGE TID_START_OUT_OF_RANGE OK TID_END_OUT_OF_RANGE TID_END_OUT_OF_RANGE TID_START_OUT_OF_RANGE"),
    (-1, "TID_START_OUT_OF_RANGE TID_START_OUT_OF_RANGE TID_END_OUT_OF_RANGE OK OK TID_START_OUT_OF_RANGE"),
])
def test_start_frames_out_of_range(step, expected):
    z = _wave_field(nt=4)
    t0 = np.array([-9, -1, 0, 2, 3, 4])
    kwargs = dict(template=7, search_radius=4, nsteps=2, step=step, min_score=0.3)
    res = vt.track(z, np.full(6, 30.0), np.full(6, 30.0), t0, **kwargs)
    assert [Status(s).name for s in res.status] == expected.split()
    np.testing.assert_array_equal(res.t_index[0], t0)
    np.testing.assert_array_equal(vt.track(z, [30.0, 30.0], [30.0, 30.0], np.array([-5, 2]), **kwargs).t_index[0], [-5, 2])

    # all of them out of range
    res = vt.track(z, np.full(2, 30.0), np.full(2, 30.0), np.array([-5, 9]), **kwargs)
    assert (res.status == Status.TID_START_OUT_OF_RANGE).all()
    assert (res.t_index == -1).sum() == 4


@pytest.mark.parametrize("subgrid", ["paraboloid", None])
def test_seeds_that_are_nowhere(subgrid):
    """In particular, large numbers must not wrap around to a place or a frame that exists."""
    z = _wave_field(nt=4)
    kwargs = dict(template=7, search_radius=4, nsteps=1, min_score=0.3, subgrid=subgrid)
    x0 = np.array([30.0, np.nan, np.inf, -1e10, 2.0**32 + 30, 1e300])
    res = vt.track(z, x0, np.full(6, 30.0), **kwargs)
    assert res.status.tolist() == [Status.OK] + 5 * [Status.TEMPLATE_READ_FAILED]
    np.testing.assert_array_equal(res.x[0], x0)
    res = vt.track(z, np.full(6, 30.0), np.full(6, 30.0), first_guess=(0.0, x0 - 30.0), **kwargs)
    assert res.status.tolist() == [Status.OK] + 5 * [Status.SCORE_COMPUTATION_FAILED]

    for t0 in ([0, 2**31, 2**32, 2**32 + 1, -(2**32), 2**62], [0.0, np.nan, np.inf, -np.inf, 2.0**32, 1e300]):
        res = vt.track(z, np.full(6, 30.0), np.full(6, 30.0), np.array(t0), **kwargs)
        assert res.status.tolist() == [Status.OK] + 5 * [Status.TID_START_OUT_OF_RANGE]
        assert ((res.t_index[0, 1:] < 0) | (res.t_index[0, 1:] >= 4)).all()


@pytest.mark.parametrize("convert", [
    lambda a: a.astype(np.float64),
    lambda a: a.astype(">f4"),
    lambda a: np.asfortranarray(a),
    lambda a: np.repeat(a, 2, axis=2)[:, :, ::2],
], ids=["float64", "big-endian", "Fortran order", "strided"])
def test_type_and_layout_of_the_input_do_not_matter(convert):
    z = _wave_field()
    mask = z > 0.98
    x0, y0 = vt.seed_grid(z.shape, spacing=5, margin=8)
    a = vt.track(z, x0, y0, t0=2, mask=mask, **_common_kwargs())
    b = vt.track(convert(z), x0, y0, t0=2, mask=np.asfortranarray(mask), **_common_kwargs())
    assert a.ok.any()
    for name in ("status", "t_index", "x", "y", "vx", "vy", "score"):
        np.testing.assert_array_equal(getattr(a, name), getattr(b, name))


def test_nan_does_not_mutate_input_array():
    z = _wave_field(nt=6, ny=20, nx=20)
    z[0, 10, 10] = np.nan
    z_before = z.copy()
    vt.track(
        z, np.array([10.0]), np.array([10.0]), t0=0,
        template=(5, 5), search_velocity=(1.0, 1.0), nsteps=1,
    )
    np.testing.assert_array_equal(z, z_before)
    assert np.isnan(z[0, 10, 10])


@pytest.mark.parametrize("seed_shape", [(), (5,), (3, 4)])
def test_seed_shape_variants(seed_shape):
    z = _wave_field()
    rng = np.random.RandomState(1)
    x0 = rng.uniform(15, 45, size=seed_shape)
    y0 = rng.uniform(15, 45, size=seed_shape)
    res = vt.track(z, x0, y0, t0=0, **_common_kwargs())

    nsteps = 4
    assert res.count.shape == seed_shape
    assert res.status.shape == seed_shape
    assert res.t_index.shape == (nsteps + 1, *seed_shape)
    assert res.x.shape == (nsteps + 1, *seed_shape)
    assert res.y.shape == (nsteps + 1, *seed_shape)
    assert res.vx.shape == (nsteps, *seed_shape)
    assert res.vy.shape == (nsteps, *seed_shape)
    assert res.score.shape == (nsteps, *seed_shape)


def test_tracker_and_track_agree():
    z = _wave_field()
    x0, y0 = vt.seed_grid(z.shape, spacing=5, margin=8)
    kwargs = _common_kwargs()

    tracker = vt.Tracker(**kwargs)
    res_tracker = tracker.track(z, x0, y0, t0=0)
    res_direct = vt.track(z, x0, y0, t0=0, **kwargs)

    np.testing.assert_array_equal(res_tracker.count, res_direct.count)
    np.testing.assert_array_equal(res_tracker.status, res_direct.status)
    for name in ("t_index", "x", "y", "vx", "vy", "score"):
        np.testing.assert_array_equal(getattr(res_tracker, name), getattr(res_direct, name))


def test_result_provenance_without_grid():
    z = _wave_field()
    x0, y0 = vt.seed_grid(z.shape, spacing=8, margin=8)
    res = vt.track(z, x0, y0, t0=0, **_common_kwargs())

    assert res.grid is None
    np.testing.assert_array_equal(res.seed_x, x0)
    np.testing.assert_array_equal(res.seed_y, y0)


def test_result_provenance_with_grid():
    from pyvttrac.grid import Grid

    z = _wave_field()
    grid = Grid(x0=100.0, y0=-50.0, dx=2.0, dy=2.0)
    x0_idx, y0_idx = vt.seed_grid(z.shape, spacing=8, margin=8)
    x0_phys, y0_phys = grid.to_phys_x(x0_idx), grid.to_phys_y(y0_idx)

    res = vt.track(z, x0_phys, y0_phys, t0=0, grid=grid, **_common_kwargs())

    assert res.grid == grid
    # seed_x/seed_y are kept in physical units (as passed in), not index units
    np.testing.assert_allclose(res.seed_x, x0_phys)
    np.testing.assert_allclose(res.seed_y, y0_phys)
    assert not np.allclose(res.seed_x, x0_idx)


def test_result_search_radius_explicit():
    z = _wave_field()
    x0, y0 = vt.seed_grid(z.shape, spacing=8, margin=8)
    res = vt.track(
        z, x0, y0, t0=0, template=(7, 7), search_radius=(3, 4), nsteps=2,
    )
    assert res.search_radius == (3, 4)


def test_result_search_radius_derived_from_velocity():
    z = _wave_field()
    x0, y0 = vt.seed_grid(z.shape, spacing=8, margin=8)
    nt = z.shape[0]
    t = np.arange(nt, dtype=np.float64)
    step = 1  # matches _common_kwargs()'s implicit default
    dt = step * (t[-1] - t[0]) / (nt - 1)
    expected = vt.search_radius_from_velocity((2.0, 2.0), dt=dt)

    res = vt.track(z, x0, y0, t0=0, time=t, **_common_kwargs())
    assert res.search_radius == expected


def test_every_step_is_searched_as_far_as_search_velocity_goes():
    rng = np.random.default_rng(0)
    image = rng.normal(size=(100, 130))
    for _ in range(3):
        image = (image + np.roll(image, 1, 0) + np.roll(image, 1, 1) + np.roll(image, -1, 0) + np.roll(image, -1, 1)) / 5
    time = np.array([0.0, 10.0, 20.0, 60.0, 70.0])                    # a gap: 14 pixels instead of 3.5
    z = np.stack([np.roll(image, round(0.35 * t), axis=1) for t in time])
    x0, y0 = vt.seed_grid(z.shape, spacing=12, margin=(24, 40))
    kwargs = dict(template=11, search_velocity=(0.1, 0.4), nsteps=1, diagnostics="score_grids", min_score=0.7)
    for t0, step, radius in ((0, 1, (2, 5)), (2, 1, (5, 17)), (3, 1, (2, 5)), (3, -1, (5, 17)), (4, -1, (2, 5))):
        res = vt.track(z, x0, y0, t0, time=time, step=step, **kwargs)
        assert res.search_radius == radius
        assert res.ok.all()
        np.testing.assert_allclose(res.vx, 0.35, atol=0.06)
    res = vt.track(z, x0, y0, [[0, 2, 3, 0, 2]] * 5, time=time, **kwargs)
    assert res.search_radius == (5, 17)                                 # the largest one
    assert res.ok.all()
    scored = ~np.isnan(res.score_grids[0, :, :, 0])
    np.testing.assert_array_equal(scored.sum(axis=(0, 1)), [5 * 11, 11 * 35, 5 * 11, 5 * 11, 11 * 35])
    assert scored[3:8, 12:23].all()                                     # smaller ones are in the middle

    # The largest one that fits into the image, which need not be a square.
    for part, center, radius in ((z[:, :25], (12, 65), (5, 17)), (z[:, :, :40], (50, 20), (2, 5))):
        res = vt.track(part, [center[1]] * 2, [center[0]] * 2, [0, 2], time=time, **kwargs)
        assert res.search_radius == radius
        assert res.score_grids.shape[1:3] == (2 * radius[0] + 1, 2 * radius[1] + 1)
        assert res.ok.tolist() == [True, radius == (5, 17)]


@pytest.mark.parametrize("nanoseconds", [1_000, 60 * 10**9])
def test_dates_and_integers_as_time(nanoseconds):
    """Nanoseconds since 1970 have more digits than a float64; intervals must be exact all the same."""
    z = _wave_field(nt=4)
    dates = np.datetime64("2026-07-01T12:00", "ns") + nanoseconds * np.arange(4)
    kwargs = dict(template=7, search_radius=4, nsteps=2, min_score=0.3)
    expected = vt.track(z, [30.0], [30.0], **kwargs)
    assert expected.ok.all()
    for time in (dates, dates.astype(np.int64), dates.astype(np.uint64), dates - dates[2]):
        res = vt.track(z, [30.0], [30.0], time=time, **kwargs)
        np.testing.assert_array_equal(res.x, expected.x)
        np.testing.assert_allclose(res.vx * nanoseconds, expected.vx, rtol=1e-12)
    backward = vt.track(z[::-1], [30.0], [30.0], time=dates[::-1].astype(np.uint64), **kwargs)
    np.testing.assert_allclose(backward.vx * nanoseconds, vt.track(z, [30.0], [30.0], 3, step=-1, **kwargs).vx, rtol=1e-12)


def test_to_dataframe_shape_and_columns():
    pytest.importorskip("pandas")
    z = _wave_field()
    x0, y0 = vt.seed_grid(z.shape, spacing=8, margin=8)
    res = vt.track(z, x0, y0, t0=0, **_common_kwargs())
    df = res.to_dataframe()

    nsteps = 4
    n_seed = x0.size
    assert len(df) == n_seed * (nsteps + 1)
    for col in ("seed", "step", "count", "status", "t_index", "x", "y", "vx", "vy", "score"):
        assert col in df.columns
    # step==0 rows have no vx/vy/score yet (no step has been taken)
    assert df.loc[df["step"] == 0, "vx"].isna().all()


@pytest.mark.parametrize("seed_shape", [(), (5,), (3, 4)])
def test_to_dataframe_values(seed_shape):
    pytest.importorskip("pandas")
    rng = np.random.default_rng(0)
    x0, y0 = rng.uniform(3, 57, seed_shape), rng.uniform(3, 57, seed_shape)  # some fail at the edge
    res = vt.track(_wave_field(), x0, y0, t0=1, **_common_kwargs())
    df = res.to_dataframe().set_index(["seed", "step"])

    assert len(df) == max(1, x0.size) * 5
    for m, at in enumerate(np.ndindex(seed_shape)):
        for j in range(5):
            row = df.loc[(m, j)]
            assert (row["count"], row["status"], row["t_index"]) == (res.count[at], res.status[at], res.t_index[(j, *at)])
            for name in ("x", "y"):
                np.testing.assert_equal(row[name], getattr(res, name)[(j, *at)])
            for name in ("vx", "vy", "score"):
                np.testing.assert_equal(row[name], getattr(res, name)[(j - 1, *at)] if j else np.nan)


def test_to_xarray_shape_and_dims():
    pytest.importorskip("xarray")
    z = _wave_field()
    x0, y0 = vt.seed_grid(z.shape, spacing=8, margin=8)
    res = vt.track(z, x0, y0, t0=0, diagnostics=True, **_common_kwargs())
    ds = res.to_xarray()

    nsteps = 4
    assert ds["x"].shape == (nsteps + 1, *x0.shape)
    assert ds["vx"].shape == (nsteps, *x0.shape)
    assert "templates" in ds
    assert "score_grids" in ds
    np.testing.assert_array_equal(ds["step"].values, np.arange(nsteps + 1))
    np.testing.assert_array_equal(ds["step_v"].values, np.arange(nsteps) + 0.5)


def test_to_xarray_step_coords_reflect_negative_step():
    pytest.importorskip("xarray")
    z = _wave_field()
    x0, y0 = vt.seed_grid(z.shape, spacing=8, margin=8)
    tracker = vt.Tracker(**_common_kwargs())
    res = tracker.track(z, x0, y0, t0=8, step=-1)
    assert res.step == -1
    ds = res.to_xarray()

    nsteps = 4
    np.testing.assert_array_equal(ds["step"].values, -np.arange(nsteps + 1))
    np.testing.assert_array_equal(ds["step_v"].values, -np.arange(nsteps) - 0.5)


@pytest.mark.parametrize("step", [1, 2, -3])
def test_to_xarray_step_v_is_halfway_between_steps(step):
    pytest.importorskip("xarray")
    res = vt.track(_wave_field(), [30.0], [30.0], 5, template=7, search_radius=5, nsteps=2, step=step, min_score=0.3)
    ds = res.to_xarray()
    np.testing.assert_array_equal(ds["step"].values, [0, step, 2 * step])
    np.testing.assert_array_equal(ds["step_v"].values, [0.5 * step, 1.5 * step])


def test_to_xarray_cf_acdd_metadata():
    pytest.importorskip("xarray")
    import numpy as np

    from pyvttrac.status import Status

    z = _wave_field()
    x0, y0 = vt.seed_grid(z.shape, spacing=8, margin=8)
    res = vt.track(z, x0, y0, t0=0, diagnostics=True, **_common_kwargs())
    ds = res.to_xarray()

    # global (dataset-level): CF + the ACDD attributes we can genuinely infer
    assert ds.attrs["Conventions"] == "CF-1.13, ACDD-1.3"
    for key in ("title", "summary", "keywords", "source", "history", "date_created"):
        assert ds.attrs.get(key), f"missing/empty global attribute {key!r}"

    # every data/coord variable gets a long_name
    for name in ds.variables:
        assert ds[name].attrs.get("long_name"), f"{name} missing long_name"

    # dimensionless by default; only `status` (a flag variable) has no `units`
    for name in ("count", "t_index", "x", "y", "vx", "vy", "score", "step", "step_v"):
        assert ds[name].attrs["units"] == "1"
    assert "units" not in ds["status"].attrs

    # status uses CF's flag_values/flag_meanings idiom, derived from the Status enum
    np.testing.assert_array_equal(ds["status"].attrs["flag_values"], [s.value for s in Status])
    assert ds["status"].attrs["flag_meanings"].split() == [s.name for s in Status]

    # _FillValue belongs in .encoding (not .attrs), or Dataset.to_netcdf() rejects it
    assert ds["t_index"].encoding["_FillValue"] == -1
    assert np.isnan(ds["x"].encoding["_FillValue"])
    assert "_FillValue" not in ds["t_index"].attrs


def test_to_xarray_units_and_global_attrs_overrides():
    pytest.importorskip("xarray")
    z = _wave_field()
    x0, y0 = vt.seed_grid(z.shape, spacing=8, margin=8)
    res = vt.track(z, x0, y0, t0=0, **_common_kwargs())

    ds = res.to_xarray(
        units={"x": "m", "y": "m", "vx": "m s-1", "vy": "m s-1"},
        global_attrs={"institution": "Example Univ.", "title": "My custom title"},
    )
    assert ds["x"].attrs["units"] == "m"
    assert ds["vx"].attrs["units"] == "m s-1"
    assert ds["score"].attrs["units"] == "1"  # untouched default
    assert ds.attrs["institution"] == "Example Univ."
    assert ds.attrs["title"] == "My custom title"  # override wins over the generic default


def test_to_xarray_writes_to_netcdf(tmp_path):
    xr = pytest.importorskip("xarray")
    z = _wave_field()
    x0, y0 = vt.seed_grid(z.shape, spacing=8, margin=8)
    res = vt.track(z, x0, y0, t0=0, **_common_kwargs())
    ds = res.to_xarray()

    path = tmp_path / "result.nc"
    ds.to_netcdf(path)
    ds2 = xr.open_dataset(path)
    assert ds2.attrs["Conventions"] == "CF-1.13, ACDD-1.3"
    np.testing.assert_allclose(ds2["x"].values, ds["x"].values, equal_nan=True)


def test_to_xarray_separable_seed_grid_gets_1d_coords():
    pytest.importorskip("xarray")
    z = _wave_field()
    x0, y0 = vt.seed_grid(z.shape, spacing=8, margin=8)
    res = vt.track(z, x0, y0, t0=0, **_common_kwargs())
    ds = res.to_xarray()

    assert ds["seed_x"].dims == ("seed_1",)
    assert ds["seed_y"].dims == ("seed_0",)
    np.testing.assert_allclose(ds["seed_x"].values, x0[0, :])
    np.testing.assert_allclose(ds["seed_y"].values, y0[:, 0])


def test_to_xarray_scattered_1d_seed_gets_auxiliary_coord():
    pytest.importorskip("xarray")
    z = _wave_field()
    rng = np.random.RandomState(0)
    x0 = rng.uniform(15, 45, size=6)
    y0 = rng.uniform(15, 45, size=6)
    res = vt.track(z, x0, y0, t0=0, **_common_kwargs())
    ds = res.to_xarray()

    assert ds["seed_x"].dims == ("seed_0",)
    assert ds["seed_y"].dims == ("seed_0",)
    np.testing.assert_allclose(ds["seed_x"].values, x0)


def test_to_xarray_non_separable_2d_seed_gets_full_auxiliary_coord():
    pytest.importorskip("xarray")
    z = _wave_field()
    # each row has independent x values -> not expressible as a 1-D x axis
    x0 = np.array([[15.0, 20.0], [16.0, 25.0]])
    y0 = np.array([[15.0, 15.0], [25.0, 25.0]])
    res = vt.track(z, x0, y0, t0=0, **_common_kwargs())
    ds = res.to_xarray()

    assert ds["seed_x"].dims == ("seed_0", "seed_1")
    assert ds["seed_y"].dims == ("seed_0", "seed_1")
    np.testing.assert_allclose(ds["seed_x"].values, x0)


def test_to_xarray_almost_regular_seeds_keep_their_positions():
    """1-D coordinates would misplace them."""
    pytest.importorskip("xarray")
    grid = vt.Grid(x0=5.0e6, y0=5.0e6, dx=2000.0, dy=2000.0)
    for off_x, off_y in ((1.0, 1.0), (1.0, 0.0), (0.0, 1.0)):    # small fractions of the coordinates
        x0, y0 = np.meshgrid(*[5.0e6 + 2000.0 * np.arange(15, 45, 10)] * 2)
        x0[1, 1] += off_x
        y0[1, 1] += off_y
        ds = vt.track(_wave_field(), x0, y0, grid=grid, template=7, search_radius=5, nsteps=1).to_xarray()
        np.testing.assert_array_equal(ds["seed_x"].values, x0)
        np.testing.assert_array_equal(ds["seed_y"].values, y0)


def test_to_xarray_units_from_grid():
    pytest.importorskip("xarray")
    from pyvttrac.grid import Grid

    z = _wave_field()
    grid = Grid(x0=0.0, y0=0.0, dx=2.0, dy=2.0, x_units="m", y_units="m", velocity_units="m s-1")
    x0_idx, y0_idx = vt.seed_grid(z.shape, spacing=8, margin=8)
    x0, y0 = grid.to_phys_x(x0_idx), grid.to_phys_y(y0_idx)

    res = vt.track(z, x0, y0, t0=0, grid=grid, **_common_kwargs())
    ds = res.to_xarray()

    assert ds["x"].attrs["units"] == "m"
    assert ds["y"].attrs["units"] == "m"
    assert ds["vx"].attrs["units"] == "m s-1"
    assert ds["vy"].attrs["units"] == "m s-1"
    assert ds["seed_x"].attrs["units"] == "m"
    assert ds["seed_y"].attrs["units"] == "m"
    assert ds["score"].attrs["units"] == "1"  # untouched


def test_to_xarray_explicit_units_override_grid_units():
    pytest.importorskip("xarray")
    from pyvttrac.grid import Grid

    z = _wave_field()
    grid = Grid(x0=0.0, y0=0.0, dx=2.0, dy=2.0, x_units="m")
    x0_idx, y0_idx = vt.seed_grid(z.shape, spacing=8, margin=8)
    x0, y0 = grid.to_phys_x(x0_idx), grid.to_phys_y(y0_idx)

    res = vt.track(z, x0, y0, t0=0, grid=grid, **_common_kwargs())
    ds = res.to_xarray(units={"x": "km"})
    assert ds["x"].attrs["units"] == "km"


def test_to_xarray_without_grid_units_stay_dimensionless():
    pytest.importorskip("xarray")
    z = _wave_field()
    x0, y0 = vt.seed_grid(z.shape, spacing=8, margin=8)
    res = vt.track(z, x0, y0, t0=0, **_common_kwargs())
    ds = res.to_xarray()
    for name in ("x", "y", "vx", "vy"):
        assert ds[name].attrs["units"] == "1"


def test_to_xarray_missing_dependency_raises_informative_error(monkeypatch):
    import builtins

    z = _wave_field(nt=6, ny=20, nx=20)
    res = vt.track(
        z, np.array([10.0]), np.array([10.0]), t0=0,
        template=(5, 5), search_velocity=(1.0, 1.0), nsteps=1,
    )

    real_import = builtins.__import__

    def fake_import(name, *args, **kwargs):
        if name == "xarray":
            raise ImportError("simulated: xarray not installed")
        return real_import(name, *args, **kwargs)

    monkeypatch.setattr(builtins, "__import__", fake_import)
    with pytest.raises(ImportError, match="xarray"):
        res.to_xarray()


def test_diagnostics_are_nan_where_nothing_was_computed():
    z = _wave_field(nt=4)
    z[2, 40, 40] = np.nan                                   # stops the second seed in the second step
    res = vt.track(z, [15.0, 40.0, 2.0], [15.0, 40.0, 2.0], template=7, search_radius=(2, 4), nsteps=3, min_score=0.0,
                   diagnostics=True)
    assert res.count.tolist() == [4, 2, 0]
    missing = np.isnan(res.templates)
    np.testing.assert_array_equal(missing.all(axis=(1, 2)), missing.any(axis=(1, 2)))
    np.testing.assert_array_equal(missing.any(axis=(1, 2)), [[0, 0, 1], [0, 0, 1], [0, 1, 1], [0, 1, 1]])
    assert np.isnan(res.score_grids[:, :, :, 2]).all() and np.isnan(res.score_grids[1:, :, :, 1]).all()
    assert not np.isnan(res.score_grids[:, :, :, 0]).any() and not np.isnan(res.score_grids[0, :, :, 1]).any()


def test_diagnostics_templates_only():
    z = _wave_field()
    x0, y0 = vt.seed_grid(z.shape, spacing=5, margin=8)
    res = vt.track(z, x0, y0, t0=0, diagnostics="templates", **_common_kwargs())
    assert res.templates is not None
    assert res.score_grids is None


def test_diagnostics_score_grids_only():
    z = _wave_field()
    x0, y0 = vt.seed_grid(z.shape, spacing=5, margin=8)
    res = vt.track(z, x0, y0, t0=0, diagnostics="score_grids", **_common_kwargs())
    assert res.templates is None
    assert res.score_grids is not None


def test_diagnostics_tuple_is_same_as_true():
    z = _wave_field()
    x0, y0 = vt.seed_grid(z.shape, spacing=5, margin=8)
    kwargs = _common_kwargs()
    res_tuple = vt.track(z, x0, y0, t0=0, diagnostics=("templates", "score_grids"), **kwargs)
    res_true = vt.track(z, x0, y0, t0=0, diagnostics=True, **kwargs)
    np.testing.assert_array_equal(res_tuple.templates, res_true.templates)
    np.testing.assert_array_equal(res_tuple.score_grids, res_true.score_grids)


def test_diagnostics_unknown_string_raises():
    z = _wave_field(nt=6, ny=20, nx=20)
    with pytest.raises(ValueError, match="unknown"):
        vt.track(
            z, np.array([10.0]), np.array([10.0]), t0=0,
            template=(5, 5), search_velocity=(1.0, 1.0), nsteps=1,
            diagnostics="bogus",
        )


def test_tracker_per_call_step_overrides_config_without_mutating_it():
    z = _wave_field()
    x0, y0 = vt.seed_grid(z.shape, spacing=5, margin=8)
    tracker = vt.Tracker(**_common_kwargs())  # config.step defaults to 1

    res_fwd = tracker.track(z, x0, y0, t0=4, step=1)
    res_bwd = tracker.track(z, x0, y0, t0=4, step=-1)

    assert tracker.config.step == 1  # unchanged by the per-call override
    np.testing.assert_array_equal(res_fwd.t_index[0], 4)
    np.testing.assert_array_equal(res_bwd.t_index[0], 4)
    # step=+1 must only ever advance forward in time; step=-1 only backward.
    fwd_valid = res_fwd.t_index >= 0
    bwd_valid = res_bwd.t_index >= 0
    assert (res_fwd.t_index[fwd_valid] >= 4).all()
    assert (res_bwd.t_index[bwd_valid] <= 4).all()


def test_tracker_track_step_none_uses_config_step():
    z = _wave_field()
    x0, y0 = vt.seed_grid(z.shape, spacing=5, margin=8)
    tracker = vt.Tracker(**_common_kwargs(), step=1)

    res_default = tracker.track(z, x0, y0, t0=0)
    res_explicit = tracker.track(z, x0, y0, t0=0, step=None)
    np.testing.assert_array_equal(res_default.t_index, res_explicit.t_index)


def test_search_radius_from_velocity_matches_internal_formula():
    # Index-unit form: matches the ceil(abs(v*dt))+1 formula `track()` uses
    # internally when search_radius isn't given explicitly.
    iy, ix = vt.search_radius_from_velocity((2.0, 3.0), dt=2.5)
    assert (iy, ix) == (6, 9)  # ceil(2*2.5)+1=6, ceil(3*2.5)+1=9

    # Physical-unit form via a Grid.
    grid = vt.Grid(x0=0.0, y0=0.0, dx=2.0, dy=2.0, unit_factor=1000.0)
    iy_g, ix_g = vt.search_radius_from_velocity((4000.0, 6000.0), dt=2.5, grid=grid)
    assert (iy_g, ix_g) == (iy, ix)  # 4000 m/s / (2 km * 1000 m/km) = 2 index units/s


def test_velocity_from_search_radius_roundtrip_is_at_least_original():
    for v in ((2.0, 3.0), (0.4, 0.05), (7.9, 1.0)):
        for dt in (2.5, -2.5, 1.0):
            radius = vt.search_radius_from_velocity(v, dt=dt)
            v_back = vt.velocity_from_search_radius(radius, dt=dt)
            assert v_back[0] >= abs(v[0]) - 1e-9
            assert v_back[1] >= abs(v[1]) - 1e-9


def test_velocity_from_search_radius_is_never_negative():
    # a search radius carries no direction; dt's sign must not leak through
    vy1, vx1 = vt.velocity_from_search_radius((6, 9), dt=2.5)
    vy2, vx2 = vt.velocity_from_search_radius((6, 9), dt=-2.5)
    assert vy1 == vy2 >= 0
    assert vx1 == vx2 >= 0


def test_velocity_from_search_radius_with_grid():
    grid = vt.Grid(x0=0.0, y0=0.0, dx=2.0, dy=2.0, unit_factor=1000.0)
    vy_idx, vx_idx = vt.velocity_from_search_radius((6, 9), dt=2.5)
    vy_phys, vx_phys = vt.velocity_from_search_radius((6, 9), dt=2.5, grid=grid)
    assert vy_phys == pytest.approx(vy_idx * 2.0 * 1000.0)
    assert vx_phys == pytest.approx(vx_idx * 2.0 * 1000.0)


def test_velocity_from_search_radius_matches_v1_convention():
    # v1 pyVTTrac's set_ixyhw_directly: vxhw = (ixhw - 1) / dtmean
    vy, vx = vt.velocity_from_search_radius((6, 9), dt=2.5)
    assert vy == pytest.approx((6 - 1) / 2.5)
    assert vx == pytest.approx((9 - 1) / 2.5)


def test_to_dataframe_missing_dependency_raises_informative_error(monkeypatch):
    import builtins

    z = _wave_field(nt=6, ny=20, nx=20)
    res = vt.track(
        z, np.array([10.0]), np.array([10.0]), t0=0,
        template=(5, 5), search_velocity=(1.0, 1.0), nsteps=1,
    )

    real_import = builtins.__import__

    def fake_import(name, *args, **kwargs):
        if name == "pandas":
            raise ImportError("simulated: pandas not installed")
        return real_import(name, *args, **kwargs)

    monkeypatch.setattr(builtins, "__import__", fake_import)
    with pytest.raises(ImportError, match="pandas"):
        res.to_dataframe()

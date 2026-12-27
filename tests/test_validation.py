"""Input validation: every check must raise a clear
exception rather than crash, corrupt memory, or silently misbehave.
"""

import dataclasses

import numpy as np
import pytest

import pyvttrac as vt
from pyvttrac.config import TrackingConfig
from pyvttrac.grid import Grid
from pyvttrac.status import Status


def _small_z(nt=6, ny=20, nx=20):
    rng = np.random.RandomState(0)
    return rng.randn(nt, ny, nx).astype(np.float32)


# ---------------------------------------------------------------------------
# TrackingConfig / Tracker construction-time validation
# ---------------------------------------------------------------------------


def test_template_size_must_be_positive():
    with pytest.raises(ValueError):
        TrackingConfig(template=(0, 5), search_velocity=(1.0, 1.0))
    with pytest.raises(ValueError):
        TrackingConfig(template=(5, -1), search_velocity=(1.0, 1.0))


def test_template_must_have_at_least_3_pixels():
    """Any 2 pixels correlate perfectly."""
    for size in (1, (1, 2), (2, 1)):
        with pytest.raises(ValueError, match="3 pixels"):
            TrackingConfig(template=size, search_radius=2)
    for size in (2, (1, 3), (3, 1)):
        TrackingConfig(template=size, search_radius=2)


def test_search_radius_must_be_at_least_1():
    """With 0, no window has the neighbors that a peak needs."""
    for radius in (0, (0, 3), (3, -1)):
        with pytest.raises(ValueError, match="search_radius"):
            TrackingConfig(template=5, search_radius=radius)


@pytest.mark.parametrize("arguments", [
    dict(template=7.5), dict(template=(7, 7.5)), dict(search_radius=2.5), dict(nsteps=1.5), dict(step=0.5),
    dict(min_samples=3.5), dict(search_radius=np.nan),
])
def test_numbers_of_pixels_and_steps_must_be_whole(arguments):
    with pytest.raises(ValueError):
        TrackingConfig(**(dict(template=7, search_radius=2) | arguments))


def test_whole_numbers_of_any_type_are_accepted():
    cfg = TrackingConfig(template=7.0, search_radius=(np.int16(2), np.float32(3.0)), nsteps=np.int64(2), step=-1.0)
    assert (cfg.template, cfg.search_radius, cfg.nsteps, cfg.step) == ((7, 7), (2, 3), 2, -1)
    assert all(type(n) is int for n in (*cfg.template, *cfg.search_radius, cfg.nsteps, cfg.step))
    with pytest.raises(ValueError, match="whole"):
        vt.Tracker(7, search_radius=2).track(_small_z(), [9.0], [9.0], step=1.5)


def test_min_peak_prominence_requires_template_at_least_3():
    with pytest.raises(ValueError):
        TrackingConfig(template=(2, 2), search_velocity=(1.0, 1.0), min_peak_prominence=0.03)
    # must not raise when template is big enough
    TrackingConfig(template=(3, 3), search_velocity=(1.0, 1.0), min_peak_prominence=0.03)


def test_method_must_be_xcor_or_ncov():
    with pytest.raises(ValueError):
        TrackingConfig(template=(5, 5), search_velocity=(1.0, 1.0), method="bogus")


def test_subgrid_must_be_valid_choice():
    with pytest.raises(ValueError):
        TrackingConfig(template=(5, 5), search_velocity=(1.0, 1.0), subgrid="bogus")
    # valid choices must not raise
    for s in ("paraboloid", "gaussian", "paraboloid5", "gaussian5", None):
        TrackingConfig(template=(5, 5), search_velocity=(1.0, 1.0), subgrid=s)


def test_search_velocity_and_search_radius_are_mutually_exclusive_and_required():
    with pytest.raises(ValueError):
        TrackingConfig(template=(5, 5))  # neither given
    with pytest.raises(ValueError):
        TrackingConfig(template=(5, 5), search_velocity=(1.0, 1.0), search_radius=(3, 3))  # both given


def test_step_must_not_be_zero():
    with pytest.raises(ValueError):
        TrackingConfig(template=(5, 5), search_velocity=(1.0, 1.0), step=0)


def test_nsteps_must_be_at_least_1():
    with pytest.raises(ValueError):
        TrackingConfig(template=(5, 5), search_velocity=(1.0, 1.0), nsteps=0)


def test_min_samples_must_be_at_least_1():
    with pytest.raises(ValueError):
        TrackingConfig(template=(5, 5), search_velocity=(1.0, 1.0), min_samples=0)


def test_default_of_min_samples_follows_the_template():
    cfg = TrackingConfig(template=(5, 7), search_radius=2)
    assert cfg.min_samples is None and cfg.samples_needed == 9
    assert dataclasses.replace(cfg, template=13).samples_needed == 43
    assert [dataclasses.replace(cfg, min_samples=n).samples_needed for n in (1, 3, 20)] == [3, 3, 20]


def test_max_velocity_change_components_must_be_positive():
    with pytest.raises(ValueError):
        TrackingConfig(template=(5, 5), search_velocity=(1.0, 1.0), max_velocity_change=(0.0, 1.0))
    with pytest.raises(ValueError):
        TrackingConfig(template=(5, 5), search_velocity=(1.0, 1.0), max_velocity_change=(1.0, -0.5))


def test_min_score_scalar_is_broadcast_to_pair():
    cfg = TrackingConfig(template=(5, 5), search_velocity=(1.0, 1.0), min_score=0.75)
    assert cfg.min_score == (0.75, 0.75)


# ---------------------------------------------------------------------------
# track() / Tracker.track() data-shape validation
# ---------------------------------------------------------------------------


def test_z_must_be_3d():
    z2d = _small_z()[0]
    with pytest.raises(ValueError):
        vt.track(z2d, np.array([5.0]), np.array([5.0]), template=(5, 5), search_velocity=(1.0, 1.0))


def test_z_must_have_at_least_2_time_steps():
    z1 = _small_z(nt=1)
    with pytest.raises(ValueError):
        vt.track(z1, np.array([5.0]), np.array([5.0]), template=(5, 5), search_velocity=(1.0, 1.0))


def test_mask_shape_must_match_z():
    z = _small_z()
    bad_mask = np.zeros((z.shape[0] - 1, *z.shape[1:]), dtype=bool)
    with pytest.raises(ValueError):
        vt.track(
            z, np.array([5.0]), np.array([5.0]), template=(5, 5), search_velocity=(1.0, 1.0),
            mask=bad_mask,
        )


def test_x0_y0_shape_mismatch():
    z = _small_z()
    with pytest.raises(ValueError):
        vt.track(
            z, np.array([5.0, 6.0]), np.array([5.0]),
            template=(5, 5), search_velocity=(1.0, 1.0),
        )


def test_t0_shape_mismatch():
    z = _small_z()
    with pytest.raises(ValueError):
        vt.track(
            z, np.array([5.0, 6.0]), np.array([5.0, 6.0]), t0=np.array([0, 1, 2]),
            template=(5, 5), search_velocity=(1.0, 1.0),
        )


def test_t0_must_be_whole():
    for t0 in (0.5, [0.0, 1.5]):
        with pytest.raises(ValueError, match="t0"):
            vt.track(_small_z(), [9.0, 9.0], [9.0, 9.0], t0, template=5, search_radius=2)
    vt.track(_small_z(), [9.0, 9.0], [9.0, 9.0], [0.0, np.nan], template=5, search_radius=2)


@pytest.mark.parametrize("time", [
    [0.0, 5.0, 5.0], [0.0, 5.0, 3.0], [0.0, np.nan, 2.0], [0.0, 1.0, np.inf],
    [23.83, 0.0, 0.17],                                     # hours of the day, over midnight
    np.array(["2026-01-01", "NaT", "2026-01-03"], dtype="datetime64[D]"),
    np.array(["NaT", "2026-01-02", "2026-01-03"], dtype="datetime64[ns]"),
    np.ma.array([0.0, 1.0, 2.0], mask=[0, 1, 0]),
    np.ma.array(np.arange(3).astype("datetime64[s]"), mask=[0, 1, 0]),
])
def test_time_must_be_strictly_monotonic(time):
    """Even in frames that no seed gets to: the times are wrong, so nothing can be relied on."""
    for nsteps in (1, 2):
        with pytest.raises(ValueError, match="increasing"):
            vt.track(_small_z(nt=3), [9.0], [9.0], time=time, template=5, search_radius=2, nsteps=nsteps)


def test_time_shape_mismatch():
    z = _small_z()
    with pytest.raises(ValueError):
        vt.track(
            z, np.array([5.0]), np.array([5.0]), time=np.arange(z.shape[0] - 1, dtype=np.float64),
            template=(5, 5), search_velocity=(1.0, 1.0),
        )


# ---------------------------------------------------------------------------
# Grid validation
# ---------------------------------------------------------------------------


def test_grid_dx_dy_must_be_nonzero():
    with pytest.raises(ValueError):
        Grid(x0=0.0, y0=0.0, dx=0.0, dy=1.0)
    with pytest.raises(ValueError):
        Grid(x0=0.0, y0=0.0, dx=1.0, dy=0.0)


@pytest.mark.parametrize("arguments", [
    dict(unit_factor=0.0), dict(unit_factor=np.nan), dict(dx=np.nan), dict(dy=np.inf), dict(x0=np.nan), dict(y0=np.inf),
])
def test_grid_numbers_must_be_finite_and_unit_factor_nonzero(arguments):
    with pytest.raises(ValueError):
        Grid(**(dict(x0=0.0, y0=0.0, dx=1.0, dy=1.0) | arguments))


@pytest.mark.parametrize("grid", ["Auto", dict(x0=0.0, y0=0.0, dx=2.0, dy=2.0), (0.0, 0.0, 2.0, 2.0), 2.0])
def test_grid_of_another_type_is_not_ignored(grid):
    with pytest.raises(ValueError, match="grid"):
        vt.track(_small_z(), [9.0], [9.0], template=5, search_radius=2, grid=grid)
    xr = pytest.importorskip("xarray")
    z = _small_z()                                              # nor taken for "auto"
    z = xr.DataArray(z, dims=("time", "y", "x"), coords=dict(y=np.arange(z.shape[1]), x=np.arange(z.shape[2])))
    with pytest.raises(ValueError, match="grid"):
        vt.track(z, [9.0], [9.0], template=5, search_radius=2, grid=grid)


# ---------------------------------------------------------------------------
# Template-read boundary handling: a seed whose subgrid-interpolation stencil
# leans toward the domain's low edge (fractional part < 0, so the bilinear
# stencil needs one extra column/row *below* the template's own footprint)
# must be rejected like any other out-of-range template, not read past the
# array's start.
# ---------------------------------------------------------------------------


def _edge_marker_z(nt=4, ny=20, nx=20):
    z = np.zeros((nt, ny, nx), dtype=np.float32)
    z[:, :, -1] = 1000.0  # distinctive value at the far (right/bottom) edge
    return z


def test_low_edge_subpixel_seed_x_is_rejected_not_corrupted():
    z = _edge_marker_z()
    # 0-based x=1.9 -> fractional part < 0 after rounding -> stencil reaches
    # for the column left of the template's own left edge.
    res = vt.track(
        z, np.array([1.9]), np.array([10.0]), t0=0,
        template=(5, 5), search_radius=(2, 2), nsteps=1,
        first_guess=(np.array([0.0]), np.array([5.0])),
        min_score=(-2.0, -2.0), diagnostics="templates",
    )
    assert res.status[0] == Status.TEMPLATE_READ_FAILED
    # The far-edge marker must never appear in this template: if it does,
    # the read wrapped around the array instead of being rejected.
    assert not np.any(res.templates[0, :, :, 0] == 1000.0)


def test_low_edge_subpixel_seed_y_is_rejected_not_corrupted():
    z = _edge_marker_z()
    res = vt.track(
        z, np.array([10.0]), np.array([1.9]), t0=0,
        template=(5, 5), search_radius=(2, 2), nsteps=1,
        first_guess=(np.array([5.0]), np.array([0.0])),
        min_score=(-2.0, -2.0), diagnostics="templates",
    )
    assert res.status[0] == Status.TEMPLATE_READ_FAILED
    assert not np.any(res.templates[0, :, :, 0] == 1000.0)


def test_low_edge_subpixel_seed_is_rejected_with_mask_too():
    # read_template_visible() has the same stencil-vs-bounds-check shape as
    # read_template(); exercise it via a mask that doesn't otherwise reject.
    z = _edge_marker_z()
    mask = np.zeros(z.shape, dtype=bool)
    res = vt.track(
        z, np.array([1.9]), np.array([10.0]), t0=0,
        template=(5, 5), search_radius=(2, 2), nsteps=1,
        first_guess=(np.array([0.0]), np.array([5.0])),
        min_score=(-2.0, -2.0), mask=mask, min_samples=1,
    )
    assert res.status[0] == Status.TEMPLATE_READ_FAILED


def test_integer_seed_at_same_edge_is_unaffected():
    # Sanity check: an integer-valued seed at the same nominal position
    # (no subpixel stencil, isx == 0) is a legitimate in-bounds read and
    # must keep succeeding -- the boundary fix must not overcorrect.
    z = _edge_marker_z()
    res = vt.track(
        z, np.array([2.0]), np.array([10.0]), t0=0,
        template=(5, 5), search_radius=(2, 2), nsteps=1,
        first_guess=(np.array([0.0]), np.array([5.0])),
        min_score=(-2.0, -2.0),
    )
    assert res.status[0] != Status.TEMPLATE_READ_FAILED

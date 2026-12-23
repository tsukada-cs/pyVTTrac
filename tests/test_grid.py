"""Grid: physical <-> index coordinate round-trips, unit_factor, and
non-equally-spaced-coordinate rejection.
"""

import numpy as np
import pytest

import pyvttrac as vt
from pyvttrac.grid import Grid
from pyvttrac.status import Status


def test_index_to_phys_roundtrip():
    grid = Grid(x0=100.0, y0=-50.0, dx=2.0, dy=3.0)
    x_index = np.array([0.0, 1.5, 10.0, -2.0])
    y_index = np.array([0.0, -1.5, 5.0, 20.0])

    x_phys = grid.to_phys_x(x_index)
    y_phys = grid.to_phys_y(y_index)
    np.testing.assert_allclose(grid.to_index_x(x_phys), x_index)
    np.testing.assert_allclose(grid.to_index_y(y_phys), y_index)


def test_phys_to_index_roundtrip():
    grid = Grid(x0=0.0, y0=0.0, dx=0.5, dy=1.25)
    x_phys = np.array([0.0, 10.0, -3.25, 100.0])
    y_phys = np.array([0.0, 5.0, -1.25, 50.0])

    x_index = grid.to_index_x(x_phys)
    y_index = grid.to_index_y(y_phys)
    np.testing.assert_allclose(grid.to_phys_x(x_index), x_phys)
    np.testing.assert_allclose(grid.to_phys_y(y_index), y_phys)


def test_dx_dy_keep_their_sign():
    grid = Grid(x0=0.0, y0=0.0, dx=-2.0, dy=-3.0)
    assert grid.dx == -2.0
    assert grid.dy == -3.0


def test_dx_dy_reject_zero():
    with pytest.raises(ValueError):
        Grid(x0=0.0, y0=0.0, dx=0.0, dy=1.0)
    with pytest.raises(ValueError):
        Grid(x0=0.0, y0=0.0, dx=1.0, dy=0.0)


def test_roundtrip_with_descending_coordinate():
    # A descending y axis (e.g. latitude) has negative dy; index<->phys must
    # still round-trip, and to_index_y must return the correct sign (this is
    # the exact regression covered by Grid.from_coords([10,9,8,7], ...)).
    grid = Grid.from_coords(x_coord=np.array([0.0, 1.0, 2.0, 3.0]), y_coord=np.array([10.0, 9.0, 8.0, 7.0]))
    assert grid.dy == pytest.approx(-1.0)
    assert grid.to_index_y(9.0) == pytest.approx(1.0)

    y_index = np.array([0.0, 1.0, 2.0, 3.0])
    y_phys = grid.to_phys_y(y_index)
    np.testing.assert_allclose(y_phys, [10.0, 9.0, 8.0, 7.0])
    np.testing.assert_allclose(grid.to_index_y(y_phys), y_index)


def test_max_velocity_change_is_effective_with_negative_dy():
    # A descending y axis must not silently disable max_velocity_change
    # (this is the `dvy > 0` bug: a negative dy makes the physical->index
    # conversion of a positive max_velocity_change come out negative).
    z = _wave_field()
    grid = Grid(x0=0.0, y0=59.0, dx=1.0, dy=-1.0)
    x0, y0 = grid.to_phys_x(np.array([15.0])), grid.to_phys_y(np.array([15.0]))

    res_free = vt.track(
        z, x0, y0, t0=0, template=(7, 7), search_velocity=(6.0, 6.0), nsteps=2, grid=grid,
    )
    res_capped = vt.track(
        z, x0, y0, t0=0, template=(7, 7), search_velocity=(6.0, 6.0), nsteps=2, grid=grid,
        max_velocity_change=(0.01, 0.01),
    )
    assert res_capped.status[0] == Status.VELOCITY_CHANGE_TOO_LARGE
    assert res_free.status[0] != Status.VELOCITY_CHANGE_TOO_LARGE


@pytest.mark.parametrize("dy", [1.0, -1.0])
@pytest.mark.parametrize("axis", ["y", "x"])
def test_max_velocity_change_limits_each_component(axis, dy):
    """A pattern that rests and then moves by 2 pixels along one axis."""
    a = np.random.default_rng(0).normal(size=(60, 60))
    for _ in range(3):
        a = (a + np.roll(a, 1, 0) + np.roll(a, 1, 1) + np.roll(a, -1, 0) + np.roll(a, -1, 1)) / 5
    z = np.stack([a, a, np.roll(a, 2, axis=0 if axis == "y" else 1)])
    grid = Grid(x0=0.0, y0=0.0, dx=1.0, dy=dy)
    x0, y0 = vt.seed_grid(z.shape, 8, 16)
    kwargs = dict(template=9, search_radius=4, nsteps=2, grid=grid)
    for along, across, allowed in ((2.5, 1.0, True), (1.5, 1.0, False), (1.5, 9.0, False)):
        limits = (along, across) if axis == "y" else (across, along)
        res = vt.track(z, x0, grid.to_phys_y(y0), max_velocity_change=limits, **kwargs)
        assert (res.status == (Status.OK if allowed else Status.VELOCITY_CHANGE_TOO_LARGE)).all()


def _wave_field(nt=8, ny=60, nx=60, k=2 * np.pi / 12, cx=1.5, cy=1.5):
    t = np.arange(nt, dtype=np.float64)
    tg, yg, xg = np.meshgrid(t, np.arange(ny), np.arange(nx), indexing="ij")
    z = np.sin(k * (xg - cx * tg)) * np.cos(k * (yg - cy * tg))
    return z.astype(np.float32)


def test_velocity_roundtrip_with_unit_factor():
    grid = Grid(x0=0.0, y0=0.0, dx=2.0, dy=2.0, unit_factor=1000.0)
    vx_phys = np.array([0.0, 50.0, -25.0])
    vy_phys = np.array([0.0, -10.0, 40.0])

    vx_index = grid.velocity_to_index_x(vx_phys)
    vy_index = grid.velocity_to_index_y(vy_phys)
    np.testing.assert_allclose(grid.velocity_to_phys_x(vx_index), vx_phys)
    np.testing.assert_allclose(grid.velocity_to_phys_y(vy_index), vy_phys)

    # unit_factor actually changes the conversion (index space is smaller by
    # `unit_factor` for a given physical velocity)
    grid_no_uf = Grid(x0=0.0, y0=0.0, dx=2.0, dy=2.0, unit_factor=1.0)
    assert grid.velocity_to_index_x(50.0) == pytest.approx(grid_no_uf.velocity_to_index_x(50.0) / 1000.0)


def test_unit_factor_default_is_one():
    grid = Grid(x0=0.0, y0=0.0, dx=2.0, dy=2.0)
    vx_phys = 10.0
    np.testing.assert_allclose(grid.velocity_to_index_x(vx_phys), vx_phys / 2.0)


def test_from_coords_infers_origin_and_spacing():
    x_coord = np.array([10.0, 12.0, 14.0, 16.0])
    y_coord = np.array([-5.0, -3.0, -1.0])
    grid = Grid.from_coords(x_coord, y_coord)
    assert grid.x0 == 10.0
    assert grid.y0 == -5.0
    assert grid.dx == pytest.approx(2.0)
    assert grid.dy == pytest.approx(2.0)


def test_from_coords_rejects_non_equally_spaced():
    x_coord = np.array([0.0, 1.0, 2.0, 5.0])  # not equally spaced
    y_coord = np.array([0.0, 1.0, 2.0])
    with pytest.raises(ValueError):
        Grid.from_coords(x_coord, y_coord)


@pytest.mark.parametrize("first, step, size", [(-0.0999, 5.6e-5, 3500), (100.0, 0.02, 3500), (4.5e6, -1000.0, 5500)],
                         ids=["radians", "degrees", "meters"])
def test_from_coords_is_not_misled_by_rounded_coordinates(first, step, size):
    """In single precision, two neighbors do not tell the spacing accurately enough for a large image."""
    exact = first + step * np.arange(size)
    grid = Grid.from_coords(exact.astype(np.float32), exact.astype(np.float32))
    assert grid.dx == pytest.approx(step, rel=1e-5)
    np.testing.assert_allclose(grid.to_index_x(exact), np.arange(size), rtol=0, atol=0.02)
    np.testing.assert_allclose(grid.to_index_y(exact), np.arange(size), rtol=0, atol=0.02)


@pytest.mark.parametrize("coordinate", [
    [0.0, 1.0, 2.02, 3.0, 4.0],
    np.cumsum(np.linspace(1.0, 1.001, 200)),                # slowly growing steps add up to 2.5 % of a pixel
    [0.0, 1.0, np.nan, 3.0], [np.nan, 1.0, 2.0], [1.0, 1.0, 1.0], [0.0, 1.0, 0.0],
])
def test_from_coords_rejects_what_misplaces_pixels(coordinate):
    with pytest.raises(ValueError, match="equally spaced"):
        Grid.from_coords(coordinate, [0.0, 1.0])
    with pytest.raises(ValueError, match="equally spaced"):
        Grid.from_coords([0.0, 1.0], coordinate)


def test_from_coords_requires_at_least_two_points():
    with pytest.raises(ValueError):
        Grid.from_coords(np.array([1.0]), np.array([0.0, 1.0]))


def test_units_default_to_none():
    grid = Grid(x0=0.0, y0=0.0, dx=2.0, dy=2.0)
    assert grid.x_units is None
    assert grid.y_units is None
    assert grid.velocity_units is None


def test_units_do_not_affect_conversions():
    plain = Grid(x0=10.0, y0=-5.0, dx=2.0, dy=-3.0, unit_factor=1000.0)
    labeled = Grid(
        x0=10.0, y0=-5.0, dx=2.0, dy=-3.0, unit_factor=1000.0,
        x_units="m", y_units="degrees_north", velocity_units="m s-1",
    )

    x_index = np.array([0.0, 1.5, -2.0])
    y_index = np.array([0.0, -1.5, 5.0])
    v_index = np.array([0.0, 3.0, -4.0])

    np.testing.assert_array_equal(plain.to_phys_x(x_index), labeled.to_phys_x(x_index))
    np.testing.assert_array_equal(plain.to_phys_y(y_index), labeled.to_phys_y(y_index))
    np.testing.assert_array_equal(plain.to_index_x(x_index), labeled.to_index_x(x_index))
    np.testing.assert_array_equal(plain.to_index_y(y_index), labeled.to_index_y(y_index))
    np.testing.assert_array_equal(
        plain.velocity_to_phys_x(v_index), labeled.velocity_to_phys_x(v_index)
    )
    np.testing.assert_array_equal(
        plain.velocity_to_phys_y(v_index), labeled.velocity_to_phys_y(v_index)
    )


def test_from_coords_passes_through_units():
    grid = Grid.from_coords(
        x_coord=np.array([0.0, 1.0, 2.0]),
        y_coord=np.array([10.0, 9.0, 8.0]),
        x_units="m",
        y_units="degrees_north",
        velocity_units="m s-1",
    )
    assert grid.x_units == "m"
    assert grid.y_units == "degrees_north"
    assert grid.velocity_units == "m s-1"

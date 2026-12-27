"""The fit of the peak between pixels: a paraboloid whose axes may be tilted."""

import numpy as np
import pytest

import pyvttrac as vt


def streaks(x, y, seed=0, length=6.0, width=2.5, angle=35.0):
    """A pattern stretched along a direction, as an exact function of x and y."""
    rng = np.random.default_rng(seed)
    a = np.radians(angle)
    k = rng.standard_normal((2, 400)) / np.array([[length], [width]])
    kx, ky = np.cos(a) * k[0] - np.sin(a) * k[1], np.sin(a) * k[0] + np.cos(a) * k[1]
    phase = rng.uniform(0, 2 * np.pi, k.shape[1])
    return sum(np.cos(p * x + q * y + f) for p, q, f in zip(kx, ky, phase)) / np.sqrt(k.shape[1] / 2)


def around(res):
    """The 3 * 3 scores around the best window of every seed that is OK, and the displacement to this window."""
    grids = res.score_grids[0][:, :, res.ok]
    ry, rx = (n // 2 for n in grids.shape[:2])
    l, k = np.unravel_index(np.nanargmax(grids.reshape(-1, grids.shape[-1]), 0), grids.shape[:2])
    nine = np.stack([grids[b - 1:b + 2, a - 1:a + 2, i] for i, (b, a) in enumerate(zip(l, k))]).astype(float)
    return nine, k - rx, l - ry


def fitted(nine):
    """x and y of the vertex without and with the corners, and the determinant of the curvatures."""
    c, (left, right), (below, above) = nine[:, 1, 1], nine[:, 1, ::2].T, nine[:, ::2, 1].T
    gx, gy, cxx, cyy = (right - left) / 2, (above - below) / 2, 2 * c - left - right, 2 * c - below - above
    cxy = (nine[:, 0, 2] + nine[:, 2, 0] - nine[:, 0, 0] - nine[:, 2, 2]) / 4
    det = cxx * cyy - cxy**2
    return np.stack([gx / cxx, gy / cyy]), np.stack([cyy * gx - cxy * gy, cxx * gy - cxy * gx]) / det, det


@pytest.mark.parametrize("spacing", [2, 9])        # dense seeds share sums, sparse ones do not
@pytest.mark.parametrize("gaussian", [False, True])
def test_tilted_peak(spacing, gaussian):
    """Along a streak the pattern hardly changes. A fit of x and y apart then misses the peak across it as well."""
    y, x = np.mgrid[:90.0, :90.0]
    kwargs = dict(template=13, search_radius=4, nsteps=1, min_score=-1.0)
    name = "gaussian" if gaussian else "paraboloid"
    errors = {n: [] for n in (name, name + "5")}
    for dx, dy in ((0.3, 0.4), (0.5, 0.5), (-0.4, 0.3), (1.25, -0.5)):
        z = [streaks(x, y), streaks(x - dx, y - dy)]
        x0, y0 = vt.seed_grid((2, 90, 90), spacing=spacing, margin=16)
        for n, e in errors.items():
            res = vt.track(z, x0, y0, subgrid=n, **kwargs)
            assert res.ok.mean() > 0.95
            e.append(np.hypot(res.vx - dx, res.vy - dy)[0][res.ok])
    now, before = (np.sqrt(np.mean(np.concatenate(e) ** 2)) for e in errors.values())
    assert now < 0.65 * before and before > 0.4, (now, before)


def test_formula():
    y, x = np.mgrid[:80.0, :80.0]
    rng = np.random.default_rng(1)
    z = [streaks(x, y) + rng.normal(0, 0.3, x.shape), streaks(x - 0.4, y - 0.6) + rng.normal(0, 0.3, x.shape)]
    x0, y0 = vt.seed_grid((2, 80, 80), spacing=9, margin=12)
    kwargs = dict(template=9, search_radius=3, nsteps=1, min_score=-1.0, diagnostics="score_grids")
    new, old = vt.track(z, x0, y0, **kwargs), vt.track(z, x0, y0, subgrid="paraboloid5", **kwargs)
    assert np.array_equal(new.status, old.status) and np.array_equal(new.score, old.score, equal_nan=True) and new.ok.sum() > 30
    nine, k, l = around(new)
    apart, vertex, det = fitted(nine)
    near = (det > 0) & (np.abs(vertex).max(0) <= 1)
    assert 0 < near.sum() < near.size                                # both ways are used
    expected = np.where(near, vertex, apart) + [k, l]
    got = lambda r: np.stack([r.vx[0][r.ok], r.vy[0][r.ok]])
    np.testing.assert_allclose(got(new), expected, atol=2e-3)
    np.testing.assert_allclose(got(old), apart + [k, l], atol=1e-4)


def test_untilted_peak_and_missing_corners():
    """Without a tilt, the corners change nothing; nor do they if one of them has no score."""
    y, x = np.mgrid[:41.0, :41.0]
    bump = lambda dx, dy: np.exp(-((x - 20 - dx) ** 2) / 18 - (y - 20 - dy) ** 2 / 18)
    kwargs = dict(template=9, search_radius=3, nsteps=1, min_score=-1.0, diagnostics="score_grids")
    res = [vt.track([bump(0, 0), bump(0.0, 0.3)], [20], [20], subgrid=s, **kwargs) for s in ("paraboloid", "paraboloid5")]
    np.testing.assert_allclose(res[0].vx, res[1].vx, atol=1e-5)
    np.testing.assert_allclose(res[0].vy, res[1].vy, atol=1e-5)

    z = [streaks(x, y), streaks(x - 0.4, y - 0.4)]
    free = [vt.track(z, [20], [20], subgrid=s, **kwargs) for s in ("paraboloid", "paraboloid5")]
    assert np.hypot(free[0].vx - free[1].vx, free[0].vy - free[1].vy) > 0.02
    mask = np.zeros((2, 41, 41), dtype=bool)
    nine, k, l = around(free[0])
    mask[1, 20 + l[0] + 5, 20 + k[0] + 5] = True                     # seen by the window at the upper right corner only
    hidden = [vt.track(z, [20], [20], subgrid=s, mask=mask, min_samples=81, **kwargs) for s in ("paraboloid", "paraboloid5")]
    assert np.isnan(around(hidden[0])[0]).sum() == 1
    assert hidden[0].vx == hidden[1].vx and hidden[0].vy == hidden[1].vy
    np.testing.assert_allclose([hidden[0].vx, hidden[0].vy], [free[1].vx, free[1].vy], atol=1e-4)

"""Missing, masked and constant pixels, and values of extreme magnitude: what
cannot be compared must not enter a result, let alone one with `Status.OK`.
"""

import numpy as np
import pytest

import pyvttrac as vt
from pyvttrac import Status

OUTPUTS = ("count", "status", "t_index", "x", "y", "vx", "vy", "score")


def _texture(seed, n, width):
    """Smooth random field (periodic), standard deviation 1."""
    k2 = np.fft.fftfreq(n)[:, None] ** 2 + np.fft.fftfreq(n) ** 2
    spectrum = np.fft.fft2(np.random.default_rng(seed).normal(size=(n, n))) * np.exp(-2 * (np.pi * width) ** 2 * k2)
    a = np.fft.ifft2(spectrum).real
    return a / a.std()


def _moving(a, vx, nt=2):
    """Images of `a` moving by `vx` pixels per frame in x."""
    phase = np.exp(-2j * np.pi * np.fft.fftfreq(a.shape[1]) * vx)
    return np.stack([np.fft.ifft(np.fft.fft(a, axis=1) * phase**t, axis=1).real for t in range(nt)]).astype(np.float32)


def _clouds(background, n=200):
    """Clouds over a uniform background, moving by 1.3 pixels."""
    z = _moving(_texture(1, n, 4.0) + 0.35 * _texture(2, n, 1.2), 1.3)
    return (np.maximum(80.0 * z, 0.0) + background).astype(np.float32)


def _error(res, vx):
    return np.hypot(res.vx[0] - vx, res.vy[0])


def _assert_same(a, b, atol=0.0):
    for name in OUTPUTS:
        np.testing.assert_allclose(getattr(a, name), getattr(b, name), rtol=0, atol=atol, err_msg=name)


# ---------------------------------------------------------------------------
# Constant pixels
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("background", [0.0, 290.3])
@pytest.mark.parametrize("masked", [False, True])
def test_windows_without_a_score_do_not_enter_the_subgrid_fit(background, masked):
    z = _clouds(background)
    x0, y0 = vt.seed_grid(z.shape, 1, 14)
    mask = z > background + 130.0 if masked else None
    res = vt.track(z, x0, y0, template=7, search_radius=3, nsteps=1, mask=mask, min_samples=25)
    assert res.ok.mean() > 0.3
    assert np.nanmax(res.score) <= 1.0          # was 251
    assert np.nanmax(np.abs(res.x[1] - res.x[0])) <= 3.0      # the best window is within 2 pixels, and the peak within 1 from it
    assert (_error(res, 1.3)[res.ok] > 1.0).mean() < 0.02


@pytest.mark.parametrize("background", [0.0, 0.1, 290.3])
@pytest.mark.parametrize("masked", [False, True])
def test_scores_of_constant_windows(background, masked):
    """The correlation with a constant is undefined, but the covariance is 0."""
    z = _clouds(background)
    mask = np.zeros(z.shape, dtype=bool)
    mask[1, ::9, ::9] = masked
    x0, y0 = (a.ravel().astype(int) for a in vt.seed_grid(z.shape, 5, 14))
    windows = np.lib.stride_tricks.sliding_window_view(np.where(mask, np.nan, z), (7, 7), axis=(1, 2))
    template = windows[0, y0 - 3, x0 - 3]
    keep = np.ptp(template, axis=(1, 2)) > 0
    x0, y0, template = x0[keep], y0[keep], template[keep]
    kwargs = dict(template=7, search_radius=2, nsteps=1, min_score=-9.0, mask=mask, diagnostics="score_grids")
    xcor, ncov = (vt.track(z, x0, y0, method=m, **kwargs).score_grids[0] for m in ("xcor", "ncov"))
    number = 0
    for ly, lx in np.ndindex(5, 5):
        window = windows[1, y0 + ly - 5, x0 + lx - 5]
        constant, no_contrast = (np.nanmax(a, axis=(1, 2)) == np.nanmin(a, axis=(1, 2))
                                 for a in (window, np.where(np.isnan(window), np.nan, template)))
        number += constant.sum()
        np.testing.assert_array_equal(np.isnan(xcor[ly, lx]), constant | no_contrast)
        np.testing.assert_array_equal(np.isnan(ncov[ly, lx]), no_contrast)
        np.testing.assert_allclose(ncov[ly, lx][constant & ~no_contrast], 0.0, atol=1e-3)
    assert 0.02 < number / xcor.size < 0.5
    assert np.nanmax(np.abs(xcor)) < 1.0001


@pytest.mark.parametrize("value", [0.0, 0.1, 300.7, -273.15])
@pytest.mark.parametrize("masked", [False, True])
@pytest.mark.parametrize("method", ["xcor", "ncov"])
def test_constant_template_is_rejected(value, masked, method):
    z = _moving(_texture(2, 60, 2.0), 1.0)
    z[0, 20:41, 20:41] = value
    mask = None
    if masked:
        mask = np.zeros(z.shape, bool)
        mask[0, 28, 28] = True
        z[0, 28, 28] = 1000.0                   # hidden, so it is no contrast
    res = vt.track(z, [30.0, 30.3], [30.0, 30.0], template=9, search_radius=3, nsteps=1, mask=mask, min_score=-1.0,
                   method=method)
    assert (res.status == Status.LOW_CONTRAST).all()


# ---------------------------------------------------------------------------
# Masked pixels
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("subgrid", ["paraboloid", "gaussian", None])
@pytest.mark.parametrize("method", ["xcor", "ncov"])
def test_no_peak_next_to_a_window_without_a_score(subgrid, method):
    """The template might match even better there."""
    z = _moving(_texture(3, 60, 2.0), 1.0)
    mask = np.zeros(z.shape, bool)
    mask[1, :, 36] = True                       # hides 9 of 81 pixels from the windows 2 or more to the right
    kwargs = dict(template=9, search_radius=3, nsteps=1, min_score=0.5, subgrid=subgrid, method=method,
                  mask=mask, diagnostics="score_grids")
    res = vt.track(z, [30.0], [30.0], min_samples=72, **kwargs)
    assert res.ok.all() and _error(res, 1.0)[0] < (0.5 if method == "xcor" else 1.0)
    res = vt.track(z, [30.0], [30.0], min_samples=73, **kwargs)
    assert res.status[0] == Status.PEAK_NOT_FOUND
    grid = res.score_grids[0, ..., 0]
    assert np.isnan(grid[:, 5:]).all() and np.nanargmax(grid[3]) == 4


def test_masked_template_pixels_do_not_count():
    """Not even if nothing is masked in the search region."""
    z = _moving(_texture(4, 120, 1.5), 1.0)
    mask = np.zeros(z.shape, bool)
    mask[0] = np.random.default_rng(4).random(z.shape[1:]) < 0.15
    z[mask] = 1000.0
    x0, y0 = vt.seed_grid(z.shape, 3, 12)
    kwargs = dict(template=9, search_radius=3, nsteps=1, mask=mask, min_samples=30, min_score=0.0)
    res = vt.track(z, x0, y0, **kwargs)
    assert res.ok.mean() > 0.95
    assert (_error(res, 1.0)[res.ok] > 0.5).mean() < 0.01

    # nor do they for the screening of the template
    assert (vt.track(z, x0, y0, min_contrast=100.0, **kwargs).status == Status.LOW_CONTRAST).all()
    z[mask] = 0.0
    prominence = [vt.track(np.where(mask, fill, z), x0, y0, min_peak_prominence=0.05, **kwargs) for fill in (0.0, 1000.0)]
    assert 0.1 < prominence[0].ok.mean() < 0.9
    _assert_same(*prominence)


def test_masked_neighbors_do_not_leak_into_interpolated_templates():
    z = _moving(_texture(5, 160, 1.5), 1.3)
    mask = np.broadcast_to(np.random.default_rng(5).random(z.shape[1:]) < 0.05, z.shape)
    x0, y0 = vt.seed_grid(z.shape, 3, 14)
    for shift in (0.0, 0.4):
        kwargs = dict(template=13, search_radius=3, nsteps=1, mask=mask, min_samples=84, min_score=0.0, diagnostics=True)
        res = vt.track(np.where(mask, z + 10.0, z), x0 + shift, y0 - shift, **kwargs)
        assert res.ok.mean() > 0.95
        assert (_error(res, 1.3)[res.ok] > 0.5).mean() < 0.01
        _assert_same(res, vt.track(np.where(mask, 9.97e36, z), x0 + shift, y0 - shift, **kwargs))


@pytest.mark.parametrize("method", ["xcor", "ncov"])
def test_two_visible_pixels_are_not_enough(method):
    """Any two pixels correlate perfectly."""
    z = _moving(_texture(6, 60, 1.0), 1.0)
    mask = np.zeros(z.shape, bool)
    mask[0] = mask[1] = np.random.default_rng(6).random(z.shape[1:]) < 0.75
    mask[1] = np.roll(mask[1], 7, axis=0)
    x0, y0 = vt.seed_grid(z.shape, 2, 8)
    kwargs = dict(template=5, search_radius=2, nsteps=1, mask=mask, method=method, min_score=-9.0, diagnostics="score_grids")
    few, three = (vt.track(z, x0, y0, min_samples=n, **kwargs) for n in (1, 3))
    _assert_same(few, three)
    windows = np.lib.stride_tricks.sliding_window_view(~mask, (5, 5), axis=(1, 2))
    for m in range(0, x0.size, 7):
        x, y = int(x0.flat[m]), int(y0.flat[m])
        n = (windows[0, y - 2, x - 2] & windows[1, y - 4:y + 1, x - 4:x + 1]).sum(axis=(2, 3))
        grid = few.score_grids[0].reshape(5, 5, -1)[..., m]
        if few.status.flat[m] not in (Status.TEMPLATE_READ_FAILED, Status.SCORE_COMPUTATION_FAILED):
            np.testing.assert_array_equal(np.isnan(grid), n < 3)
        else:
            assert (n < 3).all()


@pytest.mark.parametrize("template, needed", [((5, 7), 9), ((8, 8), 16), ((3, 3), 3), ((2, 2), 3)])
def test_by_default_a_quarter_of_the_pixels_must_be_visible(template, needed):
    """Rounded up, and never less than 3. This holds for the template and for what it is compared with."""
    z = _moving(_texture(20, 60, 1.5), 0.0)
    x0, y0 = vt.seed_grid(z.shape, 3, 12)
    kwargs = dict(template=template, search_radius=2, nsteps=1, min_score=-1.0, diagnostics="score_grids")
    for frame in (0, 1):
        mask = np.zeros(z.shape, bool)
        mask[frame] = np.random.default_rng(20).random(z.shape[1:]) < 1 - needed / np.prod(template)
        windows = np.lib.stride_tricks.sliding_window_view(~mask, template, axis=(1, 2)).sum(axis=(3, 4))
        top, left = (a.astype(int) - n // 2 for a, n in zip((y0, x0), template))
        res = vt.track(z, x0, y0, mask=mask, **kwargs)
        few = windows[0, top, left] < needed
        np.testing.assert_array_equal(res.status == Status.TEMPLATE_READ_FAILED, few)
        for ly, lx in np.ndindex(5, 5):
            np.testing.assert_array_equal(np.isnan(res.score_grids[0, ly, lx]),
                                          few | (windows[1, top + ly - 2, left + lx - 2] < needed))
        assert 0.1 < np.isnan(res.score_grids).mean() < 0.9
        _assert_same(res, vt.track(z, x0, y0, mask=mask, min_samples=needed, **kwargs))


# ---------------------------------------------------------------------------
# Missing pixels
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("axis", ["x", "y"])
@pytest.mark.parametrize("position, missing, status", [
    (29.7, 26, Status.TEMPLATE_READ_FAILED),    # used by the interpolation
    (29.7, 34, Status.OK),                      # outside of the template
    (30.3, 34, Status.TEMPLATE_READ_FAILED),
    (30.3, 26, Status.OK),
    (30.0, 26, Status.OK),
    (30.0, 27, Status.TEMPLATE_READ_FAILED),
])
def test_missing_pixels_next_to_a_fractional_template(axis, position, missing, status):
    z = _moving(_texture(7, 60, 2.0), 0.0)
    x0, y0 = ([position], [30.0]) if axis == "x" else ([30.0], [position])
    z[(0, slice(None), missing) if axis == "x" else (0, missing)] = np.nan
    assert vt.track(z, x0, y0, template=7, search_radius=3, nsteps=1).status[0] == status


@pytest.mark.parametrize("size, first, last", [(7, 6, 33), (8, 7, 33)])
def test_all_pixels_up_to_the_edges_can_be_used(size, first, last):
    z = _moving(_texture(8, 40, 1.5), 0.0)
    x0, y0 = vt.seed_grid(z.shape, 1)
    res = vt.track(z, x0, y0, template=size, search_radius=3, nsteps=1)
    np.testing.assert_array_equal(res.ok, (x0 >= first) & (x0 <= last) & (y0 >= first) & (y0 <= last))


def _with_missing_pixels(kind):
    z = _moving(_texture(9, 80, 2.0), 0.7, nt=3)
    hole = np.random.default_rng(9).random(z.shape) < 0.002
    if kind == "missing_value":
        return np.where(hole, -999.9, z), dict(missing_value=-999.9)     # not a single-precision number
    if kind == "two of them":
        return np.where(hole, np.where(z > 0, np.nan, -999.0), z), dict(missing_value=-999.0)
    if kind == "missing_value=nan":
        return np.where(hole, np.nan, z), dict(missing_value=np.nan)
    if kind == "masked array":
        return np.ma.array(z, mask=hole), {}
    if kind == "list of masked arrays":
        return [np.ma.array(a, mask=b) for a, b in zip(z, hole)], {}
    return np.where(hole, dict(nan=np.nan, inf=np.inf, minus_inf=-np.inf, too_large=1e200)[kind], z.astype(np.float64)), {}


@pytest.mark.filterwarnings("ignore:overflow")
@pytest.mark.parametrize("spacing", [1, 6])
@pytest.mark.parametrize("kind", ["inf", "minus_inf", "too_large", "missing_value", "two of them", "missing_value=nan",
                                  "masked array", "list of masked arrays"])
def test_all_kinds_of_missing_pixels_are_equivalent(kind, spacing):
    x0, y0 = vt.seed_grid((80, 80), spacing, 8)
    results = []
    for k in ("nan", kind):
        z, extra = _with_missing_pixels(k)
        results.append(vt.track(z, x0 + 0.2, y0, template=9, search_radius=3, nsteps=2, min_score=0.5, **extra))
    assert 0.2 < results[0].ok.mean() < 0.8
    _assert_same(*results)


@pytest.mark.parametrize("missing_value", [None, 0.0, 1e20])
@pytest.mark.parametrize("fill", [0.0, -32768.0, 1e20, np.nan, np.inf])
def test_pixels_that_are_hidden_and_masked_are_ignored(fill, missing_value):
    """Whatever the masked array holds there."""
    z = _moving(_texture(16, 80, 2.0), 0.7, nt=3) + 10
    hole = np.stack([_texture(seed, 80, 2.0) > 1.5 for seed in (17, 18, 19)])
    x0, y0 = vt.seed_grid(z.shape, 4, 10)
    kwargs = dict(template=9, search_radius=3, nsteps=2, min_samples=30)
    expected = vt.track(np.where(hole, 1.0, z), x0, y0, mask=hole, **kwargs)
    assert expected.ok.mean() > 0.5
    hidden = np.ma.array(np.where(hole, fill, z), mask=hole)
    res = vt.track(hidden, x0, y0, mask=hole, missing_value=missing_value, **kwargs)
    _assert_same(res, expected, 1e-9)   # (sums for dense seeds run across the hole)

    # Those that are only hidden are missing.
    mask = hole.copy()
    mask[:, 40:] = False
    res = vt.track(hidden, x0, y0, mask=mask, missing_value=missing_value, **kwargs)
    _assert_same(res, vt.track(np.where(hole & ~mask, np.nan, np.where(hole, 1.0, z)), x0, y0, mask=mask, **kwargs), 1e-9)
    assert res.ok[y0 < 25].mean() > 0.5 > 0.2 > res.ok[y0 > 50].mean()


def test_hidden_elements_of_other_arguments():
    z = _moving(_texture(10, 60, 2.0), 1.0)
    hidden = np.array([False, True, False])

    def masked(a):
        return np.ma.array(a, mask=hidden)

    seeds = np.array([20.0, 30.0, 40.0])
    kwargs = dict(template=9, search_radius=3, nsteps=1)
    for subgrid in ("paraboloid", None):
        res = vt.track(z, masked(seeds), seeds, subgrid=subgrid, **kwargs)
        assert res.status.tolist() == [Status.OK, Status.TEMPLATE_READ_FAILED, Status.OK]
        np.testing.assert_array_equal(res.x[0], [20.0, np.nan, 40.0])
        np.testing.assert_array_equal(res.seed_x, [20.0, np.nan, 40.0])
    res = vt.track(z, seeds, seeds, masked([0, 0, 0]), **kwargs)
    assert res.status.tolist() == [Status.OK, Status.TID_START_OUT_OF_RANGE, Status.OK]
    res = vt.track(z, seeds, seeds, first_guess=(0.0, masked([0.0, 0.0, 0.0])), **kwargs)
    assert res.status.tolist() == [Status.OK, Status.SCORE_COMPUTATION_FAILED, Status.OK]

    # hidden in the mask itself: unknown, so not visible
    mask = np.ma.array(np.zeros(z.shape, bool), mask=False)
    mask[:, 25:36, 25:36] = np.ma.masked
    res = vt.track(z, seeds, seeds, mask=mask, min_samples=40, **kwargs)
    assert res.status.tolist() == [Status.OK, Status.TEMPLATE_READ_FAILED, Status.OK]


# ---------------------------------------------------------------------------
# Magnitude
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("masked", [False, True])
@pytest.mark.parametrize("offset", [0.0, 1000.0])
@pytest.mark.parametrize("method", ["xcor", "ncov"])
def test_units_of_the_images_do_not_matter(method, offset, masked):
    """Multiplying by a power of two rounds nothing. Hence, the results must be the same, to the last bit."""
    z = _moving(_texture(11, 60, 2.0), 1.3, nt=3) + np.float32(offset)
    mask = np.stack([_texture(seed, 60, 3.0) > 1.0 for seed in (12, 13, 14)]) if masked else None
    x0, y0 = vt.seed_grid(z.shape, 5, 14)
    kwargs = dict(template=21, search_radius=2, nsteps=2, mask=mask, min_samples=200, method=method, diagnostics="score_grids")
    expected = vt.track(z, x0, y0, **kwargs)
    assert expected.ok.mean() > 0.5
    for exponent in range(-60, 60, 1 if masked else 7):
        res = vt.track(np.ldexp(z, exponent), x0, y0, **kwargs)
        _assert_same(res, expected)
        np.testing.assert_array_equal(res.score_grids, expected.score_grids, err_msg=str(exponent))


def test_units_of_the_images_do_not_matter_for_dense_seeds():
    z = _moving(_texture(15, 60, 2.0), 1.3)
    x0, y0 = vt.seed_grid(z.shape, 1, 10)
    kwargs = dict(template=9, search_radius=3, nsteps=1)
    expected = vt.track(z, x0, y0, **kwargs)
    for exponent in range(-110, 120, 10):
        res = vt.track(np.ldexp(z, exponent), x0, y0, **kwargs)
        np.testing.assert_array_equal(res.status, expected.status)
        np.testing.assert_allclose(res.x, expected.x, rtol=0, atol=1e-4, err_msg=str(exponent))

"""Dense seeds are tracked together, with sums that they share
(src/pyvttrac/shared.f90); a seed on its own is tracked by scoring.f90. Both must
find the same peaks: the results may differ by rounding errors only. For the same
seeds, neither the number of workers nor the diagnostics may change anything.
"""

import numpy as np
import pytest

import pyvttrac as vt

OUTPUTS = ("count", "status", "t_index", "x", "y", "vx", "vy", "score")


def _texture(rng, ny, nx, width):
    """Smooth random field (periodic), standard deviation 1."""
    k2 = np.fft.fftfreq(ny)[:, None] ** 2 + np.fft.rfftfreq(nx) ** 2
    spectrum = np.fft.rfft2(rng.normal(size=(ny, nx))) * np.exp(-2 * (np.pi * width) ** 2 * k2)
    a = np.fft.irfft2(spectrum, s=(ny, nx))
    return a / a.std()


def _images(nt=5, ny=90, nx=96):
    """A texture that moves by (2, 1) pixels per frame and slowly turns into
    another one, with a saturated part and an area of constant value."""
    rng = np.random.default_rng(0)
    a, b = _texture(rng, ny, nx, 2.0), _texture(rng, ny, nx, 2.0)
    z = np.stack([np.roll(a + 0.15 * t * b, (t, 2 * t), axis=(0, 1)) for t in range(nt)])
    z = 270.0 + 4.0 * np.minimum(z, 1.0)
    z[:, 50:80, 5:40] = 270.0
    return z.astype(np.float32)


def _seeds(z, spacing=1, margin=(16, 20)):
    x0, y0 = vt.seed_grid(z.shape, spacing=spacing, margin=margin)
    return x0.ravel() + 0.3, y0.ravel() - 0.2


def _assert_same(a, b, pick=slice(None)):
    for name in OUTPUTS:
        np.testing.assert_array_equal(getattr(a, name), getattr(b, name)[..., pick], err_msg=name)


def _assert_same_as_alone(dense, z, x0, y0, picks, **kwargs):
    """Track the seeds `picks` one by one and compare."""
    assert len(picks) > 50
    alone = [vt.track(z, x0[i:i + 1], y0[i:i + 1], **kwargs) for i in picks]
    for name in OUTPUTS:
        a = np.concatenate([getattr(r, name) for r in alone], axis=-1)
        b = getattr(dense, name)[..., picks]
        if name in ("count", "status", "t_index"):
            np.testing.assert_array_equal(a, b, err_msg=name)
        else:
            np.testing.assert_allclose(a, b, rtol=0, atol=5e-5 if name == "score" else 2e-3, err_msg=name)


CASES = {
    "default": dict(),
    "wide search": dict(search_radius=12, nsteps=1),
    "even template": dict(template=(8, 10)),
    "small template": dict(template=5),
    "fixed template": dict(fixed_template=True),
    "backward": dict(t0=4, step=-1),
    "every other frame": dict(step=2, nsteps=2),
    "margin": dict(min_score_margin=0.3),
    "gaussian": dict(subgrid="gaussian"),
    "without the corners": dict(subgrid="paraboloid5"),
    "whole pixels": dict(subgrid=None),
    "screening": dict(min_contrast=2.0, min_peak_prominence=0.01, max_velocity_change=(0.5, 0.5)),
    "covariance": dict(method="ncov"),
}


@pytest.mark.parametrize("case", CASES)
def test_dense_seeds_give_the_same_results_as_single_ones(case):
    z = _images()
    kwargs = dict(t0=0, template=11, search_radius=6, nsteps=3, min_score=0.5) | CASES[case]
    x0, y0 = _seeds(z)
    dense = vt.track(z, x0, y0, **kwargs)
    assert 0.1 < dense.ok.mean() < 1.0

    _assert_same_as_alone(dense, z, x0, y0, np.arange(5, x0.size, 17), **kwargs)
    _assert_same(vt.track(z, x0, y0, diagnostics="score_grids", **kwargs), dense)
    _assert_same(vt.track(z, x0, y0, workers=1, **kwargs), dense)
    _assert_same(vt.track(z, x0, y0, workers=3, **kwargs), dense)


def test_peaks_are_the_highest_scores():
    z = _images()
    x0, y0 = _seeds(z)
    res = vt.track(z, x0, y0, t0=0, template=11, search_radius=6, nsteps=1, min_score=-1.0, subgrid=None,
                   diagnostics="score_grids")
    ok = res.ok
    grids = res.score_grids[0].reshape(13 * 13, -1)[:, ok]
    np.testing.assert_allclose(res.score[0, ok], np.nanmax(grids, axis=0), rtol=0, atol=2e-5)
    ky, kx = np.unravel_index(np.nanargmax(grids, axis=0), (13, 13))
    np.testing.assert_array_equal(res.x[1, ok] - res.x[0, ok], kx - 6)
    np.testing.assert_array_equal(res.y[1, ok] - res.y[0, ok], ky - 6)


def test_dense_seeds_in_random_order_and_from_different_frames():
    z = _images()
    x0, y0 = _seeds(z)
    rng = np.random.default_rng(1)
    x0, y0 = x0 + rng.uniform(-0.5, 0.5, x0.size), y0 + rng.uniform(-0.5, 0.5, y0.size)
    order = rng.permutation(x0.size)
    kwargs = dict(template=11, search_radius=6, nsteps=2, min_score=0.5)
    t0 = rng.integers(-1, 6, x0.size)  # some start or end outside of the images
    guess = (rng.normal(size=x0.size), rng.normal(size=x0.size))

    sorted_ = vt.track(z, x0, y0, t0, first_guess=guess, **kwargs)
    shuffled = vt.track(z, x0[order], y0[order], t0[order], first_guess=(guess[0][order], guess[1][order]), **kwargs)
    full = vt.track(z, x0, y0, t0, first_guess=guess, diagnostics="score_grids", **kwargs)
    _assert_same(full, sorted_)
    _assert_same(shuffled, sorted_, order)


@pytest.mark.parametrize("template", [11, (8, 10)])
@pytest.mark.parametrize("kind", ["nan", "missing_value", "mask"])
def test_dense_seeds_around_missing_pixels(kind, template):
    z = _images()
    hole = np.zeros(z.shape, dtype=bool)
    hole[:, 30:33, 60:64] = True
    hole[0, 70, 70] = True  # only in the frame of the templates
    hole[1, 45, 70] = True  # only in the frame to search
    extra = {}
    if kind == "mask":
        extra = dict(mask=hole, min_samples=70)
    else:
        z[hole] = np.nan if kind == "nan" else -999.0
        if kind == "missing_value":
            extra = dict(missing_value=-999.0)
    x0, y0 = _seeds(z)
    kwargs = dict(t0=0, template=template, search_radius=6, nsteps=2, min_score=0.5) | extra
    dense = vt.track(z, x0, y0, **kwargs)
    assert 0.1 < dense.ok.mean() < 1.0
    _assert_same(vt.track(z, x0, y0, diagnostics="score_grids", **kwargs), dense)
    # Seeds in lines across the holes and beyond their reach.
    lines = np.flatnonzero((np.round(y0) == 31) | (np.round(y0) == 45) | np.isin(np.round(x0), (62, 70)))
    _assert_same_as_alone(dense, z, x0, y0, lines, **kwargs)


def test_fixed_template_is_kept_when_all_other_seeds_fail():
    """A seed's template must survive that other templates are read in between."""
    z = _images()
    x0, y0 = vt.seed_grid(z.shape, spacing=1, margin=(16, 20))
    mask = np.zeros(z.shape, dtype=bool)
    mask[0] = True
    mask[0, 25:36, 55:66] = False  # all that the template at (60, 30) needs
    kwargs = dict(t0=0, template=11, search_radius=6, nsteps=4, min_score=0.3, fixed_template=True, mask=mask,
                  min_samples=121)
    dense = vt.track(z, x0, y0, **kwargs)
    only = (x0 == 60) & (y0 == 30)
    assert (dense.ok == only).all()
    alone = vt.track(z, [60.0], [30.0], **kwargs)
    assert alone.ok.all()
    np.testing.assert_allclose(alone.x, dense.x[:, only], rtol=0, atol=2e-3)
    np.testing.assert_allclose(alone.y, dense.y[:, only], rtol=0, atol=2e-3)


@pytest.mark.parametrize("transform", [
    lambda z: z * 0.0 + 1.0,                                       # nothing to track
    lambda z: z * 1.0e-6,
    lambda z: z * 1.0e20,                                          # too large to be squared in single precision
    lambda z: z + 1.0e6,                                           # few significant digits left
    lambda z: np.round(z),                                         # many equal scores
    lambda z: z + 0.5 * np.arange(z.shape[2], dtype=np.float32),   # all windows look alike
], ids=["constant", "tiny", "huge", "offset", "steps", "ramp"])
def test_dense_seeds_in_unfavorable_images(transform):
    z = transform(_images()).astype(np.float32)
    x0, y0 = _seeds(z)
    kwargs = dict(t0=0, template=9, search_radius=5, nsteps=1, min_score=-1.0, subgrid=None)
    dense = vt.track(z, x0, y0, **kwargs)
    picks = np.arange(5, x0.size, 5)
    alone = [vt.track(z, x0[i:i + 1], y0[i:i + 1], **kwargs) for i in picks]
    for name in ("status", "x", "y"):  # the very same windows, even if scores are almost equal
        np.testing.assert_array_equal(np.concatenate([getattr(r, name) for r in alone], axis=-1),
                                      getattr(dense, name)[..., picks], err_msg=name)

    kwargs = dict(t0=0, template=9, search_radius=5, nsteps=2, min_score=0.5)
    dense = vt.track(z, x0, y0, **kwargs)
    _assert_same(vt.track(z, x0, y0, diagnostics="score_grids", **kwargs), dense)


@pytest.mark.parametrize("noise", [0.0, 1.0e-6, 1.0e-4])
def test_windows_that_match_almost_equally_well(noise):
    """In a periodic image, windows one period apart have the same score up to rounding errors, or up to
    a difference that is even smaller. Which one is the best must not depend on how the scores are computed."""
    rng = np.random.default_rng(5)
    z = np.tile(_texture(rng, 5, 6, 0.8), (2, 14, 12)) + noise * rng.normal(size=(2, 70, 72))
    z = (z + 3.0).astype(np.float32)
    x0, y0 = vt.seed_grid(z.shape, 1, 14)
    x0, y0 = x0.ravel(), y0.ravel()
    kwargs = dict(t0=0, template=7, search_radius=7, nsteps=1)
    dense = vt.track(z, x0, y0, **kwargs)
    assert dense.ok.all()
    assert np.hypot(dense.vx, dense.vy).max() > 5
    if noise == 0:                       # one period apart in y: exactly equal, and the last one counts
        assert (np.rint(dense.vy) == 5).all()
    picks = np.arange(0, x0.size, 3)
    alone = [vt.track(z, x0[i:i + 1], y0[i:i + 1], **kwargs) for i in picks]
    np.testing.assert_allclose(np.concatenate([r.x for r in alone], axis=-1), dense.x[:, picks], rtol=0, atol=2e-3)
    np.testing.assert_allclose(np.concatenate([r.y for r in alone], axis=-1), dense.y[:, picks], rtol=0, atol=2e-3)


@pytest.mark.parametrize("frame", [0, 1])
def test_reach_of_a_missing_pixel(frame):
    """It affects the seeds that use it, wherever it is relative to the groups in which seeds are tracked."""
    image = _images(nt=2)[:, :44]
    x0, y0 = np.meshgrid(np.arange(12, 60), np.arange(12, 30))
    x0, y0 = x0.ravel(), y0.ravel()
    shift = 0.2 if frame == 0 else 0.0
    for offset in range(34):
        z = image.copy()
        px, py = 20 + offset, 8 + offset
        z[frame, py, px] = np.nan
        res = vt.track(z, x0 - shift, y0 - shift, t0=0, template=8, search_radius=2, nsteps=1, min_score=-1.0)
        # Template: pixels -4..3 around the center, and -5 for the interpolation. Windows: 2 more to each side.
        lo, hi = (-5, 3) if frame == 0 else (-6, 5)
        reached = (px - x0 >= lo) & (px - x0 <= hi) & (py - y0 >= lo) & (py - y0 <= hi)
        failed = np.isin(res.status, [vt.Status.TEMPLATE_READ_FAILED, vt.Status.SCORE_COMPUTATION_FAILED])
        np.testing.assert_array_equal(failed, reached, err_msg=str(offset))

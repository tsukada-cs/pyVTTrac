"""Compare `track()` with an independent implementation of what is documented
(reference.py), step by step, for random images, seeds and options."""

import numpy as np
import pytest

import pyvttrac as vt
from reference import Reference, check

BATCHES, CASES = 10, 20


def _texture(rng, ny, nx, width):
    """Smooth random field (periodic), standard deviation 1."""
    k2 = np.fft.fftfreq(ny)[:, None] ** 2 + np.fft.rfftfreq(nx) ** 2
    spectrum = np.fft.rfft2(rng.normal(size=(ny, nx))) * np.exp(-2 * (np.pi * width) ** 2 * k2)
    a = np.fft.irfft2(spectrum, s=(ny, nx))
    return a / a.std()


def _images(rng, nt, ny, nx):
    """A texture that moves and slowly turns into another one; often with areas of constant value."""
    a, b = (_texture(rng, ny, nx, rng.uniform(1.0, 3.0)) for _ in range(2))
    vy, vx = rng.integers(-2, 3, 2)
    z = np.stack([np.roll(a + 0.2 * t * b, (t * vy, t * vx), axis=(0, 1)) for t in range(nt)])
    kind = rng.choice(["plain", "saturated", "clouds", "steps"], p=[0.4, 0.3, 0.2, 0.1])
    if kind == "saturated":
        z = 270.3 + 10.0 * np.minimum(z, rng.uniform(-0.2, 1.0))
    elif kind == "clouds":
        z = np.maximum(z - rng.uniform(-0.5, 0.5), 0.0)
    elif kind == "steps":
        z = np.round(4.0 * z)
    return z.astype(np.float32)


def _random_case(number):
    """Arguments for `track()` that depend on nothing but `number`."""
    rng = np.random.default_rng(number)

    def chance(p):
        return rng.random() < p

    nt, ny, nx = (int(rng.integers(a, b)) for a, b in ((2, 7), (30, 70), (30, 70)))
    z = _images(rng, nt, ny, nx)
    nsy, nsx = (int(n) for n in (rng.integers(3, 14, 2) if chance(0.5) else [rng.integers(3, 14)] * 2))
    if chance(0.05):
        nsy, nsx = 1, 5

    data = {}
    if chance(0.4):
        data["time"] = np.cumsum(rng.uniform(0.5, 2.0, nt)) if chance(0.7) else 10.0 * np.arange(nt)
    if chance(0.3):  # missing pixels
        hole = rng.random(z.shape) < rng.choice([0.0005, 0.005])
        fill = rng.choice([np.nan, np.inf, -999.0])
        z[hole] = fill
        if fill == -999.0:
            data["missing_value"] = fill
    if chance(0.4):
        if chance(0.5):
            mask = rng.random(z.shape) < rng.choice([0.03, 0.3])
        else:
            mask = np.stack([_texture(rng, ny, nx, 4.0) for _ in range(nt)]) > rng.uniform(0.3, 1.5)
        data["mask"] = mask
        z[mask & np.isfinite(z)] += rng.choice([0.0, 50.0])  # what is hidden must not matter

    options = dict(
        template=(nsy, nsx),
        nsteps=int(rng.integers(1, 4)),
        step=int(rng.choice([1, 1, 1, -1, 2])),
        method=str(rng.choice(["xcor", "ncov"], p=[0.8, 0.2])),
        subgrid=[None, "paraboloid", "gaussian", "paraboloid5", "gaussian5"][rng.choice(5, p=[0.2, 0.4, 0.2, 0.1, 0.1])],
        min_score=(float(rng.choice([-1.0, 0.4, 0.8])), float(rng.choice([-1.0, 0.4, 0.7]))),
        fixed_template=chance(0.3),
        min_samples=[1, None, nsy * nsx // 2 + 1][rng.choice(3)],
    )
    dt = abs(np.diff(data["time"]).mean()) if "time" in data else 1.0
    if chance(0.3):
        options["max_velocity_change"] = tuple(rng.uniform(0.2, 2.0, 2) / dt)
    if chance(0.3):
        options["min_contrast"] = float(rng.choice([0.5, 2.0, 5.0]))
    if chance(0.2) and min(nsy, nsx) >= 3:
        options["min_peak_prominence"] = float(rng.choice([0.01, 0.2]))
    if chance(0.3):
        options["min_score_margin"] = float(rng.choice([0.02, 0.2]))
    if chance(0.7):
        options["search_radius"] = tuple(int(r) for r in rng.integers(1, 6, 2))
    else:
        options["search_velocity"] = tuple(rng.uniform(0.0, 3.0, 2) / dt)

    if chance(0.5):  # dense
        x0, y0 = vt.seed_grid(z.shape, spacing=int(rng.integers(1, 3)), margin=int(rng.integers(0, 8)))
    else:
        x0, y0 = rng.uniform(-3, nx + 2, (4, 30)), rng.uniform(-3, ny + 2, (4, 30))
        x0, y0 = (np.round(a) if chance(0.3) else a for a in (x0, y0))
    if chance(0.3):
        x0, y0 = x0 + rng.uniform(-0.5, 0.5), y0 + rng.uniform(-0.5, 0.5)
    t0 = rng.integers(-1, nt + 1, x0.shape) if chance(0.4) else int(rng.integers(0, nt))
    first_guess = tuple(rng.uniform(-2.5, 2.5, 2) / dt) if chance(0.4) else (0.0, 0.0)
    return z, x0, y0, t0, first_guess, data, options


@pytest.mark.parametrize("batch", range(BATCHES))
def test_same_as_reference(batch):
    agree = undecided = 0
    for number in range(batch * CASES, (batch + 1) * CASES):
        z, x0, y0, t0, first_guess, data, options = _random_case(number)
        res = vt.track(z, x0, y0, t0, first_guess=first_guess, diagnostics=number % 3 == 0, **data, **options)

        options.pop("nsteps")
        if "search_velocity" in options:
            time, step = data.get("time", np.arange(len(z))), options["step"]
            dt = [abs(time[t + step] - time[t]) if 0 <= t + step < len(z) else 0.0 for t in range(len(z))]
            options["radius"] = [[int(np.ceil(v * dt_)) + 1 for v in options["search_velocity"]] for dt_ in dt]
            options.pop("search_velocity")
        else:
            options["radius"] = options.pop("search_radius")
        some = np.random.default_rng(number).permutation(x0.size)[:60]
        try:
            a, u = check(res, Reference(z, **data, **options), x0, y0, t0, first_guess, some)
        except AssertionError as e:
            raise AssertionError(f"case {number}: {e}") from None
        agree += a
        undecided += u
    # Rounding errors may decide about a few steps, but if these were many, the test would show nothing.
    assert agree > 500 and undecided < 0.1 * agree


def test_random_cases_reach_every_status():
    seen = set()
    for number in range(BATCHES * CASES):
        z, x0, y0, t0, first_guess, data, options = _random_case(number)
        seen.update(np.unique(vt.track(z, x0, y0, t0, first_guess=first_guess, **data, **options).status))
    assert seen == set(vt.Status)

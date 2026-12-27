"""What `track()` is documented to do, for one step of one seed, in plain NumPy.

Slow, but simple and in double precision; it shares no code with the Fortran
core. `test_reference.py` compares the two.
"""

import numpy as np

import pyvttrac as vt

EPS = float(np.finfo(np.float32).eps)
S = vt.Status


def nearest(x):
    """Round half away from zero."""
    return int(np.copysign(np.floor(np.abs(x) + 0.5), x))


class Failed(Exception):
    """The step fails, with the status `args[0]`."""


class Reference:
    """The images, and the parameters of `track()`; `radius` is (iy, ix), or one such pair for each frame.

    After a step, `undecided` is not empty if two numbers that decide its outcome
    are so close that the library, which computes in single precision, may
    rightly come to another one. It names them.
    """

    def __init__(self, z, time=None, mask=None, missing_value=None, *, template, radius, step=1, method="xcor",
                 subgrid="paraboloid", min_score=(0.8, 0.7), max_velocity_change=None, min_contrast=None,
                 min_peak_prominence=None, min_score_margin=None, fixed_template=False, min_samples=None):
        z = np.asarray(z, dtype=np.float32).astype(np.float64)
        self.nt, self.ny, self.nx = z.shape
        self.missing = ~np.isfinite(z)
        if missing_value is not None:
            self.missing |= z == np.float64(np.float32(missing_value))
        self.z = np.where(self.missing, 0.0, z)
        self.time = np.arange(self.nt, dtype=float) if time is None else np.asarray(time, dtype=float)
        self.mask = None if mask is None or not np.any(mask) else np.asarray(mask, dtype=bool)
        self.nsy, self.nsx = template
        self.radius = np.broadcast_to(radius, (self.nt, 2))
        self.step, self.method, self.subgrid = step, method, subgrid
        self.min_score, self.max_velocity_change = min_score, max_velocity_change
        self.min_contrast, self.min_peak_prominence = min_contrast, min_peak_prominence
        self.min_score_margin, self.fixed_template = min_score_margin, fixed_template
        quarter = int(np.ceil(self.nsy * self.nsx / 4))
        self.min_samples = 3 if self.mask is None else max(quarter if min_samples is None else min_samples, 3)

    def less(self, a, b, tolerance, what):
        if abs(a - b) <= tolerance:
            self.undecided = what
        return a < b

    def step_from(self, t0, j, x, y, vx, vy, x_first, y_first):
        """Step number `j` of a seed that is at (x, y): its new x, y, vx, vy and score.

        (vx, vy) is the velocity of the step before, or the first guess if j = 0,
        and (x_first, y_first) where the seed started. Raises `Failed`.
        """
        self.undecided = ""
        frame = t0 + j * self.step
        if not 0 <= frame < self.nt:
            raise Failed(S.TID_START_OUT_OF_RANGE)
        if self.fixed_template:
            self.template, visible = self.read_template(t0, x_first, y_first)
        else:
            self.template, visible = self.read_template(frame, x, y)
        self.screen_template(self.template[visible], self.template, visible)
        if not 0 <= frame + self.step < self.nt:
            raise Failed(S.TID_END_OUT_OF_RANGE)

        dt = self.time[frame + self.step] - self.time[frame]
        xc, yc = x + vx * dt, y + vy * dt
        if not np.isfinite([xc, yc]).all():
            raise Failed(S.SCORE_COMPUTATION_FAILED)
        for a, v in ((xc, vx), (yc, vy)):
            self.less(abs(a - np.trunc(a)), 0.5, 1e-9 if v != 0 else -1, "center of the search")
        xc, yc = nearest(xc), nearest(yc)
        ry, rx = self.radius[frame]
        self.surface = self.score_windows(frame + self.step, visible, xc, yc, ry, rx)
        l, k, score, margin = self.find_peak(self.surface)
        x_new, y_new = xc - rx + k, yc - ry + l

        if self.min_score_margin and self.less(margin, self.min_score_margin, 2 * self.tolerance.max(), "margin"):
            raise Failed(S.SCORE_MARGIN_TOO_SMALL)
        if self.less(score, self.min_score[min(j, 1)], self.score_error, "score"):
            raise Failed(S.SCORE_BELOW_THRESHOLD)
        vx_new, vy_new = (x_new - x) / dt, (y_new - y) / dt
        if self.max_velocity_change is not None and j > 0:
            limit_y, limit_x = self.max_velocity_change
            too_large = [self.less(limit, abs(v - before), self.position_error / abs(dt), "velocity change")
                         for v, before, limit in ((vx_new, vx, limit_x), (vy_new, vy, limit_y))]
            if any(too_large):
                raise Failed(S.VELOCITY_CHANGE_TOO_LARGE)
        return x_new, y_new, vx_new, vy_new, score

    def read_template(self, frame, x, y):
        """A template centered at (x, y), by bilinear interpolation, and which of its pixels are visible."""
        if not np.isfinite([x, y]).all():
            raise Failed(S.TEMPLATE_READ_FAILED)
        xi, yi = nearest(x), nearest(y)
        dx, dy = x - xi, y - yi
        value, weight = np.zeros((2, self.nsy, self.nsx))
        for ky, wy in ((0, 1 - abs(dy)), (int(np.sign(dy)), abs(dy))):
            for kx, wx in ((0, 1 - abs(dx)), (int(np.sign(dx)), abs(dx))):
                if wx * wy == 0:
                    continue
                top, left = yi + ky - self.nsy // 2, xi + kx - self.nsx // 2
                if top < 0 or left < 0 or top + self.nsy > self.ny or left + self.nsx > self.nx:
                    raise Failed(S.TEMPLATE_READ_FAILED)
                at = np.s_[frame, top:top + self.nsy, left:left + self.nsx]
                if self.missing[at].any():
                    raise Failed(S.TEMPLATE_READ_FAILED)
                w = wx * wy * (np.ones(value.shape) if self.mask is None else ~self.mask[at])
                value += w * self.z[at]
                weight += w
        # At least half of the weight must be on visible pixels; only these count.
        visible = weight >= 0.5
        if ((np.abs(weight - 0.5) < 1e-6) & (weight != 0.5)).any():
            self.undecided = "visibility"
        return np.where(visible, value / np.where(visible, weight, 1.0), np.nan), visible

    def constant(self, lo, hi):
        """Is hi - lo only a rounding error? (For arrays; NaN counts as constant.)"""
        spread = (hi - lo) / np.maximum(4 * EPS * np.maximum(np.abs(lo), np.abs(hi)), 1e-300)
        if ((spread > 0.1) & (spread < 10)).any():
            self.undecided = "constant pixels"
        return ~(spread > 1)

    def screen_template(self, values, tmpl, visible):
        if values.size < self.min_samples:
            raise Failed(S.TEMPLATE_READ_FAILED)
        lo, hi = values.min(), values.max()
        rounding = 4 * EPS * max(abs(lo), abs(hi))
        if self.constant(np.array([lo]), np.array([hi])).any():
            raise Failed(S.LOW_CONTRAST)
        if self.min_contrast and self.less(hi - lo, self.min_contrast, rounding, "contrast"):
            raise Failed(S.LOW_CONTRAST)
        if self.min_peak_prominence:
            inner = np.zeros(tmpl.shape, dtype=bool)
            inner[1:-1, 1:-1] = True
            a, b = tmpl[visible & inner], tmpl[visible & ~inner]
            if a.size == 0 or b.size == 0:
                raise Failed(S.PEAK_NOT_INSIDE_TEMPLATE)
            margin = self.min_peak_prominence * (a.max() - a.min())
            peak = self.less(b.max() + margin, a.max(), rounding, "prominence")
            trough = self.less(a.min(), b.min() - margin, rounding, "prominence")
            if not (peak or trough):
                raise Failed(S.PEAK_NOT_INSIDE_TEMPLATE)

    def score_windows(self, frame, visible, xc, yc, ry, rx):
        """Scores of the windows centered at up to (rx, ry) from (xc, yc); NaN where there is none."""
        top, left = yc - ry - self.nsy // 2, xc - rx - self.nsx // 2
        height, width = self.nsy + 2 * ry, self.nsx + 2 * rx
        if top < 0 or left < 0 or top + height > self.ny or left + width > self.nx:
            raise Failed(S.SCORE_COMPUTATION_FAILED)
        at = np.s_[frame, top:top + height, left:left + width]
        if self.missing[at].any():
            raise Failed(S.SCORE_COMPUTATION_FAILED)
        windows = np.lib.stride_tricks.sliding_window_view
        shape = (self.nsy, self.nsx)
        y = windows(self.z[at], shape)
        v = np.broadcast_to(visible, y.shape)                # pixels visible in both
        if self.mask is not None:
            v = v & ~windows(self.mask[at], shape)
        x = np.broadcast_to(np.where(visible, self.template, 0.0), y.shape)
        n = v.sum(axis=(2, 3))
        if (n < self.min_samples).all():
            raise Failed(S.SCORE_COMPUTATION_FAILED)

        def total(a):
            return np.where(v, a, 0.0).sum(axis=(2, 3))

        def extent(a):
            return np.where(v, a, np.inf).min(axis=(2, 3)), np.where(v, a, -np.inf).max(axis=(2, 3))

        with np.errstate(all="ignore"):
            dx, dy = x - (total(x) / n)[..., None, None], y - (total(y) / n)[..., None, None]
            sxx, syy, sxy = total(dx * dx), total(dy * dy), total(dx * dy)
            scores = sxy / np.sqrt(sxx) / np.sqrt(syy) if self.method == "xcor" else sxy / sxx
            none = n < self.min_samples
            none |= self.constant(*extent(x))
            if self.method == "xcor":
                none |= self.constant(*extent(y))
            # Rounding errors of the pixels, relative to how much they vary.
            size_x, size_y = np.abs(self.template[visible]).max(), np.abs(self.z[at]).max()
            std_x, std_y = np.sqrt(sxx / n), np.sqrt(syy / n)
            if self.method == "xcor":
                self.tolerance = 3e-5 + 5 * EPS * (size_x / std_x + size_y / std_y)
            else:
                self.tolerance = ((3e-5 + 5 * EPS * size_x / std_x) * std_y + 5 * EPS * size_y) / std_x
        self.tolerance = np.where(none, 0.0, self.tolerance)
        return np.where(none, np.nan, scores)

    def find_peak(self, s):
        """Row and column of the peak, the highest score, and by how much it is above the highest one at the edge."""
        if np.isnan(s).all():
            raise Failed(S.PEAK_NOT_FOUND)
        ny, nx = s.shape
        l, k = max(zip(*np.nonzero(s == np.nanmax(s))), key=lambda at: (at[1], at[0]))
        c, tolerance = s[l, k], self.tolerance
        rival = s + tolerance >= c - tolerance[l, k]
        rival[l, k] = False
        if rival.any():
            self.undecided = "highest score"
        if l in (0, ny - 1) or k in (0, nx - 1):
            raise Failed(S.PEAK_NOT_FOUND)
        left, right, below, above = s[l, k - 1], s[l, k + 1], s[l - 1, k], s[l + 1, k]
        if np.isnan([left, right, below, above]).any():
            raise Failed(S.PEAK_NOT_FOUND)               # it may be higher still in that direction
        edge = np.concatenate([s[0], s[-1], s[:, 0], s[:, -1]])
        score, margin = c, np.inf if np.isnan(edge).all() else c - np.nanmax(edge)

        near = tolerance[l - 1:l + 2, k - 1:k + 2].max()
        self.score_error, self.position_error = tolerance[l, k], 0.0
        if self.subgrid is None:
            return l, k, score, margin
        if self.subgrid.startswith("gaussian"):
            if self.less(min(left, right, below, above), 0.0, near, "positive scores") or min(left, right, below, above) <= 0:
                raise Failed(S.PEAK_NOT_FOUND)
            near = near / min(left, right, below, above)
            c, left, right, below, above = np.log([c, left, right, below, above])
        curve_x, curve_y = 2 * c - left - right, 2 * c - below - above
        for curve in (curve_x, curve_y):
            if self.less(curve, 0.0, 4 * near, "curvature") or curve == 0:
                raise Failed(S.PEAK_NOT_FOUND)
        self.position_error = 1e-9 + 4 * near / min(curve_x, curve_y)
        apart = np.array([(above - below) / (2 * curve_y), (right - left) / (2 * curve_x)])
        y, x = self.vertex(s[l - 1:l + 2, k - 1:k + 2], near, apart)
        return l + y, k + x, score, margin

    def vertex(self, scores, near, apart):
        """The highest point of the paraboloid through the 3 * 3 scores around the best window, relative to
        this window; `apart`, which leaves out the corners, if there is none within a pixel."""
        if self.subgrid.endswith("5") or np.isnan(scores).any():
            return apart
        if self.subgrid.startswith("gaussian"):
            if self.less(scores.min(), 0.0, near * scores[1, 1], "positive corners") or scores.min() <= 0:
                return apart
            near = near * scores[1, 1] / scores.min()
            scores = np.log(scores)
        d = np.arange(-1, 2)
        slope = np.array([(d @ scores)[1], (scores @ d)[1]]) / 2                    # for y and x: central differences
        mixed = d @ scores @ d / 4
        hessian = np.array([[np.diff(scores[:, 1], 2)[0], mixed], [mixed, np.diff(scores[1], 2)[0]]])
        flattest = -np.linalg.eigvalsh(hessian)[1]                                   # curvature along the long axis of the peak
        if self.less(flattest, 0.0, 5 * near, "curvature of the paraboloid") or flattest == 0:
            return apart
        vertex = np.linalg.solve(hessian, -slope)
        error = 1e-9 + 8 * near / flattest * (1 + np.abs(vertex).max())
        if self.less(1.0, np.abs(vertex).max(), error, "distance of the vertex"):
            return apart
        self.position_error = error
        return vertex


def check(res, ref, x0, y0, t0, first_guess=(0.0, 0.0), seeds=None):
    """Compare every step in `res` with `ref`, starting each from where `res` got to.

    Returns the numbers of steps that agree, and of steps that are undecided.
    """
    x0, y0 = np.ravel(x0), np.ravel(y0)
    t0 = np.broadcast_to(np.ravel(t0), x0.shape)
    vy0, vx0 = (np.broadcast_to(np.ravel(g), x0.shape) for g in first_guess)
    n, nsteps = x0.size, res.vx.shape[0]
    x, y, vx, vy, score, t_index = (np.reshape(a, (-1, n)) for a in (res.x, res.y, res.vx, res.vy, res.score, res.t_index))
    status, count = np.ravel(res.status), np.ravel(res.count)
    templates = None if res.templates is None else np.reshape(res.templates, (*res.templates.shape[:3], n))
    surfaces = None if res.score_grids is None else np.reshape(res.score_grids, (*res.score_grids.shape[:3], n))
    assert ref.method == "ncov" or not (score > 1).any()
    agree = undecided = 0
    for m in range(n) if seeds is None else seeds:
        seed = f"seed {m} at ({x0[m]}, {y0[m]}) in frame {t0[m]}"
        done = nsteps if status[m] == S.OK else max(count[m] - 1, 0)      # steps completed
        assert np.isnan([a[done:, m] for a in (vx, vy, score)]).all(), seed
        assert np.isnan([a[done + 1:, m] for a in (x, y)]).all() and (t_index[done + 1:, m] == -1).all(), seed
        assert count[m] == (done + 1 if done else 0), seed
        for j in range(min(done + 1, nsteps)):
            before = (vx0[m], vy0[m]) if j == 0 else (vx[j - 1, m], vy[j - 1, m])
            ref.template = ref.surface = None
            try:
                expected = ref.step_from(int(t0[m]), j, x[j, m], y[j, m], *before, x[0, m], y[0, m])
                outcome = S.OK
            except Failed as e:
                outcome = e.args[0]
            found = S.OK if j < done else S(int(status[m]))
            if found == S.VELOCITY_CHANGE_TOO_LARGE and j == 0 and nsteps > 1:
                break          # found in the second step, which also discards the first
            where = f"{seed}, step {j}: {found!r}, expected {outcome!r}"
            if ref.undecided:
                undecided += 1
                break
            assert found == outcome, where
            if outcome == S.OK:
                got = [a[j + (a is x or a is y), m] for a in (x, y, vx, vy, score)]
                dt = abs(ref.time[int(t0[m]) + (j + 1) * ref.step] - ref.time[int(t0[m]) + j * ref.step])
                allowed = [ref.position_error] * 2 + [ref.position_error / dt + 1e-9] * 2 + [ref.score_error]
                assert (np.abs(np.subtract(got, expected)) <= allowed).all(), f"{where}\n{got}\n{expected}\n{allowed}"
                assert t_index[j + 1, m] == t0[m] + (j + 1) * ref.step, where
            if templates is not None and ref.template is not None and not ref.fixed_template and outcome not in (
                S.TEMPLATE_READ_FAILED, S.LOW_CONTRAST, S.PEAK_NOT_INSIDE_TEMPLATE):
                got, visible = templates[j, ..., m], ~np.isnan(ref.template)
                assert not np.isnan(got).any(), where
                size = np.abs(ref.template[visible]).max()
                np.testing.assert_allclose(got[visible], ref.template[visible], rtol=0, atol=4 * EPS * size, err_msg=where)
            if surfaces is not None and ref.surface is not None:
                got = surfaces[j, ..., m].copy()        # sized for the largest search radius
                ry, rx = (int(size) // 2 for size in got.shape)
                own = np.s_[ry - ref.surface.shape[0] // 2:ry + ref.surface.shape[0] // 2 + 1,
                            rx - ref.surface.shape[1] // 2:rx + ref.surface.shape[1] // 2 + 1]
                got, rest = got[own].copy(), got
                rest[own] = np.nan
                assert np.isnan(rest).all(), where
                np.testing.assert_array_equal(np.isnan(got), np.isnan(ref.surface), err_msg=where)
                assert (np.abs(got - ref.surface) <= ref.tolerance)[~np.isnan(got)].all(), where
            agree += 1
    return agree, undecided

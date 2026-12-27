from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Optional, Tuple, Union

import numpy as np

Pair = Tuple[float, float]

# How to find the peak between pixels. Those with a 5 leave out the scores at the four
# corners, i.e. the tilt of the peak, as versions before 3.0.0 and VTTrac.jl do.
SUBGRID = ("paraboloid", "gaussian", "paraboloid5", "gaussian5", None)


def _float_pair(value, name: str) -> Pair:
    if np.isscalar(value):
        return (float(value), float(value))
    try:
        a, b = value
    except (TypeError, ValueError) as e:
        raise ValueError(f"`{name}` must be a scalar or a 2-tuple") from e
    return (float(a), float(b))


def _whole_number(value, name: str) -> int:
    """`value` as an int. Rounding or truncating it would change what was asked for."""
    if value != int(value):
        raise ValueError(f"`{name}` must be a whole number (got {value!r})")
    return int(value)


def _int_pair(value, name: str) -> Tuple[int, int]:
    if np.isscalar(value):
        value = (value, value)
    try:
        a, b = value
    except (TypeError, ValueError) as e:
        raise ValueError(f"`{name}` must be a scalar or a 2-tuple") from e
    return (_whole_number(a, name), _whole_number(b, name))


@dataclass(frozen=True)
class TrackingConfig:
    """Reusable tracking parameters (everything `Tracker` bundles up-front).

    Data-specific arguments (z, x0/y0/t0, time, mask, first_guess,
    missing_value, grid, diagnostics) are passed per-call to `track()`
    instead -- see api.py.
    """

    template: Tuple[int, int]  # (ny, nx)
    search_velocity: Optional[Pair] = None  # (vy, vx), index units unless a Grid is used
    search_radius: Optional[Tuple[int, int]] = None  # (iy, ix), pixels
    nsteps: int = 2
    method: str = "xcor"
    subgrid: Optional[str] = "paraboloid"  # one of SUBGRID
    step: int = 1
    min_score: Union[float, Pair] = (0.8, 0.7)
    max_velocity_change: Optional[Pair] = None  # (dvy, dvx)
    min_contrast: Optional[float] = None
    min_peak_prominence: Optional[float] = None
    min_score_margin: Optional[float] = None
    fixed_template: bool = False
    min_samples: Optional[int] = None  # None: a quarter of the template's pixels
    workers: Optional[int] = None

    def __post_init__(self):
        object.__setattr__(self, "template", _int_pair(self.template, "template"))
        object.__setattr__(self, "min_score", _float_pair(self.min_score, "min_score"))
        for name in ("nsteps", "step"):
            object.__setattr__(self, name, _whole_number(getattr(self, name), name))
        if self.min_samples is not None:
            object.__setattr__(self, "min_samples", _whole_number(self.min_samples, "min_samples"))
        if self.search_velocity is not None:
            object.__setattr__(
                self, "search_velocity", _float_pair(self.search_velocity, "search_velocity")
            )
        if self.search_radius is not None:
            object.__setattr__(
                self, "search_radius", _int_pair(self.search_radius, "search_radius")
            )
        if self.max_velocity_change is not None:
            object.__setattr__(
                self, "max_velocity_change", _float_pair(self.max_velocity_change, "max_velocity_change")
            )

        nsy, nsx = self.template
        if nsy < 1 or nsx < 1:
            raise ValueError("`template` sizes must each be >= 1")
        if nsy * nsx < 3:
            raise ValueError("`template` must have at least 3 pixels: any 2 correlate perfectly")
        if self.min_peak_prominence is not None and (nsy < 3 or nsx < 3):
            raise ValueError(
                "`template` sizes must each be >= 3 when `min_peak_prominence` is set"
            )
        if self.min_score_margin is not None and self.min_score_margin < 0:
            raise ValueError("`min_score_margin` must be >= 0")
        if self.method not in ("xcor", "ncov"):
            raise ValueError('`method` must be "xcor" or "ncov"')
        if self.subgrid not in SUBGRID:
            raise ValueError(f"`subgrid` must be one of {', '.join(map(repr, SUBGRID))}")
        if (self.search_velocity is None) == (self.search_radius is None):
            raise ValueError(
                "exactly one of `search_velocity` or `search_radius` must be specified"
            )
        if self.search_radius is not None and min(self.search_radius) < 1:
            raise ValueError("`search_radius` components must each be >= 1")
        if self.step == 0:
            raise ValueError("`step` must not be 0")
        if self.nsteps < 1:
            raise ValueError("`nsteps` must be >= 1")
        if self.min_samples is not None and self.min_samples < 1:
            raise ValueError("`min_samples` must be >= 1")
        if self.max_velocity_change is not None:
            dvy, dvx = self.max_velocity_change
            if dvy <= 0 or dvx <= 0:
                raise ValueError("`max_velocity_change` components must be positive")

    @property
    def samples_needed(self) -> int:
        """How many visible pixels a score needs. Follows from `min_samples`."""
        nsy, nsx = self.template
        n = math.ceil(nsy * nsx / 4) if self.min_samples is None else self.min_samples
        return max(n, 3)  # any 2 correlate perfectly

    @property
    def use_subgrid(self) -> bool:
        return self.subgrid is not None

    @property
    def use_gaussian_subgrid(self) -> bool:
        return self.subgrid in ("gaussian", "gaussian5")

    @property
    def use_subgrid_corners(self) -> bool:
        return self.subgrid in ("paraboloid", "gaussian")

from __future__ import annotations

from dataclasses import dataclass
from typing import Optional

import numpy as np


@dataclass(frozen=True)
class Grid:
    """Physical-coordinate <-> index-coordinate mapping for `track(..., grid=...)`.

    Replaces v1's `set_grid_par` / `setup_eq_grid` / `trac_eq_grid` /
    `calc_ixyhw_from_v_eq_grid`. Conversion formulas match those v1 methods:
    - index = (phys - origin) / spacing
    - index velocity = phys velocity / (spacing * unit_factor)

    `dx`/`dy` are signed and kept as given (only zero is rejected): a
    descending coordinate axis (e.g. latitude/`y` in many satellite products)
    legitimately has a negative spacing, and `to_index_*`/`to_phys_*`/
    `velocity_to_index_*`/`velocity_to_phys_*` round-trip correctly for
    either sign. Callers that need a magnitude (e.g. a search-radius pixel
    count) must take `abs()` themselves.

    `x_units`/`y_units`/`velocity_units` are plain metadata (e.g. `"m"`,
    `"degrees_east"`, `"m s-1"`): they never affect any conversion here, and
    are not validated. `TrackResult.to_xarray()` uses them, when present, as
    the default `units` attribute for `x`/`y`/`vx`/`vy`.
    """

    x0: float
    y0: float
    dx: float
    dy: float
    unit_factor: float = 1.0
    x_units: Optional[str] = None
    y_units: Optional[str] = None
    velocity_units: Optional[str] = None

    def __post_init__(self):
        if self.dx == 0 or self.dy == 0:
            raise ValueError("Grid.dx and Grid.dy must be non-zero")
        if self.unit_factor == 0:
            raise ValueError("Grid.unit_factor must be non-zero")
        if not np.isfinite([self.x0, self.y0, self.dx, self.dy, self.unit_factor]).all():
            raise ValueError("Grid.x0, .y0, .dx, .dy and .unit_factor must be finite")

    def to_index_x(self, x_phys):
        return (np.asarray(x_phys, dtype=np.float64) - self.x0) / self.dx

    def to_index_y(self, y_phys):
        return (np.asarray(y_phys, dtype=np.float64) - self.y0) / self.dy

    def to_phys_x(self, x_index):
        return np.asarray(x_index, dtype=np.float64) * self.dx + self.x0

    def to_phys_y(self, y_index):
        return np.asarray(y_index, dtype=np.float64) * self.dy + self.y0

    def velocity_to_index_x(self, vx_phys):
        return np.asarray(vx_phys, dtype=np.float64) / (self.dx * self.unit_factor)

    def velocity_to_index_y(self, vy_phys):
        return np.asarray(vy_phys, dtype=np.float64) / (self.dy * self.unit_factor)

    def velocity_to_phys_x(self, vx_index):
        return np.asarray(vx_index, dtype=np.float64) * self.dx * self.unit_factor

    def velocity_to_phys_y(self, vy_index):
        return np.asarray(vy_index, dtype=np.float64) * self.dy * self.unit_factor

    @staticmethod
    def from_coords(
        x_coord,
        y_coord,
        *,
        x_units: Optional[str] = None,
        y_units: Optional[str] = None,
        velocity_units: Optional[str] = None,
    ) -> "Grid":
        """Infer a Grid from 1-D, equally-spaced coordinate arrays (used by `grid="auto"`)."""
        x_coord = np.asarray(x_coord, dtype=np.float64)
        y_coord = np.asarray(y_coord, dtype=np.float64)
        dx = _uniform_step(x_coord, "x")
        dy = _uniform_step(y_coord, "y")
        return Grid(
            x0=float(x_coord[0]),
            y0=float(y_coord[0]),
            dx=dx,
            dy=dy,
            x_units=x_units,
            y_units=y_units,
            velocity_units=velocity_units,
        )


def _uniform_step(coord: np.ndarray, axis_name: str) -> float:
    if coord.size < 2:
        raise ValueError(f"{axis_name} coordinate must have at least 2 points to infer a Grid")
    # From end to end: the difference of two neighbors can be off by the rounding
    # of the coordinates (often float32), which adds up over the whole axis.
    step = (coord[-1] - coord[0]) / (coord.size - 1)
    deviation = np.abs(coord - (coord[0] + step * np.arange(coord.size)))
    if step == 0 or not (deviation <= 0.01 * abs(step)).all():  # also if any is NaN
        raise ValueError(
            f"{axis_name} coordinate is not equally spaced; pass an explicit `Grid` "
            'instead of grid="auto" (non-equally-spaced grids are outside the algorithm\'s scope)'
        )
    return float(step)

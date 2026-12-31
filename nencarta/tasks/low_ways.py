"""
Move the stretches of stream drawn through high ground onto the low ground beside them.

Relocation (see stream_relocation) judges a reach as a whole: a line on its river but where it cuts a corner of the
canyon, or is drawn a cell or two up its wall, stays, and the burn cuts it tens of metres deep into the wall. Where
the DEM dams the river, relocation can't judge the line at all: the DEM is burned through along it first, so its flow
path is the line. Its rules can't be loosened to catch these without moving streams that are where they should be on
flat ground.

So this comes after it, and looks only at the stretches the burn would cut deep. Water only falls, so a line is cut
down to the lowest ground upstream of it: little on a floodplain, but deep up the wall of a canyon, and there the
canyon's floor is beside the line. The stretch takes the lowest way along it, from where the line leaves low ground to
where it comes back, and goes no lower than there, as water can't climb back out. Where there is none, as where the
DEM has the floor itself too high, the line stays. So does a line on the land cover's water, unless the way is on it
as much: it is on its river, whatever the DEM has there.
"""
from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass

import geopandas as gpd
import numpy as np
import pandas as pd
import shapely
from scipy import ndimage
from scipy.spatial import cKDTree

from nencarta.logger import LOG
from nencarta.tasks.channel_detection import within_distance
from nencarta.tasks.main_channels import _least_cost_way
from nencarta.tasks.stream_conflation import (
    FlowNetwork,
    cell_sizes_m,
    prepare_source_network,
)
from nencarta.tasks.stream_relocation import WHOLE_LINE_COLUMN, _climbs, drawn_as


@dataclass
class LowWaySettings:
    """When a stretch of stream is moved onto lower ground. All in metres, so they mean the same on any DEM."""
    # A stretch is looked at where the burn would cut it deep_m or more deep, more than a DEM's errors on a
    # floodplain, for deep_run_m or more: a line that clips a cell of a bluff is on its river, and is left as it is.
    # It runs on either way to where the line is back on its river, cut ground_m or less, or else to where it is cut
    # least within search_m along it: one bump would move a river cut a few metres all along for kilometres
    deep_m: float = 20.0
    deep_run_m: float = 50.0
    ground_m: float = 3.0
    # Its lowest way is looked for within search_m of it, each metre along the way costing one, and one more for each
    # metre it would be cut, or is below where it comes back to the line: the line from there on would be cut that more.
    # It is taken where that cuts away max_cut of what the line would, or less, both in all and for each metre: below a
    # pit all of a river is cut deep, and a way across its meanders cuts less only as it is shorter
    search_m: float = 500.0
    max_cut: float = 0.5
    # A way that strays more than near_m from the line is another channel, not the one the line clips the bank of. It is
    # taken only where the line runs deep_m or more above it, the median of where they are that far apart: up the
    # canyon's wall all along, not over a hump the DEM has on the river the line is on
    near_m: float = 45.0
    water_class: int = 80  # in the land cover (ESA WorldCover's)


def take_low_ways(
        source_gdf: gpd.GeoDataFrame,
        dem: np.ndarray,
        geotransform: tuple,
        projection: str,
        id_col: str,
        ds_col: str,
        valid_mask: np.ndarray | None = None,
        settings: LowWaySettings | None = None,
        land: np.ndarray | Callable[[], np.ndarray | None] | None = None,
        burn_gap_m: float = np.inf,
) -> tuple[gpd.GeoDataFrame, list]:
    """
    ``source_gdf`` with its stretches drawn through high ground moved onto the lowest way beside them (see the module),
    and the ids of the reaches redrawn. ``dem`` is the DEM before burning, in ``source_gdf``'s CRS. ``land`` is ESA
    WorldCover on its grid, or a function that reads it, called only if there is a lower way. A stretch keeps its ends,
    and stays off the lines of the other reaches. Where the vertices of a line WHOLE_LINE_COLUMN doesn't mark are more
    than ``burn_gap_m`` apart, the burn doesn't cut between them (see move_streams._line_cells), and the line isn't
    moved there.
    """
    s = settings or LowWaySettings()
    if source_gdf.empty:
        return source_gdf, []

    z = np.asarray(dem)
    valid = np.isfinite(z) if valid_mask is None else np.asarray(valid_mask, np.bool_) & np.isfinite(z)
    source = prepare_source_network(source_gdf, id_col, ds_col, None, None,
                                    FlowNetwork.without_flow(z.shape, geotransform, projection, valid))
    if source.ids.size == 0:
        return source_gdf, []

    dx_by_row, dy = cell_sizes_m(geotransform, projection, z.shape[0])
    gap_m = np.full(source.ids.size, np.inf)
    if WHOLE_LINE_COLUMN in source_gdf:
        whole = source_gdf.loc[source_gdf[WHOLE_LINE_COLUMN].fillna(False).astype(bool), id_col]
        gap_m[~np.isin(source.ids, pd.to_numeric(whole, errors="coerce"))] = burn_gap_m
    ways = _LowWays(source, z, valid, geotransform, float(np.median(dx_by_row)), dy, s, land, gap_m)
    ways.run()
    if not ways.moved:
        return source_gdf, []

    out = source_gdf.copy()
    position = {int(i): x for x, i in enumerate(source.ids)}
    geometry = out.geometry.to_numpy().copy()
    for row, rid in enumerate(pd.to_numeric(out[id_col], errors="coerce").to_numpy()):
        x = position.get(int(rid)) if np.isfinite(rid) else None
        if x in ways.moved:
            geometry[row] = drawn_as(ways.drawn(x), geometry[row], source.geometry[x])

    out[out.geometry.name] = geometry
    moved = sorted(source.ids[list(ways.moved)].tolist())
    LOG.info(f"{len(moved)} reaches moved off high ground the burn would cut them {s.deep_m:g} m or more deep into: "
             f"{moved}.")
    return out, moved


class _LowWays:
    """
    take_low_ways' work, on lines in metres across the grid (x = column * dx, y = row * dy). ``lines`` has a point
    in each cell a reach's line goes through, ``heights`` its ground (NaN where the burn doesn't cut), and
    ``vertices`` where on the map it is, if it is a vertex of the line (else NaN, and it isn't drawn).
    """

    def __init__(self, source, z, valid, geotransform, dx, dy, settings, land, gap_m):
        self.source, self.z, self.valid, self.settings = source, z, valid, settings
        self.gt, self.dx, self.dy = geotransform, dx, dy
        self._land = land
        self.lines, self.vertices, self.heights = [], [], []
        for x in range(source.ids.size):
            points, vertices, cut = self._line(x, gap_m[x])
            self.lines.append(points)
            self.vertices.append(vertices)
            self.heights.append(np.where(cut, self._ground(points), np.nan))

        joined = source.ds >= 0
        joined[source.ds[source.ds >= 0]] = True
        for x in np.flatnonzero(~joined):  # the network can't say which way one runs that is joined to no other
            if _climbs(self.heights[x]):
                for each in (self.lines, self.vertices, self.heights):
                    each[x] = each[x][::-1]
                source.geometry[x] = shapely.reverse(source.geometry[x])

        self.moved = set()

    def to_map(self, mxy: np.ndarray) -> np.ndarray:
        return np.column_stack((self.gt[0] + mxy[:, 0] / self.dx * self.gt[1],
                                self.gt[3] + mxy[:, 1] / self.dy * self.gt[5]))

    def drawn(self, x: int) -> np.ndarray:
        """Reach x's line on the map, with the vertices it had wherever it wasn't moved."""
        return self.vertices[x][np.isfinite(self.vertices[x][:, 0])]

    def _line(self, x: int, gap_m: float) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Reach x's vertices and the middles of the cells the burn fills between them (see move_streams._line_cells):
        in metres, on the map, and whether the burn cuts them, those between vertices up to ``gap_m`` apart. A diagonal
        step from cell to cell has none between: the cells beside it can be far higher, and aren't cut."""
        xy = shapely.get_coordinates(self.source.geometry[x])
        mxy = np.column_stack(((xy[:, 0] - self.gt[0]) / self.gt[1] * self.dx,
                               (xy[:, 1] - self.gt[3]) / self.gt[5] * self.dy))
        cells = np.floor(mxy / (self.dx, self.dy))
        step = np.diff(cells, axis=0)
        steps = np.abs(step).max(axis=1).astype(np.int64)
        between = np.maximum(steps - 1, 0)
        above = np.repeat(np.arange(steps.size), between)
        k = np.arange(above.size) - np.repeat(np.cumsum(between) - between, between) + 1
        share = k / steps[above]
        filled = (np.floor(cells[above] + step[above] * share[:, None] + 0.5) + 0.5) * (self.dx, self.dy)
        cut = (np.abs(step) * (self.dx, self.dy)).max(axis=1)[above] <= gap_m
        order = np.argsort(np.concatenate((np.arange(len(xy)), above + share)), kind="stable")
        return (np.vstack((mxy, filled))[order], np.vstack((xy, np.full(filled.shape, np.nan)))[order],
                np.concatenate((np.ones(len(xy), bool), cut))[order])

    def _rows_cols(self, mxy: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """The row and column under each point (0 off the DEM), and whether it is on the DEM."""
        rows, cols = np.floor(mxy[:, 1] / self.dy).astype(np.int64), np.floor(mxy[:, 0] / self.dx).astype(np.int64)
        on = (rows >= 0) & (rows < self.z.shape[0]) & (cols >= 0) & (cols < self.z.shape[1])
        rows, cols = np.where(on, rows, 0), np.where(on, cols, 0)
        return rows, cols, on & self.valid[rows, cols]

    def _ground(self, mxy: np.ndarray) -> np.ndarray:
        """The DEM's height under each point, NaN off it."""
        rows, cols, on = self._rows_cols(mxy)
        return np.where(on, self.z[rows, cols], np.nan).astype(np.float64)

    def run(self) -> None:
        source = self.source
        # Whose line each cell is under, counted from 1
        self.owner = np.zeros(self.z.shape, np.int32)
        for x, line in enumerate(self.lines):
            self._own(x, line)

        # From the top of the network down, as each reach is cut at least as low as those flowing into it
        waiting = np.bincount(source.ds[source.ds >= 0], minlength=source.ids.size)
        ready = np.flatnonzero(waiting == 0).tolist()
        above = np.full(source.ids.size, np.inf)
        while ready:
            x = ready.pop()
            level = self._level(x, above[x])
            for a, b in self._deep_stretches(x, level):
                way = self._low_way(x, a, b, level)
                if way is not None:
                    self._take(x, a, b, way)

            d = int(source.ds[x])
            if d >= 0:
                above[d] = min(above[d], self._level(x, above[x])[-1])
                waiting[d] -= 1
                if waiting[d] == 0:
                    ready.append(d)

    def _take(self, x: int, a: int, b: int, way: np.ndarray) -> None:
        """Redraw reach x's line down ``way`` between its points a and b."""
        for end in (a, b):
            if np.isnan(self.vertices[x][end, 0]):
                self.vertices[x][end] = self.to_map(self.lines[x][[end]])[0]
        for each, new in ((self.lines, way), (self.vertices, self.to_map(way)), (self.heights, self._ground(way))):
            each[x] = np.concatenate((each[x][:a + 1], new, each[x][b:]))

        self._own(x, way)
        self.moved.add(x)

    def _own(self, x: int, line: np.ndarray) -> None:
        rows, cols, on = self._rows_cols(line)
        self.owner[rows[on], cols[on]] = x + 1

    def _level(self, x: int, above: float) -> np.ndarray:
        """How low the burn cuts reach x's line at each point: to the lowest ground on it so far, and ``above`` it."""
        return np.fmin.accumulate(np.fmin(self.heights[x], above))

    def _deep_stretches(self, x: int, level: np.ndarray) -> list:
        """The first and last points of the stretches of reach x's line cut deep, from the last up, so that moving one
        leaves the others' points where they are."""
        s = self.settings
        line = self.lines[x]
        cut = self.heights[x] - level  # NaN off the DEM and where the burn doesn't cut, and no stretch crosses that
        deep = np.flatnonzero(cut >= s.deep_m)
        if deep.size == 0:
            return []

        along = np.concatenate(([0.0], np.cumsum(np.hypot(*np.diff(line, axis=0).T))))
        on_ground = ~(cut > s.ground_m)
        # Deep points are of one stretch unless the line is back on the ground between them, or for search_m not deep
        grounds = np.cumsum(on_ground)
        apart = (np.diff(grounds[deep]) > 0) | (np.diff(along[deep]) > s.search_m)
        stretches = []
        for first, last in zip(deep[np.concatenate(([True], apart))], deep[np.concatenate((apart, [True]))]):
            above = np.arange(stretches[-1][1] if stretches else 0, first + 1)
            above = above[along[above] >= along[first] - s.search_m]
            below = np.flatnonzero((along >= along[last]) & (along <= along[last] + s.search_m))
            a = above[on_ground[above]][-1] if on_ground[above].any() else above[::-1][np.argmin(cut[above[::-1]])]
            b = below[on_ground[below]][0] if on_ground[below].any() else below[np.argmin(cut[below])]
            both = (cut[first:last] >= s.deep_m) & (cut[first + 1:last + 1] >= s.deep_m)
            run = np.diff(along[first:last + 1])[both].sum()
            if run >= s.deep_run_m and np.isfinite(cut[a:b + 1]).all():
                stretches.append((int(a), int(b)))

        return stretches[::-1]

    def _water_in(self, window: tuple[slice, slice]) -> np.ndarray | None:
        """Where the land cover, read the first time it's asked for, has water; None without it or on another grid."""
        if callable(self._land):
            self._land = self._land()
        if self._land is not None and np.shape(self._land) != self.z.shape:
            self._land = None
        return None if self._land is None else self._land[window] == self.settings.water_class

    def _low_way(self, x: int, a: int, b: int, level: np.ndarray) -> np.ndarray | None:
        """The lowest way beside reach x's line between its points a and b (see LowWaySettings), without its ends, or
        None where it isn't low enough."""
        s = self.settings
        line, level = self.lines[x][a:b + 1], level[a:b + 1]
        rows, cols, _ = self._rows_cols(line)
        pad = int(np.ceil(s.search_m / min(self.dx, self.dy))) + 1
        r0, c0 = max(int(rows.min()) - pad, 0), max(int(cols.min()) - pad, 0)
        window = np.s_[r0:int(rows.max()) + pad + 1, c0:int(cols.max()) + pad + 1]
        rows, cols = rows - r0, cols - c0
        z = self.z[window].astype(np.float64)
        on_line = np.zeros(z.shape, bool)
        on_line[rows, cols] = True
        # Each cell would be cut as low as the line is beside it. Where it is lower than where the line goes on, the
        # line below would be cut that much more
        beside = np.full(z.shape, np.inf)
        np.minimum.at(beside, (rows, cols), level)
        nearest = ndimage.distance_transform_edt(~on_line, sampling=(self.dy, self.dx), return_distances=False,
                                                 return_indices=True)
        cut = np.maximum(z - beside[tuple(nearest)], 0.0) + np.maximum(level[-1] - z, 0.0)
        others = (self.owner[window] > 0) & (self.owner[window] != x + 1) & ~on_line
        cost = np.where(self.valid[window] & ~others & within_distance(on_line, (self.dy, self.dx), s.search_m),
                        1.0 + cut, np.inf)
        ncols = z.shape[1]
        way = _least_cost_way(cost, int(rows[0]) * ncols + int(cols[0]), int(rows[-1]) * ncols + int(cols[-1]), self.dx,
                              self.dy)
        if way.size < 2:
            return None

        way_rows, way_cols = np.divmod(way, ncols)
        centres = np.column_stack(((way_cols + c0 + 0.5) * self.dx, (way_rows + r0 + 0.5) * self.dy))

        def cut_away(points, depth):  # the area of the cut's long section, in m2, and its length
            steps = np.hypot(*np.diff(points, axis=0).T)
            return float((steps * (depth[1:] + depth[:-1]) / 2).sum()), float(steps.sum())

        way_cut, way_m = cut_away(centres, cut[way_rows, way_cols])
        line_cut, line_m = cut_away(line, cut[rows, cols])
        if way_cut > s.max_cut * line_cut * min(1.0, way_m / line_m):
            return None

        aside = cKDTree(line).query(centres)[0].max()
        gap, nearest = cKDTree(centres).query(line)
        apart = gap > s.near_m
        if max(aside, gap.max()) > s.near_m:
            above = z[rows, cols] - z[way_rows, way_cols][nearest]
            if not apart.any() or np.median(above[apart]) < s.deep_m:
                return None

        water = self._water_in(window)
        if water is not None and water[rows, cols].mean() > water[way_rows, way_cols].mean():
            return None

        return centres[1:-1]

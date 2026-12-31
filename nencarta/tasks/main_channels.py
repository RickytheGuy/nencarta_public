"""
Move the big rivers a source network draws down a side channel into the main one beside it.

Relocation (see stream_relocation) puts a line on the channel nearest it, which needn't be the river's: GEOGLOWS sends
the Mississippi down a chute 120 m wide above the mouth of the Arkansas, and the St. Lawrence down a power canal and the
river it ends in. The DEM's flow directions can't tell which channel is the main one, its water being level across both,
but how wide its flat water is can: a river draining as much as those has a channel several hundred metres wide.

How wide is asked in turn: first the least a big river's water should be, then twice and four times that, as a side
channel can be that wide too. The
river goes on in the widest channel there is a way down. A river is moved only as far as its water is too narrow, so
one whose main channel comes back to it only beyond that stays.
"""
from __future__ import annotations

import heapq
import itertools
from collections.abc import Callable
from dataclasses import dataclass

import geopandas as gpd
import numpy as np
import pandas as pd
import shapely
from numba import njit
from scipy import ndimage
from scipy.spatial import cKDTree

from nencarta.logger import LOG
from nencarta.tasks.channel_detection import (
    ChannelSettings,
    flat_cells,
    height_step,
    within_distance,
)
from nencarta.tasks.stream_conflation import (
    FlowNetwork,
    cell_sizes_m,
    prepare_source_network,
)
from nencarta.tasks.stream_relocation import WHOLE_LINE_COLUMN, drawn_as


@dataclass
class MainChannelSettings:
    """When a big river is on a side channel, and what its main channel is. Distances are in metres."""
    # A main channel is flat water at least a share of the river's expected width across, width_per_sqrt_km2 metres per
    # square root of its drainage area in km2 (see channel_detection): the first of shares, and then each of the others,
    # where a wider channel yet runs beside the one the river is on. Only rivers for which the first is min_cells cells
    # or more are looked at: the two channels of a narrower one can't be told apart by their widths. In cells, not
    # metres, as what the DEM can show goes by its cells. A fifth: the DEM's water is narrower than the river, and rivers
    # narrow
    shares: tuple[float, ...] = (0.2, 0.4, 0.8)
    width_per_sqrt_km2: float = 1.1
    min_cells: float = 3.0
    # The river is on a side channel where it is off such water for min_side_m or more, and gets min_widths_apart times
    # that width or more away from the way down the main channel. Shorter or nearer, it passes an island or a bar
    min_side_m: float = 2500.0
    min_widths_apart: float = 2.0
    # The way down the main channel is looked for within search_m of the river, or as far as the stretch's ends are
    # apart, if that is no more than max_window_cells cells (60 km across, 30 m cells): what the search has the memory
    # and time for, whatever the cells' size. It is at least min_on of it on water that wide, crosses no more than
    # max_ground_m of ground (a dam across the river, as wide as a 30 m DEM shows it), and is no longer than max_length
    # times the river's own. Its water is no higher than where it leaves the river nor lower than where it comes back,
    # give or take channel_detection's flat_rise_m
    search_m: float = 2500.0
    max_window_cells: int = 4_000_000
    min_on: float = 0.8
    max_ground_m: float = 400.0
    max_length: float = 3.0
    # Where a reach comes onto the line of the next this far or more below its start, the river goes on from there
    junction_m: float = 150.0


def take_main_channels(
        source_gdf: gpd.GeoDataFrame,
        dem: np.ndarray,
        geotransform: tuple,
        projection: str,
        id_col: str,
        ds_col: str,
        area_col: str,
        valid_mask: np.ndarray | None = None,
        settings: MainChannelSettings | None = None,
        network: Callable[[], gpd.GeoDataFrame | None] | None = None,
) -> tuple[gpd.GeoDataFrame, list]:
    """
    ``source_gdf`` with its big rivers moved out of side channels into the main one, and the ids of the reaches redrawn.

    Where a river parts round an island or a bend it has cut off, or is dammed beside a canal, a source network can take
    either way, and relocation keeps it there: a side channel is a channel. The DEM's flat water says which is the
    main one. Each big river is followed down its largest reaches. Where it leaves water as wide as it should be
    for longer than it takes to pass an island, the way back to that water that keeps to its middle is looked for, and
    the river takes it if it is there (see MainChannelSettings). A river with no wider water beside it, as in a canyon,
    stays where it is, however narrow.

    The reaches along the side channel share the new way by their lengths, but for the last, which starts where the two
    channels meet if most of it is below there. The reaches that flowed into the river along the side channel run on down
    it to there, and flow into the reach that starts there. One stays as it is where the side channel is a reach left out
    of ``source_gdf``: its line isn't relocated, and can run up a hillside.

    ``dem`` is in ``source_gdf``'s CRS, and ``area_col`` is the drainage area (km2) at each reach's outlet. ``network``
    reads the whole network, with the reaches left out of ``source_gdf``: a river is followed through them, as it may
    leave the main channel in one (those in pieces are left out, as the St. Lawrence above that canal is), but they
    aren't redrawn. It is called only if there is a big river.
    """
    s = settings or MainChannelSettings()
    if source_gdf.empty:
        return source_gdf, []

    dx_by_row, dy = cell_sizes_m(geotransform, projection, dem.shape[0])
    dx = float(np.median(dx_by_row))
    narrowest = s.min_cells * float(np.sqrt(dx * dy))
    largest = max(pd.to_numeric(source_gdf[area_col], errors="coerce").max(), 0.0)
    if not s.shares[0] * s.width_per_sqrt_km2 * np.sqrt(largest) >= narrowest:
        return source_gdf, []

    z = np.asarray(dem)
    valid = np.isfinite(z) if valid_mask is None else np.asarray(valid_mask, np.bool_) & np.isfinite(z)
    water = ChannelSettings()
    if height_step(z, valid) > water.max_flat_step_m:  # most of its land is flat too
        return source_gdf, []

    flow = FlowNetwork.without_flow(z.shape, geotransform, projection, valid)
    whole = network() if network is not None else None
    if whole is None:
        whole = source_gdf
    else:
        lines = dict(zip(source_gdf[id_col], source_gdf.geometry))
        whole = whole.set_geometry([lines.get(i, line) for i, line in zip(whole[id_col], whole.geometry)],
                                   crs=source_gdf.crs)

    source = prepare_source_network(whole, id_col, ds_col, None, area_col, flow)
    kept = np.isin(source.ids, pd.to_numeric(source_gdf[id_col], errors="coerce"))
    rivers = _BigRivers(source, kept, z, valid, flat_cells(z, valid, water.flat_min_cells), geotransform, dx, dy, s,
                        water.flat_rise_m)
    rivers.run(narrowest)
    moved, carried_on = (sorted(source.ids[[x for x in xs if kept[x]]].tolist())
                         for xs in (rivers.moved, rivers.redrawn - rivers.moved))
    if not moved and not carried_on:
        return source_gdf, []

    out = source_gdf.copy()
    position = {int(i): x for x, i in enumerate(source.ids)}
    geometry = out.geometry.to_numpy().copy()
    whole_line = out[WHOLE_LINE_COLUMN].to_numpy().copy() if WHOLE_LINE_COLUMN in out else None
    for row, rid in enumerate(pd.to_numeric(out[id_col], errors="coerce").to_numpy()):
        x = position.get(int(rid)) if np.isfinite(rid) else None
        if x not in rivers.redrawn:
            continue

        geometry[row] = drawn_as(rivers.to_map(rivers.lines[x]), geometry[row], source.geometry[x])
        if whole_line is not None and x in rivers.moved:  # onto water
            whole_line[row] = True

    out[out.geometry.name] = geometry
    if whole_line is not None:
        out[WHOLE_LINE_COLUMN] = whole_line

    for x, d in rivers.into.items():
        out.loc[out[id_col] == source.ids[x], ds_col] = source.ids[d] if kept[d] else -1

    LOG.info(f"{len(moved)} reaches of big rivers moved out of side channels into the main one: {moved}. "
             f"{len(carried_on)} flowing into them carried on down the side channel: {carried_on}.")
    return out, moved + carried_on


class _BigRivers:
    """take_main_channels' work, on lines in metres across the grid (x = column * dx, y = row * dy)."""

    def __init__(self, source, kept, z, valid, flat, geotransform, dx, dy, settings, level_m):
        self.source, self.z, self.valid, self.flat, self.settings = source, z, valid, flat, settings
        self.kept = kept  # whether each reach is in the network being moved, not only read to follow the rivers
        self.gt, self.dx, self.dy, self.R = geotransform, dx, dy, float(np.sqrt(dx * dy))
        self.level_m = level_m
        self.width = settings.width_per_sqrt_km2 * np.sqrt(np.maximum(source.area, 0.0))  # each reach's expected width
        self.wide = settings.shares[0] * self.width  # and how wide its main channel is at least
        self.lines, self.on_wide = {}, {}
        self.redrawn, self.moved, self.into = set(), set(), {}  # into: the reach each carried on one now flows into

    def to_map(self, mxy: np.ndarray) -> np.ndarray:
        return np.column_stack((self.gt[0] + mxy[:, 0] / self.dx * self.gt[1],
                                self.gt[3] + mxy[:, 1] / self.dy * self.gt[5]))

    def _line(self, x: int) -> np.ndarray:
        """Reach x's line as it is now, with vertices at most a cell apart."""
        if x not in self.lines:
            xy = shapely.get_coordinates(self.source.geometry[x])
            mxy = np.column_stack(((xy[:, 0] - self.gt[0]) / self.gt[1] * self.dx,
                                   (xy[:, 1] - self.gt[3]) / self.gt[5] * self.dy))
            self.lines[x] = shapely.get_coordinates(shapely.segmentize(shapely.LineString(mxy), self.R))

        return self.lines[x]

    def _rows_cols(self, mxy: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """The row and column under each point (0 off the DEM), and whether it is on the DEM."""
        rows, cols = np.floor(mxy[:, 1] / self.dy).astype(np.int64), np.floor(mxy[:, 0] / self.dx).astype(np.int64)
        on = (rows >= 0) & (rows < self.z.shape[0]) & (cols >= 0) & (cols < self.z.shape[1])
        rows, cols = np.where(on, rows, 0), np.where(on, cols, 0)
        return rows, cols, on & self.valid[rows, cols]

    def _window(self, rows: np.ndarray, cols: np.ndarray, pad_m: float) -> tuple[slice, slice]:
        pad = int(np.ceil(pad_m / self.R)) + 1
        return (slice(max(int(rows.min()) - pad, 0), int(rows.max()) + pad + 1),
                slice(max(int(cols.min()) - pad, 0), int(cols.max()) + pad + 1))

    def _wide_water(self, window: tuple[slice, slice], width: float) -> np.ndarray:
        """The flat water in ``window`` at least ``width`` across: covered by discs that wide that fit in it. Off the
        window counts as land."""
        flat = np.pad(self.flat[window], 1)
        middle = ~within_distance(~flat, (self.dy, self.dx), width / 2)
        if not middle.any():
            return middle[1:-1, 1:-1]

        return (flat & within_distance(middle, (self.dy, self.dx), width / 2))[1:-1, 1:-1]

    def _on_wide_water(self, x: int, width: float) -> np.ndarray:
        """Whether each point of reach x's line is on water ``width`` across."""
        if (x, width) not in self.on_wide:
            rows, cols, on = self._rows_cols(self._line(x))
            wide = np.zeros(rows.size, bool)
            if on.any():
                window = self._window(rows[on], cols[on], width)
                wide[on] = self._wide_water(window, width)[rows[on] - window[0].start, cols[on] - window[1].start]
            self.on_wide[x, width] = wide

        return self.on_wide[x, width]

    def run(self, narrowest: float) -> None:
        """Move the rivers whose main channel is at least ``narrowest`` wide, the largest first: those that flowed into a
        river's side channel are carried on down it, and can be big rivers off their own main channel there."""
        source, big = self.source, self.wide >= narrowest
        self.upstream = [[] for _ in range(source.ids.size)]
        for x in np.flatnonzero(source.ds >= 0):
            self.upstream[source.ds[x]].append(int(x))

        main = [max(ups, key=lambda u: source.area[u]) if ups else -1 for ups in self.upstream]
        rivers = []
        for top in np.flatnonzero(big):
            if main[top] >= 0 and big[main[top]]:
                continue

            river = [int(top)]
            while source.ds[river[-1]] >= 0 and main[source.ds[river[-1]]] == river[-1]:
                river.append(int(source.ds[river[-1]]))
            rivers.append(river)

        for share in self.settings.shares:
            self.wide = share * self.width
            for river in sorted(rivers, key=lambda r: -source.area[r[-1]]):
                tried = set()
                while self._leave_a_side_channel(river, tried):
                    pass

    def _leave_a_side_channel(self, river: list, tried: set) -> bool:
        """Move the first stretch of ``river`` (its reaches, from the top down) that is on a side channel with a main one
        beside it, but for those ``tried`` before. Whether one was. The river can come back to its main channel in the
        larger river it flows into, as one that joins that river's side channel does, so it is followed into that."""
        joins = int(self.source.ds[river[-1]])
        course = river + [joins] * (joins >= 0)
        starts = self._starts(course)
        points = np.vstack([self._line(x)[k:] for x, k in zip(course, starts)])
        owner = np.repeat(course, [len(self._line(x)) - k for x, k in zip(course, starts)])
        width = {x: float(self.wide[x]) for x in river} | {joins: float(self.wide[river[-1]])}
        wide = np.concatenate([self._on_wide_water(x, width[x])[k:] for x, k in zip(course, starts)])
        rows, cols, on = self._rows_cols(points)
        along = np.concatenate(([0.0], np.cumsum(np.hypot(*np.diff(points, axis=0).T))))
        for a, b in self._stretches(river, wide, on, along, owner):
            ends = (tuple(points[a]), tuple(points[b]))
            if ends in tried:
                continue

            tried.add(ends)
            way = self._main_channel(points[a:b + 1], rows[a:b + 1], cols[a:b + 1], along[b] - along[a],
                                     width[owner[a]])
            if way is not None and owner[a] != joins:
                way, a, b = self._between(way, a, b, points, along, width[owner[a]])
                self._take(way, a, b, course, joins, points, owner, along)
                return True

        return False

    def _starts(self, river: list) -> list:
        """Which point of each reach's line the reach above comes onto it at: relocation can carry that one on past the
        line's start (see RelocationSettings.junction_m), and the river doesn't run back up to it."""
        starts = [0]
        for above, x in itertools.pairwise(river):
            gap = np.hypot(*(self._line(x) - self._line(above)[-1]).T)
            nearest = int(np.argmin(gap))
            starts.append(nearest if gap[0] > self.settings.junction_m and nearest < len(gap) - 1 else 0)

        return starts

    def _stretches(self, river: list, wide: np.ndarray, on: np.ndarray, along: np.ndarray, owner: np.ndarray) -> list:
        """The stretches of the river off ``wide`` water at least min_side_m long, as the points on wide water at their
        ends. One no longer than the river's expected width passes an island or a bar, and is left out; ones with less
        wide water than that between them are one, as a side channel can cross the main one, or have a wide spot. One
        that doesn't start or end on wide water isn't looked at: the main channel there is off the DEM, or unknown."""
        at = np.unique(np.concatenate(([0], np.flatnonzero(wide), [wide.size - 1])))
        stretches = []
        for a, b in itertools.pairwise(at):
            width = self.width[owner[a]]
            if b == a + 1 or along[b] - along[a] <= width:
                continue

            if stretches and along[a] - along[stretches[-1][1]] < width:
                stretches[-1][1] = b
            else:
                stretches.append([a, b])

        return [(a, b) for a, b in stretches
                if wide[a] and wide[b] and along[b] - along[a] >= self.settings.min_side_m and on[a:b + 1].all()]

    def _main_channel(self, line: np.ndarray, rows: np.ndarray, cols: np.ndarray, length: float,
                      width: float) -> np.ndarray | None:
        """The way down the main channel from the start to the end of ``line``, a stretch of river ``length`` long off
        water ``width`` wide, or None without one (see MainChannelSettings)."""
        s = self.settings
        window = self._window(rows, cols, max(s.search_m, float(np.hypot(*(line[-1] - line[0])))))
        if self.flat[window].size > s.max_window_cells:
            return None

        rows, cols = rows - window[0].start, cols - window[1].start
        z = self.z[window].astype(np.float64)
        level = (z <= z[rows[0], cols[0]] + self.level_m) & (z >= z[rows[-1], cols[-1]] - self.level_m)
        water = self.flat[window] & level
        wide = self._wide_water(window, width) & level
        # The middle of the wide water is the cheapest way, and other water and ground are only crossed to get to it
        bank = ndimage.distance_transform_edt(np.pad(wide, 1), sampling=(self.dy, self.dx))[1:-1, 1:-1]
        cost = np.where(wide, 1.0 + width / 2 / np.maximum(bank, self.R / 2),
                        np.where(water, NARROW_WATER_COST, GROUND_COST))
        cost[~self.valid[window]] = np.inf
        ncols = cost.shape[1]
        way = _least_cost_way(cost, int(rows[0]) * ncols + int(cols[0]), int(rows[-1]) * ncols + int(cols[-1]),
                              self.dx, self.dy)
        if way.size < 2:
            return None

        way_rows, way_cols = np.divmod(way, ncols)
        way = np.column_stack(((way_cols + window[1].start + 0.5) * self.dx,
                               (way_rows + window[0].start + 0.5) * self.dy))
        steps = np.hypot(*np.diff(way, axis=0).T)
        if wide[way_rows, way_cols].mean() < s.min_on or steps.sum() > s.max_length * length \
                or steps[~water[way_rows, way_cols][1:]].sum() > s.max_ground_m \
                or cKDTree(way).query(line)[0].max() < s.min_widths_apart * width:
            return None

        return way

    def _between(self, way: np.ndarray, a: int, b: int, points: np.ndarray, along: np.ndarray,
                 width: float) -> tuple[np.ndarray, int, int]:
        """``way`` from where it last passes the river above point a to where it first passes it below point b, and
        those points: the mouth of a side channel is wide too, and the way to it runs past where the river goes on. Not
        looked for farther along the river than the two are apart."""
        reach = along[b] - along[a]
        below = np.flatnonzero((np.arange(along.size) >= b) & (along <= along[b] + reach))
        gap, nearest = cKDTree(points[below]).query(way)
        end = int(np.argmax(gap <= width / 2))  # the way ends on point b
        above = np.flatnonzero((np.arange(along.size) <= a) & (along >= along[a] - reach))
        gap_above, nearest_above = cKDTree(points[above]).query(way[:end + 1])
        start = int(np.flatnonzero(gap_above <= width / 2)[-1])  # and starts on point a
        if start >= end:
            return way, a, b

        return way[start:end + 1], int(above[nearest_above[start]]), int(below[nearest[end]])

    def _take(self, way: np.ndarray, a: int, b: int, river: list, joins: int, points: np.ndarray, owner: np.ndarray,
              along: np.ndarray) -> None:
        """Redraw ``river`` down ``way`` between its ``points`` a and b (each on reach ``owner``, ``along`` it), but not
        the reach it ``joins``, its last."""
        first, last = river.index(owner[a]), river.index(owner[b])
        # The reaches flowing in along the side channel run on down it, but for those that end by the main channel, and
        # where it is a reach left out of the network: its line was never checked against the DEM
        # The main channel's least width, whatever the share it was found with: with the widest, tributaries that end
        # hundreds of metres off the river's new line were left there
        near = self.settings.min_widths_apart * self.settings.shares[0] * float(self.width[owner[a]])
        for t in [t for d in river[first:last + 1] if d != joins for t in self.upstream[d] if t not in river]:
            end = self._line(t)[-1]
            k = int(np.argmin(np.hypot(*(points - end).T)))
            if a < k < b and self.kept[owner[k:b + 1]].all() and np.hypot(*(way - end).T).min() > near:
                self._redraw(t, np.vstack((self._line(t), points[k:b + 1])))
                self.upstream[self.source.ds[t]].remove(t)
                self.upstream[river[last]].append(t)
                self.source.ds[t] = self.into[t] = river[last]

        # The last reach starts where the channels meet, unless most of it is along the side channel. The one above it
        # runs on to there, if it is in the network: the way ends within half the water's width of it, hundreds of metres
        # on the largest rivers
        below = points[b:][owner[b:] == river[last]]
        meet = below[:1] if self.kept[river[last]] else below[:0]
        sharing = river[first:last + 1]
        if river[last] == joins:
            sharing, below = sharing[:-1], meet
        elif last > first and 2 * np.count_nonzero(owner[b:] == river[last]) >= np.count_nonzero(owner == river[last]):
            sharing = sharing[:-1]
            self._redraw(river[last], below)
            self.moved.add(river[last])
            below = meet

        lengths = [max(along[a:b + 1][owner[a:b + 1] == x].max() - along[a:b + 1][owner[a:b + 1] == x].min(), self.R)
                   for x in sharing]
        way_along = np.concatenate(([0.0], np.cumsum(np.hypot(*np.diff(way, axis=0).T))))
        cuts = np.searchsorted(way_along, np.cumsum(lengths) / np.sum(lengths) * way_along[-1] * (1 - 1e-9))
        start = 0
        for k, (x, cut) in enumerate(zip(sharing, cuts)):
            parts = [way[start:cut + 1]]
            if k == 0:
                parts.insert(0, points[:a][owner[:a] == x])
            if k == len(sharing) - 1:
                parts.append(below)

            start = cut
            line = np.vstack(parts)
            if len(line) >= 2:
                self._redraw(x, line)
                self.moved.add(x)

    def _redraw(self, x: int, line: np.ndarray) -> None:
        self.lines[x] = line
        self.on_wide = {key: wide for key, wide in self.on_wide.items() if key[0] != x}
        self.redrawn.add(x)


# What a metre of the way down a main channel costs over water narrower than it and over ground, where one down its
# middle costs under 2 (see _BigRivers._main_channel)
NARROW_WATER_COST = 5.0
GROUND_COST = 20.0


@njit(cache=True)
def _least_cost_way(cost: np.ndarray, start: int, goal: int, dx: float, dy: float) -> np.ndarray:
    """The 8-connected cells (flat indices) of the cheapest way from ``start`` to ``goal``, a metre in a cell costing its
    ``cost`` (inf: no way through); empty without one."""
    nrows, ncols = cost.shape
    cost = cost.ravel()
    best = np.full(cost.size, np.inf)
    above = np.full(cost.size, -1, np.int64)
    best[start] = 0.0
    heap = [(0.0, start)]
    while len(heap) > 0:
        so_far, cell = heapq.heappop(heap)
        if cell == goal:
            break

        if so_far > best[cell]:
            continue

        row = cell // ncols
        col = cell - row * ncols
        for d_row in range(-1, 2):
            for d_col in range(-1, 2):
                r, c = row + d_row, col + d_col
                if (d_row == 0 and d_col == 0) or r < 0 or r >= nrows or c < 0 or c >= ncols:
                    continue

                neighbour = r * ncols + c
                if cost[neighbour] == np.inf:
                    continue

                step = np.sqrt((d_row * dy) ** 2 + (d_col * dx) ** 2)
                total = so_far + step * (cost[cell] + cost[neighbour]) / 2
                if total < best[neighbour]:
                    best[neighbour] = total
                    above[neighbour] = cell
                    heapq.heappush(heap, (total, neighbour))

    if best[goal] == np.inf:
        return np.empty(0, np.int64)

    way = [goal]
    while way[-1] != start:
        way.append(above[way[-1]])

    return np.array(way[::-1])

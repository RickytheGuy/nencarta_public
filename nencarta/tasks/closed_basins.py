"""
Closed basins: ground no river leaves, where the source network's rivers end, as in the Great Basin's playas.

Filled to where it would spill, as every depression in the DEM is, a closed basin is a flat tens of metres deep and
thousands of km2 across, and the flow paths over it run to its rim: its rivers were moved onto lines climbing out of it.
So the lowest cell of the low its rivers end in is made a sink, off the DEM the flow directions come from as the ocean is,
and the basin drains there.
"""
import heapq
from collections.abc import Callable

import geopandas as gpd
import numpy as np
from numba import njit

from nencarta.logger import LOG
from nencarta.tasks.stream_conflation import (
    FlowNetwork,
    _sample_lines,
    prepare_source_network,
)
from nencarta.tasks.stream_relocation import _downhill_where_alone

# A river ends in a closed basin where the DEM has its end this far or more below where the ground around it would spill:
# a shallower one is as likely the DEM's own error, and the paths across it stay near its floor
BASIN_DEPTH_M = 5.0
# In a closed basin, a river ends in a low of its own where the DEM has its end this far or more below the lowest way from
# it to the basin's sink. Less than in BASIN_DEPTH_M: its river ends there, so the low is no error of the DEM's to fill
LOW_DEPTH_M = 0.5


def closed_basin_sinks(
        source_gdf: gpd.GeoDataFrame,
        ends: Callable[[], set],
        dem: np.ndarray,
        filled: np.ndarray,
        geotransform: tuple,
        projection: str,
        id_col: str,
        ds_col: str,
        valid: np.ndarray,
        min_depth_m: float = BASIN_DEPTH_M,
        low_depth_m: float = LOW_DEPTH_M,
) -> np.ndarray:
    """
    The cells (flat indices) the closed basins of ``dem`` the lines of ``source_gdf`` end in, ``min_depth_m`` or more
    deep there, drain to. ``filled`` is the DEM filled, and is filled again in place for the basins to drain to them.

    A basin drains to the lowest cell of the low a river ends in: the basin itself, or a low in it ``low_depth_m`` or
    more deep at the river's end. The basin's own lowest cell can be a pit no river runs to, with a sill between: the
    lake the rivers end in stayed filled to that sill, all of it flooded by any river above it.

    ``ends`` gives the ids of the reaches that end where they do in the source, not because what they drain into is off
    the DEM or left out; it is only called where a reach ends in a depression. A depression some river goes on out of,
    as the valley above a dam the DEM closes, is none. Within a basin, the lows its other rivers end in are looked for
    again once it drains.
    """
    none = np.empty(0, np.int64)
    if source_gdf.empty:
        return none

    flow = FlowNetwork.without_flow(dem.shape, geotransform, projection, valid)
    source = prepare_source_network(source_gdf, id_col, ds_col, None, None, flow)
    if source.ids.size == 0:
        return none

    z, water = np.asarray(dem, np.float64).ravel(), filled.ravel()
    _, _, _, offsets, cells, inside = _sample_lines(source.geometry, flow, flow.cell_size_m)
    inside &= np.asarray(valid, np.bool_).ravel()[cells]
    order = _downhill_where_alone(np.where(inside, z[cells], np.nan), offsets, source.ds)
    cells, inside = cells[order], inside[order]
    reach = np.repeat(np.arange(source.ids.size), np.diff(offsets))[inside]
    cells = cells[inside]
    last = np.full(source.ids.size, -1, np.int64)
    last[reach] = cells  # the last assigned: a reach's samples run downstream
    outlets = np.flatnonzero((source.ds < 0) & (last >= 0))
    outlets = outlets[water[last[outlets]] - z[last[outlets]] >= min_depth_m]
    if outlets.size == 0:
        return none

    outlets = outlets[np.isin(source.ids[outlets], list(ends()))]
    river = _outlet_of_each(source.ds)
    deep = water[cells] - z[cells] >= min_depth_m
    cells, river = cells[deep], river[reach[deep]]
    basin = np.zeros(z.size, np.int32)
    sinks = []
    n = 0
    todo = [int(last[r]) for r in outlets]

    def goes_on(n: int, depth_m: float, closed: bool) -> bool:
        """
        Whether some river ``depth_m`` or more under the water marked ``n`` in ``basin`` goes on out of it. In a basin
        known to be ``closed``, only one with more of its course there than any that ends there: another may just graze
        the low's rim on its way to its own.
        """
        under = (basin[cells] == n) & (water[cells] - z[cells] >= depth_m)
        course = np.bincount(river[under], minlength=last.size)
        ends_there = (last >= 0) & (basin[last] == n)
        going_on = course[~ends_there].max(initial=0)
        return bool(going_on > (course[ends_there].max(initial=0) if closed else 0))

    while todo:
        end = todo[-1]
        # In a basin that drains by now, a river ends in a low of its own however shallow
        closed = bool(basin[end] < 0)
        depth_m = low_depth_m if closed else min_depth_m
        if water[end] - z[end] < depth_m:
            todo.pop()
            continue

        n += 1
        pool = _pool(end, z, water, basin, n, flow.ncols)
        if goes_on(n, depth_m, closed):
            todo = [cell for cell in todo if basin[cell] != n]
            continue

        spills_at = float(water[end])
        sink = _lowest_near(pool, end, z, flow.ncols)
        _drain(sink, z, water, basin, n, flow.ncols)
        while water[end] - z[end] >= low_depth_m:
            # A sill lies between the river's end and that cell: the basin drains to the low on the river's side
            low = _pool(end, z, water, basin, n + 1, flow.ncols)
            on = goes_on(n + 1, low_depth_m, True)
            basin[low] = -n
            if on:
                break

            basin[pool] = n
            water[pool] = spills_at
            sink = _lowest_near(low, end, z, flow.ncols)
            _drain(sink, z, water, basin, n, flow.ncols)

        sinks.append((sink, spills_at - float(z[sink])))

    if sinks:
        LOG.info(f"{len(sinks)} closed basins the rivers end in drain to the lows they end in, up to "
                 f"{max(depth for _, depth in sinks):.0f} m below where they would spill")

    return np.unique(np.array([sink for sink, _ in sinks], np.int64))


def _lowest_near(cells: np.ndarray, end: int, z: np.ndarray, ncols: int) -> int:
    """The lowest of ``cells``, the nearest one to cell ``end`` of those as low."""
    lowest = cells[z[cells] == z[cells].min()]
    rows, cols = np.divmod(lowest, ncols)
    row, col = divmod(end, ncols)
    return int(lowest[np.argmin((rows - row) ** 2 + (cols - col) ** 2)])


def _outlet_of_each(ds: np.ndarray) -> np.ndarray:
    """The last reach down from each (``ds``: the one below each, -1 for none)."""
    outlet = np.where(ds < 0, np.arange(ds.size), ds)
    while True:
        further = outlet[outlet]
        if np.array_equal(further, outlet):
            return outlet

        outlet = further


@njit(cache=True)
def _pool(start: int, z: np.ndarray, water: np.ndarray, basin: np.ndarray, n: int, ncols: int) -> np.ndarray:
    """The cells under the same water as cell ``start``, connected to it, marked ``n`` in ``basin``."""
    level = water[start]
    nrows = z.size // ncols
    cells = [start]
    basin[start] = n
    i = 0
    while i < len(cells):
        row, col = divmod(cells[i], ncols)
        i += 1
        for r in range(max(row - 1, 0), min(row + 2, nrows)):
            for c in range(max(col - 1, 0), min(col + 2, ncols)):
                cell = r * ncols + c
                if basin[cell] != n and water[cell] == level and z[cell] < level:
                    basin[cell] = n
                    cells.append(cell)

    return np.array(cells)


@njit(cache=True)
def _drain(sink: int, z: np.ndarray, water: np.ndarray, basin: np.ndarray, n: int, ncols: int) -> None:
    """Lower the ``water`` over the pool marked ``n`` in ``basin`` to where it drains to ``sink``: each cell's is the
    lowest there is a way to the sink from it at (Priority-Flood, see move_streams._priority_flood)."""
    nrows = z.size // ncols
    heap = [(z[sink], sink)]
    water[sink] = z[sink]
    basin[sink] = -n
    while heap:
        level, cell = heapq.heappop(heap)
        row, col = divmod(cell, ncols)
        for r in range(max(row - 1, 0), min(row + 2, nrows)):
            for c in range(max(col - 1, 0), min(col + 2, ncols)):
                beside = r * ncols + c
                if basin[beside] == n:
                    basin[beside] = -n
                    water[beside] = max(level, z[beside])
                    heapq.heappush(heap, (water[beside], beside))

"""
Stream beds that run downhill: the burned DEM along the streams as they were moved.

The streams are burned where the source draws them, and then moved onto the flow paths, which leave the burned lines here
and there: over a hump the burn cut beside them, or out of a stretch it cut far below the ground. Along the moved
stream the bed then climbs, by tens of metres in places, and ARC's water stands behind the climb.
"""
import heapq

import numpy as np
from numba import njit

from nencarta.tasks.stream_conflation import d8_offset_tables

# A stretch of a bed is only changed where that takes MIN_CHANGE_M or more somewhere along it: a DEM's own noise is less
MIN_CHANGE_M = 1.0
# Raising a cell the burn cut back toward its ground counts this much less than cutting one lower: the ground is the DEM's
CUT_WEIGHT = 10
# Leaving a cell a pool, under the bed the others give the river, counts this much more than cutting: a DEM's rivers are too
# high more often than too low, as in a canyon narrower than its cells, where some of them take in the walls
POOL_WEIGHT = 5
# And cutting water the DEM levels counts this much more: its level is the river's
WATER_WEIGHT = 50
# The bed below a mine pit isn't held as low as the pit: a hollow this deep or more, that a circle of this radius fits
# in at half its depth.
PIT_DEPTH_M = 30.0
PIT_RADIUS_M = 90.0


def run_beds_downhill(fixed: np.ndarray, ground: np.ndarray, streams: np.ndarray, flowdir: np.ndarray, area_km2: dict,
                      valid: np.ndarray, cell_sizes: tuple[np.ndarray, float], off: np.ndarray | None = None) -> int:
    """
    Change ``fixed``, the burned DEM, in place where the beds of ``streams`` (reach ids, draining ``area_km2`` by id, 0
    off them), going down ``flowdir``, climb, and return how many cells it changed.

    Each river, from its head down through the larger river at each junction to its end, gets the bed that never climbs
    and is nearest its own: the sum of its cells' changes is the least, those that only put back what the burn cut from
    ``ground``, the DEM before the burn, counting 1 / CUT_WEIGHT. So a hump is cut through and a stretch burned too low
    is raised, whichever is less. No cell is raised above its ground, nor above the one before it, but for a mine pit
    that the DEM has in the bed (see PIT_DEPTH_M): it stays a pool, and the bed below it is as high as if it weren't
    there. ``cell_sizes`` are the cells' width in metres on each row and their height (see cell_sizes_m). No stream runs
    ``off``, in the lakes.
    """
    streams = np.where(valid & (streams > 0), streams, 0)
    if off is not None:
        streams[off] = 0

    cells, down = _stream_cells(streams, flowdir, *d8_offset_tables())
    if cells.size == 0:
        return 0

    ids, reach = np.unique(streams.ravel()[cells], return_inverse=True)
    area = np.array([area_km2.get(int(i), 0.0) for i in ids])
    along, ends = _river_paths(down, reach, area)
    bed = fixed.ravel()[cells].astype(np.float64)
    top = np.maximum(ground.ravel()[cells].astype(np.float64), bed)
    level = _level(ground, cells)
    new = _never_climbing(bed, top, level, along, ends, CUT_WEIGHT, CUT_WEIGHT * POOL_WEIGHT, WATER_WEIGHT, MIN_CHANGE_M,
                          PIT_DEPTH_M, PIT_RADIUS_M, cells, ground, valid, *cell_sizes)
    changed = new != bed
    fixed.ravel()[cells[changed]] = new[changed]
    return int(changed.sum())


def cut_to_the_fill(fixed: np.ndarray, filled: np.ndarray, streams: np.ndarray, valid: np.ndarray) -> int:
    """
    Cut ``fixed``, the burned DEM, in place to ``filled`` at the ``streams``' ``valid`` cells where it is MIN_CHANGE_M or
    more above it, and return how many.

    The filled DEM is cut through what a stream can't go round (see move_streams._run_lines_down_fill), and the floods are
    mapped on it: with the bed left above, ARC's water stands that much too high on it.
    """
    on = np.flatnonzero((streams > 0) & valid)
    bed, fill = fixed.ravel()[on], filled.ravel()[on]
    above = bed - fill >= MIN_CHANGE_M
    fixed.ravel()[on[above]] = fill[above]
    return int(above.sum())


def stream_segments(streams: np.ndarray, flowdir: np.ndarray, valid: np.ndarray,
                    ) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """
    ``streams`` cut at their junctions, each piece after all that flow into it, as move_streams._run_lines_down_fill
    takes lines: the last cells of the pieces flowing into each, end to end, and where each piece's end; the cells of
    each, from upstream down, end to end, and where each piece's end (flat indices).
    """
    cells, down = _stream_cells(np.where(valid, streams, 0), flowdir, *d8_offset_tables())
    starts, start_ends, along, ends = _segments(down)
    return cells[starts], start_ends, cells[along], ends


@njit(cache=True)
def _stream_cells(streams: np.ndarray, flowdir: np.ndarray, d_rows: np.ndarray, d_cols: np.ndarray,
                  ) -> tuple[np.ndarray, np.ndarray]:
    """The stream cells (flat indices), and for each the place among them of the one it drains into, or -1."""
    nrows, ncols = streams.shape
    ids, codes = streams.ravel(), flowdir.ravel()
    cells = np.flatnonzero(ids > 0)
    down = np.full(cells.size, -1, np.int64)
    for i in range(cells.size):
        code = codes[cells[i]]
        if code <= 0 or code >= d_rows.size or (d_rows[code] == 0 and d_cols[code] == 0):
            continue

        row, col = cells[i] // ncols + d_rows[code], cells[i] % ncols + d_cols[code]
        if 0 <= row < nrows and 0 <= col < ncols and ids[row * ncols + col] > 0:
            down[i] = np.searchsorted(cells, row * ncols + col)

    return cells, down


@njit(cache=True)
def _river_paths(down: np.ndarray, reach: np.ndarray, area: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """
    Each river's cells from its head down, end to end, and where each river's end. At a junction, the reach's own cell
    above goes on, or else the one of the reach draining most; the others end above it.
    """
    n = down.size
    up = np.full(n, -1, np.int64)
    for i in range(n):
        d = down[i]
        if d < 0:
            continue

        u = up[d]
        own = reach[i] == reach[d]
        if u < 0 or (own and reach[u] != reach[d]) or (own == (reach[u] == reach[d]) and area[reach[i]] > area[reach[u]]):
            up[d] = i

    along = np.empty(n, np.int64)
    ends = []
    k = 0
    for i in range(n):
        if up[i] >= 0:
            continue

        j = i
        while True:
            along[k] = j
            k += 1
            d = down[j]
            if d < 0 or up[d] != j:
                break

            j = d

        ends.append(k)

    return along[:k], np.array(ends, np.int64)


@njit(cache=True)
def _segments(down: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """stream_segments, by the cells' places."""
    n = down.size
    waiting = np.zeros(n, np.int64)
    for d in down:
        if d >= 0:
            waiting[d] += 1

    joins = waiting > 1
    first = np.zeros(n + 1, np.int64)  # the cells draining into each: into[first[d]:first[d + 1]]
    first[1:] = np.cumsum(waiting)
    filled = first[:-1].copy()
    into = np.empty(first[-1], np.int64)
    for i in range(n):
        if down[i] >= 0:
            into[filled[down[i]]] = i
            filled[down[i]] += 1

    ready = [i for i in range(n) if waiting[i] == 0]
    starts = [0 for _ in range(0)]
    start_ends = [0 for _ in range(0)]
    along = np.empty(n, np.int64)
    ends = [0 for _ in range(0)]
    k = 0
    while ready:
        i = ready.pop()
        for u in into[first[i]:first[i + 1]]:
            starts.append(u)  # noqa: PERF402

        start_ends.append(len(starts))
        while True:
            along[k] = i
            k += 1
            d = down[i]
            if d < 0:
                break

            if joins[d]:
                waiting[d] -= 1
                if waiting[d] == 0:
                    ready.append(d)

                break

            i = d

        ends.append(k)

    return np.array(starts, np.int64), np.array(start_ends, np.int64), along[:k], np.array(ends, np.int64)


@njit(cache=True)
def _level(ground: np.ndarray, cells: np.ndarray) -> np.ndarray:
    """Whether each of the ``cells`` is exactly as high as two or more of its neighbours, as water a DEM levels is."""
    nrows, ncols = ground.shape
    out = np.zeros(cells.size, np.bool_)
    for i in range(cells.size):
        row, col = divmod(cells[i], ncols)
        equal = 0
        for r in range(max(row - 1, 0), min(row + 2, nrows)):
            for c in range(max(col - 1, 0), min(col + 2, ncols)):
                equal += ground[r, c] == ground[row, col]

        out[i] = equal >= 3  # itself too

    return out


@njit(cache=True)
def _never_climbing(bed: np.ndarray, top: np.ndarray, level: np.ndarray, along: np.ndarray, ends: np.ndarray,
                    cut_weight: int, pool_weight: int, water_weight: int, min_change: float,
                    pit_depth: float, pit_radius: float, where: np.ndarray, ground: np.ndarray, valid: np.ndarray,
                    dx: np.ndarray, dy: float) -> np.ndarray:
    """The ``bed`` of each river (cells along[ends[i - 1]:ends[i]]) as run_beds_downhill changes it, ``top`` its ground;
    ``where`` are the cells' places (flat indices) in the DEM, ``ground``."""
    out = bed.copy()
    first = 0
    for end in ends:
        cells = along[first:end]
        first = end
        climbs = False
        for k in range(1, cells.size):
            climbs |= bed[cells[k]] > bed[cells[k - 1]]

        if not climbs:
            continue

        # The hollows are judged with a pool and a cut counting the same, so that a heavier pool doesn't have them filled
        nearest = _nearest_falling(bed[cells], top[cells], level[cells], np.zeros(cells.size, np.bool_), cut_weight,
                                   cut_weight, water_weight)
        hollows = _hollows(bed[cells], top[cells], nearest)
        nearest = _nearest_falling(bed[cells], top[cells], level[cells], hollows, cut_weight, pool_weight, water_weight)

        # Raised to its ground at most, never to climb but out of a pool, and only the stretches some of which change by
        # min_change. The burn never climbs, so it cut the ground below a mine pit as low as the pit, on to the next
        # water it leaves as it is, kilometres on: held to the cell before, the bed would stay a trench that deep
        pools = _pools(top[cells], nearest, hollows, pit_depth, pit_radius, where[cells], ground, valid, dx, dy)
        above = np.inf  # the bed above, but in pools
        a = 0
        while a < cells.size:
            b = a
            most = 0.0
            before = above
            while b < cells.size:
                value = min(nearest[b], top[cells[b]])
                if value > bed[cells[b]]:
                    value = max(bed[cells[b]], min(value, before))

                if value == bed[cells[b]]:
                    break

                nearest[b] = value
                most = max(most, abs(value - bed[cells[b]]))
                if not pools[b]:
                    before = value

                b += 1

            if most >= min_change:
                out[cells[a:b]] = nearest[a:b]

            for k in range(a, min(b + 1, cells.size)):
                if not pools[k]:
                    above = out[cells[k]]

            a = b + 1

    return out


@njit(cache=True)
def _hollows(bed: np.ndarray, top: np.ndarray, nearest: np.ndarray) -> np.ndarray:
    """
    The cells whose ground is a hollow in the bed, not the bed a hump stands on: where ``nearest`` runs level, they lie
    farther below it than any cell there is cut. Counted in the bed, they would have the ground below them cut part of
    the way down to theirs, and stay pools.
    """
    out = np.zeros(bed.size, np.bool_)
    a = 0
    while a < bed.size:
        b = a
        most = 0.0
        while b < bed.size and nearest[b] == nearest[a]:
            most = max(most, bed[b] - nearest[b])
            b += 1

        for k in range(a, b):
            out[k] = nearest[k] - top[k] > most

        a = b

    return out


@njit(cache=True)
def _pools(top: np.ndarray, nearest: np.ndarray, hollows: np.ndarray, pit_depth: float, pit_radius: float,
           where: np.ndarray, ground: np.ndarray, valid: np.ndarray, dx: np.ndarray, dy: float) -> np.ndarray:
    """The stretches of a bed whose ground (``top``) is under ``nearest``, with one of the ``hollows`` in them that is
    ``pit_depth`` or more under it and, at half its depth, ``pit_radius`` or more wide (see _circle_fits)."""
    out = np.zeros(top.size, np.bool_)
    a = 0
    while a < top.size:
        b = a
        pit = False
        while b < top.size and top[b] < nearest[b]:
            if not pit and hollows[b] and nearest[b] - top[b] >= pit_depth:
                pit = _circle_fits(ground, valid, where[b], (nearest[b] + top[b]) / 2, pit_radius, dx, dy)

            b += 1

        out[a:b] = pit
        a = b + 1

    return out


@njit(cache=True)
def _circle_fits(ground: np.ndarray, valid: np.ndarray, cell: int, height: float, radius: float, dx: np.ndarray,
                 dy: float) -> bool:
    """Whether some circle of ``radius`` metres around or beside ``cell`` has all its ``ground`` below ``height``."""
    nrows, ncols = ground.shape
    row, col = divmod(cell, ncols)
    width = dx[row]
    down, across = int(radius / dy), int(radius / width)
    for r in range(row - down, row + down + 1):
        for c in range(col - across, col + across + 1):
            if ((r - row) * dy) ** 2 + ((c - col) * width) ** 2 > radius ** 2:
                continue

            fits = True
            for i in range(r - down, r + down + 1):
                for j in range(c - across, c + across + 1):
                    if fits and ((i - r) * dy) ** 2 + ((j - c) * width) ** 2 <= radius ** 2:
                        fits = 0 <= i < nrows and 0 <= j < ncols and valid[i, j] and ground[i, j] < height

            if fits:
                return True

    return False


@njit(cache=True)
def _nearest_falling(bed: np.ndarray, top: np.ndarray, level: np.ndarray, free: np.ndarray, cut_weight: int,
                     pool_weight: int, water_weight: int) -> np.ndarray:
    """
    The heights that never rise from first to last and change ``bed`` the least: the sum, over the cells, of cut_weight
    times how far below its bed one is (water_weight times that too, where ``level``), how far above it up to its
    ``top``, and pool_weight times how far above that; the ``free`` cells don't count.

    From the last cell up, the least sum as a function of the height there is convex and piecewise linear, and never
    rises once the best height below is allowed for: the heap holds where its slope changes, and by how much ("slope
    trick").
    """
    n = bed.size
    best = np.empty(n)
    heap = [(0.0, 0) for _ in range(0)]
    for i in range(n - 1, -1, -1):
        if free[i]:
            best[i] = -heap[0][0] if heap else np.inf
            continue

        cut = cut_weight * water_weight if level[i] else cut_weight
        heapq.heappush(heap, (-bed[i], cut + 1))
        heapq.heappush(heap, (-top[i], pool_weight - 1))
        over = pool_weight
        while over > 0:
            height, weight = heapq.heappop(heap)
            if weight > over:
                heapq.heappush(heap, (height, weight - over))

            over -= weight

        best[i] = -heap[0][0]

    lowest = np.inf
    for i in range(n):  # the best at each, given what is above it
        lowest = min(lowest, best[i])
        best[i] = lowest if lowest < np.inf else top[i]

    return best

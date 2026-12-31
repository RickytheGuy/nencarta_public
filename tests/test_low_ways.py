"""Stretches of stream drawn through high ground, moved onto the low ground beside them (nencarta.tasks.low_ways)."""
import geopandas as gpd
import numpy as np
import pytest
import shapely
from test_stream_relocation import utm_wkt

from nencarta.tasks.low_ways import LowWaySettings, take_low_ways
from nencarta.tasks.stream_relocation import WHOLE_LINE_COLUMN

ROWS, COLS = 80, 200
RIVER = 40


def grid(cell):
    return (500000.0, cell, 0.0, 4000000.0, 0.0, -cell)


def line(cell, *cells):
    gt = grid(cell)
    return shapely.LineString([(gt[0] + (c + 0.5) * cell, gt[3] - (r + 0.5) * cell) for r, c in cells])


def canyon(cell=30.0, wall=80.0, floor=0.0, half_width_m=60.0):
    """A plateau ``wall`` m over a canyon floor that falls east 1 m a km, with a bend north between columns 80 and 120:
    the canyon goes round it, 240 m off its axis. ``floor`` raises the bend's floor."""
    rows, cols = np.mgrid[0:ROWS, 0:COLS]
    axis = RIVER - (240 / cell) * np.clip(np.minimum(cols - 80, 120 - cols) / (300 / cell), 0, 1)
    dem = 500 - cols * cell / 1000.0
    off = np.abs(rows - axis) * cell
    dem = np.where(off <= half_width_m, dem, dem + wall)
    dem[(off <= half_width_m) & (cols > 82) & (cols < 118)] += floor
    return dem, np.round(axis[0]).astype(int)


def network(cell, reaches):
    """(id, id downstream, cells from the top down), drawn downstream to upstream as GEOGLOWS draws them"""
    return gpd.GeoDataFrame({"riverId": [r[0] for r in reaches], "nextRiverId": [r[1] for r in reaches]},
                            geometry=[shapely.reverse(line(cell, *r[2])) for r in reaches], crs=utm_wkt())


def take(src, dem, cell=30.0, **kwargs):
    return take_low_ways(src, dem, grid(cell), utm_wkt(), "riverId", "nextRiverId", **kwargs)


def cells_of(geometry, cell):
    xy = shapely.get_coordinates(shapely.segmentize(geometry, cell / 2))[::-1]
    gt = grid(cell)
    return np.floor((gt[3] - xy[:, 1]) / cell).astype(int), np.floor((xy[:, 0] - gt[0]) / cell).astype(int)


@pytest.mark.parametrize("cell", [30.0, 10.0])
def test_a_line_over_a_canyons_wall_goes_round_the_bend_on_its_floor(cell):
    # Straight across the neck of the bend, 80 m up. On either DEM it takes the canyon, within half its width
    k = int(30 / cell)
    rows, cols = np.mgrid[0:ROWS * k, 0:COLS * k]
    coarse, axis = canyon()
    dem = np.repeat(np.repeat(coarse, k, 0), k, 1)
    src = network(cell, [(1, -1, [(RIVER * k, 0), (RIVER * k, COLS * k - 1)])])
    out, moved = take(src, dem, cell)
    assert moved == [1]
    r, c = cells_of(out.geometry[0], cell)
    assert (np.abs(r // k - axis[c // k]) <= 3).all()
    level = np.minimum.accumulate(dem[r, c])
    assert (dem[r, c] - level).max() < 1
    # Its ends, and the way it is drawn, stay
    assert np.array_equal(*(shapely.get_coordinates(x.geometry[0])[[0, -1]] for x in (out, src)))


@pytest.mark.parametrize("wall, floor", [
    (15.0, 0.0),  # a bank, or a terrace: not deep enough to tell from the DEM's errors
    (80.0, 60.0),  # the DEM has the canyon's floor too high there: no lower way
])
def test_a_line_stays_where_it_isnt_deep_or_has_no_lower_way(wall, floor):
    dem, _ = canyon(wall=wall, floor=floor)
    src = network(30.0, [(1, -1, [(RIVER, 0), (RIVER, COLS - 1)])])
    out, moved = take(src, dem)
    assert moved == [] and out is src


def test_a_line_stays_off_ground_farther_away_than_search_m():
    dem, _ = canyon()
    src = network(30.0, [(1, -1, [(RIVER, 0), (RIVER, COLS - 1)])])
    assert take(src, dem, settings=LowWaySettings(search_m=150.0))[1] == []


def test_a_line_that_falls_steeply_stays():
    # Down a cliff 80 m high into the canyon: water falls there, and nothing is cut
    dem, axis = canyon()
    src = network(30.0, [(1, -1, [(5, 50), (RIVER, 50), (RIVER, 60)])])
    assert take(src, dem)[1] == []


def test_a_reach_is_cut_as_low_as_the_one_flowing_into_it():
    # Reach 2 is all on the plateau across the neck but for its end: only reach 1, on the floor above it, says it is up
    # a wall. It keeps where they meet, and goes down to the floor from there
    dem, axis = canyon()
    src = network(30.0, [(1, 2, [(RIVER, 0), (RIVER, 88)]), (2, -1, [(RIVER, 88), (RIVER, COLS - 1)])])
    out, moved = take(src, dem)
    assert 2 in moved
    r, c = cells_of(out.set_index("riverId").geometry[2], 30.0)
    assert (np.abs(r - axis[c]) <= 3)[c > 100].all()


def test_a_way_stays_off_the_other_reaches_lines():
    # Reach 2 runs down the bend's floor: reach 1's way isn't over it
    dem, axis = canyon()
    floor = [(int(axis[c]), c) for c in range(70, COLS)]
    src = network(30.0, [(1, -1, [(RIVER + 1, 0), (RIVER + 1, COLS - 1)]), (2, -1, floor)])
    out, moved = take(src, dem)
    r, c = cells_of(out.set_index("riverId").geometry[1], 30.0)
    assert not (set(zip(r.tolist(), c.tolist())) & set(floor[12:48]))
    assert out.set_index("riverId").geometry[2].equals(src.geometry[1])


def falling(height=500.0):
    """Ground that falls east 0.3 m a km, so that a line alone runs that way."""
    return height - np.mgrid[0:ROWS, 0:COLS][1] * 0.01


def test_a_river_below_a_pit_keeps_its_meanders():
    # The top of the line has a pit 25 m deep, so the burn would cut all of the river below it that deep. The way across
    # the necks of its meanders is cut as deep: it is only shorter
    dem = falling()
    dem[RIVER, 3:6] -= 25
    meanders = [(RIVER, 0)]
    for c in range(10, 190, 12):
        meanders += [(RIVER, c), (RIVER - 14, c), (RIVER - 14, c + 6), (RIVER, c + 6)]
    src = network(30.0, [(1, -1, meanders + [(RIVER, COLS - 1)])])
    assert take(src, dem)[1] == []


def test_one_bump_on_a_river_cut_a_few_metres_moves_no_more_than_search_m_of_it():
    # 5 m of cut all along, more than ground_m, and one bump on the line, with a lower channel all along beside it
    dem = falling(505)
    dem[RIVER, 0:3] -= 5
    dem[RIVER - 1, 3:] -= 5
    dem[RIVER, 100:103] += 30
    src = network(30.0, [(1, -1, [(RIVER, 0), (RIVER, COLS - 1)])])
    out, moved = take(src, dem)
    assert moved == [1]
    r, c = cells_of(out.geometry[0], 30.0)
    off = c[r != RIVER]
    assert off.min() >= 100 - 500 / 30 - 1 and off.max() <= 102 + 500 / 30 + 1


@pytest.mark.parametrize("shape, moves", [("peak", False), ("plateau", True)])
def test_a_line_takes_another_channel_only_from_well_above_it(shape, moves):
    # High ground 600 m long and 720 m across on the line, 30 m up, and as low a way round it. Where it is a hump, that
    # high only at its top, the DEM may have it on the river; where the line is that high all along, it is up a wall
    dem = falling()
    up = np.full(20, 30.0) if shape == "plateau" else 30 - 3 * np.abs(np.arange(20) - 9.5)
    dem[RIVER - 12:RIVER + 13, 100:120] += up
    src = network(30.0, [(1, -1, [(RIVER, 0), (RIVER, COLS - 1)])])
    assert take(src, dem)[1] == ([1] if moves else [])


@pytest.mark.parametrize("water_on, moves", [("line", False), ("way", True), (None, True)])
def test_a_line_on_the_land_covers_water_stays(water_on, moves):
    dem, axis = canyon()
    land = np.full(dem.shape, 60, np.uint8)
    cols = np.arange(COLS)
    if water_on is not None:
        land[RIVER if water_on == "line" else axis, cols] = 80
    src = network(30.0, [(1, -1, [(RIVER, 0), (RIVER, COLS - 1)])])
    asked = []
    out, moved = take(src, dem, land=lambda: asked.append(1) or land)
    assert moved == ([1] if moves else []) and len(asked) == 1
    # Read only where there is a lower way, and not used on another grid
    flat = np.full(dem.shape, 500.0)
    assert take(src, flat, land=lambda: asked.append(1) or land)[1] == [] and len(asked) == 1
    assert take(src, dem, land=land[1:])[1] == [1]


def test_a_diagonal_step_isnt_cut_through_the_cells_beside_it():
    # A river down a diagonal, its line from cell to cell, between walls 80 m high: the burn doesn't cut those, and the
    # line crosses the corner between them
    dem = np.full((ROWS, COLS), 580.0)
    k = np.arange(ROWS)
    dem[k, 99 - k] = 500 - 0.1 * k
    src = network(30.0, [(1, -1, [(i, 99 - i) for i in k])])
    out, moved = take(src, dem)
    assert moved == [] and out is src


def test_the_rest_of_a_line_keeps_its_vertices():
    # Vertices off the middles of their cells, and far apart: the burn cuts what it did but where the line is moved
    dem, _ = canyon()
    src = network(30.0, [(1, -1, [(RIVER + 0.3, 0.2), (RIVER - 0.4, 40.3), (RIVER, 100), (RIVER + 0.2, 160.4),
                                  (RIVER, COLS - 1)])])
    out, moved = take(src, dem)
    assert moved == [1]
    before, after = (shapely.get_coordinates(x.geometry[0]) for x in (src, out))
    kept = [0, 1, 3, 4]  # all but the one up the wall
    assert (before[kept][:, None] == after[None]).all(2).any(1).all()
    x = (after[:, 0] - 500000.0) / 30
    assert (x < 75).sum() == 2 and (x > 125).sum() == 2


@pytest.mark.parametrize("whole, moves", [(True, True), (False, False)])
def test_a_line_isnt_moved_where_the_burn_doesnt_cut_it(whole, moves):
    dem, _ = canyon()
    src = network(30.0, [(1, -1, [(RIVER, 0), (RIVER, COLS - 1)])])
    src[WHOLE_LINE_COLUMN] = whole
    assert take(src, dem, burn_gap_m=100.0)[1] == ([1] if moves else [])


def test_a_way_doesnt_go_down_another_valley_and_climb_back_out():
    # High ground on the line, 30 m up, and beside it only a valley 25 m lower than the river, which it would come back
    # to. All of the river below would be cut that deep
    dem = falling()
    dem[:, 100:120] += 30
    dem[RIVER - 8:RIVER - 4, 95:125] = 475
    dem[RIVER - 8:RIVER, 95:100] = dem[RIVER - 8:RIVER, 120:125] = 475
    src = network(30.0, [(1, -1, [(RIVER, 0), (RIVER, COLS - 1)])])
    assert take(src, dem)[1] == []


@pytest.mark.parametrize("cells, moves", [(2, False), (6, True)])
def test_a_line_that_clips_a_cell_of_a_bluff_stays(cells, moves):
    dem = falling()
    dem[RIVER:, 100:100 + cells] += 25
    src = network(30.0, [(1, -1, [(RIVER, 0), (RIVER, COLS - 1)])])
    assert take(src, dem)[1] == ([1] if moves else [])

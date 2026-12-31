"""
Closed basins drain to their lowest cells, not over their rims (nencarta.tasks.closed_basins).

Each DEM is a slope down to the east edge with a bowl in it, on test_stream_relocation's 30 m grid.
"""
import numpy as np
import pandas as pd
import pytest
from shapely.geometry import LineString, MultiLineString

from test_burn_and_move_streams import centre, misplaced_watershed, read_d8_paths, write_raster
from test_stream_relocation import COLS, GT, ROWS, line, network, utm_wkt

from nencarta.core.raster import Raster
from nencarta.core.vector import Vector
from nencarta.tasks.closed_basins import closed_basin_sinks
from nencarta.tasks.move_streams import burn_streams_and_move_streams, fill_depressions

BOWL = (60, 100)  # the bowl's lowest cell


def bowl(depth=20.0, radius=30, second=None, second_m=12.0):
    """Ground falling 0.1 m a column to the east, with a bowl ``depth`` below it. ``second``: another bowl's lowest cell
    within the first, ``second_m`` below the ground around it."""
    rows, cols = np.mgrid[0:ROWS, 0:COLS]
    dem = 100 - 0.1 * cols
    dem = dem - depth * np.clip(1 - np.hypot(rows - BOWL[0], cols - BOWL[1]) / radius, 0, None)
    if second is not None:
        dem = dem - second_m * np.clip(1 - np.hypot(rows - second[0], cols - second[1]) / 6, 0, None)
    return dem


def sinks_of(src, dem, ends=None):
    valid = np.ones(dem.shape, bool)
    filled = fill_depressions(dem, valid)
    sinks = closed_basin_sinks(src, lambda: set(src.riverId) if ends is None else ends, dem, filled, GT, utm_wkt(),
                               "riverId", "nextRiverId", valid)
    return [divmod(int(s), COLS) for s in sinks], filled


def test_a_basin_a_river_ends_in_drains_to_its_lowest_cell():
    dem = bowl()
    src = network([(1, -1, line((60, 40), (60, 95)), 50.0)])
    sinks, filled = sinks_of(src, dem)
    assert sinks == [BOWL]
    # Filled as with the sink off the DEM: nothing stands in the bowl any more
    valid = np.ones(dem.shape, bool)
    valid[BOWL] = False
    assert np.allclose(filled[valid], fill_depressions(dem, valid)[valid])
    assert (filled - dem).max() < 0.5


@pytest.mark.parametrize("why", ["a river goes on out", "left out below", "shallow"])
def test_other_depressions_stay_filled(why):
    dem = bowl(depth=6.0 if why == "shallow" else 20.0)
    src = network([(1, -1, line((60, 40), (60, 95)), 50.0)])
    ends = None
    if why == "a river goes on out":  # as in the valley above a dam
        src = network([(1, -1, line((60, 40), (60, 95)), 50.0), (2, -1, line((40, 90), (60, 105), (60, COLS - 2)), 90.0)])
    elif why == "left out below":
        ends = set()

    sinks, filled = sinks_of(src, dem, ends)
    assert sinks == [] and np.array_equal(filled, fill_depressions(dem, np.ones(dem.shape, bool)))


def test_a_basin_within_a_basin_drains_too_if_a_river_ends_in_it():
    dem = bowl(second=(60, 82))
    main, side = (1, -1, line((30, 100), (58, 100)), 50.0), (2, -1, line((60, 60), (60, 82)), 20.0)
    assert sinks_of(network([main]), dem)[0] == [BOWL]
    assert sinks_of(network([main, side]), dem)[0] == [(60, 82), BOWL]


def test_a_basin_drains_to_the_low_its_river_ends_in_not_to_a_deeper_pit():
    # A pit no river runs to, 2 m below the floor the river ends on, with a sill between: drained to the pit alone, the
    # floor stays filled up to the sill
    dem = bowl(second=(60, 82), second_m=16.0)
    assert dem[60, 82] < dem[BOWL]
    sinks, filled = sinks_of(network([(1, -1, line((30, 100), (58, 100)), 50.0)]), dem)
    assert sinks == [BOWL]
    assert filled[58, 100] - dem[58, 100] < 0.5


def test_a_river_that_grazes_a_low_doesnt_keep_the_river_that_ends_there_from_draining_it():
    dem = bowl(second=(60, 82))
    main, side = (1, -1, line((45, 72), (56, 84), (60, 100)), 50.0), (2, -1, line((60, 60), (60, 82)), 20.0)
    assert sinks_of(network([main, side]), dem)[0] == [(60, 82), BOWL]


def test_a_river_into_a_closed_basin_is_moved_down_to_its_floor(workspace_tmp):
    workspace = misplaced_watershed(workspace_tmp, relocate=True)
    dem = Raster(workspace.assigned_dem).read_array()
    rows, cols = np.mgrid[0:60, 0:120]
    # The valley falls 25 m to column 90 and then climbs 30 m: 23, drawn to column 92, ends in a basin
    dem = (dem + 0.2 * (119 - cols) + 1.25 * np.clip(cols - 90, 0, None)).astype(np.float32)
    write_raster(workspace.assigned_dem, dem, nodata=-9999.0)
    source = Vector(workspace.DEM_StrmShp).to_geopandas()
    source.loc[source.LINKNO == 23, "geometry"] = LineString([centre(30, 92), centre(30, 80)])
    source.to_file(workspace.DEM_StrmShp)
    burn_streams_and_move_streams(workspace)

    _, raster, streams = read_d8_paths(workspace)
    assert set(streams.LINKNO) == {21, 22, 23}
    assert np.nonzero(raster == 23)[1].max() <= 91  # it ends on the floor, and doesn't climb out of the basin
    fixed, filled = Raster(workspace.fixed_dem).read_array(), Raster(workspace.filled_dem).read_array()
    assert (fixed > 0).all()  # the sink has its height, or ARC would take it for the sea
    assert (filled > 0).all() and filled[30, 80] < dem[30, 80] + 1


@pytest.mark.parametrize("in_the_basin", [True, False])
def test_a_river_ends_in_a_basin_its_last_reach_is_drawn_across_in_pieces(workspace_tmp, in_the_basin):
    # As across a playa's lakes: the last reach, in two pieces, is left out, and the river ends where it does all the
    # same if it is all in the basin. With a piece up on the valley's side it may go on out, and the basin stays filled
    workspace = misplaced_watershed(workspace_tmp, relocate=True)
    workspace.configs.drop_multilinestrings = True
    dem = Raster(workspace.assigned_dem).read_array()
    rows, cols = np.mgrid[0:60, 0:120]
    dem = (dem + 0.2 * (119 - cols) + 1.25 * np.clip(cols - 90, 0, None)).astype(np.float32)
    write_raster(workspace.assigned_dem, dem, nodata=-9999.0)
    source = Vector(workspace.DEM_StrmShp).to_geopandas()
    source.loc[source.LINKNO == 23, "geometry"] = LineString([centre(30, 88), centre(30, 80)])
    source.loc[source.LINKNO == 23, "DSLINKNO"] = 24
    row = 32 if in_the_basin else 2
    last = source[source.LINKNO == 23].assign(LINKNO=24, DSLINKNO=-1, geometry=[MultiLineString(
        [[centre(30, 90), centre(30, 88)], [centre(row, 91), centre(row, 89)]])])
    pd.concat([source, last]).to_file(workspace.DEM_StrmShp)
    burn_streams_and_move_streams(workspace)

    filled = Raster(workspace.filled_dem).read_array()
    assert (filled[30, 80] < dem[30, 80] + 1) == in_the_basin

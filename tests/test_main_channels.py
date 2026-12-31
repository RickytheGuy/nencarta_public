"""
Moving big rivers out of side channels into the main one beside it (nencarta.tasks.main_channels).

Each test has a river 13 cells wide and a channel 3 cells wide that leaves it and comes back, the water of both level, on
test_stream_relocation's 30 m grid, and a source network that draws the river down the narrow one.
"""
import numpy as np
import pytest

from test_stream_relocation import CELL, COLS, GT, ROWS, cells_of, line, network, utm_wkt

from nencarta.tasks.main_channels import take_main_channels

BIG_KM2 = 1e6  # a river expected 1,100 m wide, whose main channel is at least 220 m, 8 cells, wide
MAIN = 60  # the main channel's middle row


def forked(side=10, first=40, last=160, dam=None):
    """Ground at 20 m with a river 13 cells wide along row MAIN, its water at 10 m, and a channel 3 cells wide leaving it
    at column ``first`` for row ``side`` and coming back to it at column ``last``. ``dam``: columns of ground across the
    main channel, its water 1 m lower below them."""
    rows, cols = np.mgrid[0:ROWS, 0:COLS]
    dem = 20 + 0.013 * rows + 0.017 * cols
    dem[MAIN - 6:MAIN + 7, :] = 10.0
    dem[side - 1:side + 2, first - 1:last + 2] = 10.0
    dem[side - 1:MAIN - 6, first - 1:first + 2] = 10.0
    dem[side - 1:MAIN - 6, last - 1:last + 2] = 10.0
    if dam is not None:
        dem[MAIN - 6:MAIN + 7, dam[0]:dam[1]] = 20.0
        dem[MAIN - 6:MAIN + 7, dam[1]:] = 9.0
    return dem


def down_the_side(side=10, first=40, last=160):
    """The river as reaches 1 (above the fork), 2 (down the side channel) and 3 (below it), and reach 4 flowing into the
    side channel halfway down it."""
    half = (first + last) // 2
    return network([
        (1, 2, line((MAIN, 2), (MAIN, first)), BIG_KM2),
        (2, 3, line((MAIN, first), (side, first), (side, last), (MAIN, last)), BIG_KM2 + 1),
        (3, -1, line((MAIN, last), (MAIN, COLS - 3)), BIG_KM2 + 2),
        (4, 2, line((side - 8, half), (side, half)), 5.0),
    ])


def main_channels(src, dem, **kwargs):
    return take_main_channels(src, dem, GT, utm_wkt(), "riverId", "nextRiverId", "area", **kwargs)


def test_a_big_river_down_a_side_channel_takes_the_main_one():
    src = down_the_side()
    out, redrawn = main_channels(src, forked())
    assert 2 in redrawn
    rows, cols = cells_of(out.geometry[1])
    assert (np.abs(rows - MAIN) <= 6).all() and cols.min() <= 45 and cols.max() >= 155
    # Drawn as before, downstream end first, and still joined to the reaches above and below
    assert cols[0] > cols[-1]
    lines = dict(zip(out.riverId, out.geometry))
    assert lines[1].distance(lines[2]) < CELL and lines[2].distance(lines[3]) < CELL


def test_the_reach_above_runs_on_to_where_the_next_one_starts():
    # Reach 3 starts on the side channel, but most of it is below where the channels meet, so it keeps its line there. The
    # way down the main channel ends within half its width of that line, and reach 2 goes on to it
    src = down_the_side()
    src.loc[1, "geometry"] = line((MAIN, 40), (10, 40), (10, 160), (30, 160))
    src.loc[2, "geometry"] = line((30, 160), (MAIN, 160), (MAIN, COLS - 3))
    out, redrawn = main_channels(src, forked())
    lines = dict(zip(out.riverId, out.geometry))
    assert {2, 3} <= set(redrawn)
    assert cells_of(lines[3])[0].min() >= MAIN - 6
    assert lines[2].distance(lines[3]) < 1e-6


def test_a_reach_flowing_into_the_side_channel_runs_on_down_it():
    src = down_the_side()
    out, redrawn = main_channels(src, forked())
    assert 4 in redrawn
    rows, cols = cells_of(out.geometry[3])
    on_side = (rows == 10) & (cols > 100) & (cols < 155)
    assert on_side.sum() > 40  # on along the side channel
    assert np.abs(rows[0] - MAIN) <= 6  # to the main one, where it flows into the reach there
    joined = out.nextRiverId[3]
    assert joined in (2, 3) and out.geometry[3].distance(dict(zip(out.riverId, out.geometry))[joined]) < CELL


@pytest.mark.parametrize("change", ["canyon", "island", "small", "coarse heights"])
def test_a_river_stays_where_it_is_without_a_wider_channel_beside_it(change):
    src, dem = down_the_side(), forked()
    if change == "canyon":  # the only channel: narrow, but there is no other
        dem[MAIN - 6:MAIN + 7, 50:150] = 20.0
    elif change == "island":  # 1,300 m along it
        src, dem = down_the_side(side=46, first=80, last=110), forked(side=46, first=80, last=110)
    elif change == "small":
        src["area"] /= 100
    else:  # whole metres: most of the land is as flat as the water
        dem = np.round(dem)

    out, redrawn = main_channels(src, dem, network=None if change != "small" else pytest.fail)
    assert redrawn == [] and out is src


@pytest.mark.parametrize("width, crossed", [(8, True), (20, False)])
def test_a_dam_on_the_main_channel_is_crossed_but_not_wider_ground(width, crossed):
    out, redrawn = main_channels(down_the_side(), forked(dam=(100, 100 + width)))
    assert (2 in redrawn) == crossed


def test_a_river_is_followed_through_the_reaches_left_out():
    whole = down_the_side()
    src = whole[whole.riverId != 1].reset_index(drop=True)
    # Reach 2 starts partway down the side channel, and reach 1, left out, is what left the main one
    whole.loc[0, "geometry"] = line((MAIN, 2), (MAIN, 40), (10, 40), (10, 50))
    whole.loc[1, "geometry"] = src.loc[0, "geometry"] = line((10, 50), (10, 160), (MAIN, 160))
    assert main_channels(src, forked())[1] == []
    out, redrawn = main_channels(src, forked(), network=lambda: whole)
    assert 2 in redrawn and 1 not in redrawn and list(out.riverId) == [2, 3, 4]
    assert (np.abs(cells_of(out.geometry[0])[0] - MAIN) <= 6).all()


def test_a_reach_flowing_into_one_left_out_is_not_carried_down_its_line():
    # Its line wasn't checked against the DEM, so the reach stays as it is, and so does the network
    whole = down_the_side()
    src = whole[whole.riverId != 2].reset_index(drop=True)
    out, redrawn = main_channels(src, forked(), network=lambda: whole)
    assert 4 not in redrawn
    assert out.geometry[2].equals(src.geometry[2]) and out.nextRiverId[2] == 2


def test_a_big_river_joining_a_side_channel_finds_its_own_main_channel():
    # Drawn into the first river's side channel, while its own main channel runs on across that one into the first's
    dem = forked()
    dem[0:MAIN - 6, 101:114] = 10.0
    src = down_the_side()
    src.loc[3, "area"], src.loc[3, "geometry"] = BIG_KM2 / 2, line((0, 107), (10, 107))
    out, _ = main_channels(src, dem)
    rows, cols = cells_of(out.geometry[3])
    assert ((np.abs(cols - 107) <= 6) | (np.abs(rows - MAIN) <= 6)).all()  # on none of the side channel
    lines = dict(zip(out.riverId, out.geometry))
    assert np.abs(cells_of(lines[2])[0] - MAIN).max() <= 12  # nor is the first
    assert lines[4].distance(lines[out.nextRiverId[3]]) < 2 * CELL


def test_a_side_channel_that_only_touches_the_main_one_is_left_alone():
    # Back on the main channel for 300 m, the river leaves it again for good: moved out of the first stretch alone, it
    # would cross back to the side channel
    dem = forked(last=100)
    dem[9:12, 109:] = 10.0
    dem[9:MAIN - 6, 109:112] = 10.0
    src = network([(1, 2, line((MAIN, 2), (MAIN, 40), (10, 40), (10, 100), (MAIN, 100), (MAIN, 110)), BIG_KM2),
                   (2, -1, line((MAIN, 110), (10, 110), (10, COLS - 3)), BIG_KM2 + 1)])
    assert main_channels(src, dem)[1] == []
    # Without that second side channel, it is moved
    src.loc[1, "geometry"] = line((MAIN, 110), (MAIN, COLS - 3))
    assert 1 in main_channels(src, dem)[1]


def test_a_side_channel_as_wide_as_a_big_river_must_be_still_gives_way_to_a_far_wider_one():
    # The side channel is 9 cells wide, 270 m, over the 220 m the main channel must be at least: as the St. Lawrence's at
    # Sorel. The main one is 13 cells, 390 m, too narrow to be asked for, until it is as wide as the river goes: 17 cells
    dem = forked(side=16)
    dem[12:21, 36:165] = 10.0
    dem[12:MAIN - 6, 36:45] = dem[12:MAIN - 6, 156:165] = 10.0
    src = down_the_side(side=16)
    assert main_channels(src, dem)[1] == []
    dem[MAIN - 8:MAIN + 9, :] = 10.0
    out, redrawn = main_channels(src, dem)
    assert 2 in redrawn
    assert (np.abs(cells_of(out.geometry[1])[0] - MAIN) <= 8).all()


def test_a_reach_that_ends_well_off_the_main_channel_runs_on_down_the_side_one():
    # That main channel is found with a share of 440 m of this river's 1,100. Reach 4 ends in the side channel 600 m
    # from it, and was taken to end by it: within twice the share's width, not twice the least, 220 m
    dem = forked(side=16)
    dem[12:21, 36:165] = 10.0
    dem[12:MAIN - 6, 36:45] = dem[12:MAIN - 6, 156:165] = 10.0
    dem[MAIN - 8:MAIN + 9, :] = 10.0
    src = down_the_side(side=16)
    src.loc[3, "geometry"] = line((MAIN - 20, 20), (MAIN - 20, 40))
    out, redrawn = main_channels(src, dem)
    lines = dict(zip(out.riverId, out.geometry))
    assert {2, 4} <= set(redrawn)
    assert lines[4].distance(lines[out.nextRiverId[3]]) < CELL

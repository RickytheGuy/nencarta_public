"""Stream beds that run downhill after the streams are moved (nencarta.tasks.stream_beds)."""
from itertools import pairwise, product

import numpy as np
import pytest

from nencarta.tasks.stream_beds import _nearest_falling, cut_to_the_fill, run_beds_downhill, stream_segments

EAST, SOUTH = 2, 8  # D8 codes


def river(bed, ground=None):
    """A river east along the middle row of a 5-row grid, its bed ``bed`` and the ground before the burn ``ground``; the
    land beside it is 50 m higher, uneven."""
    bed = np.asarray(bed, np.float32)
    land = 200 + np.arange(5 * bed.size, dtype=np.float32).reshape(5, -1) % 7
    fixed, before = land.copy(), land.copy()
    fixed[2], before[2] = bed, bed if ground is None else ground
    streams = np.zeros(fixed.shape, np.int32)
    streams[2] = 7
    return fixed, before, streams, np.full(fixed.shape, EAST, np.int16)


def run(fixed, before, streams, flowdir, area=None, off=None):
    return run_beds_downhill(fixed, before, streams, flowdir, area or {7: 10.0}, np.ones(fixed.shape, bool),
                             (np.full(fixed.shape[0], 30.0), 30.0), off)


def test_a_hump_is_cut_to_the_bed_above_it():
    bed = np.linspace(100, 90, 41)
    humped = bed.copy()
    humped[20:23] += 12
    fixed, before, streams, flowdir = river(humped)
    assert run(fixed, before, streams, flowdir) == 3
    assert np.diff(fixed[2]).max() <= 0.5  # the bed's fall along the hump
    unchanged = np.r_[0:20, 23:41]
    assert np.array_equal(fixed[2, unchanged], humped.astype(np.float32)[unchanged])
    assert np.array_equal(fixed[[0, 1, 3, 4]], before[[0, 1, 3, 4]])


def test_a_stretch_burned_too_low_is_put_back_to_the_ground():
    ground = np.linspace(100, 90, 41)
    bed = ground.copy()
    bed[10:15] -= 8  # burned; the stream leaves the burned line at column 15
    fixed, before, streams, flowdir = river(bed, ground)
    run(fixed, before, streams, flowdir)
    assert (np.diff(fixed[2]) <= 0).all()
    assert (fixed[2] <= before[2]).all() and np.abs(fixed[2, 15:] - before[2, 15:]).max() == 0
    assert (fixed[2, 10:15] == fixed[2, 15]).all()


def test_a_hollow_the_dem_has_stays_a_pool():
    bed = np.linspace(100, 90, 41)
    bed[10:15] -= 8
    fixed, before, streams, flowdir = river(bed)
    assert run(fixed, before, streams, flowdir) == 0


@pytest.mark.parametrize("depth, width, put_back", [(40, 9, True), (40, 1, False), (15, 9, False)])
def test_the_bed_below_a_mine_pit_comes_back_to_the_ground(depth, width, put_back):
    # The burn never climbs, so past a mine pit it cut the ground as low as the pit, up to the next water it leaves. The
    # bed stayed there, a trench as deep as the pit. Below a narrow or shallow hollow it stays: in a wooded canyon
    # FABDEM's ground is too high, and the hollow is where it shows the river
    ground = np.linspace(100, 90, 81)
    ground[8:17] -= depth
    bed = ground.copy()
    bed[17:35] = ground[16]
    fixed, before, streams, flowdir = (np.pad(a, ((4, 4), (0, 0)), "edge") for a in river(bed, ground))
    streams[:] = np.where(np.arange(13)[:, None] == 6, 7, 0)
    pit = slice(6 - width // 2, 7 + width // 2)
    fixed[pit, 8:17] = before[pit, 8:17] = ground[8:17]
    run(fixed, before, streams, flowdir)
    assert np.array_equal(fixed[6, :17], before[6, :17])
    assert (np.abs(fixed[6, 17:35] - before[6, 17:35]).max() < 5) == put_back
    if put_back:
        assert (np.diff(fixed[6, 17:]) <= 0).all() and (fixed[6] <= before[6]).all()


def test_a_stretch_put_back_to_uneven_ground_climbs_no_more_than_it_did():
    ground = np.linspace(100, 90, 41)
    ground[[11, 13]] -= [3, 5]  # as where a canyon's walls are in the other cells
    bed = ground.copy()
    bed[10:15] = 88
    fixed, before, streams, flowdir = river(bed, ground)
    run(fixed, before, streams, flowdir)
    assert (np.diff(fixed[2, :16])[:14] <= 0).all() and (fixed[2, 10:13] > 92).all()


def test_a_bed_above_the_filled_dem_is_cut_to_it():
    fixed, _, streams, _ = river(np.linspace(100, 90, 41))
    filled = fixed.copy()
    filled[2, 10:13] -= [0.5, 8, 9]
    filled[2, 30], valid = -9999, np.ones(fixed.shape, bool)
    valid[2, 30] = False
    before = fixed.copy()
    assert cut_to_the_fill(fixed, filled, streams, valid) == 2
    assert np.array_equal(np.argwhere(fixed != before), [[2, 11], [2, 12]]) and fixed[2, 11] == filled[2, 11]


def test_climbs_under_a_metre_and_lakes_are_left_alone():
    bed = np.linspace(100, 90, 41)
    bed[20] += 1.0
    fixed, before, streams, flowdir = river(bed)
    assert run(fixed, before, streams, flowdir) == 0
    bed[20] += 30
    fixed, before, streams, flowdir = river(bed)
    off = np.zeros(fixed.shape, bool)
    off[2, 18:22] = True
    assert run(fixed, before, streams, flowdir, off=off) == 0


def test_level_water_is_not_cut_for_the_ground_beside_it():
    # The bed comes to a river's level water, 30 cells of it, from 40 cells of its own 3 m below: cut, or put back?
    ground = np.r_[np.linspace(110, 100.5, 40), np.full(30, 100.0)]
    bed = ground.copy()
    bed[20:40] = 97.0
    fixed, before, streams, flowdir = river(bed, ground)
    before[1:4, 40:] = fixed[1:4, 40:] = 100.0
    run(fixed, before, streams, flowdir)
    assert (fixed[2, 40:] == 100).all() and (fixed[2, 20:40] >= 100).all()


def test_the_larger_river_goes_on_at_a_junction_and_the_other_keeps_its_mouth():
    fixed, before, streams, flowdir = river(np.linspace(100, 90, 41))
    streams[:2, 20] = 9
    flowdir[:2, 20] = SOUTH
    streams[2, 20:] = 8
    fixed[:2, 20] = before[:2, 20] = [96, 80]  # the tributary's mouth is below the river
    fixed[2, 20:23] = before[2, 20:23] = [105, 106, 104]
    run(fixed, before, streams, flowdir, {7: 10.0, 8: 15.0, 9: 5.0})
    assert np.diff(fixed[2]).max() <= 0.5 and fixed[1, 20] == 80
    starts, start_ends, cells, ends = stream_segments(streams, flowdir, np.ones(fixed.shape, bool))
    assert ends.tolist()[-1] == cells.size == 43 and start_ends.tolist() == [0, 0, 2]
    assert sorted(starts.tolist()) == [41 + 20, 2 * 41 + 19] and cells[ends[1]] == 2 * 41 + 20


def test_the_nearest_falling_bed_is_the_least_change():
    # Against every bed made of the heights there are
    falling = np.array([x for x in product(range(10), repeat=6) if all(a >= b for a, b in pairwise(x))], float)
    rng = np.random.default_rng(1)
    for _ in range(12):
        bed = rng.integers(0, 6, 6).astype(float)
        top = bed + rng.integers(0, 4, 6)
        level, free = rng.random(6) < 0.2, rng.random(6) < 0.2

        def cost(x):
            cut = np.where(level, 250, 5) * np.clip(bed - x, 0, None)
            return (~free * (cut + np.clip(np.minimum(x, top) - bed, 0, None) + 15 * np.clip(x - top, 0, None))).sum()

        best = _nearest_falling(bed, top, level, free, 5, 15, 50)
        assert (np.diff(best) <= 0).all()
        assert cost(best) == pytest.approx(min(cost(x) for x in falling))

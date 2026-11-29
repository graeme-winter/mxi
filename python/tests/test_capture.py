"""mxeq capture: integration's boxes against the indexed strong spots
(Graeme, 29 November: a spot seen before its box in mxi-view)."""

import numpy as np

from mxeq import capture


def test_overruns_count_frames_and_pixels_outside_the_box():
    box = np.array([[10, 20, 10, 20, 5, 15]] * 3)
    spot = np.array(
        [
            [12, 18, 12, 18, 7, 12],  # inside
            [12, 18, 12, 18, 3, 12],  # two frames before
            [8, 22, 12, 18, 7, 17],  # two after, four pixels to the sides
        ]
    )
    before, after, side = capture.overruns(spot, box)
    assert list(before) == [0, 2, 0]
    assert list(after) == [0, 0, 2]
    assert list(side) == [0, 0, 4]


def test_each_spot_meets_the_nearest_box_of_its_index_and_experiment():
    box_id = np.array([0, 0, 0, 1])
    box_hkl = np.array([[1, 2, 3], [1, 2, 3], [4, 5, 6], [1, 2, 3]])
    box_z = np.array([10.0, 190.0, 50.0, 12.0])
    spot_id = np.array([0, 0, 1, 0])
    spot_hkl = np.array([[1, 2, 3], [1, 2, 3], [1, 2, 3], [7, 7, 7]])
    spot_z = np.array([185.0, 11.0, 11.0, 5.0])
    m = capture.match(spot_id, spot_hkl, spot_z, box_id, box_hkl, box_z)
    # The same reflection twice in a turn: each spot its own sighting; the
    # same index in another experiment its own; an index never predicted none.
    assert list(m) == [1, 0, 3, -1]


def test_strong_spots_with_an_early_tail_overrun_before_and_arrive_early():
    rng = np.random.default_rng(3)
    n = 4000
    box = np.tile([0, 10, 0, 10, 10, 20], (n, 1))
    strength = rng.exponential(1000.0, n)
    strong = strength > np.quantile(strength, 0.75)
    # A strong spot keeps an early tail of two frames; a weak one its peak.
    spot = np.tile([2, 8, 2, 8, 12, 18], (n, 1))
    spot[strong, 4] = 8
    dz = np.where(strong, -0.3, 0.1)
    d = rng.uniform(1.5, 20.0, n)
    t = rng.uniform(1.0, 3.0, n)
    r = capture.analyse_arrays(spot, box, d, t, strength, bins=4, dz=dz)
    weakest, strongest = r.by_strength[0], r.by_strength[-1]
    assert weakest.frac_before == 0.0
    assert strongest.frac_before > 0.95 and abs(strongest.frames_before - 2.0) < 1e-9
    assert strongest.dz < 0 < weakest.dz
    assert r.overall.frac_after == 0.0


def test_a_spot_deeper_than_twice_its_box_is_set_aside():
    box = np.tile([0, 10, 0, 10, 10, 20], (4, 1))
    spot = np.tile([2, 8, 2, 8, 12, 18], (4, 1))
    spot[0, 4], spot[0, 5] = 0, 300  # a streak or merged spots, not one spot
    d, t, strength = np.full(4, 3.0), np.full(4, 1.2), np.arange(4.0) + 1
    r = capture.analyse_arrays(spot, box, d, t, strength, bins=1)
    assert r.overlong == 1 and r.matched == 3
    assert r.overall.frac_before == 0.0 and r.overall.frac_after == 0.0

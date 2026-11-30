"""mxi-kabsch: the indexed spots in Kabsch space (mxi_ui/kabsch.py; Graeme,
29 November)."""

import os
import sys

import numpy as np
import pytest

BUILD = os.environ.get("MXI_BUILD", "build")
sys.path.insert(0, BUILD)


def points_file(path, sigma_d=0.03, sigma_m=0.1):
    """Two spots: one at zeta 1, a pixel at its centre with an image eps3
    0.1 wide about it; one at zeta 0.5 off centre by (0.01, 0.02, 0.05)."""
    import h5py

    with h5py.File(path, "w") as f:
        p = f.create_group("points")
        p["spot"] = np.array([0, 0, 1], np.int32)
        p["e1"] = np.array([0.0, 0.01, 0.01], np.float32)
        p["e2"] = np.array([0.0, 0.0, 0.02], np.float32)
        p["e3"] = np.array([0.0, 0.0, 0.05], np.float32)
        p["e3_width"] = np.array([0.1, 0.1, 0.05], np.float32)
        p["counts"] = np.array([30.0, 10.0, 8.0], np.float32)
        p["mask"] = np.array([5, 3, 5], np.uint8)
        s = f.create_group("spots")
        s["row"] = np.array([0, 1])
        s["first"] = np.array([0, 2])
        s["count"] = np.array([2, 1])
        s["panel"] = np.array([0, 0], np.int32)
        for name, values in (
            ("d", [5.0, 2.0]),
            ("zeta", [1.0, -0.5]),
            ("tan_theta", [0.1, 0.25]),
            ("x", [10.0, 20.0]),
            ("y", [10.0, 20.0]),
            ("z", [5.0, 6.0]),
            ("phi", [0.5, 0.6]),
            ("strength", [30.0, 8.0]),
            ("centroid_e1", [0.0, 0.01]),
            ("centroid_e2", [0.0, 0.02]),
            ("centroid_e3", [0.0, 0.05]),
        ):
            s[name] = np.array(values)
        f.attrs["sigma_d"] = sigma_d
        f.attrs["sigma_m"] = sigma_m
        f.attrs["osc_width"] = 0.1
    return str(path)


def kabsch():
    from mxi_ui import kabsch as k

    return k


def test_each_spot_sums_to_one_and_eps3_spreads_over_its_image(tmp_path):
    k = kabsch()
    data = k.load(points_file(tmp_path / "p.h5"))
    chosen = k.choose(data)
    cube, edges = k.binned(data, chosen, k.Options(n=21))
    assert cube.sum() == pytest.approx(2.0), "two spots, each to one"
    # The first spot's pixel at the centre: its image 0.1 wide in eps3, the
    # bins 2 * 0.5 / 21 = 0.048 wide, so spread over three bins.
    along3 = cube[10, 10, :]
    assert np.count_nonzero(along3 > 1e-9) == 3
    assert along3.sum() == pytest.approx(1.0, rel=1e-6)


def test_background_pixels_only_when_asked_and_counts_unnormalised(tmp_path):
    k = kabsch()
    data = k.load(points_file(tmp_path / "p.h5"))
    chosen = k.choose(data)
    raw = k.Options(n=21, normalise=False, foreground=False)
    cube, _ = k.binned(data, chosen, raw)
    assert cube.sum() == pytest.approx(48.0)
    cube, _ = k.binned(data, chosen, k.Options(n=21, normalise=False))
    assert cube.sum() == pytest.approx(38.0), "the background pixel left out"


def test_centroids_rotation_angle_and_sigmas(tmp_path):
    k = kabsch()
    data = k.load(points_file(tmp_path / "p.h5"))
    only_second = np.array([False, True])
    _e1, _e2, lo, hi, _w = k.coordinates(data, only_second, k.Options())
    assert lo[0] == pytest.approx(0.025) and hi[0] == pytest.approx(0.075)
    e1, e2, lo, hi, _w = k.coordinates(data, only_second, k.Options(centroid=True))
    assert e1[0] == pytest.approx(0.0, abs=1e-7) and lo[0] == pytest.approx(-0.025)
    # In the rotation angle: eps3 / zeta, zeta -0.5, the ends sorted.
    _e1, _e2, lo, hi, _w = k.coordinates(data, only_second, k.Options(rotation=True))
    assert lo[0] == pytest.approx(-0.15) and hi[0] == pytest.approx(-0.05)
    e1, _e2, lo, _hi, _w = k.coordinates(data, only_second, k.Options(scaled=True))
    assert e1[0] == pytest.approx(0.01 / 0.03) and lo[0] == pytest.approx(0.25)


def test_spots_chosen_by_resolution_crossing_and_strength(tmp_path):
    k = kabsch()
    data = k.load(points_file(tmp_path / "p.h5"))
    assert list(k.choose(data, d=(3.0, 10.0))) == [True, False]
    assert list(k.choose(data, t=(1.5, 3.0))) == [False, True]
    assert list(k.choose(data, strength=(10.0, 100.0))) == [True, False]


def test_the_models_curve_is_a_unit_gaussian_when_scaled(tmp_path):
    k = kabsch()
    data = k.load(points_file(tmp_path / "p.h5"))
    chosen = k.choose(data)
    options = k.Options(scaled=True, n=81, half=6.0)
    _cube, edges = k.binned(data, chosen, options)
    curves = k.model(data, chosen, options, edges)
    centres = 0.5 * (edges[0][1:] + edges[0][:-1])
    sd = np.sqrt(np.sum(curves[0] * centres**2))
    assert sd == pytest.approx(1.0, rel=0.02)
    assert curves[2].sum() == pytest.approx(1.0)


def test_the_window_draws_every_way(tmp_path):
    tkinter = pytest.importorskip("tkinter")
    try:
        root = tkinter.Tk()
    except tkinter.TclError:
        pytest.skip("no display")
    root.withdraw()
    from mxi_ui.kabsch import Viewer

    try:
        v = Viewer(root, points_file(tmp_path / "p.h5"))
        root.update()
        for var in (v.scaled, v.rotation, v.centroid, v.log, v.slice, v.one):
            var.set(True)
            v.redraw()
            root.update()
        assert "spot" in v.count.cget("text")
        assert len(v.photos) == 3
    finally:
        root.destroy()

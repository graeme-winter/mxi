"""mxeq pairwise-r: data sets scaled together, R a pair a shell.

Planted: data sets the same but for one scaled by 1.1, whose R must be 0.1 over
1.05 exactly; data sets of pure noise, which must read sqrt 2; isomorphous data
sets with Gaussian errors, whose R must be what their sigmas predict; and two
groups of crystals whose intensities differ more the higher the resolution,
which must be found apart, by more in the outer shells, and ordered together.
"""

import json

import gemmi
import numpy as np
import pytest

from mxeq import cli, pairwise
from mxeq import equivalents as eq
from mxeq.refl import ReflectionTable, write

HALL = " P 2 2"
CELL = (40.0, 50.0, 60.0)
SCALED = 1 << 26
OUTLIER = 1 << 23


def unique_hkl(d_min=2.5):
    a, b, c = CELL
    h = np.array(
        [
            (i, j, k)
            for i in range(0, int(a / d_min) + 1)
            for j in range(0, int(b / d_min) + 1)
            for k in range(0, int(c / d_min) + 1)
            if (i, j, k) != (0, 0, 0)
        ]
    )
    s2 = (h[:, 0] / a) ** 2 + (h[:, 1] / b) ** 2 + (h[:, 2] / c) ** 2
    return h[s2 <= 1 / d_min**2], s2[s2 <= 1 / d_min**2]


def observations(truth, hkl, rng, per=3, sigma=None):
    """Each unique reflection observed per times, under random operators of the
    group and Friedel; sigma None for exact values."""
    ops = [
        np.array(op.rot, dtype=np.int64) // op.DEN
        for op in gemmi.symops_from_hall(HALL).sym_ops
    ]
    idx = np.repeat(np.arange(len(hkl)), per)
    out = np.empty((len(idx), 3), dtype=np.int64)
    for n, i in enumerate(idx):
        out[n] = hkl[i] @ ops[rng.integers(len(ops))] * rng.choice([-1, 1])
    value = truth[idx].astype(float)
    var = np.ones(len(idx)) if sigma is None else np.full(len(idx), sigma**2)
    if sigma is not None:
        value = value + sigma * rng.normal(size=len(idx))
    return out, value, var


def loaded(intensities, sigma=None, per=3, seed=1, d_min=2.5):
    rng = np.random.default_rng(seed)
    hkl, _ = unique_hkl(d_min)
    sets = []
    for i, truth in enumerate(intensities):
        h, v, var = observations(truth(hkl), hkl, rng, per, sigma)
        sets.append(pairwise.DataSet(i, f"set{i}", h, v, var))
    a = np.diag(CELL)
    setting = np.linalg.inv(a)
    return pairwise.Loaded(HALL, sets, setting.T @ setting)


def test_a_scale_of_one_point_one_reads_its_exact_r():
    hkl, _ = unique_hkl()
    base = np.random.default_rng(5).exponential(1000.0, len(hkl)) + 10.0
    lookup = lambda f: (lambda h: f * base)  # noqa: E731
    result = pairwise.analyse(loaded([lookup(1.0), lookup(1.0), lookup(1.1)]), 4)
    for s in range(5):
        assert result.r[s, 0, 1] == pytest.approx(0.0, abs=1e-12)
        assert result.r[s, 0, 2] == pytest.approx(0.1 / 1.05, rel=1e-9)
        assert result.r[s, 2, 1] == result.r[s, 1, 2]
        assert np.isnan(result.r[s, 1, 1])


def test_pure_noise_reads_root_two():
    zero = lambda h: np.zeros(len(h))  # noqa: E731
    result = pairwise.analyse(loaded([zero, zero], sigma=50.0, per=1), 3)
    assert result.r[-1, 0, 1] == pytest.approx(np.sqrt(2.0), rel=0.03)


def test_isomorphous_data_read_what_their_sigmas_predict():
    hkl, s2 = unique_hkl(2.0)
    rng = np.random.default_rng(7)
    truth = rng.exponential(400.0, len(hkl)) * np.exp(-10.0 * s2)
    same = lambda h: truth  # noqa: E731
    result = pairwise.analyse(loaded([same] * 4, sigma=20.0, d_min=2.0), 6)
    iu = np.triu_indices(4, 1)
    ratio = result.relative[:, iu[0], iu[1]]
    assert np.all(np.abs(ratio - 1.0) < 0.06), ratio
    # Weaker data further out: R rises with resolution, and so does its
    # prediction.
    assert np.all(np.diff(result.r[:-1, 0, 1]) > 0)


def two_groups(seed=3):
    """Five crystals: 0, 2 and 4 one form, 1 and 3 another, the second's
    intensities differing from the first's by a random factor whose width
    grows with resolution."""
    hkl, s2 = unique_hkl(2.0)
    rng = np.random.default_rng(seed)
    first = rng.exponential(1000.0, len(hkl)) + 50.0
    second = first * np.exp(rng.normal(size=len(hkl)) * 2.0 * s2)
    forms = [first, second, first, second, first]
    return loaded([(lambda h, f=f: f) for f in forms], sigma=5.0, d_min=2.0)


def test_two_forms_are_found_apart_more_at_high_resolution_and_ordered_together():
    result = pairwise.analyse(two_groups(), 5)
    within = [(0, 2), (0, 4), (2, 4), (1, 3)]
    between = [(0, 1), (0, 3), (1, 2), (2, 3), (1, 4), (3, 4)]
    for s in range(6):
        w = max(result.r[s][p] for p in within)
        b = min(result.r[s][p] for p in between)
        assert b > w, (s, w, b)
    rel = result.relative
    assert max(rel[-1][p] for p in within) < 1.2
    assert min(rel[-1][p] for p in between) > 2.0
    outer, inner = result.r[-2][0, 1], result.r[0][0, 1]
    assert outer > 3 * inner
    order = list(pairwise.cluster_order(result))
    position = {d: order.index(d) for d in range(5)}
    assert {position[1], position[3]} in ({0, 1}, {3, 4})


def test_shells_are_resolution_from_the_cell_and_hold_equal_counts():
    result = pairwise.analyse(two_groups(), 4)
    assert result.d_max[0] == pytest.approx(max(CELL), rel=1e-9)  # (0, 0, 1)
    assert result.d_min[-1] == pytest.approx(2.0, abs=0.02)
    assert np.all(np.diff(result.d_max) < 0)
    counts = result.unique[:-1, 0]
    assert counts.max() - counts.min() <= 2


def test_too_little_in_common_is_no_r():
    hkl, _ = unique_hkl()
    rng = np.random.default_rng(2)
    base = rng.exponential(1000.0, len(hkl))
    data = loaded([lambda h: base, lambda h: base], sigma=10.0)
    # The second data set keeps only five reflections' observations.
    keep = np.isin(
        eq.asu_keys(data.data_sets[1].hkl, HALL),
        np.unique(eq.asu_keys(data.data_sets[1].hkl, HALL))[:5],
    )
    s = data.data_sets[1]
    data.data_sets[1] = pairwise.DataSet(
        1, s.name, s.hkl[keep], s.intensity[keep], s.variance[keep]
    )
    result = pairwise.analyse(data, 2, min_common=10)
    assert np.isnan(result.r[-1, 0, 1])
    assert result.common[-1, 0, 1] == 5
    assert "-" in pairwise.report(result)


def experiments(n, halls=None):
    crystals, exps = [], []
    for i in range(n):
        crystals.append(
            {
                "__id__": "crystal",
                "real_space_a": [CELL[0], 0, 0],
                "real_space_b": [0, CELL[1], 0],
                "real_space_c": [0, 0, CELL[2]],
                "space_group_hall_symbol": (halls or [HALL] * n)[i],
            }
        )
        exps.append(
            {
                "__id__": "Experiment",
                "identifier": f"x{i}",
                "crystal": i,
                "imageset": i,
                "scan": i,
            }
        )
    return {
        "__id__": "ExperimentList",
        "experiment": exps,
        "crystal": crystals,
        "imageset": [{"template": f"/data/xtal{i}_######.cbf"} for i in range(n)],
        "scan": [{"image_range": [1, 900], "oscillation": [0.0, 0.1]}] * n,
    }


def table(data, outlier_rows=0):
    hkl, value, var, ids = [], [], [], []
    for s in data.data_sets:
        hkl.append(s.hkl)
        value.append(s.intensity)
        var.append(s.variance)
        ids.append(np.full(len(s.hkl), s.index))
    n = sum(len(h) for h in hkl)
    rng = np.random.default_rng(0)
    isf = rng.uniform(0.5, 2.0, n)
    flags = np.full(n, SCALED, dtype=np.uint64)
    value = np.concatenate(value)
    if outlier_rows:
        # Absurd values, flagged as scaling's outliers: they must not count.
        flags[:outlier_rows] |= OUTLIER
        value[:outlier_rows] = 1e9
    t = ReflectionTable(nrows=n)
    for name, v, kind in (
        (
            "miller_index",
            np.concatenate(hkl).astype(np.int32),
            "cctbx::miller::index<>",
        ),
        ("id", np.concatenate(ids).astype(np.int32), "int"),
        ("flags", flags, "std::size_t"),
        ("inverse_scale_factor", isf, "double"),
        ("intensity.scale.value", value * isf, "double"),
        ("intensity.scale.variance", np.concatenate(var) * isf**2, "double"),
    ):
        t.columns[name] = v
        t.types[name] = kind
    t.identifiers = {s.index: f"x{s.index}" for s in data.data_sets}
    return t


def figures(page):
    """Each Plotly.newPlot's traces and layout, from the page."""
    out = []
    for chunk in page.split("Plotly.newPlot(")[1:]:
        body = chunk.split(", {responsive: true});")[0]
        decoder = json.JSONDecoder()
        start = body.index("[")
        traces, end = decoder.raw_decode(body, start)
        layout, _ = decoder.raw_decode(body, body.index("{", end))
        out.append((traces, layout))
    return out


def test_the_command_reads_files_and_draws_every_shell_on_one_scale(tmp_path, capsys):
    data = two_groups()
    expt_path, refl_path = tmp_path / "scaled.expt", tmp_path / "scaled.refl"
    expt_path.write_text(json.dumps(experiments(5)))
    write(str(refl_path), table(data, outlier_rows=40))
    page, csv = tmp_path / "r.html", tmp_path / "r.csv"
    status = cli.main(
        [
            "pairwise-r",
            str(expt_path),
            str(refl_path),
            "--shells",
            "4",
            "--order",
            "cluster",
            "--html",
            str(page),
            "--csv",
            str(csv),
        ]
    )
    assert status == 0
    text = capsys.readouterr().out
    assert "5 data sets scaled together, 10 pairs, 4 shells" in text
    assert "xtal3_######.cbf 1-900" in text
    assert "R on one scale, 0 to" in text

    # The file's numbers are the analysis of the same data, the outliers gone
    # and the inverse scale factors undone.
    direct = pairwise.analyse(data, 4)
    rows = [line.split(",") for line in csv.read_text().splitlines()[1:]]
    assert len(rows) == 5 * 10
    for shell, _, _, i, j, common, r, _ in rows:
        s = 4 if shell == "all" else int(shell) - 1
        i, j = int(i), int(j)
        assert int(common) <= direct.common[s, i, j]
        assert float(r) == pytest.approx(direct.r[s, i, j], rel=0.05)

    # The page: mxi correlation's head, Viridis, and every shell's matrix --
    # all resolution first -- bound to the one coloraxis, its z the R above.
    html = page.read_text()
    assert "plotly-2.27.0.min.js" in html
    assert "max-width:1100px" in html
    assert "P 2 2 2" in html and "xtal3_######.cbf 1-900" in html
    (r_traces, r_layout), (q_traces, q_layout) = figures(html)
    for traces, layout in ((r_traces, r_layout), (q_traces, q_layout)):
        maps = [t for t in traces if t.get("coloraxis") == "coloraxis"]
        assert len(maps) == 5
        assert all("colorscale" not in t for t in maps)
        assert layout["coloraxis"]["colorscale"] == "Viridis"
        assert layout["coloraxis"]["cmin"] == 0
        largest = max(v for t in maps for row in t["z"] for v in row if v is not None)
        assert largest <= layout["coloraxis"]["cmax"] < 1.6 * largest
    assert r_layout["annotations"][0]["text"].startswith("all, ")
    order = [int(x) for x in r_traces[0]["x"]]
    assert sorted(order) == list(range(5))
    r_file = {
        (int(i), int(j)): float(r)
        for shell, _, _, i, j, _, r, _ in rows
        if shell == "all"
    }
    for a, i in enumerate(order):
        assert r_traces[0]["z"][a][a] is None
        for b, j in enumerate(order):
            if i < j:
                assert r_traces[0]["z"][a][b] == pytest.approx(
                    100 * r_file[(i, j)], rel=1e-3
                )


def test_too_little_in_common_is_grey_on_the_page(tmp_path):
    hkl, _ = unique_hkl()
    rng = np.random.default_rng(2)
    base = rng.exponential(1000.0, len(hkl))
    data = loaded([lambda h: base] * 3, sigma=10.0)
    s = data.data_sets[2]
    s2 = ((s.hkl / np.array(CELL)) ** 2).sum(1)
    keep = s2 < 1 / 6.0**2  # the third data set to 6 A only
    data.data_sets[2] = pairwise.DataSet(
        2, s.name, s.hkl[keep], s.intensity[keep], s.variance[keep]
    )
    result = pairwise.analyse(data, 3)
    page = tmp_path / "p.html"
    pairwise.write_html(result, str(page), "scaled.rflx")
    traces, _ = figures(page.read_text())[0]
    grey = [t for t in traces if t.get("showscale") is False]
    assert grey, "no grey cells drawn"
    for t in grey:
        axis = t["xaxis"]
        shown = next(m for m in traces if m.get("coloraxis") and m["xaxis"] == axis)
        for a in range(3):
            for b in range(3):
                assert (t["z"][a][b] == 1) == (a != b and shown["z"][a][b] is None)


def test_fixed_scales_and_where_plotly_comes_from(tmp_path, capsys):
    data = two_groups()
    expt_path, refl_path = tmp_path / "scaled.expt", tmp_path / "scaled.refl"
    expt_path.write_text(json.dumps(experiments(5)))
    write(str(refl_path), table(data))
    page = tmp_path / "fixed.html"
    cli.main(
        [
            "pairwise-r",
            str(expt_path),
            str(refl_path),
            "--html",
            str(page),
            "--scale",
            "0",
            "50",
            "--scale-relative",
            "0",
            "5",
            "--plotly",
            "plotly.min.js",
            "--no-matrices",
        ]
    )
    text = capsys.readouterr().out
    assert (
        "R on one scale, 0 to 50 per cent; R / R expected on one scale, 0 to 5" in text
    )
    assert "R, per cent, each shell" not in text
    html = page.read_text()
    assert '<script src="plotly.min.js">' in html
    (_, r_layout), (_, q_layout) = figures(html)
    assert (r_layout["coloraxis"]["cmin"], r_layout["coloraxis"]["cmax"]) == (0, 50)
    assert (q_layout["coloraxis"]["cmin"], q_layout["coloraxis"]["cmax"]) == (0, 5)


def test_different_space_groups_are_refused(tmp_path):
    data = two_groups()
    expt_path, refl_path = tmp_path / "scaled.expt", tmp_path / "scaled.refl"
    expt_path.write_text(json.dumps(experiments(5, [HALL] * 4 + [" P 1"])))
    write(str(refl_path), table(data))
    with pytest.raises(ValueError, match="different space groups"):
        pairwise.load(str(expt_path), str(refl_path))


def test_an_experiment_list_alone_is_refused_by_name(tmp_path):
    expt_path = tmp_path / "scaled.expt"
    expt_path.write_text(json.dumps(experiments(2)))
    with pytest.raises(ValueError, match="give the scaled .expt and its .refl"):
        pairwise.load(str(expt_path))

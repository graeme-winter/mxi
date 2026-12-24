"""mxi foreground on mxi's own files: each lattice's regions marked, whatever
crystal-less experiments the list has.

A sweep's own experiment, without a crystal, is first in every .rflx since
indexing, and mxi foreground took the first: "0 reflections predicted" (Graeme,
24 December). It also took every scan to start at image 1."""

import json
import os
import subprocess

import numpy as np
import pytest
from test_verify import indexed

from mxeq import refl, rflx

BUILD = os.path.dirname(os.environ.get("MXI_FIND", "")) or os.environ.get(
    "MXI_BUILD", ""
)
MXI = os.path.join(BUILD, "mxi")
SIGMAS = ["--sigma-b", "0.05", "--sigma-m", "0.2", "--d-min", "3"]

pytestmark = pytest.mark.skipif(not os.path.exists(MXI), reason="mxi is not built")


def foreground(directory, *words):
    return subprocess.run(
        [MXI, "foreground", *map(str, words)],
        capture_output=True,
        text=True,
        cwd=directory,
    )


def as_rflx(expt, table):
    run = subprocess.run(
        [MXI, "convert", str(expt), str(table), "-o", "indexed.rflx"],
        capture_output=True,
        text=True,
        cwd=expt.parent,
    )
    assert run.returncode == 0, run.stderr
    return expt.parent / "indexed.rflx"


def test_a_rflx_with_its_sweeps_own_experiment(tmp_path):
    path = as_rflx(*indexed(tmp_path))
    listed = rflx.experiments_dict(str(path))["experiment"]
    assert [e.get("crystal") for e in listed] == [None, 0]
    run = foreground(tmp_path, path, *SIGMAS)
    assert run.returncode == 0, run.stdout + run.stderr
    assert "mxi-view foreground.rflx --pixels" in run.stdout
    out = str(tmp_path / "foreground.rflx")
    table = rflx.load_table(out)
    assert table.nrows > 0
    assert set(np.asarray(table.columns["id"])) == {1}
    assert table.identifiers[1] == listed[1]["identifier"]
    import h5py
    import hdf5plugin  # noqa: F401

    with h5py.File(out, "r") as f:
        mask = f["reflections/0/shoebox/shoebox_mask"][()]
    assert np.any(mask & 4) and np.any(mask & 2)


def test_the_dials_pair_leaves_the_crystal_less_out(tmp_path):
    path = as_rflx(*indexed(tmp_path))
    run = foreground(tmp_path, path, *SIGMAS, "-o", "masked.refl")
    assert run.returncode == 0, run.stdout + run.stderr
    assert "dials.image_viewer foreground.expt masked.refl" in run.stdout
    assert not (tmp_path / "foreground.rflx").exists()
    written = json.load(open(tmp_path / "foreground.expt"))["experiment"]
    table = refl.load(str(tmp_path / "masked.refl"))
    assert len(written) == 1 and written[0]["crystal"] == 0
    assert set(np.asarray(table.columns["id"])) == {0}
    assert table.identifiers == {0: written[0]["identifier"]}


def test_two_sweeps_one_starting_past_its_own_length(tmp_path):
    """The second sweep the first again, its images numbered from 101: as many
    regions, a hundred images on."""
    expt, table = indexed(tmp_path)
    doc = json.load(open(expt))
    first, last = doc["scan"][0]["image_range"]
    doc["scan"].append(dict(doc["scan"][0], image_range=[first + 100, last + 100]))
    doc["experiment"].append(
        dict(
            doc["experiment"][1],
            scan=1,
            identifier="1c0ffee0-0000-4000-8000-0000000000a2",
        )
    )
    json.dump(doc, open(expt, "w"))
    run = foreground(tmp_path, as_rflx(expt, table), *SIGMAS)
    assert run.returncode == 0, run.stdout + run.stderr
    out = rflx.load_table(str(tmp_path / "foreground.rflx"))
    ids = np.asarray(out.columns["id"])
    z = np.asarray(out.columns["xyzcal.px"]).reshape(-1, 3)[:, 2]
    assert set(ids) == {1, 2}
    assert np.sum(ids == 1) == np.sum(ids == 2)
    assert np.allclose(np.sort(z[ids == 2]) - 100, np.sort(z[ids == 1]))


def test_nothing_indexed_is_said(tmp_path):
    expt, _ = indexed(tmp_path)
    doc = json.load(open(expt))
    doc["experiment"] = doc["experiment"][:1]
    json.dump(doc, open(expt, "w"))
    run = foreground(tmp_path, expt, *SIGMAS)
    assert run.returncode == 1
    assert "no crystal to predict from" in run.stderr

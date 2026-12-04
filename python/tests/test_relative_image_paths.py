"""An image set's relative names, as dxtbx reads them (graeme-winter/mxi#5):
against the directory of the file they are in, not the working directory; and
written relative to each new file's directory, so that a processing directory
can be moved or shared with its data.

The issue's own layout, on the planted series:

    data/series.nxs        the images
    A/imported.expt        its template "../data/series.nxs"
    B/imported.expt        the same images, another identifier

`mxi find A/imported.expt` from the top had opened ./../data/series.nxs, and
`mxi combine A/... B/... -o combined.rflx` written ../data/... into the top.
Needs mxi built (MXI_FIND or MXI_BUILD).
"""

import json
import os
import shutil
import subprocess
import sys

import pytest

from mxeq import rflx

BUILD = os.path.dirname(os.environ.get("MXI_FIND", "")) or os.environ.get(
    "MXI_BUILD", ""
)
MXI = os.path.join(BUILD, "mxi")

pytestmark = pytest.mark.skipif(not os.path.exists(MXI), reason="mxi is not built")


@pytest.fixture(scope="module")
def tree(tmp_path_factory):
    pytest.importorskip("h5py")
    pytest.importorskip("hdf5plugin")
    root = tmp_path_factory.mktemp("relative")
    subprocess.run(
        [sys.executable, "-m", "mxeq.fixtures.nxmx", str(root / "data"), "6"],
        check=True,
        capture_output=True,
    )
    base = json.load(open(root / "data" / "series.expt"))
    for name, identifier in (
        ("A", "a0000000-0000-4000-8000-000000000001"),
        ("B", "b0000000-0000-4000-8000-000000000002"),
    ):
        (root / name).mkdir()
        document = json.loads(json.dumps(base))
        document["experiment"][0]["identifier"] = identifier
        document["experiment"][0]["imageset"] = 0
        document["imageset"] = [
            {
                "__id__": "ImageSequence",
                "template": "../data/series.nxs",
                "single_file_indices": list(range(6)),
            }
        ]
        json.dump(document, open(root / name / "imported.expt", "w"))
    return root


def mxi(cwd, *words):
    r = subprocess.run(
        [MXI, *words, "-j", "2"], cwd=cwd, capture_output=True, text=True
    )
    assert r.returncode == 0, r.stdout + r.stderr
    return r.stdout


def templates(path):
    document = (
        rflx.experiments_dict(str(path))
        if rflx.is_hdf5(str(path))
        else json.load(open(path))
    )
    for imageset in document["imageset"]:
        assert "__mxi_relative_paths__" not in imageset, "the note written"
    return [s["template"] for s in document["imageset"]]


def spots(path):
    return len(rflx.load_table(str(path))["id"])


def test_found_from_anywhere_the_same_and_written_as_read(tree):
    # From the file's own directory, as had always worked...
    mxi(tree / "A", "find", "imported.expt", "-o", "here.rflx")
    # ...and from the top, which had opened ./../data/series.nxs.
    mxi(tree, "find", "A/imported.expt", "-o", "A/strong.rflx")
    mxi(tree, "find", "B/imported.expt", "-o", "B/strong.rflx")
    n = spots(tree / "A" / "here.rflx")
    assert n > 0
    assert spots(tree / "A" / "strong.rflx") == n
    # Beside the input, the name as the input had it.
    assert templates(tree / "A" / "strong.rflx") == ["../data/series.nxs"]
    assert templates(tree / "B" / "strong.rflx") == ["../data/series.nxs"]


def test_combined_elsewhere_its_names_lead_to_the_images(tree):
    if not (tree / "A" / "strong.rflx").exists():
        test_found_from_anywhere_the_same_and_written_as_read(tree)
    mxi(tree, "combine", "A/strong.rflx", "B/strong.rflx", "-o", "combined.rflx")
    assert templates(tree / "combined.rflx") == ["data/series.nxs"] * 2
    # Converted into a directory of its own, the pair's .expt from there.
    (tree / "out").mkdir(exist_ok=True)
    mxi(tree, "convert", "combined.rflx", "--output-expt", "out/combined.expt",
        "--output-refl", "out/combined.refl")
    assert templates(tree / "out" / "combined.expt") == ["../data/series.nxs"] * 2


def test_the_whole_directory_moved_still_finds_its_images(tree):
    if not (tree / "A" / "strong.rflx").exists():
        test_found_from_anywhere_the_same_and_written_as_read(tree)
    moved = tree.parent / (tree.name + "_moved")
    shutil.rmtree(moved, ignore_errors=True)
    shutil.copytree(tree, moved)
    # A step on the moved copy, from outside it: its images the copy's own.
    mxi(moved.parent, "find", str(moved.name) + "/A/strong.rflx",
        "-o", str(moved.name) + "/A/again.rflx")
    assert spots(moved / "A" / "again.rflx") == spots(tree / "A" / "strong.rflx")
    assert templates(moved / "A" / "again.rflx") == ["../data/series.nxs"]


def test_an_absolute_name_is_written_absolute(tree):
    document = json.load(open(tree / "A" / "imported.expt"))
    master = str(tree / "data" / "series.nxs")
    document["imageset"][0]["template"] = master
    json.dump(document, open(tree / "A" / "absolute.expt", "w"))
    mxi(tree, "find", "A/absolute.expt", "-o", "A/absolute.rflx")
    assert templates(tree / "A" / "absolute.rflx") == [master]

"""--metrology: the detector's modules where they are, by the programs.

Modules are planted out of place by moving the observed spots of a refined
sweep, each by its module's shift and turn -- here, not by mxi's code -- and
mxi refine, told of it, must give back the sweep it was: and worse, told
nothing. The Panel's own arithmetic is tests/test_metrology.cc's. Needs
MXI_REFINE, MXI_POSTREFINE_EXPT and MXI_POSTREFINE_REFL; mxi process's part,
MXI_BUILD.
"""

import json
import os
import re
import subprocess

import numpy as np
import pytest

from mxeq import refl

BINARY = os.environ.get("MXI_REFINE")
EXPT = os.environ.get("MXI_POSTREFINE_EXPT")
REFL = os.environ.get("MXI_POSTREFINE_REFL")
BUILD = os.environ.get("MXI_BUILD")
needs = pytest.mark.skipif(
    not (BINARY and EXPT and REFL),
    reason="set MXI_REFINE, MXI_POSTREFINE_EXPT, MXI_POSTREFINE_REFL",
)
SIZE, GAP = (1028, 512), (12, 38)


def modules(size, pixels=0.6, mrad=0.8):
    """A metrology file's contents, each module somewhere of its own."""
    count = [(n + g) // (w + g) for n, w, g in zip(size, SIZE, GAP)]
    rng = np.random.default_rng(5)
    return {
        "schema": "mxi-metrology/1",
        "image_size": list(size),
        "count": count,
        "size": list(SIZE),
        "gap": list(GAP),
        "modules": [
            {
                "across": i + 1,
                "down": j + 1,
                "shift_px": [round(v, 4) for v in rng.normal(0, pixels, 2)],
                "turn_mrad": round(rng.normal(0, mrad), 4),
                "placed": True,
            }
            for j in range(count[1])
            for i in range(count[0])
        ],
    }


def moved(xy, file):
    """Places on the grid, as modules there would record them."""
    i, j = (
        np.clip((xy[:, k] + GAP[k] / 2) // (SIZE[k] + GAP[k]), 0, file["count"][k] - 1)
        for k in (0, 1)
    )
    at = (j * file["count"][0] + i).astype(int)
    shift = np.array([m["shift_px"] for m in file["modules"]])[at]
    turn = 1e-3 * np.array([m["turn_mrad"] for m in file["modules"]])[at]
    u = xy[:, 0] - i * (SIZE[0] + GAP[0]) - SIZE[0] / 2
    v = xy[:, 1] - j * (SIZE[1] + GAP[1]) - SIZE[1] / 2
    return xy + shift + np.column_stack([-turn * v, turn * u])


def refine(where, *arguments, expt=EXPT, refl_file=None):
    done = subprocess.run(
        [BINARY, str(expt), str(refl_file), "-o", "out.rflx", *arguments],
        cwd=where,
        capture_output=True,
        text=True,
    )
    return done


def rmsd(done):
    assert done.returncode == 0, done.stdout[-2000:] + done.stderr[-2000:]
    found = re.search(r"RMSD over those \d+: ([\d.]+) px, ([\d.]+) px", done.stdout)
    return np.array([float(v) for v in found.groups()])


@pytest.fixture()
def planted(tmp_path):
    size = json.load(open(EXPT))["detector"][0]["panels"][0]["image_size"]
    if any((n + g) % (w + g) for n, w, g in zip(size, SIZE, GAP)):
        pytest.skip("not a detector of these modules")
    file = modules(size)
    (tmp_path / "modules.json").write_text(json.dumps(file))
    table = refl.load(REFL)
    name = "xyzobs.px.value"
    px = np.array(table.columns[name])
    px[:, :2] = moved(px[:, :2], file)
    table.columns[name] = px
    refl.write(str(tmp_path / "moved.refl"), table)
    return tmp_path


@needs
def test_refinement_told_of_the_modules(planted):
    was = rmsd(refine(planted, refl_file=REFL))
    told = refine(planted, "--metrology", "modules.json", refl_file="moved.refl")
    assert "modules placed" in told.stdout
    assert np.allclose(rmsd(told), was, atol=0.01)
    untold = rmsd(refine(planted, refl_file="moved.refl"))
    assert (untold > was + 0.2).all()


@needs
def test_the_file_written_carries_them(planted):
    assert rmsd(refine(planted, "--metrology", "modules.json", refl_file="moved.refl"))[
        0
    ]
    again = subprocess.run(
        [BINARY, "out.rflx", "-o", "again.rflx"],
        cwd=planted,
        capture_output=True,
        text=True,
    )
    first = rmsd(refine(planted, "--metrology", "modules.json", refl_file="moved.refl"))
    assert np.allclose(rmsd(again), first, atol=0.005)


@needs
@pytest.mark.parametrize("wrong", ["size", "missing", "not one"])
def test_a_file_for_something_else_is_refused(planted, wrong):
    file = json.loads((planted / "modules.json").read_text())
    if wrong == "size":
        file["image_size"][0] += SIZE[0] + GAP[0]
        file["count"][0] += 1
        file["modules"] = modules(file["image_size"])["modules"]
    elif wrong == "missing":
        file["modules"].pop()
    else:
        file = {"detector": "mine"}
    (planted / "modules.json").write_text(json.dumps(file))
    done = refine(planted, "--metrology", "modules.json", refl_file="moved.refl")
    assert done.returncode != 0
    assert not (planted / "out.rflx").exists()


@pytest.mark.skipif(not BUILD, reason="set MXI_BUILD")
def test_process_gives_it_to_the_step_that_takes_it(tmp_path):
    def commands(*arguments):
        done = subprocess.run(
            [os.path.join(BUILD, "mxi"), "process", *arguments, "--dry-run"],
            cwd=tmp_path,
            capture_output=True,
            text=True,
        )
        return [line for line in done.stdout.splitlines() if "--metrology" in line]

    (only,) = commands("master.nxs", "--metrology", "modules.json")
    assert only.split()[:2] == ["mxi", "import"]


@needs
@pytest.mark.skipif(not BUILD, reason="set MXI_BUILD")
def test_process_past_import_gives_it_to_refinement(planted):
    """From a file indexing wrote, import is done: refinement takes it."""
    from mxeq import rflx

    done = refine(planted, "--metrology", "modules.json", refl_file="moved.refl")
    assert done.returncode == 0
    steps = subprocess.run(
        [
            os.path.join(BUILD, "mxi"),
            "process",
            "out.rflx",
            "--metrology",
            "modules.json",
            "--dry-run",
        ],
        cwd=planted,
        capture_output=True,
        text=True,
    )
    # Refined already: nothing left takes it, and it is said.
    assert "--metrology" not in steps.stdout
    assert "--metrology not used" in steps.stderr
    assert "mxi_modules" in str(
        rflx.experiments_dict(str(planted / "out.rflx"))["detector"][0]["panels"][
            0
        ].keys()
    )

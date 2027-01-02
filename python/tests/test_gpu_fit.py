"""Profile fitting in single precision -- mxi_integrate --gpu -- agrees with the
double-precision fit.

--gpu-emulate runs on the CPU exactly the single-precision steps a device runs
(src/fit_device.hh), without the CPU's exact recomputation of a subdivision near
a cell boundary, which float could not make exact anyway. On the 300 image sweep
it differs from the double fit by a median of 9e-6 sigma and at most 0.036, the
same reflections fitted. This holds it to thirty times looser than that, so
that it catches the two drifting apart and not rounding.

Needs the matched data the post-refinement test uses: MXI_INTEGRATE,
MXI_POSTREFINE_EXPT and MXI_POSTREFINE_REFL.
"""

import json
import os
import subprocess

import numpy as np
import pytest

from mxeq import refl

BINARY = os.environ.get("MXI_INTEGRATE")
EXPT = os.environ.get("MXI_POSTREFINE_EXPT")
REFL = os.environ.get("MXI_POSTREFINE_REFL")
PRF = 1 << 9

needs_data = pytest.mark.skipif(
    not (BINARY and EXPT and REFL),
    reason="set MXI_INTEGRATE, MXI_POSTREFINE_EXPT and MXI_POSTREFINE_REFL",
)


def integrate(tmp_path, name, *extra, expt=EXPT):
    run = subprocess.run(
        [
            BINARY,
            str(expt),
            REFL,
            "--last-image",
            "60",
            "--threads",
            "2",
            "-o",
            name + ".refl",
            "--output-expt",
            name + ".expt",
            *extra,
        ],
        capture_output=True,
        text=True,
        cwd=tmp_path,
    )
    assert run.returncode == 0, run.stderr
    return refl.load(str(tmp_path / (name + ".refl")))


def column(table, name):
    try:
        return np.asarray(table[name])
    except Exception:
        return np.asarray(table.columns[name])


def with_modules(tmp_path):
    """The sweep's experiments, its detector's modules out of place
    (--metrology): half a pixel, a milliradian."""
    e = json.load(open(EXPT))
    panel = e["detector"][0]["panels"][0]
    count = [
        (n + g) // (w + g)
        for n, w, g in zip(panel["image_size"], (1028, 512), (12, 38))
    ]
    rng = np.random.default_rng(3)
    shift = rng.normal(0, [0.5, 0.5, 1.0], (count[0] * count[1], 3))
    panel["mxi_modules"] = {
        "count": count,
        "size": [1028, 512],
        "gap": [12, 38],
        "shift_px_px_mrad": shift.ravel().tolist(),
    }
    (tmp_path / "modules.expt").write_text(json.dumps(e))
    return tmp_path / "modules.expt"


@needs_data
@pytest.mark.parametrize("modules", [False, True])
def test_single_precision_fitting_agrees_with_double(tmp_path, modules):
    expt = with_modules(tmp_path) if modules else EXPT
    double = integrate(tmp_path, "double", expt=expt)
    single = integrate(tmp_path, "single", "--gpu-emulate", expt=expt)
    fa = (column(double, "flags").astype(np.int64) & PRF) != 0
    fb = (column(single, "flags").astype(np.int64) & PRF) != 0
    assert fa.sum() > 100, "a silent test: nothing profile fitted"
    assert (
        fa == fb
    ).all(), f"{int((fa != fb).sum())} reflections fitted by one and not the other"
    ia = column(double, "intensity.prf.value").astype(float)[fa]
    ib = column(single, "intensity.prf.value").astype(float)[fa]
    sigma = np.sqrt(column(double, "intensity.prf.variance").astype(float)[fa])
    d = np.abs(ia - ib) / sigma
    assert np.median(d) < 1e-3, f"median {np.median(d)} sigma"
    assert d.max() < 0.1, f"largest {d.max()} sigma"


@needs_data
def test_every_fit_submitted_to_a_device_is_collected(tmp_path):
    """--gpu starts a batch on the device and goes back to reading frames,
    collecting the fits later -- and must collect every one before the table is
    written. Where there is no device, MXI_FIT_FAKE_DEVICE=1 pretends to be one,
    fitting a submitted batch by the same emulation, so --gpu's path must give
    --gpu-emulate's table byte for byte. It did not once: the last call returned
    before collecting when it had no boxes of its own, and 6089 fits were lost.
    """
    env = dict(os.environ, MXI_FIT_FAKE_DEVICE="1")
    run = subprocess.run(
        [
            BINARY,
            EXPT,
            REFL,
            "--last-image",
            "60",
            "--threads",
            "2",
            "--gpu",
            "-o",
            "fake.refl",
            "--output-expt",
            "fake.expt",
        ],
        capture_output=True,
        text=True,
        cwd=tmp_path,
        env=env,
    )
    assert run.returncode == 0, run.stderr
    if "a pretended device" not in run.stdout:
        pytest.skip("this build has a real device")
    integrate(tmp_path, "emulated", "--gpu-emulate")
    assert (tmp_path / "fake.refl").read_bytes() == (
        tmp_path / "emulated.refl"
    ).read_bytes()


@needs_data
def test_a_device_fit_that_fails_is_code_8_exactly_where_the_cpu_says_why(tmp_path):
    # A device returns only that a fit failed; the CPU's fit says why (4, 5 or
    # 7). profile.failure on the device's path must be 8 exactly there, and
    # every other code the CPU's -- but for a reflection wholly in a gap, no
    # foreground pixel measured, which the mask alone shows: it is not sent to
    # the device, and is 5 on both (14 November).
    integrate(tmp_path, "emulated", "--gpu-emulate")
    integrate(tmp_path, "cpu")
    d = np.asarray(
        refl.load(str(tmp_path / "emulated.refl")).columns["profile.failure"]
    ).ravel()
    c = np.asarray(
        refl.load(str(tmp_path / "cpu.refl")).columns["profile.failure"]
    ).ravel()
    measured = np.asarray(
        refl.load(str(tmp_path / "cpu.refl")).columns["num_pixels.foreground"]
    ).ravel()
    in_a_gap = measured == 0
    assert np.array_equal(d, np.where(np.isin(c, [4, 5, 7]) & ~in_a_gap, 8, c))

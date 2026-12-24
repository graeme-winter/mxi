"""mxi_scale --anomalous keeps Friedel mates apart in scaling, and only there.

With a strong anomalous signal, I(+) and I(-) of an acentric reflection
differ; merged into one group, the difference is taken for error -- the error
model inflates every sigma and outlier rejection throws the largest differences
away (tests/test_scale.cc measures it). --anomalous scales them as separate
groups. The merging statistics split each pair themselves, so they must count
symmetry-unique reflections either way, not the groups scaled. Needs MXI_SCALE,
MXI_SCALE_EXPT and MXI_SCALE_REFL.
"""

import os
import re
import subprocess

import numpy as np
import pytest

from mxeq import refl
from mxeq.equivalents import OUTLIER_IN_SCALING, asu_keys
from mxeq.unique import load

BINARY = os.environ.get("MXI_SCALE")
EXPT = os.environ.get("MXI_SCALE_EXPT")
REFL = os.environ.get("MXI_SCALE_REFL")


def scale(tmp_path, name, *extra):
    run = subprocess.run(
        [
            BINARY,
            EXPT,
            REFL,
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
    return run.stdout


def total_unique(report):
    found = re.search(r"^Total unique\s+(\d+)", report, flags=re.M)
    assert found, "no merging table"
    return int(found[1])


def unique_in(tmp_path, name):
    """The symmetry-unique reflections of a scaled table: those with an
    observation left, and those rejected whole."""
    expt, table = str(tmp_path / (name + ".expt")), str(tmp_path / (name + ".refl"))
    kept = load(expt, table, name)
    columns = refl.load(table).columns
    flags = np.asarray(columns["flags"]).astype(np.int64)
    hkl = np.asarray(columns["miller_index"]).reshape(-1, 3)
    outlier = (flags & OUTLIER_IN_SCALING) != 0
    left = set(asu_keys(kept.hkl, kept.hall).tolist())
    return left, set(asu_keys(hkl[outlier], kept.hall).tolist()) - left


@pytest.mark.skipif(
    not (BINARY and EXPT and REFL),
    reason="set MXI_SCALE, MXI_SCALE_EXPT and MXI_SCALE_REFL",
)
def test_anomalous_splits_the_groups_scaled_and_not_the_statistics(tmp_path):
    plain = scale(tmp_path, "plain")
    apart = scale(tmp_path, "apart", "--anomalous")
    assert "Friedel mates kept apart" not in plain
    split = re.search(
        r"kept apart \(--anomalous\): (\d+) groups scaled, from (\d+)", apart
    )
    assert split, apart
    groups, unique = int(split[1]), int(split[2])
    assert unique < groups < 2 * unique, "acentric mates apart, centric ones together"
    # Not the same number from both: two observations that disagree are both
    # rejected (24 November), and which do is not the same with mates apart.
    # A reflection is missing from the statistics only where all of it was.
    for name, report in (("plain", plain), ("apart", apart)):
        left, gone = unique_in(tmp_path, name)
        assert total_unique(report) == len(left)
        assert len(left) + len(gone) == unique

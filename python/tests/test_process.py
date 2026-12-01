"""mxi process: the eight steps in turn, each option to the steps it
belongs to; a failing step stops it, named, with its log and its command."""

import os
import subprocess
import sys

import pytest

from test_ui import takes

BUILD = os.path.dirname(os.environ.get("MXI_FIND", "")) or os.environ.get(
    "MXI_BUILD", ""
)
MXI = os.path.join(BUILD, "mxi")

pytestmark = pytest.mark.skipif(not os.path.exists(MXI), reason="mxi is not built")

ALL = [
    "--gpu",
    "-j",
    "4",
    "--cell",
    "78,78,78,90,90,90",
    "--space-group",
    "I213",
    "--d-min-auto",
    "--no-joint",
    "--anomalous",
]


def dry(*words):
    run = subprocess.run(
        [MXI, "process", *words, "--dry-run"], capture_output=True, text=True
    )
    assert run.returncode == 0, run.stderr
    return run.stdout.splitlines()


def test_each_option_goes_to_its_steps():
    assert dry("a.nxs", "b.nxs", *ALL) == [
        "mxi import a.nxs b.nxs -j 4",
        "mxi find imported.rflx --gpu -j 4",
        "mxi index strong.rflx --unit-cell 78,78,78,90,90,90 --space-group I213 --no-joint -j 4",
        "mxi refine indexed.rflx -j 4",
        "mxi integrate refined.rflx --gpu -j 4",
        "mxi symmetry integrated.rflx -j 4",
        "mxi scale symmetrized.rflx --space-group I213 --d-min-auto --anomalous -j 4",
        "mxi export scaled.rflx -j 4",
    ]
    assert dry("a.nxs") == [
        "mxi import a.nxs",
        "mxi find imported.rflx",
        "mxi index strong.rflx",
        "mxi refine indexed.rflx",
        "mxi integrate refined.rflx",
        "mxi symmetry integrated.rflx",
        "mxi scale symmetrized.rflx",
        "mxi export scaled.rflx",
    ]


def test_a_space_group_without_a_cell_goes_to_scaling_alone():
    lines = dry("a.nxs", "--space-group", "I213")
    assert lines[2] == "mxi index strong.rflx"
    assert lines[6] == "mxi scale symmetrized.rflx --space-group I213"


def test_every_option_it_passes_is_one_its_step_takes():
    # Cannot drift from the steps: each flag on each command, in its --help.
    for line in dry("a.nxs", *ALL):
        words = line.split()
        step = words[1]
        helped = subprocess.run([MXI, step, "--help"], capture_output=True, text=True)
        for flag in [w for w in words[2:] if w.startswith("-")]:
            assert takes(helped.stdout + helped.stderr, flag), f"mxi {step} {flag}"


def test_a_failing_step_stops_it_named_with_its_log_and_command(tmp_path):
    # The planted series is no NXmx mxi import reads: step 1 fails.
    subprocess.run(
        [sys.executable, "-m", "mxeq.fixtures.nxmx", str(tmp_path), "6"],
        check=True,
        capture_output=True,
    )
    run = subprocess.run(
        [MXI, "process", "series.nxs", "-j", "2"],
        capture_output=True,
        text=True,
        cwd=tmp_path,
    )
    assert run.returncode == 1
    assert "stopped at step 1 of 8, mxi import, which failed (exit 1)" in run.stderr
    assert (
        "mxi_import.log" in run.stderr
        and "  mxi import series.nxs -j 2\n" in run.stderr
    )
    assert "step 1 of 8: mxi import series.nxs -j 2" in run.stdout
    assert "step 2 of 8" not in run.stdout and not (tmp_path / "strong.rflx").exists()
    assert (tmp_path / "mxi_process.log").exists()


def test_it_needs_the_images_and_refuses_what_it_does_not_take():
    none = subprocess.run([MXI, "process"], capture_output=True, text=True)
    assert none.returncode == 2 and "master files" in none.stderr
    odd = subprocess.run(
        [MXI, "process", "a.nxs", "--max-lattices", "2"], capture_output=True, text=True
    )
    assert odd.returncode == 2 and "--max-lattices" in odd.stderr


@pytest.fixture
def strong(tmp_path):
    from test_verify import indexed

    indexed(tmp_path)  # the planted series, its spots found: strong.rflx
    return tmp_path


def dry_in(where, *words):
    run = subprocess.run(
        [MXI, "process", *words, "--dry-run"], capture_output=True, text=True, cwd=where
    )
    return run.returncode, run.stdout.splitlines(), run.stderr


def test_a_file_picks_up_after_the_step_that_wrote_it(strong):
    code, lines, notes = dry_in(strong, "strong.rflx", "-j", "2")
    assert code == 0 and lines == [
        "mxi index strong.rflx -j 2",
        "mxi refine indexed.rflx -j 2",
        "mxi integrate refined.rflx -j 2",
        "mxi symmetry integrated.rflx -j 2",
        "mxi scale symmetrized.rflx -j 2",
        "mxi export scaled.rflx -j 2",
    ]
    assert "strong.rflx: after mxi_find, which wrote it -- from mxi index on" in notes


def test_a_cluster_is_scaled_afresh_and_exported(strong):
    # A cluster carries the summary it was cut from, scaling's last; its
    # writer, mxi correlation, says it is to be scaled again.
    import shutil

    import h5py

    shutil.copy(strong / "strong.rflx", strong / "cluster_0.rflx")
    with h5py.File(strong / "cluster_0.rflx", "a") as f:
        f.attrs["creator"] = "mxi_correlation"
    code, lines, notes = dry_in(
        strong,
        "cluster_0.rflx",
        "--d-min-auto",
        "--gpu",
        "--cell",
        "78,78,78,90,90,90",
        "--space-group",
        "I213",
    )
    assert code == 0 and lines == [
        "mxi scale cluster_0.rflx --space-group I213 --d-min-auto",
        "mxi export scaled.rflx",
    ]
    assert "--cell not used" in notes and "--gpu not used" in notes
    assert "--space-group not used" not in notes, "scaling takes it"


def test_without_its_writer_the_summarys_last_step_and_with_neither_refused(strong):
    import h5py

    with h5py.File(strong / "strong.rflx", "a") as f:
        del f.attrs["creator"]
    code, lines, notes = dry_in(strong, "strong.rflx")
    assert (
        code == 0 and lines[0] == "mxi index strong.rflx"
    ), "the summary: mxi_find last"
    with h5py.File(strong / "strong.rflx", "a") as f:
        del f["summary"]
    code, lines, notes = dry_in(strong, "strong.rflx")
    assert code == 1 and "says neither the step that wrote it" in notes


def test_a_failure_picking_up_says_how_to_go_on(strong):
    run = subprocess.run(
        [MXI, "process", "strong.rflx", "-j", "2"],
        capture_output=True,
        text=True,
        cwd=strong,
    )
    assert run.returncode != 0
    failed = run.stderr.split("stopped at step ")[1].split(",")[0]  # "2 of 6"
    assert failed.endswith("of 6")
    assert "or all that remains:\n  mxi process " in run.stderr and "-j 2" in run.stderr


def test_a_report_on_a_cut_summary_leaves_out_what_was_left_out(strong):
    # A cluster's records lack the whole run's figures (summary_cut.hh): the
    # report is still made, from what is there.
    import h5py
    import numpy as np

    with h5py.File(strong / "strong.rflx", "a") as f:
        g = f["summary/steps/0"]
        keys = [k.decode() if isinstance(k, bytes) else k for k in g.attrs["__keys__"]]
        del g["spots_by_resolution"]
        g.attrs["__keys__"] = np.array(
            [k for k in keys if k != "spots_by_resolution"], dtype=h5py.string_dtype()
        )
    run = subprocess.run(
        [MXI, "report", "strong.rflx", "-o", "cut.html"],
        capture_output=True,
        text=True,
        cwd=strong,
    )
    assert run.returncode == 0, run.stderr
    assert "spots per image" in (strong / "cut.html").read_text().lower()


def masked(where, source):
    """`source` masked by mxi untrusted, as Graeme masked his: masked.rflx."""
    (where / "mask.json").write_text('[{"panel": 0, "rectangle": [0, 0, 20, 20]}]')
    run = subprocess.run(
        [MXI, "untrusted", source, "--set", "mask.json", "-o", "masked.rflx"],
        capture_output=True,
        text=True,
        cwd=where,
    )
    assert run.returncode == 0, run.stderr
    return where / "masked.rflx"


def test_a_masked_file_goes_on_from_spot_finding(strong):
    # Graeme's: masked.rflx, written by mxi untrusted, had been refused. The
    # regions change the pixels finding and integration use: from finding
    # on, even where the file masked had its spots found already.
    masked(strong, "strong.rflx")
    code, lines, notes = dry_in(strong, "masked.rflx", "--d-min-auto", "--gpu")
    assert code == 0 and lines[0] == "mxi find masked.rflx --gpu" and len(lines) == 7
    assert "after mxi_untrusted, which wrote it -- from mxi find on" in notes


def test_past_a_program_with_no_step_the_last_step_known(strong):
    # A writer, and a last step, of no rule (mxi split, say): the summary
    # walked back to the last program that has one -- here spot finding.
    import h5py

    path = masked(strong, "strong.rflx")
    with h5py.File(path, "a") as f:
        f.attrs["creator"] = "mxi_split"
        f["summary/steps/1"].attrs["program"] = "mxi_split"
    code, lines, notes = dry_in(strong, "masked.rflx")
    assert (
        code == 0 and lines[0] == "mxi index masked.rflx"
    ), "after mxi_find, the last known"
    assert "after mxi_find, the last step its summary records" in notes


def test_timing_to_the_steps_that_time_themselves_and_a_table_of_each(strong):
    # Graeme: --timing is not allowed for mxi process; it probably should be.
    # To each step that takes it (not export, which has nothing to time); at
    # the end, mxi process's own table, a row a step run -- here stopping at
    # refinement, as the planted series does.
    code, lines, _ = dry_in(strong, "strong.rflx", "--timing")
    assert code == 0
    assert all(
        ("--timing" in l) == (not l.startswith("mxi export")) for l in lines
    ), lines
    run = subprocess.run(
        [MXI, "process", "strong.rflx", "--timing", "-j", "1"],
        capture_output=True,
        text=True,
        cwd=strong,
    )
    assert run.returncode == 1
    tables = run.stdout.split("\nTiming\n")
    assert len(tables) >= 3, "index's own, refine's or not, and mxi process's"
    last = tables[-1]
    assert "mxi index" in last and "mxi refine" in last and "total" in last, last
    assert "mxi process indexed.rflx -j 1 --timing" in run.stderr, "said again to go on"

"""The C++ tests write temporary files where the system keeps them
(std::filesystem::temp_directory_path), never to a hard-coded /tmp: Windows
has none, and the Windows cross-compile here builds the tests without running
them -- test_reference_model.cc's four tests failed only on the Windows
release build (29 November)."""

import pathlib
import re

ROOT = pathlib.Path(__file__).resolve().parents[2]


def test_no_cpp_test_names_tmp():
    offenders = []
    for path in sorted((ROOT / "tests").rglob("*.cc")):
        for number, line in enumerate(path.read_text(errors="replace").splitlines(), 1):
            if re.search(r'"/tmp\b', line):
                offenders.append(f"{path.relative_to(ROOT)}:{number}")
    assert not offenders, offenders

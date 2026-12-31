"""Tab completion, in bash and zsh themselves, each on a terminal of its own.

Keys are typed as a person would, tabs among them, and the line then run: a
stand-in for mxi, first on the PATH, hands the shell's questions to the real
one and writes down the arguments of anything else. So what is checked is what
a command would have been given -- a name with a space in it one argument. The
bash is whichever is here: macOS's, 3.2, completes by a way of its own
(src/completion.cc), which any other is made to take too, with compopt off.
"""

import os
import pathlib
import re
import select
import shutil
import subprocess
import sys
import time

import pytest

if sys.platform == "win32":
    pytest.skip(
        "terminals, and bash and zsh, as POSIX has them", allow_module_level=True
    )

import pty  # noqa: E402

BUILD = os.path.dirname(os.environ.get("MXI_FIND", "")) or os.environ.get(
    "MXI_BUILD", ""
)
MXI = os.path.abspath(os.path.join(BUILD, "mxi"))
ROOT = pathlib.Path(__file__).resolve().parents[2]

pytestmark = pytest.mark.skipif(not os.path.exists(MXI), reason="mxi is not built")

sys.path.insert(0, str(ROOT / "scripts"))
import command_reference  # noqa: E402

SHELLS = ["zsh", "bash", "bash without compopt"]
READY = "ready> "


class Terminal:
    def __init__(self, shell, tmp_path):
        self.data = tmp_path / "data"
        (self.data / "a dir").mkdir(parents=True)
        for name in (
            "integrated.rflx",
            "indexed.rflx",
            "my file.rflx",
            "a dir/deep.rflx",
            "old.expt",
            "old.refl",
            "notes.txt",
            "x.nxs",
            "model.pdb",
        ):
            (self.data / name).touch()
        home = tmp_path / "home"
        home.mkdir()
        (home / "homely.rflx").touch()
        bin_ = tmp_path / "bin"
        bin_.mkdir()
        self.ran = tmp_path / "ran"
        stand_in = bin_ / "mxi"
        stand_in.write_text(
            "#!/bin/sh\n"
            f"case $1 in __complete|completion) exec '{MXI}' \"$@\" ;; esac\n"
            f"printf '%s\\n' \"$@\" > '{self.ran}.part'\n"
            f"mv '{self.ran}.part' '{self.ran}'\n"
        )
        stand_in.chmod(0o755)
        name = shell.split()[0]
        lines = [f"PS1='{READY}'"]
        if "without" in shell:
            lines.append("enable -n compopt 2>/dev/null")
        lines.append(f'eval "$(mxi completion {name})"')
        (home / f".{name}rc").write_text("\n".join(lines) + "\n")
        env = {
            "HOME": str(home),
            "ZDOTDIR": str(home),
            "PATH": f"{bin_}:{os.environ['PATH']}",
            "TERM": "dumb",
            "LC_ALL": "C",
        }
        argv = [shutil.which(name), "-i"]
        if name == "bash":
            argv[1:1] = ["--noprofile", "--rcfile", str(home / ".bashrc")]
        pid, self.fd = pty.fork()
        if pid == 0:
            os.chdir(self.data)
            os.execve(argv[0], argv, env)
        self.pid = pid
        self.seen = ""
        self.until(lambda: READY in self.seen)

    def until(self, done, seconds=20):
        end = time.time() + seconds
        while not done():
            if time.time() > end:
                raise AssertionError(f"waited {seconds} s; the terminal: {self.seen!r}")
            if select.select([self.fd], [], [], 0.05)[0]:
                self.seen += os.read(self.fd, 65536).decode(errors="replace")

    def runs(self, keys):
        """The arguments mxi is given by these keys and a return."""
        self.ran.unlink(missing_ok=True)
        os.write(self.fd, (keys + "\r").encode())
        self.until(self.ran.exists)
        return self.ran.read_text().splitlines()

    def lists(self, keys, wanted):
        """What the terminal shows for these keys, once it shows `wanted`."""
        self.seen = ""
        os.write(self.fd, keys.encode())
        self.until(lambda: wanted in self.seen)
        time.sleep(0.3)
        self.until(lambda: not select.select([self.fd], [], [], 0)[0])
        return self.seen

    def close(self):
        os.close(self.fd)
        os.waitpid(self.pid, 0)


@pytest.fixture(params=SHELLS)
def terminal(request, tmp_path):
    if not shutil.which(request.param.split()[0]):
        pytest.skip(f"no {request.param}")
    t = Terminal(request.param, tmp_path)
    yield t
    t.close()


@pytest.mark.parametrize(
    "keys, given",
    [
        ("mxi sym\t", ["symmetry"]),
        ("mxi sym\tinteg\t", ["symmetry", "integrated.rflx"]),
        ("mxi sym\tinteg\t--sc\t", ["symmetry", "integrated.rflx", "--scale-p1"]),
        ("mxi sea\t", ["search-beam"]),
        (
            "mxi scale --abs\tm\tind\t",
            ["scale", "--absorption-level", "medium", "indexed.rflx"],
        ),
        # The DIALS pair where no .rflx begins so; another name where neither.
        ("mxi index old.e\told.r\t", ["index", "old.expt", "old.refl"]),
        ("mxi show not\t", ["show", "notes.txt"]),
        ("mxi import x\t", ["import", "x.nxs"]),
        ("mxi symmetry --reference m\t", ["symmetry", "--reference", "model.pdb"]),
        # Quoted, by the shell and by whoever types; into directories; home's.
        ("mxi show my\t", ["show", "my file.rflx"]),
        ("mxi show my\\ f\t", ["show", "my file.rflx"]),
        ('mxi show "my f\t', ["show", "my file.rflx"]),
        ("mxi show a\tde\t", ["show", "a dir/deep.rflx"]),
        ("mxi show ../data/integ\t", ["show", "../data/integrated.rflx"]),
    ],
)
def test_keys_give_the_arguments(terminal, keys, given):
    # An open quote is closed by the shell with the name.
    assert terminal.runs(keys) == given


def test_a_file_of_the_home_directory(terminal):
    (given,) = terminal.runs("mxi show ~/home\t")[1:]
    assert given.endswith("/home/homely.rflx")


def test_tab_again_lists_the_rflx_files_and_no_others(terminal):
    seen = terminal.lists("mxi sym\t\t\t", "integrated.rflx")
    assert "indexed.rflx" in seen
    for other in ("notes.txt", "old.expt", "x.nxs"):
        assert other not in seen


def test_a_number_is_not_completed_with_files(terminal):
    assert terminal.runs("mxi index --d-min \t2 ind\t") == [
        "index",
        "--d-min",
        "2",
        "indexed.rflx",
    ]


def test_a_flag_alone_leaves_the_files_after_it(tmp_path):
    """mxi forward and mxi grid took the file after --timing as its value, and
    then had none (31 December)."""
    for name, _ in command_reference.commands(MXI):
        ask = [MXI, "__complete", name]
        options = subprocess.run([*ask, "-"], capture_output=True, text=True).stdout
        if "\t--timing\t" in options:
            after = subprocess.run(
                [*ask, "--timing", ""], capture_output=True, text=True
            )
            assert after.stdout.startswith("files\t"), f"mxi {name} --timing FILE"


def test_every_commands_options_are_offered_as_its_help_has_them(tmp_path):
    """Each option heading a line of a command's help is offered, and asking
    writes nothing where it is asked."""
    for name, _ in command_reference.commands(MXI):
        answer = subprocess.run(
            [MXI, "__complete", name, "-"], capture_output=True, text=True, cwd=tmp_path
        )
        assert answer.returncode == 0 and answer.stderr == "", name
        offered = {line.split("\t")[1] for line in answer.stdout.splitlines()}
        text = subprocess.run(
            [MXI, name, "--help"], capture_output=True, text=True, cwd=tmp_path
        ).stdout
        headed = set(re.findall(r"^ {2,4}(-[-a-z0-9]+)", text, re.M)) | {"--help"}
        assert headed <= offered, f"mxi {name}: {headed - offered} not offered"
    assert list(tmp_path.iterdir()) == []

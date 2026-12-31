# mxi

```
░▒▓ █▀▄▀█ ▀▄▀ █
░▒▓ █ ▀ █ ▄▀▄ █
```

mxi is a data processing package for NXmx format macromolecular crystallography
(MX) data: from the diffraction images to scaled intensities, unmerged and
merged, ready for structure solution -- spot finding, indexing, refinement,
integration, symmetry, scaling, merging, the clustering of data from many
crystals, and what the scaled data say of twinning. Small molecules too: `--small-molecule` lets the symmetry
step consider every space group, centrosymmetric ones among them.

**It is a new, standalone package.** mxi is a completely new project, written from
scratch in C++. It contains no DIALS code and does not need DIALS installed.
It is compatible with DIALS: it follows DIALS' methods, reads and writes
DIALS' files, and any step can be exchanged for DIALS' own (see [Working with
DIALS](#working-with-dials)).

**Its purpose is almost instant data processing.** mxi aims to process data as
DIALS does, with results of similar quality, an order of magnitude more quickly
-- fast enough to keep pace with modern detectors, and to give results while the
crystal is still mounted. Spot finding and integration can run on a GPU,
through CUDA or Apple's Metal.

**It reads NXmx format data only.**
[NXmx](https://journals.iucr.org/m/issues/2020/05/00/ti5018/index.html)
is the community standard format for X-ray
diffraction images: a layout, built on the HDF5 file format, that keeps the
images together with everything needed to interpret them -- the X-ray beam,
the detector's geometry, how the crystal was rotated -- so that any program
can read data from any beamline the same way. Modern detectors, such as
DECTRIS's EIGER, write it directly; older formats can be converted, for example
CBF by [cbf2nxmx](https://github.com/graeme-winter/cbf2nxmx).

* **How it works:** [`docs/algorithms.md`](docs/algorithms.md), each stage's methods and sources.
* **A tutorial:** [`docs/tutorials/cows-pigs-people.md`](docs/tutorials/cows-pigs-people.md), many crystals, and which belong together.
* **How it differs from DIALS, and why:** [`docs/review.md`](docs/review.md).
* **Every command's options:** [`docs/commands.md`](docs/commands.md), from each command's own `--help`.
* **What changed in each release:** [`RELEASE_NOTES.md`](RELEASE_NOTES.md).
* **Open issues:** [`docs/outstanding.md`](docs/outstanding.md).

## Installing

From PyPI, for most, best into an environment of its own:

```sh
python3 -m venv ~/mxi
~/mxi/bin/pip install mxi             # or mxi-cuda, Linux with an NVIDIA GPU
export PATH="$HOME/mxi/bin:$PATH"     # and in ~/.bashrc
mxi --version
mxi-ui --check                        # what the interface still needs, if anything
```

That brings `mxi`, `mxi-ui` (the interface), `mxi-view` (its image viewer and
mask editor) and `mxeq` (the referee), all of one version, and the Python they
need. Install `mxi` or `mxi-cuda`, not both: they give the same commands.
Release candidates are there too, for `pip install --pre`.

Each release is also on this repository's GitHub **Releases** page, built for
each machine in two forms: the same **wheels**, and an **archive** with `mxi`
alone.

**The wheels**, which pip chooses between -- or, downloaded, takes by name,
`pip install mxi-<version>-py3-none-manylinux_2_28_x86_64.whl`:

| wheel | for |
|---|---|
| `mxi-<version>-py3-none-manylinux_2_28_x86_64.whl` | Linux on x86_64, on the CPU: glibc 2.28 or later -- RHEL 8 and 9 and their clones, Ubuntu 20.04 on, Debian 11 on -- no GPU or driver needed |
| `mxi_cuda-<version>-py3-none-manylinux_2_28_x86_64.whl` | the same, with an NVIDIA GPU from Volta (V100) to Blackwell: needs the NVIDIA driver for CUDA 12 (525 or later) |
| `mxi-<version>-py3-none-manylinux_2_28_aarch64.whl` | Linux on ARM64, on the CPU, glibc 2.28 or later: a Raspberry Pi 4 or 5 with a 64-bit OS, ARM servers (Graviton, Ampere, Grace) |
| `mxi_cuda-<version>-py3-none-manylinux_2_28_aarch64.whl` | the same, with an NVIDIA GPU on an ARM server: the GH200 and GB200, Hopper and Blackwell; needs the NVIDIA driver for CUDA 12. Not Jetson |
| `mxi-<version>-py3-none-macosx_13_0_arm64.whl` | macOS 13 or later on Apple silicon, with Metal |
| `mxi-<version>-py3-none-win_amd64.whl` | Windows 10 (1903) or later, or 11, on x86_64, on the CPU |

Python 3.10 to 3.14: every package the wheel needs has wheels of its own for
these, on Linux, macOS and Windows alike. On a newer Python some may not yet
-- in December 2026 gemmi had none for 3.15 -- and pip then tries to build
them from source, which wants a compiler and HDF5 installed, and fails with a
long error about them. With the Python launcher, choose the version:
`py -3.14 -m venv mxi-env` on Windows, `python3.14 -m venv ~/mxi` elsewhere.

The interface needs tkinter, which is not pip's to install -- python.org's Python
has it; on Linux the system's `python3-tk`, and Homebrew's `python-tk` on
macOS -- and `mxi-ui --check` says so if it is missing. `mxi-ui` finds the
`mxi` installed with it whether or not the environment is on the `PATH`.

**The archive**, for a machine without Python, or only the programs: unpack
it and put its `bin` on the `PATH` -- `mxi` alone, nothing else to install:
HDF5, FFTW and the rest are built in, their licences in the archive's
`licenses/`. With FFTW, which is GPL, the released program is distributed
under the GPL's terms; mxi's own source is BSD-3-Clause.

| archive | for |
|---|---|
| `mxi-<version>-linux-x86_64.tar.gz` | as its wheel above |
| `mxi-<version>-linux-x86_64-cuda.tar.gz` | |
| `mxi-<version>-linux-arm64.tar.gz` | |
| `mxi-<version>-linux-arm64-cuda.tar.gz` | |
| `mxi-<version>-macos-arm64.tar.gz` | |
| `mxi-<version>-windows-x86_64.zip` | `mxi.exe` alone |

```sh
tar -xzf mxi-<version>-linux-x86_64.tar.gz
export PATH="$PWD/mxi-<version>-linux-x86_64/bin:$PATH"   # and in ~/.bashrc
mxi --version
```

On macOS the program in the archive is not signed, so macOS blocks it once
downloaded: clear the quarantine flag once, after unpacking.

```sh
xattr -dr com.apple.quarantine mxi-<version>-macos-arm64
```

On Windows, unzip it and put its `bin` on the `PATH`, or run
`bin\mxi.exe` there. The Windows wheel installs as the others do:
`py -3.14 -m venv mxi-env`, then `mxi-env\Scripts\pip install mxi`, and
`mxi-env\Scripts\mxi-ui`.

### Tab completion

For zsh, macOS's shell, a line in `~/.zshrc`, after any that puts `mxi` on the
`PATH`; for bash, the second in `~/.bashrc`:

```sh
eval "$(mxi completion zsh)"
eval "$(mxi completion bash)"
```

In a new shell `sym<TAB>` after `mxi` is then `mxi symmetry`, and `<TAB>` again
lists the `.rflx` files there; `-<TAB>` lists a command's options -- in zsh, with what
each is for -- and after one that wants a file or one of a few words, those. A
DIALS pair's files are offered where no `.rflx` begins as typed, and any file
where neither does. A later mxi needs nothing done: the shell asks the `mxi` on
the line itself at each tab.

To build instead, take `mxi-<version>-source.tar.gz` from the same page: the
complete source, its submodules included, which GitHub's own source archives
leave out. How releases are made: `docs/release.md`.

The latest build of `main`, not yet released, is the pre-release `snapshot`,
rebuilt on every push: the `mxi` binary alone for each platform, at a fixed
address -- for a machine with no compilers, to try what is coming:

```sh
curl -LO https://github.com/graeme-winter/mxi/releases/download/snapshot/mxi-snapshot-linux-arm64-cuda.tar.gz
```

Its `mxi --version`, and the first line of every log, give the version and the
commit it was built from: `mxi 1.3.2+3806819`.

## Building

Requires CMake 3.20 or later (tried with 3.22, Ubuntu 22.04's, and 4.4), a
C++20 compiler with its C compiler, and HDF5's C library; and the submodules,
gemmi (space groups), bitshuffle (the images' compression) and, on Linux,
mimalloc (its `malloc`). The configure stops if any is missing.

```sh
# Debian and Ubuntu
sudo apt-get install libhdf5-dev
# or macOS
brew install hdf5
# or: conda install -c conda-forge hdf5

git submodule update --init --recursive
cmake -S . -B build && cmake --build build
ctest --test-dir build
```

The build leaves one program, `mxi`, in `build/`: every step is a command of it
-- `mxi find`, `mxi index` -- and `mxi help` lists them. Either put `build/` on
the `PATH`, or install `mxi`, with `mxi-view`'s Python beside it, into a `bin`
directory and put that on it:

```sh
cmake --install build --prefix ~/.local     # then ~/.local/bin on the PATH
```

That installs `mxi` alone. `mxi-ui` and `mxi-view`, its image viewer and
mask editor, are Python with tkinter (`docs/ui.md`), in the wheel with mxeq,
the referee -- which, sharing the wheel, still imports nothing of mxi's: it
judges mxi's files, so it must not share mxi's reading of them. From a
checkout, `pip install ./python` gives them, finding the `mxi` on the `PATH`;
the build directory has them beside its `mxi` too, to run and test from
there.

Build options:

| option | |
| --- | --- |
| `-DMXI_CUDA=ON` | spot finding and profile fitting on an NVIDIA GPU; `-DCMAKE_CUDA_ARCHITECTURES="80;90"` for cards other than this machine's. Needs CUDA 11.6 or later with GCC 11 or later -- CUDA 12, as the releases are built, from NVIDIA's repository; Ubuntu 22.04's own nvidia-cuda-toolkit, CUDA 11.5, cannot compile GCC 11's standard library, and the configure says so |
| `-DMXI_METAL=ON -DMETAL_CPP_DIR=DIR` | the same on Apple silicon; `DIR` holds `Metal/Metal.hpp`, Apple's metal-cpp from <https://developer.apple.com/metal/cpp/>. One device backend at a time. |
| `-DMXI_FFTW=ON` | indexing's transform by FFTW, about three times the built-in's speed; GPL, so opt-in; the releases include it, and are distributed under the GPL's terms. `-DFFTW3_LIBRARY=... -DFFTW3_INCLUDE_DIR=...` where it is not found. |
| `-DMXI_AVX2=OFF` | a binary for x86 CPUs without AVX2 |
| `-DMXI_MIMALLOC=OFF` | the C library's `malloc`, not mimalloc (`third_party/mimalloc`), which Linux builds use by default: glibc's, with many threads on two sockets, cost integration 11 s of 38 |
| `-DMXI_SSE41=OFF` | for x86 CPUs without SSE4.1 (before 2009) |
| `-DMXI_SANITIZE=ON` | AddressSanitizer and UndefinedBehaviorSanitizer, for the tests; or `address`, `undefined` or `thread` alone |

## Usage

### The interface

```sh
mxi-ui                  # in a directory of data, processed or not
```

The steps below as forms, each building the real command and running it,
its log, summary and plots beside it, and each step's images, spots and
predictions in a viewer of their own: for processing, and for learning what
the commands do ([`docs/ui.md`](docs/ui.md)). It needs Python with tkinter;
`mxi-ui --check` says what is missing and how to install it.

### The main sequence

```sh
mxi import    master.nxs              # the experiment list, a sweep each master  -> imported.rflx
mxi find      imported.rflx           # strong spots on every image                -> strong.rflx
mxi index     strong.rflx             # the lattice, by 3D FFT                     -> indexed.rflx
mxi refine    indexed.rflx            # beam, detector, scan-varying crystal       -> refined.rflx
mxi integrate refined.rflx            # summation and profile fitting              -> integrated.rflx
mxi symmetry  integrated.rflx         # the Laue group and space group, reindexed  -> symmetrized.rflx
mxi scale     symmetrized.rflx        # scaled, with merging statistics            -> scaled.rflx
mxi export    scaled.rflx             # an unmerged MTZ                            -> scaled.mtz
mxi merge     scaled.rflx             # a merged MTZ, with amplitudes              -> merged.mtz
```

Or the first eight in turn, for routine data (mxi merge is not among them), with
the options they share sent to the steps they belong to -- `-j` to every step,
`--gpu` to spot finding and integration, a known cell and space group to
indexing and scaling, `--no-joint` to indexing for several crystals,
`--small-molecule` to symmetry, `--d-min-auto` and `--anomalous` to scaling:

```sh
mxi process master.nxs --gpu -j 8 --d-min-auto
mxi process master.nxs --cell 78,78,78,90,90,90 --space-group I213
mxi process CIX*.nxs --no-joint --d-min-auto   # several crystals, a sweep each
mxi process master.nxs --small-molecule   # every space group, centrosymmetric too
mxi process master.nxs --dry-run      # the eight commands, printed, none run
mxi process strong.rflx -j 8          # picks up after the step that wrote it: index on
mxi process ../cluster_0.rflx --d-min-auto   # a cluster from mxi correlation: scale, export
```

Given a `.rflx` instead of images, it picks up after the step that wrote the
file -- its writer, the file's `creator` -- and finishes: a cluster written by
`mxi correlation --write-clusters` is scaled afresh and exported, and a file
masked by `mxi untrusted` (`masked.rflx`) goes on from spot finding. Each step is
the command above, run as it would be by hand, with its own output and log;
data needing more than these options are processed a step at a time. A step
that fails stops it: which step, its exit code, its log, and how to go on once
it is put right -- the step's own command, or `mxi process` on its input for
all that remains. It writes `refined.rflx`, `scaled.rflx` and `scaled.mtz`; the
other steps' files stay in memory, and are written only where the next step
fails, or with `--keep-all`. Where it starts, where each option goes, and how to go on,
with their flows: [`docs/process.md`](docs/process.md).

Each step reads the last one's file and writes its own, under the name shown
unless `-o` names another: a `.rflx`, mxi's own format -- HDF5 holding the
experiment list, the reflections and the processing's summary
([`docs/rflx.md`](docs/rflx.md)). Every program takes `--help` and `--version`
and writes what it prints to `mxi_<program>.log` too, but for `mxi show`,
`mxi report` and `mxi readtest`, which keep no log; the main sequence's
programs from `mxi find` to `mxi scale` take `--timing`, where the time went. Every command takes `-j N` or
`--threads N`, the threads for everything it does in parallel: by default every
core the job may use -- on Linux its CPU affinity, so that a batch system's
allocation or `taskset` is respected -- and on a shared node `-j` holds a job
to its share.
`mxi find --gpu` and `mxi integrate --gpu` use a GPU where the build has one.

**Checking a lattice (optional):** `mxi verify indexed.rflx` -- or any later
step's file -- says how much of what each lattice predicts was observed, by
resolution shell: every reflection predicted to the indexed spots' limit,
against the strong spots, judged as indexing judges them. Indexing counts the
spots a lattice explains; this counts what it should explain and does not, so
that a wrong cell or a second crystal shows ([`docs/multi-lattice.md`](docs/multi-lattice.md)).
It changes nothing, and is not part of the sequence.

**Several sweeps of one crystal:** name every master to `mxi import`; each
program takes them all, the sweeps indexed in one basis, each its own crystal
and scale model ([`docs/multi-sweep.md`](docs/multi-sweep.md)).

**Several crystals in one beam:** `mxi index --max-lattices N`; each lattice
is refined, integrated and scaled as its own experiment, the detector shared,
cosym bringing them to one setting in `mxi symmetry`
([`docs/multi-lattice.md`](docs/multi-lattice.md)).

**Many crystals, a data set each:** after scaling them together,
`mxi correlation scaled.rflx --write-clusters` finds the groups that belong
together by their intensities, writes each as its own `.rflx` to scale alone,
and an HTML report ([`docs/correlation.md`](docs/correlation.md)).

**Data sets processed separately** -- each integrated on its own, say -- are
joined by `mxi combine a.rflx b.rflx ... -o combined.rflx`, then go through
`mxi symmetry` and `mxi scale` together; `mxi split` takes data sets out
again, each alone or a chosen few together.

**A model of the crystal**, to settle an indexing ambiguity against it: `mxi
symmetry combined.rflx --reference model.pdb` (or mmCIF) chooses, of the
lattice's indexings in the space group found, the one whose intensities best
match the model's |F_calc|^2, so that crystals or structures come out aligned
with the model and each other from the outset. New since 1.3.4 and still being
evaluated for robustness ([`docs/symmetry.md`](docs/symmetry.md)).

The options most often wanted -- every option of every command is in
[`docs/commands.md`](docs/commands.md):

| program | options |
| --- | --- |
| `mxi find` | `-g`/`--gpu`; `--min-spot-size N`; `--no-shoeboxes`; `--progress-from N` a progress bar from N images (100) |
| `mxi index` | `--d-min D`; `--max-cell A`; `--max-lattices N`; `--no-joint` sweeps indexed apart; `--unit-cell a,b,c,α,β,γ` the basis chosen to match a known cell; `--space-group NAME` the crystal in that group's setting, refined constrained to it -- with `--unit-cell`, the cell in that setting, P 1 without it; `--real-space-grid` the basis vectors by the real-space grid search, with a known cell |
| `mxi refine` | `--static` one crystal setting for the scan; `--scan-varying N` N control points; `--shared-crystal`; `--joint` several sweeps in one fit, where by default each sweep is refined on its own; `--interval DEG` a control point per DEG degrees (10); `--crystal-restraint W` the scan-varying crystal tied to the static one (1e6); `--sample-offset` each crystal's centre of diffraction off the rotation axis, two parameters a lattice; each crystal constrained to the space group its file records, never reindexed |
| `mxi integrate` | `-g`/`--gpu`; `--d-min D`, `--d-max D`; `--postrefine`; `--summation-only` |
| `mxi symmetry` | `--max-delta D` the lattice's tolerance; `--no-cosym`; `--small-molecule` every space group with the Patterson group, centrosymmetric, mirrors and glides too, the absences' ties broken by mean \|E²-1\|; `--reference MODEL` the indexing a model of the crystal agrees with (new, under evaluation) |
| `mxi scale` | `--d-min-auto`, `--d-min D`, `--d-max D`; `--space-group NAME`; `--anomalous`; `--anomalous`; `--absorption-level` low, medium or high; `--error-model-fit` regression or individual; `--scale-restraint W` each sweep's scale tied to its level (1); `--exclude E:FIRST:LAST` an experiment's images left out, as many as wanted |
| `mxi correlation` | `--write-clusters`, `--prefix P`; `--html FILE`; `--min-samples N`; `--dimensions N` |
| `mxi triage` | what the scaled intensities say of twinning, as phenix.xtriage: moments, N(Z), the L test, the twin laws' H-test fractions, a summary ([`docs/triage.md`](docs/triage.md)) |
| `mxi export` | `--partiality-threshold P`; `--min-isigi S`; `--d-min D` |
| `mxi merge` | `--each` each crystal merged alone; `--d-min D`, `--d-max D`; `--no-anomalous`; `--free-fraction X` ([`docs/merge.md`](docs/merge.md)) |
| `mxi process` | `--gpu`; `--cell a,b,c,α,β,γ`; `--space-group NAME`; `--no-joint` several sweeps, each a crystal indexed on its own; `--small-molecule`; `--d-min-auto`; `--anomalous`; `--dry-run` the commands printed, none run; `--timing` each step's, and a table of the steps' |
| `mxi show` | `--models`; `--unit-cell` each crystal's cell, a line each; `--reflections`; `--summary`; `--step NAME` one step's record -- any of them, in that order; none, everything |

### The other tools

| program | |
| --- | --- |
| `mxi show` | what a file holds: the models, the reflections by what has been done to them, each program's summary -- or a part, `--unit-cell` each crystal's cell a line, `--step NAME` one step's record ([`docs/output.md`](docs/output.md)) |
| `mxi report` | an HTML report of a file's processing, every step's figures and plots ([`docs/output.md`](docs/output.md)) |
| `mxi convert` | between `.rflx` and DIALS' `.expt` and `.refl` (below) |
| `mxi combine` | several runs' files joined into one: data sets processed separately, to go through symmetry and scaling together |
| `mxi split` | a file's data sets apart, each into its own file, or the ones named into one |
| `mxi-view` | the images, with the spots and predictions found on them, summed where asked, and the detector's untrusted regions drawn and saved: mxi-ui's viewer ([`docs/mask.md`](docs/mask.md)) |
| `mxi-ui` | the interface: the workflow's steps as forms, each run as its mxi command, its log, summary and plots; each step's images in a viewer of their own with its spots and predictions; for processing and for teaching. tkinter and matplotlib, no Qt ([`docs/ui.md`](docs/ui.md)) |
| `mxi untrusted` | list, set from a mask file, or clear the untrusted regions, or add the hot pixels to them (`--hot`), with no window |
| `mxi search-beam` | the beam centre from the strong spots, when the header's is too far out for indexing ([`docs/search_beam.md`](docs/search_beam.md)) |
| `mxi max` | the largest count on a valid pixel, and whether the images fit in 16 bits (for `mxi find --gpu-force`) |
| `mxi verify` | how much of what each lattice predicts was seen: every reflection predicted to the indexed spots' resolution, against the spots indexed, by shell |
| `mxi profile` | the profile model estimated from strong spots, and how much of each spot it holds |
| `mxi residuals` | refinement's residuals by resolution, detector module, or anything else |
| `mxi foreground` | shoeboxes marking the integration region, for `mxi-view --pixels` or dials.image_viewer |
| `mxi grid` | spot density in Kabsch's frame, and spot widths across the detector |
| `mxi forward` | the model rendered onto the pixels, against the data |
| `mxi background` | the robust background fitted to pixel values |
| `mxi readtest` | how fast the images read and decompress |

## Working with DIALS

**The files.** Every program reads DIALS' `.expt` and `.refl` as well as a
`.rflx`, and writes them on request (`--output-expt`, `--output-refl`, or `-o`
naming a `.refl`). `mxi convert` goes either way: `mxi convert indexed.rflx`
writes `indexed.expt` and `indexed.refl`; `mxi convert indexed.expt
indexed.refl` the `.rflx`. Two things DIALS cannot read stay behind: each
sweep's own crystal-less experiment, which mxi carries through indexing
(dials/dials#1029; `--keep-sweeps` keeps them), and mxi's scale model.

**Swapping steps.** Any step can be DIALS': `dials.symmetry` and `dials.scale`
take mxi's integrated reflections, mxi's programs take DIALS' at any stage,
and `dials.image_viewer`, `dials.export` and `dials.merge` read mxi's output.

**The equivalents:**

| mxi | DIALS |
| --- | --- |
| `mxi import` | `dials.import` |
| `mxi find` | `dials.find_spots` |
| `mxi index` | `dials.index` |
| `mxi refine` | `dials.refine` |
| `mxi integrate` | `dials.integrate` |
| `mxi symmetry` | `dials.symmetry`, with `dials.cosym` for several crystals |
| `mxi scale` | `dials.scale`, with `dials.estimate_resolution` and `dials.two_theta_refine` |
| `mxi correlation` | `dials.correlation_matrix` |
| `mxi export` | `dials.export` |
| `mxi merge` | `dials.merge` |
| `mxi search-beam` | `dials.search_beam_position` |
| `mxi show`, `mxi report` | `dials.show`, `dials.report` |

Where they differ, and by how much, is in [`docs/review.md`](docs/review.md).

## mxeq: comparisons and regression runs

`mxeq` is a Python package that judges mxi's output, independently of it: it
reads files and imports nothing from `src/`.

```sh
pip install -e python                    # mxeq, mxi_tools, mxi-ui, mxi-view
```

**Comparing with DIALS** ([`python/README.md`](python/README.md)): `mxeq check` compares two
pipelines at a boundary; `compare-expt` two experiment lists; `trend`,
`explain` and `disagree` where two integrations differ, and why; `unique` two
scaled data sets a reflection at a time; `equivalents` integration's bias
against the data's own symmetry equivalents, with no second program. `truth` judges a scaled data set against a refined
structure's Fc^2, a SHELXL `.fcf`: absolutely, where the others are relative.

**Regression runs** ([`docs/regression.md`](docs/regression.md)): `mxeq regress` builds a commit,
runs the chain over a set of real data sets, and keeps every figure in a
history, so that runs, commits and machines can be compared:

```sh
mxeq regress init                        # datasets.toml and build.toml, to fill in
mxeq regress run                         # the current commit over every data set
mxeq regress compare --against reference # what changed, past its tolerance
```

## Tests

`ctest --test-dir build` runs the C++ tests. `pytest python/tests` runs the
Python tests: mxeq's, the interface's, and those of the programs, which run
them on data given through `MXI_*` environment variables and are skipped,
saying which, without them (`pytest -rs` lists the reasons).

`MXI_BUILD`, the build directory, is the one most need: the programs are found
in it -- `MXI_FIND`, `MXI_INTEGRATE` and the like, each from the build's link
to `mxi` for that command, unless set apart.

`scripts/setup_test_data.sh` does it all: fetches a small real data set,
processes it with the build's `mxi`, and prints the variables and the command
that sets them:

```sh
scripts/setup_test_data.sh                 # --build DIR, for one not in build/
. test-data/ins10/processed/environment.sh
pytest -rs python/tests
```

The data set is 300 images of cubic insulin, 30 degrees, the detector's central
4M, some 300 MB from
[mxi-test-data](https://github.com/graeme-winter/mxi-test-data)'s releases, into
`test-data/ins10/` (or `$MXI_TEST_DATA/ins10/`); `scripts/fetch-test-data.sh`
fetches it alone, its checksums verified, to try mxi on. Run the script again
after a build that changes what mxi writes. It sets all but the two lattices',
the small molecule's and dials.import's:

| variable | what | for |
|---|---|---|
| `MXI_POSTREFINE_EXPT`, `MXI_POSTREFINE_REFL` | a refined model and its indexed reflections, the DIALS pair (`mxi convert refined.rflx`), of a rotation sweep of 150 images or more -- the tests' was the 300-image insulin sweep | one pass against two, the device's fit against the CPU's, several sweeps, post-refinement, sweeps indexed and refined apart |
| `MXI_TEST_EXPT`, `MXI_TEST_REFL` | the same kind of pair; the same files will do | integration's reproducibility across thread counts |
| `MXI_POSTREFINE_IMAGES`, `MXI_TEST_IMAGES` | the images, where the `.expt` does not find them | as above |
| `MXI_SCALE_EXPT`, `MXI_SCALE_REFL` | a symmetrized sweep, the DIALS pair (`mxi convert symmetrized.rflx`), in its conventional setting -- centred where its lattice is, as insulin's I 2 3 | scaling, its options and models, export; symmetry given data already centred |
| `MXI_TWO_LATTICES`, `_REFINED`, `_INTEGRATED`, `_SYMMETRIZED`, `_SCALED` | two lattices in one sweep, at each step | several lattices, from indexing to export |
| `MXI_SYMMETRY_DATA` | a sweep's `integrated.rflx` | `mxi merge`, and `mxi symmetry --scale-p1` |
| `MXI_SMALL_MOLECULE` | an integrated small molecule, its group centrosymmetric | `--small-molecule` and scaling in such a group |
| `MXI_TEMPLATE_EXPT` | an experiment list to borrow geometry from | the spot finder's scan range |
| `MXI_DIALS_IMPORTED` | dials.import's `imported.expt`, with `MXI_TEST_IMAGES` | import against DIALS |

Some of the tests' limits are for that sweep, and another may fail them with
nothing wrong.

mxi-ui's window tests need a display -- a desktop, or xvfb -- and are skipped
where `MXI_NO_WINDOW_TESTS` is set, as the release builds set it.

## Acknowledgements

mxi implements methods described in the following papers, and is tested
against the software they describe; please cite them alongside mxi:

* **DIALS:** Winter, G., Waterman, D. G., Parkhurst, J. M., Brewster, A. S.,
  Gildea, R. J., Gerstel, M., Fuentes-Montero, L., Vollmar, M.,
  Michels-Clark, T., Young, I. D., Sauter, N. K. & Evans, G. (2018).
  DIALS: implementation and evaluation of a new integration package.
  *Acta Cryst.* D74, 85–97. https://doi.org/10.1107/S2059798317017235
* **XDS:** Kabsch, W. (2010). XDS. *Acta Cryst.* D66, 125–132.
  https://doi.org/10.1107/S0907444909047337; and Kabsch, W. (2010).
  Integration, scaling, space-group assignment and post-refinement.
  *Acta Cryst.* D66, 133–144. https://doi.org/10.1107/S0907444909047374
* **cosym:** Gildea, R. J. & Winter, G. (2018). Determination of Patterson
  group symmetry from sparse multi-crystal data sets in the presence of an
  indexing ambiguity. *Acta Cryst.* D74, 405–410.
  https://doi.org/10.1107/S2059798318002978
* **Scaling:** Beilsten-Edmands, J., Winter, G., Gildea, R., Parkhurst, J.,
  Waterman, D. & Evans, G. (2020). Scaling diffraction data in the DIALS
  software package: algorithms and new approaches for multi-crystal scaling.
  *Acta Cryst.* D76, 385–399. https://doi.org/10.1107/S2059798320003198
* **Clustering:** Thompson, A. J., Beilsten-Edmands, J., Tam, C.,
  Sanchez-Weatherby, J., Sandy, J., Mikolajek, H., Axford, D., Jaho, S.,
  Hough, M. A. & Winter, G. (2025). Enhanced intensity-based clustering of
  isomorphous multi-crystal data sets in the presence of subtle variations.
  *Acta Cryst.* D81, 278–290. https://doi.org/10.1107/S2059798325004589

The other methods mxi uses, and their references, are in
[`docs/algorithms.md`](docs/algorithms.md).

mxi was developed at the Northeastern Collaborative Access Team (NE-CAT)
beamlines, which are funded by the National Institute of General Medical
Sciences from the National Institutes of Health (P30 GM124165). NE-CAT is
at the Advanced Photon Source, a U.S. Department of Energy (DOE) Office of
Science User Facility operated for the DOE Office of Science by Argonne
National Laboratory under Contract No. DE-AC02-06CH11357.

# What the programs say, and for whom

STATUS: built, 12 and 13 October 2026, as Graeme decided (below); the GUI
built since as mxi-ui (November, docs/ui.md), reading the summaries below.

Graeme: the programs' output is technical -- where the data are -- and light on
crystallography, refinement's progress and the like. DIALS's logs are mostly of
no use either, but some of each is what the tutorials send people to; and
`dials_ui` (github.com/graeme-winter/dials_ui), a GUI over the DIALS programs,
could be ported to mxi.

## What was read

**DIALS's logs** for a 1800 image thaumatin sweep (`dials.import` to
`dials.scale`), 6000 lines between them. The useful part is a few tables a
program, among configuration echoed back and per-image counts: indexing's
candidate solutions, its crystal model and the indexed fraction, each
macrocycle's residuals, outliers and refinement steps; refinement's RMSDs and
the cell with e.s.d.s; integration's profile model (sigma_b, sigma_m) and its
summaries by resolution and overall; symmetry's elements, scored with their
order and axis, the subgroups and the choice; scaling's model, its error model,
the merging statistics and the resolution limits.

**The tutorials** (dials_tutorials, slac-2026/WORKFLOW.md, the GUI workflow)
point people at: from import, whether the wavelength, distance, beam centre
and image count look right; from spot finding, its progress and spots per
image; from indexing, the cell and the fraction indexed, "ideally close to
100%"; from refinement, the RMSDs against indexing's, and the cell and
orientation varying a little over the scan; from symmetry, the individual
elements and the subgroups' likelihoods, and the conclusion; from scaling, the
merging statistics, the error model and the resolution; from merging, the
MTZ's summary and its columns.

**`dials_ui`** builds each step's command line, runs the real program, streams
its output, and reads `dials.<program>.log` back with regular expressions --
table borders, headings like "Refinement steps" and "Merging statistics by
resolution bin" -- for a Summary tab and live Plots (dialsgui/parsers.py,
860 lines; the steps in dialsgui/steps.py).

**mxi's own output**, the insulin sweep from import to export (260 lines in
all). Better than feared where it matters -- indexing's and refinement's
cycles with their RMSDs and rejections, the cell, integration's summaries by
resolution and overall, symmetry's subgroups, scaling's merging statistics
and resolution -- but uneven.

## Graeme's decisions

* The tables a program prints go into the .rflx it writes, under a top-level
  `summary` group -- less clutter than a JSON file beside it, and the file says
  how it was made. Each program carries its input's steps and adds its own.
* Developer detail under `--verbose`, to the terminal and the log alike;
  without it the crystallography alone, to both (`cat mxi_find.log`).
* No hint of the next step.
* `mxi show state.rflx`: the state of processing, summary statistics with it.
* The GUI later.

## What was built

**The summary** (`src/processing.cc`): `{"steps": [...]}` at `/summary`, in the
encoding the experiment list has; one step a program run, `program` and `time`
first, then its figures and tables, a table column by column. A program reads
its input's steps and writes them before its own; `mxi convert` carries them
between .rflx files and adds none; the DIALS pair has no place for them. On
insulin, from import to scaling: seven steps. `mxeq.rflx.summary_dict` reads
it in Python.

**mxi show FILE [REFL]**: each sweep's images, rotation, wavelength, distance
and beam centre once, each experiment on it -- its cell and space group, or the
sweep's own crystal-less one -- and its profile model; the reflections by
experiment, strong, indexed, summed, fitted, scaled, outliers; every step of
the summary in order.

Or only what is asked for, in that order: `--models`; `--unit-cell`, each
crystal's cell a line and nothing else -- experiment, sweep, a b c alpha beta
gamma, the space group last -- to read or take elsewhere; `--reflections`;
`--summary`; `--step NAME`, one step's record (`--step scale`, or
`"mxi_scale"`), refused where the summary has none.

**Each program:**

* **mxi import** -- the total rotation; the first step, each sweep as imported.
* **mxi find** -- "Finding spots on N images" where the images' path, the
  experiments, the series, threads, mask and grouping were (now `--verbose`);
  spots by resolution, ten shells of equal reciprocal volume, from the
  experiment's geometry; the ice rings the spots crowd, three times a uniform
  share and twenty spots or more; its step, with the spots per image.
* **mxi index** -- the candidate solutions the basis search weighed, its ten
  best distinct reduced cells, the chosen one marked; the beam centre and
  distance as given and after indexing; the FFT grid under `--verbose`.
* **mxi refine** -- the cell (its e.s.d.s are scaling's, from two-theta, since
  14 October: `docs/scaling.md`); scan-varying,
  the cell's range over the scan and the orientation's turn; the geometry as
  given and refined.
* **mxi integrate** -- progress each tenth of the way on runs of 100000
  reflections or more (`--progress-from`); the image path, neighbours and
  reference profiles' bookkeeping under `--verbose`; several sweeps, their
  summaries as one after each sweep's own.
* **mxi symmetry** -- each element by its order and axis as cctbx describes it,
  2 |(1,1,0), beside its letter, the likely ones marked.
* **mxi scale** -- the mean scale over each tenth of each sweep, on a line.
* **mxi export** -- the MTZ's summary: space group, cell, resolution, batches,
  every column with its type.

**mxi report FILE.rflx [-o REPORT.html]** (13 October): the processing a file
records as a page, after dials.scale's report (Graeme's example), the file
named in its title. The steps run and when, the experiments; then each step's
section from its summary, a plot a sweep wherever the data are a sweep's:

* spot finding -- a row a sweep (images, signal pixels, spots), spots per
  image a plot each, spots by resolution in bins equal in 1/d^2, ticked in d;
* indexing -- the candidates, the RMSDs by cycle;
* refinement -- the cell with e.s.d.s, the RMSDs cycle by cycle, and each
  crystal's cell over the scan, lengths beside angles, as refinement left it
  (its step records every scan point: the file's own crystals are by then
  constrained by symmetry, a cubic cell's angles 90.000);
* integration -- the profile model; a sweep at a time, <I/sigma> fitted and
  summed beside profile correlation and background by resolution, and a row
  each overall; then every sweep together;
* symmetry -- the elements and subgroups, the choice;
* scaling -- the summary laid out as DIALS lays it; CC half, <I/sigma>,
  completeness (0 to 100 per cent, multiplicity on its own axis from zero)
  and the R factors (log scale) by resolution; and from the reflections the
  inverse scale and <I/sigma> by image, each sweep from its first image.

A point a degree along every scan (14 October; Graeme: fifty blocks a sweep
drew nothing on 3600 degrees): spots per image as each degree's mean, the cell
over the scan sampled a degree apart, scaling's inverse scale and <I/sigma>
binned a degree. And the scale model the scaled file holds (mxi_physical):
the scale C and the relative B over each sweep, a point a degree, and each
lattice's absorption surface, S over the directions of the crystal frame, five
degrees a step.

Plotly from its CDN (one file, to mail; it draws with a network), plot text in
characters, not entities, which plotly does not know; an axis spans at least
what makes a constant flat (0.01 A, 0.1 degree). A step it has no section for
gets its tables; long or nested lists are left to the plots. Not yet: the error
model's normal probability plot, anomalous plots, Wilson plots -- dials.scale's analysis plots past the merging statistics.

## Since: the interface, and the commands after

**mxi-ui** (docs/ui.md), the GUI the section that stood here planned -- not a
port of `dials_ui` as planned but a program of mxi's own, in tkinter, reading
each step's figures and tables from its file's summary (mxi_tools.read_summary)
where the plan had a JSON file a program, and with its own image viewer where
the plan had kept DIALS's.

**mxi process** (docs/process.md) prints a header for each step it runs,
its command, then the step's own output; `mxi_process.log` keeps its own lines,
each step its own log as ever. It adds nothing to a summary: each step records
itself.

**mxi correlation --write-clusters** gives each cluster's file its own crystals'
history, each step's record cut to its sweeps and experiments, and adds its
own record after it (docs/rflx.md, The processing's summary).

**mxi triage** (docs/triage.md) and **mxi verify** report, to the terminal and
their logs, `mxi_triage.log` and `mxi_verify.log`; they write no file and record
nothing.

## --timing

Every program's `--timing` table gives each phase's wall time, its share, and
the process's peak memory as the phase ended (`src/timing.hh`); the peak only
rises, so the phase after which it jumps is the one that asked for it.

## The banner

Every program that keeps a log begins its output, and every log, with one line
saying what made it and where (Graeme, 14 November -- logs sent from a dozen
machines had said none of it, and each time it was asked or worked out):

```
mxi 1.3.1 (CUDA 12.8, GNU 14.2) on ws448: Linux x86_64, Intel(R) Xeon(R) W-2275 CPU @ 3.30GHz, 28 cores
```

The version; the build -- CUDA and its version, Metal, or the CPU only, and the
compiler -- from CMake (`MXI_BUILD_DESCRIPTION`); the machine's name, its system
and architecture, its processor as it names itself (CPUID on Windows, sysctl on
macOS, /proc/cpuinfo on Linux, nothing on Linux's ARM, which names no model),
and the cores the job may use, as `-j 0` takes them. mxi's main sets it
(`set_banner`); `open_log` writes it at the head of each log, and the first log
opened shows it on the terminal, once: so mxi process's log and each of its
steps' logs begin with it, the terminal showing it once.

Not shown: by `mxi show`, `mxi report` and `mxi readtest`, which keep no log --
`mxi show --unit-cell`'s lines are read by programs -- nor for `--help`, nor for
`mxi process --dry-run`, whose lines are commands to run as they stand. `mxi
--version` says the version alone, as before, for scripts.

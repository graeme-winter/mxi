# mxi process: the whole sequence, a step at a time

`mxi process` runs mxi's eight steps in turn -- import, find, index, refine,
integrate, symmetry, scale, export -- each the command a script of them would
run, on what the step before wrote, with its own output and log. It is for
routine data: complete, well-described images that need no more than the
options below. Data that need more are processed a step at a time, and
`mxi process` can take over again from any step's file.

```sh
mxi process master.nxs --gpu -j 8 --d-min-auto
mxi process master.nxs --cell 78,78,78,90,90,90 --space-group I213
mxi process CIX*.nxs --no-joint --d-min-auto     # several crystals, a sweep each
mxi process strong.rflx -j 8                     # from the step after the file's
mxi process master.nxs --keep-all                # every step's file, not only the last
mxi process master.nxs --dry-run                 # the commands, printed, none run
```

## The sequence, and where each option goes

Each step is the command it names, called in this process with the arguments
it would have had typed, `mxi STEP ...` -- its own output, its own log, and
nothing different from running it by hand; until 7 November each was a process
of its own. A step that fails says so and stops the run with the message
below; a step that crashes takes the run with it, without that message (the
price of no process starting another, which makes the code simpler and a
Windows build nearer: docs/windows.md).

```mermaid
flowchart LR
    nxs[/"MASTER.nxs ..."/] --> import
    import["mxi import"] --> imported[/"imported.rflx"/]
    imported --> find["mxi find"]
    find --> strong[/"strong.rflx"/]
    strong --> index["mxi index"]
    index --> indexed[/"indexed.rflx"/]
    indexed --> refine["mxi refine"]
    refine --> refined[/"refined.rflx"/]
    refined --> integrate["mxi integrate"]
    integrate --> integrated[/"integrated.rflx"/]
    integrated --> symmetry["mxi symmetry"]
    symmetry --> symmetrized[/"symmetrized.rflx"/]
    symmetrized --> scale["mxi scale"]
    scale --> scaled[/"scaled.rflx"/]
    scaled --> export["mxi export"]
    export --> mtz[/"scaled.mtz"/]

    gpu(["--gpu"]) -.-> find
    gpu -.-> integrate
    cell(["--cell: --unit-cell"]) -.-> index
    joint(["--no-joint"]) -.-> index
    modules(["--metrology"]) -.-> import
    group(["--space-group"]) -.-> scale
    group -.->|"with --cell: --space-group"| index
    dmin(["--d-min-auto"]) -.-> scale
    anom(["--anomalous"]) -.-> scale
    small(["--small-molecule"]) -.-> symmetry
    memory(["--one-pass, --max-memory"]) -.-> integrate
```

| Option | Goes to | As |
| --- | --- | --- |
| `-j N` | every step | `-j N` |
| `--gpu` | find, integrate | `--gpu` |
| `--cell a,b,c,α,β,γ` | index | `--unit-cell` |
| `--space-group NAME` | scale; and index where `--cell` is given | `--space-group` to both (indexing in the group, and refinement after it constrained to it, since 1 December) |
| `--metrology FILE` | import; or, started from a file past it, refine if that is still to come | `--metrology`: the detector's modules where they were measured to be (docs/metrology.md) |
| `--no-joint` | index | `--no-joint`: several sweeps, each a crystal indexed on its own |
| `--small-molecule` | symmetry | `--small-molecule`: every space group with the Patterson group, centrosymmetric too (docs/symmetry.md) |
| `--d-min-auto` | scale | `--d-min-auto`: the resolution limit from CC½ |
| `--anomalous` | scale | `--anomalous`: Friedel mates apart, for a strong anomalous signal |
| `--one-pass`, `--max-memory GB` | integrate | the same: one pass over the images whatever its memory, or the budget beyond which two are taken (docs/integration.md) |
| `--keep-all` | -- | every step's file written ("What it writes", below) |
| `--dry-run` | -- | the commands printed, none run |
| `--timing` | every step but import and export, which have nothing to time | `--timing`; and at the end mxi process's own table, each step's time -- its peak memory the run's so far, the steps one process |

Each step's header says which it is and its command, `== mxi process: step 3 of
8: mxi index strong.rflx -j 8`, and its output follows. `mxi_process.log` keeps
`mxi process`'s own lines -- the headers, its notes, a failure -- and each step
its own log as ever, `mxi_index.log` and the rest.

## Where it starts

Given images, it starts from import. Given one `.rflx`, it starts from the step
after the one that wrote the file, that file the first step's input; the
options of the steps before are said to be unused.

```mermaid
flowchart TD
    given{"Given"} -- "images, MASTER.nxs ..." --> fromImport["from mxi import"]
    given -- "one .rflx" --> creator{"Its writer, the file's<br/>creator attribute:<br/>a rule for it?"}
    creator -- yes --> next["from the step its rule names"]
    creator -- "no, or none" --> walk{"Its summary's steps,<br/>last first: one<br/>with a rule?"}
    walk -- yes --> next
    walk -- no --> refuse["refused: run the next step by hand"]
```

| Written by | Goes on from | Why |
| --- | --- | --- |
| `mxi import` | find | |
| `mxi find` | index | |
| `mxi index` | refine | |
| `mxi refine` | integrate | |
| `mxi integrate` | symmetry | |
| `mxi symmetry` | scale | |
| `mxi scale` | export | |
| `mxi correlation` | scale | a cluster (`--write-clusters`): a subset of the crystals, scaled afresh |
| `mxi untrusted` | find | untrusted regions change the pixels finding and integration use: no step before stands, whatever file was masked (`docs/mask.md`) |

The writer decides, not the summary's last step: a cluster carries its
crystals' history, scaling's among it, yet must be scaled again. Where the
writer has no rule -- `mxi split`, `mxi combine` -- the summary is walked back to
the last step that has one. It says what it went by:

```
mxi process: masked.rflx: after mxi_untrusted, which wrote it -- from mxi find on
mxi process: --cell not used: its step is done already
```

## What it writes

`refined.rflx`, `scaled.rflx` and `scaled.mtz`, with the logs. Between them the
two hold what the run found: every spot is a row of `refined.rflx`, with its
shoebox and its index, and every reflection integrated a row of `scaled.rflx`,
its raw intensities beside the scale, the summary of each step in both. The
other five -- imported, strong, indexed, integrated and symmetrized -- are handed
from step to step in memory, and written only

* where the step they are for fails: `strong.rflx` where indexing does, so that
  the commands said below can be run;
* where there is a file of that name already, from an earlier run or a step by
  hand, which would otherwise be left as if it were this run's;
* with `--keep-all`: every one.

The results are the same bytes either way. From the two files alone, scaling
again is `mxi scale scaled.rflx --d-min 1.6`, the same as from
`symmetrized.rflx`; another try at the symmetry, `mxi symmetry scaled.rflx`;
integration, `mxi integrate refined.rflx`. Indexing again is not to be had from
`refined.rflx`, which has its lattice: `mxi import` and `mxi find` first, or a
run with `--keep-all`. A run killed, or a step that crashes, leaves what is on
disk by then: `refined.rflx` once refinement is done.

(Graeme, 29 December. Handing the files on in memory was tried on 14 November
and taken out the next day, 33.3 s against 33.4 on an M4 Max: every file was
still written, and each table copied besides, on one thread. Not writing them is
the difference, and copying a column a thread: about 1.4
s less for the 16M sweep on an M5 Ultra, 11.8 in all, for 0.5 GB more at the
peak.)

## When a step fails

A step that fails stops it, at once: which step, its exit code, where its
output is, and how to go on. `mxi process` exits with the step's code (1 where
it could not start a step or tell where to begin, 2 for a mistake in its own
options).

```mermaid
flowchart TD
    step["step k fails"] --> stop["mxi process stops:<br/>step k, its exit code, its log"]
    stop --> fix["put it right: an option,<br/>a mask, a known cell ..."]
    fix --> again{"go on how?"}
    again -- "the step by hand" --> hand["mxi STEP ... (the command it printed),<br/>then mxi process on that step's output"]
    again -- "all that remains" --> rest["mxi process on the failed step's input,<br/>with its options"]
```

```
mxi process: strong.rflx written, to go on from
mxi process: stopped at step 3 of 8, mxi index, which failed (exit 1): its
output is above, and in mxi_index.log. Once it is put right, run it again --
  mxi index strong.rflx -j 8
-- and the steps after it, or all that remains:
  mxi process strong.rflx -j 8
```

The step by hand is the way for what `mxi process` does not carry: an option
for one step alone (`mxi index strong.rflx --max-lattices 2`), then `mxi
process indexed.rflx` for the rest.

## Ways through

One crystal, routine:

```mermaid
flowchart LR
    a[/"master.nxs"/] --> p["mxi process master.nxs --d-min-auto"] --> m[/"scaled.mtz"/]
```

A shadow on the detector first (`docs/mask.md`):

```mermaid
flowchart LR
    a[/"master.nxs"/] --> i["mxi import"] --> v["mxi-view imported.rflx:<br/>draw, Save"]
    v --> masked[/"masked.rflx"/] --> p["mxi process masked.rflx --d-min-auto"]
    p --> m[/"scaled.mtz"/]
```

Many crystals, then those that belong together
(`docs/tutorials/cows-pigs-people.md`, `docs/correlation.md`):

```mermaid
flowchart TD
    a[/"CIX*.nxs PIX*.nxs X*.nxs"/] --> p["mxi process ... --no-joint --d-min-auto"]
    p --> scaled[/"scaled.rflx: every crystal"/]
    scaled --> c["mxi correlation scaled.rflx --write-clusters"]
    c --> c0[/"cluster_0.rflx"/] & c1[/"cluster_1.rflx"/] & c2[/"cluster_2.rflx"/]
    c0 --> p0["mxi process ../cluster_0.rflx --d-min-auto<br/>(in 0/): scale, export"]
    c1 --> p1["... in 1/"]
    c2 --> p2["... in 2/"]
```

Each cluster carries its own crystals' history, cut from the whole run's
(`docs/rflx.md`), so that its report is its crystals'.

## What it is not

Not a way to pass options to one step: `mxi process` carries the few above
and no more, by design -- for anything else, the step by hand, then `mxi
process` on its output. Not mxi-ui: the interface runs the same commands a step
at a time, each shown and changeable before it runs (`docs/ui.md`). Its source
is `apps/mxi_process.cc`; its tests, `python/tests/test_process.py`, try its
rules with `--dry-run` -- images, a step's file, a cluster, a masked file, the
summary walked back, a refusal -- and real runs that stop.

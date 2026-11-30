# mxi-ui: the interface

An interface to mxi, for processing data and for teaching. The workflow's
steps are down the side; each is a form that builds the real `mxi` command,
shows it, runs it and shows what it wrote -- its log, its summary, its plots
-- and each step's images open in a viewer of their own, with its spots and
predictions on them. It runs mxi rather than reimplementing it, as the DIALS
workflow interface before it ran DIALS: what it does by a click can be done,
and learnt, by hand.

## Starting it

```sh
mxi-ui                 # in the current directory
mxi-ui ~/data/run1     # in another
mxi-ui --check         # whether it can run here, and what is missing
```

Installed from a release's wheel, `mxi` (or `mxi-cuda`), `mxi-ui` comes with
the `mxi` it runs, of the same version, and finds it whether or not the
environment is on the `PATH`; `python -m mxi_ui` is the same. From a build,
`mxi-ui` beside the build's `mxi` runs that one.

## What it needs

Python 3.10 or later with tkinter, Tk 8.6 or later; numpy, h5py, hdf5plugin
and matplotlib, which the wheel brings; a display. tkinter comes with Python,
but some systems package it apart, and `mxi-ui` says what to install where it
is missing: `sudo apt install python3-tk` on Debian and Ubuntu, `sudo dnf
install python3-tkinter` on Fedora, RHEL and its clones, `brew install
python-tk@3.12` (the version of Python's) with Homebrew; the python.org
installers include it. There is no Qt.

## The window

Down the left, the steps of processing -- Import, Find spots, Index, Refine,
Integrate, Symmetry, Scale, Export -- and the tools beside them -- Verify a
lattice, Correlation, Report -- each marked done where its output is in the
working directory. A directory processed before, here or by hand, opens as
it stands, on the first step not yet done. Beneath them, **View images**
(below).

On the right, the chosen step's tabs: **Setup**, its form; **Log**, what its
command printed; **Summary** and **Plots**, what its file records. Choosing
another step keeps the tab, so that going through the steps' summaries stays
on the summaries. Beneath the tabs, in view whichever is shown, the command
the form makes, with **Copy** and **Run**; at the foot, the status,
**Cancel**, and **Quit** (Cmd-Q on a Mac, Ctrl-Q elsewhere), which asks first
where a command runs or a viewer's regions are not saved.

## Running a step

A step's form has its inputs -- the previous step's output by default, Browse
to choose others; for Import, the images' master files -- its main options,
a tick box for a flag, a field for a value, a list where the choices are few;
its output where the command takes `-o`; its threads (`-j`; empty or 0, every
core the job may use); and a line for any further options, as `mxi COMMAND
--help` lists them. Resting the pointer on a field shows its option and what
it does -- `--d-min: nothing beyond this d`.

The command they make is shown beneath as it is built, to copy or to learn
from, and Run -- named for the step, "Run scale"; Cmd-Return on a Mac,
Ctrl-Return elsewhere -- runs exactly that, in the working directory, in the
background, its output streamed into the Log, cancellable. A value that
cannot be right -- a resolution that is not a number -- is said in red, and
Run waits for it. Each step keeps its entries while the window is open.

The forms show each command's main options, not all of them; the rest go in
the line for further options. Every option on a form is checked against the
command's own `--help` by the tests, so that a form cannot offer what mxi
does not take.

### Its notes, for learning

Beneath each form, the step's notes: **what it does**, in mxi's terms; **what
to look at** afterwards, in its Summary, Plots and images; **if it goes
wrong**, the usual faults and the options that answer them; and **read
more**, links to the guides that say it in full, opened in the browser (on
GitHub: the release archives carry no documents). Every option a note names
is one its command takes -- the tests check each against the command's
`--help`, as they do the forms' -- and every guide it links is there.

## A step's results

What a step produced is read from its output file -- `strong.rflx` for spot
finding, `scaled.rflx` for scaling -- whose summary records every step so far,
each command's figures and tables (`docs/rflx.md`, `docs/output.md`). Nothing
is read from the log.

**Summary**: the step, its command, its file and when it ran, its figures --
those it knows by name first (spots, indexed fraction, cell, RMSDs, Laue
group, observations, the resolution at CC½ 0.3, the error model, ...), then any
other the record holds, so that a figure a command adds later is shown -- and
its tables: scaling's merging statistics as DIALS lays them out, a row a
figure and a column overall, low and high; the candidate cells indexing
weighed; the subgroups symmetry weighed; integration's overall figures. A file
that cannot be read says why; a file without the step's record says which
steps it does record.

**Plots**, with matplotlib, its toolbar beneath to zoom, pan and save -- those
`mxi report` draws from the same records:

| Step | Plots |
| --- | --- |
| Find spots | spots per image, a line a sweep; spots by resolution |
| Index | the RMSDs, cycle by cycle |
| Refine | the RMSDs, cycle by cycle; each crystal's cell lengths and angles over the scan |
| Integrate | <I/σ> summed and profile-fitted, profile correlation, background, by resolution; with several sweeps, <I/σ> and profile correlation a line a sweep -- more than 8, each a grey line under their median, and a bar a sweep for its overall <I/σ> and profile correlation, to show which is the odd one |
| Scale | CC½, <I/σ>, completeness with multiplicity on its own axis, the R factors, by resolution |
| Correlation | the correlation matrix and the cosine-angle matrix (the angles between the data sets' cosym coordinates, as the report has them), both in OPTICS's order -- where the report orders each by its Ward dendrogram; the reachability, coloured by cluster; the data sets on their first two principal components; the functional by dimension -- from its `mxi_correlation.json`, the tool always asking for it |

A resolution axis is spaced evenly in 1/d², ticked in d. Each row of plots keeps
its height, and the tab scrolls where there are more than it shows -- by its
scrollbar, a wheel, or a trackpad's two fingers.

## The images

**View images** opens a window of its own on the chosen step's file -- its
output where it has run, else what it reads, so that after Import there are
the images alone -- as the DIALS interface opened its viewer for a step;
several can be open at once. On each image, the spots and predictions the
file holds, on exactly the images each spans: spot finding's strong spots;
indexing's spots, those indexed (green) apart from those not (red); the
predictions (blue) of refinement and integration. With several lattices on a
sweep, each lattice has a colour -- its spots strong, its predictions a lighter
tint of it, matplotlib's tab20 pairs, red left for the unindexed -- and a
layer each, to show one at a time. Each spot is drawn as its
box, the pixels it covers, as DIALS's viewer draws them -- never too small to
see zoomed out -- solid where centred on the image shown, dashed where it
spans it from a neighbour; a prediction without a box (refinement's) is a
small circle; each layer can be hidden.

- **Images**: ◀ and ▶, the arrow keys, or a number typed; where there are
  several sweeps, a list of them. The zoom is kept from image to image.
- **Sum**: the images summed from the one shown -- 10 or 50 shows a shadow
  against the summed background, and faint spots, where one image shows
  neither; the spots on any of them marked, the contrast set afresh, the sum
  stopping at the sweep's last image.
- **Zoom**: + and −, or the keys + and - (about the pointer); or drag up and
  down with the right button, or with Control and the left, a level each 30
  pixels, about where the drag began; or a wheel or a trackpad's scroll.
  Fit, 0 or a double-click shows the whole image, as the window opens.
- **The image shown**: a slider under the toolbar, as wide as the window, where
  the image is among the sweep's at a glance -- dragged, each shown as fast as
  images can be read -- an arrow each side to step one, and which it is, its
  number editable: typed, and Return, that image.
- **Pan**: drag with the left button.
- **Close** (Cmd-W, Ctrl-W): the viewer, asking first where regions are not
  saved; under `mxi-view`, the program.
- **Contrast**: set from the image, its darkest counts on the slider; three
  colour maps. **Max** holds the darkest counts at a number typed there,
  through new images and sums, the slider ranging about it; empty, fitted to
  each image again (`mxi-view --max N` to start so). Pixels at or above the
  detector's saturation value, or its count cutoff, are overloaded and drawn
  as nothing, as are those at the data type's limit -- 32-bit frames from a
  detector read out 16-bit keep its 65535 marker below the type's.
- **Pixels**, beside the spots' and lattices' toggles, where the file keeps
  its shoeboxes -- spot finding's, or
  integration's with `--save-shoeboxes`: each box's pixels by class, tinted
  over the image on the images the box spans: foreground blue, background
  green, invalid red, overlapped purple; spot finding's boxes show their
  signal pixels only, the rest of a box being merely not signal. Reduced as
  the image is, a block of pixels showing its most covering class
  (`mxi-view --pixels` to start so).
- **Under the cursor**: the pixel, its counts and its resolution.

### Untrusted regions

The detector's untrusted regions -- a backstop's shadow, its arm, a cryo
nozzle -- which spot finding and integration then leave out (`docs/mask.md`).
Their tools are the toolbar's **Masking** menu, taking no row from the image:
what the left button draws -- Look, Rectangle, Circle, Polygon -- then Undo,
Clear, Same as previous and Save. The menu's label says how many regions the
sweep has, whether they are saved, and what a click draws ("Masking: 3, not
saved (Rectangle)"); choosing a mode puts how to draw it in the readout under
the image. The left button draws what is chosen:

- **Look**: drag to pan; click a region to choose it (yellow), Delete or
  Backspace removes it.
- **Rectangle**: drag corner to corner. **Circle**: drag from its centre to
  its edge. **Polygon**: click each vertex, a double-click or Return closing
  it, Escape abandoning it. Shift-drag pans while drawing.

**Undo** (Ctrl-Z, Cmd-Z on a Mac) puts the sweep's regions back as they were
before the last change, a step at a time, each sweep its own; **Clear**
removes the sweep's; **Same as previous** copies those of the sweep shown
before, for sweeps sharing their shadows. **Save** writes `masked.rflx` beside
the file shown, with every sweep's regions, through `mxi untrusted`, and keeps
them in `mxi_mask.json`; the file shown is left as it was. Find spots then
reads `masked.rflx`. Closing the viewer with regions not saved asks first. The
regions a file holds already are shown, to change or add to.

Each pixel shown is the maximum of the detector pixels it stands for, so that
a spot one pixel wide shows at any zoom; the scale is a whole number of
pixels either way, so that the picture and its boxes agree pixel for pixel.
On a frame the size of an Eiger 16M's a view takes some 40 ms at the fit and
under 10 zoomed in (measured on a synthetic frame); a change of contrast or
colours re-colours what was reduced.

## How it works

The package, `python/src/mxi_ui`, in the wheel and beside `mxi` in the
release archives: `steps.py` and `model.py` the steps and their forms'
options, and the command a form builds; `state.py` the steps a directory has
done; `runner.py` a command in the background; `results.py` a step's facts,
tables and plots from its file's summary; `render.py` the viewer's
reduction, scale and geometry; `regions.py` its untrusted regions; `notes.py`
each step's notes; `deps.py` the check for what is needed;
`window.py` and `viewer.py` the windows; `gestures.py` a wheel's and a
trackpad's scrolling; `tooltip.py` the tooltips; `locate.py` finding `mxi`;
`app.py` the command, `mxi-ui`. Only the windows and what they need of Tk
-- `window.py`, `viewer.py`, `tooltip.py`, `gestures.py`, and `app.py` when
it opens one -- import tkinter, so that everything else imports, and is
tested, where there is no display. It finds mxi where the `MXI` environment
variable says, else beside itself, as a release archive lays it out, else on
the PATH. It reads images and files
through `mxi_tools`, as `mxi-view` does.

## Not yet

- The resolution under the cursor from a multi-panel detector's first panel
  only.
- Moving or reshaping an untrusted region, as napari could: a region is
  deleted and drawn again (`docs/outstanding.md`, 85).

## The spots in Kabsch space: mxi-kabsch

```

mxi grid refined.rflx --points points.h5   # the indexed spots' pixels as points

mxi-kabsch points.h5

```

Graeme (29 November): what may be needed more than anything for the mosaicity
problems is to look at the strong spots in Kabsch's frame, slices through e1, e2
and e3, many scaled profiles summed. mxi grid --points writes each chosen spot's
pixels -- those used in refinement, or in an integrated table every reflection
with a prediction -- in its reflection's frame, by integration's own transform
(kabsch_points, profile_grid.hh): eps1 and eps2 at each pixel's centre, its
image's eps3 range, its counts less background, its mask; with each spot's
resolution, zeta, tan theta, strength and centroid in the frame, and sigma_D and
sigma_M. A strong table's spots carry their background only if found with mxi
find --subtract-background; an integrated table's saved shoeboxes hold the whole
box, foreground and background, uncut by the threshold. --max-spots samples them
(20000), --subdivisions splits each pixel (1).

mxi-kabsch sums the chosen spots into a cube, eps1 and eps2 binned at each point
and eps3 spread over its image's range by overlap, as integration's reference
profiles are built, and draws three orthogonal views -- sums along the axis left
out, or the central plane -- and a profile along each axis with the single
Gaussian's over it, each spot's convolved with its image's width as the data are
and summed over the spots chosen. Raw in degrees, or scaled by sigma_D and
sigma_M, where every spot should look the same if the model is right; eps3, or
the rotation angle itself, eps3 / zeta, where a width fixed in rotation angle
would show the same at every zeta; about each spot's prediction or its own
centroid; each spot to one or by its counts; foreground only, or the background
too; linear or log, the log what shows the tails. The spots chosen by
resolution, crossing time 1/|zeta| and strength, each a pair of sliders on its
quantiles; or one spot at a time.

On insulin's thresholded spot-finding pixels the summed profiles lie well inside
the single Gaussian's -- 0.018 degrees on the detector against sigma_D's 0.027,
0.069 in eps3 against 0.131 for the sigma_M mxi grid estimates (the basic
estimator, strength-weighted) -- and on a log scale the e1-e3 view shows a
cross, the e3 profile shoulders.

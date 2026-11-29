# Integration

`mxi integrate` integrates rotation data by summation and by profile fitting,
and writes a reflection table that DIALS reads -- `dials.scale`,
`dials.export` and `dials.image_viewer` take it as they take their own, as the
DIALS pair: written by `-o integrated.refl --output-expt integrated.expt`, or
from `integrated.rflx`, what it writes otherwise (`docs/rflx.md`), by
`mxi convert integrated.rflx`.

This is the reference: what it does, how to run it, what it writes, the
conventions it follows, and what is still open. **Why** it is the way it is --
the measurements behind each choice and the mistakes made on the way -- is in
`docs/integration_history.md`, a notebook kept as the work happened.

**Several sweeps.** Given an experiment list of several, `mxi integrate`
integrates each sweep alone -- a whole run on a list of that one, its
reflections chosen by `id` with their shoeboxes -- and joins the tables, each row
its sweep's `id` and its image set's `imageset_id` in the joined list, as
dials.integrate writes them and dials.image_viewer reads them, and the
experiment lists, each sweep with its own profile model; a crystal they shared is
written once. Every option applies to each sweep, `--postrefine` included:
`--save-shoeboxes` keeps every sweep's shoeboxes, decoded and encoded again as
one column in the joined table, and `--save-profiles F` writes each sweep's
reference profiles to a file of its own, its index before F's extension --
profiles.txt as profiles_0.txt, profiles_1.txt (`docs/multi-sweep.md`).

## How well it works

Measured, each against the thing that can actually judge it:

* **Against DIALS, through scaling.** On 1800 images of insulin, after the
  fitted-variance fix, `dials.scale` gave Rmerge 0.038 and Rpim 0.009 on this
  output and 0.038 and 0.009 on DIALS'. With the module-gap flags corrected,
  the merging statistics on a 3600 image Eiger 16M run are close to DIALS'.
* **Against the data's own symmetry.** A reflection crossing a module gap is
  judged by its clean symmetry equivalents, which involves no other program.
  Where a tenth to a third of a reflection is lost, this output comes to 0.967
  and DIALS' to 0.777, each relative to clean reflections judged the same way
  (1800 insulin, matched inputs, unscaled).
* **Against physics.** Every prediction lies on the Ewald sphere under the
  crystal model at its own predicted position; position uncertainties give a
  pull of one on spots planted at known positions. Both are tests.

Speed, on a 3600 image Eiger 16M sweep, 1.08 million reflections, 16 threads
(the maintainer's machine):

    phase                    before    now
    reading frames           19.6 s   11.0 s
    profile fitting          35.8 s   12.2 s
    total                    67.7 s   36.9 s

## Running it

    mxi integrate refined.rflx                                    # integrated.rflx
    mxi integrate refined.expt refined.refl -o integrated.refl    # the DIALS pair

`refined.expt` is a refined experiment, scan-static or scan-varying.
`refined.refl` is optional: given, the profile model is estimated from its
indexed spots; otherwise it is read from the `.expt`'s profile block. It has to
be INDEXED reflections -- the estimate needs each spot's predicted diffracted
beam -- so the spot finder's `strong.refl` will not do, and says so. The images
are found from the `.expt`'s imageset template, or named with `--images`.

Every run writes `integrated.rflx` -- or the pair, `integrated.refl` and
`integrated.expt`, when `-o` names a `.refl` or `--output-expt` is given -- the
reflections and the models integrated with, and the profile model used as DIALS' `gaussian_rs`
block -- what `mxi symmetry` and anything after it read. Integrating again from
that `.expt` alone takes the profile model from its block, and reproduces the
first integration byte for byte.

`mxi integrate --help` is the authority on options and defaults. By purpose:

| purpose | options |
| --- | --- |
| what to integrate | `--d-min`, `--d-max` (a low resolution limit), `--first-image`, `--last-image`, `--min-zeta` (0.05) |
| the profile model | `--sigma-b`, `--sigma-m`, `--n-sigma` (3), `--box-scale` (2), `--gain` (1) |
| reference profiles | `--scan-blocks` (one per 10 degrees), `--regions` (3), `--reference-signal` (10), `--grid-points` (6; 4 before, `docs/outstanding.md` item 2), `--subdivisions` (5) |
| profile fitting | `--least-measured` (0.6), `--summation-only`, `--two-pass`, `-g`/`--gpu` (single precision on the device, `docs/gpu.md`), `--gpu-emulate` |
| speed and memory | `-j`/`--threads` (0, every core this job may use, as every command), `--window` (64), `--max-boxes` (6000 a thread, at least 20000) |
| output | `-o`, `--save-shoeboxes`, `--save-profiles`, `--save-background-parameters`, `--timing` |

Choosing a few of them:

* **`--scan-blocks`** divides the integrated range, not the whole scan, into
  blocks of their own reference profiles. One block per 100 images or so
  follows a crystal that changes. Too many and a block holds too few strong
  spots and borrows the detector average; the run reports how many did.
* **`--min-zeta`** leaves out reflections close to the rotation axis. Their
  extent in phi goes as 1/|zeta| and the smallest are forty images deep; below
  |zeta| of 0.3 summation agrees with DIALS far worse than above it.
* **`--window`** is frames read per chunk. It bounds memory, not re-reading:
  a frame is read once a pass whatever it is. Reading speed is flat from 32 to
  256; the default keeps the open boxes few.
* **`--postrefine`** integrates, refines against the centres integration
  measured -- scan-static, then scan-varying with the detector held -- and
  integrates again with the refined models, which are then what `--output-expt`
  holds. It uses only reflections that were summed and have a
  centre of mass: an undetected one's observed position is its prediction, and
  a residual of exactly zero pulls the refinement back to where it began.
  `--postrefine-points` sets the scan-varying control points; the default is
  one per 10 degrees, at least five, as `mxi refine --scan-varying` with no
  number (36 degrees and two more before 30 September 2026). It removes the
  z offset described under open questions, at the cost of integrating twice.
* **`--save-shoeboxes`** keeps pixels and masks, about 31 kB a reflection. A
  msgpack binary cannot exceed 4 GB and the writer refuses rather than wrap; a
  slice with `--first-image` and `--last-image` keeps it under.

## How it works

1. **The profile model.** sigma_b and sigma_m, from the command line, else the
   strong spots, else the `.expt`, in that order. From the strong spots, each
   pixel's count less the background its shoebox records, as Kabsch section 3.1
   step (v) says and DIALS does not: on a table from `dials.find_spots`, or
   `mxi find` by default, that background is zero and nothing changes; under
   `mxi find --subtract-background` it is the threshold's local mean, and the
   widths are the spots', not the spots' and their background's. On the 300
   image insulin sweep it took sigma_b from 0.0273 to 0.0270 degrees and left
   sigma_m at 0.1286 -- so background in the spots is not why sigma_m is wider
   than DIALS's.
2. **Prediction.** Every reflection's crossings of the Ewald sphere, once per
   turn on a sweep of more than one, with a scan-varying crystal looked up at
   each reflection's own position in the scan.
3. **Boxes.** A shoebox around each prediction: foreground within `--n-sigma`
   in Kabsch's (eps1, eps2, eps3) frame, the box `--box-scale` times wider for
   the background.
4. **The first pass.** The scan is read in chunks. A box opens with the chunk
   its first frame is in and closes when its last frame is filled, so each
   frame is read once. On closing: a robust Poisson GLM background (Parkhurst
   et al. 2016), summation with Leslie's variance (1999, equation 11), the
   centroid, and -- for strong, nearly whole reflections -- a contribution to
   the reference profile of its detector region and scan block.
   A cell with too few spots borrows its own scan block's average across the
   detector: the profile drifts along the scan, and a block's average is known
   once its reflections have been seen. (It borrowed the whole scan's until
   29 September 2026. On the 300 image sweep with 5 x 5 regions and ten blocks,
   28 of 250 cells borrow; 21 of 21031 fitted intensities moved by more than 0.1
   sigma, none by more than 0.31, and the merging statistics not at all.)
   The scan is divided into one block per 10 degrees of the range integrated
   unless `--scan-blocks` says otherwise: a block should be a fixed angle, since
   that is what the profile drifts over, and in a single pass its length is how
   long a shoebox waits to be fitted. (Five blocks whatever the scan until 29
   September 2026. On the 300 image sweep, 30 degrees, three blocks against five:
   the same Rmeas 0.041 and CC half 0.987, the lowest shell's CC half 0.977
   against 0.979, and the error model 1.009 and 0.0244 against 1.017 and 0.0236.)
5. **Fitting, in the same pass.** A box is held until the scan blocks its
   profile is interpolated from are final, then fitted by weighted least
   squares against its own pixels, with the reference profile interpolated
   between the neighbouring cells and carried onto the pixels, and let go. The variance is
   the fit's plus the background term of Leslie's equation 34, the background
   estimate's error carried through the fit's own weights (below, "The fitted
   variance").
6. **Writing.** One row per prediction.

**Both transforms share one geometry.** Learning carries counts onto the
grid (`transform_shoebox`) and fitting carries the profile back onto the
pixels (`profile_on_pixels`), and both get it from `pixel_cells` and
`plane_weights`: eps1 and eps2 at the pixel corners, interpolated, with any
subdivision near a cell boundary computed exactly, so the cells are the ones
a direct computation gives. The direct versions are kept as
`transform_shoebox_direct` and `profile_on_pixels_direct`, and the tests hold
the fast ones to them.

**The output does not depend on the thread count.** Every parallel reduction
adds in an order fixed by the data, not by the scheduler: profile learning sums
sixteen fixed blocks of reflections, each in index order, and adds them in block
order. One thread and eight give the same bytes, and a test holds it.

Profile fitting is on the pixels, not the grid, because the grid has more
points than a shoebox has pixels and one pixel reaches several of them, so
treating grid points as independent overstates the information. That and a
missing background term together had the fitted variance at 0.43 of DIALS' at
high resolution, and scaling saw it before any comparison did.

A reflection crossing a module gap is fitted to the pixels it has, and its
intensity is the fitted scale times the WHOLE profile, not the visible part --
which is what lets a fitted intensity recover what the gap took.

## The foreground, and sigma_m (1.3.3)

Since 1.3.3 the foreground is DIALS's, and so is the estimate of sigma_m: both
found by comparing with dxi's reimplementation of DIALS, which reproduces DIALS
exactly (22 November).

**The foreground.** DIALS marks a pixel foreground when the nearest of its four
corners lies within the circle of radius n sigma_D in the Kabsch coordinates
eps1, eps2, and marks it so on every image of the box -- the box alone limits it
in rotation (gaussian_rs's MaskCalculator3D). mxi had judged each pixel at its
centre, each of eps1, eps2 and eps3 within n sigma (`--foreground box`, Kabsch's
section 3.1), which left out the box's first and last images where their centres
fell outside n sigma_M. Given DIALS's own refined model and profile model of the
30 degree ins10_1, mxi's foreground was 0.81 to 0.85 of DIALS's in pixels; its
summation 1 to 3.4 per cent low; its background 0.2 to 1 per cent high (the
tails counted as background); and its profile fitting 6 to 8 per cent high from
2 A out. With DIALS's rule (`--foreground dials`, the default): the foreground
DIALS's for 99.5 per cent of reflections, summation correlation 1.0000 and
median difference 0.05 per cent, the background within 0.2 per cent, profile
fitting within 1 per cent in every shell. The price: a larger foreground carries
more background noise, I/sigma some 5 per cent lower on the full sweep; profile
fitting, weighting the outer pixels down, loses least.

**sigma_m.** mxi's default estimator had been the basic one, each image of a
reflection counted once, believed to be DIALS's; DIALS's is the extended one,
each image weighted by its counts (`--sigma-m-estimator extended`, the default).
On the 30 degree ins10_1: extended 0.0835 degrees, DIALS 0.0886, basic 0.1286.
Changed alone it had merged worse (outstanding 3) -- the box foreground had been
compensating for the wider sigma_m; changed together, the full sweep's merging
is the same or a shade better.

The boxes are DIALS's too (`--box-scale`, 2 since 1.3.3, as DIALS's sigma_b
multiplier; 1.9 had been measured against one DIALS run and left them a pixel
narrower): given DIALS's own models of ins10_1, the boxes are DIALS's for 99.9
per cent of reflections and summation agrees with DIALS's to one part in ten
million, intensities and sigmas alike.

Still different, deliberately: profile fitting's sigma, DIALS's some 20 per cent
larger in every shell. DIALS reports no variance of the fit: when its weighted
least squares converges it gives V = |I| + |sum of the background|, what a
summation over the profile's region would have (ProfileFitter, as dxi reproduces
it) -- never less than the fit's own, since fitting beats summation by weighting
the tails down. mxi reports the fit's variance from the weights it used ("The
fitted variance", below), calibrated against the scatter of equivalents. DIALS's
error model takes up the difference: a = 0.46 on the 30 degree ins10_1, its
sigmas halved to match the data. The intensities agree, to 0.7 per cent.
`--foreground box`, `--sigma-m-estimator basic` and `--box-scale 1.9` give
1.3.2's behaviour.

## Why a reflection is not profile fitted

Scaling takes only profile-fitted observations, so a reflection the fit loses is
lost to the merged data. After its summary the integrator says how many were
lost and why, and writes each reflection's reason to the table as
`profile.failure`, 0 if it was fitted (DIALS ignores the column):

| code | reason |
| --- | --- |
| 1 | the box rejected before fitting |
| 2 | no reference profile for its place and scan block |
| 3 | the profile not carried onto its pixels |
| 4 | the profile zero over the whole foreground: off its box |
| 5 | none of the foreground measured: wholly in a gap, say |
| 6 | under `--least-measured` of the profile measured |
| 7 | the least squares had no solution |
| 8 | the device's fit failed; a run without `--gpu` says which |

`mxeq failures integrated.refl` counts them and bins the failures by position in
the scan, |zeta|, the box's depth and width, place on the detector, resolution
and summed I/sigma, so that a cause shows as the variable whose bins differ. On
the 300 image insulin sweep, 1011 of 21031: 728 wholly in a gap and 283 under
0.60 measured -- the same with `--gpu-emulate`, on the device's batching path,
and with sigma_m or sigma_b forced small.

## The detector's markers

A detector marks two kinds of pixel with the largest values of its width, and
neither is a count: max() - 1 a bad pixel, max() a tile join, the gap between
modules -- 0xfffe and 0xffff in 16 bits, 0xfffffffe and 0xffffffff in 32. The
spot finder has always masked both, on the CPU and the GPU. The integrator took
only max() for a marker until 2 October 2026, so a bad pixel was filled into a
shoebox as a count of 65534: in a reflection's foreground, that much added to
its intensity; in its background, left to the robust fit. Now both are markers
(`src/fill_row.hh`): the voxel left at 0 and its validity cleared, as a tile
join's always was. Data with no bad pixels -- the insulin sweeps here -- integrate
byte for byte as before; data with them integrate differently, and rightly.

## Chunks on dense data, and filling shoeboxes

A chunk's frames are read in parallel, a frame a thread, and a chunk ends where
opening its boxes stops: so `--max-boxes` sets how many threads have a frame to
read. A fixed 20000 cut ferritin's 64 frame chunks to some 11 frames -- 6.2
million reflections over 3600 frames, 1725 opening a frame -- and on 32 threads
reading was a third busy. The default is now 6000 a thread, at least 20000:
192000 on 32 threads, measured there at 200000 to take the integration from
112.0 s to 102.2, threads 90 per cent busy, 2.2 GB more held.

With every thread busy each did its work at half the speed -- 16 cores of two
threads each -- and filling the shoeboxes, two thirds of reading's work, was a
pixel at a time with a branch each. A row of a box is now converted in one loop
with no branch, which the compiler makes SIMD, checked for the detector's markers
by an OR across it, and gone over again only where it has one: on one thread
here 1.41 s to 0.355, the same bytes.

**Not zeroing a box when it opens: tried, reverted, and done after all.** Every
voxel was set to 0 at opening and then overwritten by the fill. Leaving them
unset -- zeroing only slices no frame fills -- was tried and changed nothing on
the 32 thread machine (opening 15.05 s against 15.09), and was slower on a
MacBook. But `build_shoebox` zeroed the values too, before integration did, so
that attempt left every box still zeroed once. On 13 November both went --
`build_shoebox(..., zero_pixels = false)`, the values a `Voxels`, whose resize
does not clear -- and on Graeme's Ryzen 9950X, ferritin's opening fell from 17.0
s to 12.6, the planted series' every column the same. On the M4 Max, ferritin's
opening went from 9.06 s to 8.20 and integration from 48.6 s to 47.8 (13
November): the MacBook's slowdown of the first attempt was not this.

**A frame that cannot be read stops integration.** With the values not zeroed, a
box spanning a frame the file has no data for -- an unallocated chunk, a frame
the detector's writer never received -- would hold whatever its memory held. It
had been integrated around, its slice zero and the reflection low, with a
warning at the end; now `mxi integrate` stops at the first, naming the image and
the file. Graeme has never seen an NXmx file with one, over a great deal of
data, and would rather it said so (13 November). Spot finding still finds spots
around one.

**A frame's buffers are kept.** Each worker keeps its compressed frame and its
decompressed pixels for the run, as `series::Frame` was made for and spot
finding does: a new 36 or 72 MB buffer a frame, past what glibc's malloc keeps,
had been a new mapping from the kernel each time, faulted in a page at a time --
38 million page faults on ferritin on the Ryzen, 7 million now, reading frames
31 s to 24.

**Chunking moves the last bits of the profile fit.** The reference profiles are
sums over boxes in the order they close, which follows where chunks end: with
`--max-boxes 1000` against the default on the 300 image sweep, `intensity.prf`
differs by at most 2.5e-13 relative, the summation not at all. So the new
default changes dense data's profile-fitted intensities at that level, where
the cap binds; on the 300 image sweep it does not bind, and nothing changes.

## One pass over the images

Each frame is read once. A reflection's profile is interpolated from the cells
around it, trilinearly between cell centres, so it needs the scan block whose
centre is at or before it and the next; and a block is complete once every box
learning into it has closed, which is known before a frame is read, from the
predicted boxes. So after each chunk the blocks whose boxes have all closed are
finalised, in order, against the rule `finalise_reference` applies to the whole
scan -- a sparse cell takes its block's own average -- and every held box whose
blocks are final is fitted and dropped. A box is held without its background
array, which the fit restores from the GLM's mean as the second pass did: 5
bytes a voxel. A box learned from keeps the cells its transform computed -- where each
pixel's subdivisions fall in the grid -- and its fit uses them rather than
computing them again.

The answer is the two passes' own, byte for byte. The profiles are learned in
the same chunks and the same order, a finished cell only has zeroes added to it
afterwards, and the first pass never changes a box's pixels or mask -- only its
background, to the same constant -- so a held box is the one the second pass
would rebuild. On the 300 image sweep: identical with the defaults, with 5 x 5
regions and ten blocks and 28 cells borrowing, with one block holding every box
to the end, with shoeboxes saved, and on one thread and four; 300 frames read
where two passes read 600. On a smaller data set on a MacBook, the same SHA-1
both ways and 7.0 s against 8.1. `--two-pass` reads twice, to compare against, and
`python/tests/test_single_pass.py` holds the two to the same bytes. If a reflection ever
learned into a block already final the program stops rather than give a
different answer.

`--timing` reports the most shoeboxes held and their memory: 14060 and 0.32 GB on
the 300 image sweep, most of it, since three 100 image blocks and boxes up to
148 images deep keep nearly everything waiting. On the 360 degree 16M sweep, on a
MacBook with 16 threads: at most 79584 boxes and 2.66 GB, where an estimate from
the 300 image sweep had said 49000 and 1.1 -- boxes wait longer than the estimate
allowed. Integration there took 19.4 s against two passes' 28.4, and decompressing
41 thread-seconds against 80.

**One pass or two, by memory (1.3.3 onwards, 22 November).** A single pass holds
each closed box until the block after its own is complete, and on crowded data
that is most of its memory: Graeme's 900 images of a cell with c 200 A, sigma_m
0.17 degrees on 0.2 degree images, took a footprint of 21.1 GB in one pass and
7.2 GB in two (`/usr/bin/time -l`, peak memory footprint), in the same 29 s on
an M4 Max -- too much for a 16 GB laptop. So before an image is read the single
pass's holding is predicted from the boxes: walking the images, a box open a
chunk at a time (9 bytes a voxel: pixels, background, mask), then held (5) until
the block after its own completes; the largest total, its footprint taken as
twice that, as measured (the allocator cannot give back what the churn of boxes
leaves scattered). Over the budget -- `--max-memory` GB, else three-quarters of
the machine's memory, or a container's or job's limit if smaller (half until 24
November: 9uoa, proteindiffraction.org/project/9uoa, peaked at 32 GB where 46
was predicted, 1.6 times its boxes against escoa_17938's 2.1) -- two passes are
taken, and said; `--one-pass` insists. The two passes so chosen are
`--two-pass`'s own, column for column; with `--gpu` they fit on the CPU, as
`--two-pass` does. `--timing` gives the prediction beside what was held: on the
30 degree insulin set one pass 0.40 GB predicted against 0.34 held, two 0.16
against 0.16.

## Near the rotation axis: --min-zeta

A reflection's extent in phi goes as 1/|zeta|, so those nearest the rotation
axis are the deepest boxes, the most images read, and the worst measured.
`--min-zeta Z` (0.05, as DIALS) refuses them before a box is made -- no
shoebox in flight, no reading, no part in the profile model, whose estimate
of sigma_m and sigma_b uses the same cut (since 21 October; it had a fixed
0.05). The report says how many: "zeta below the cut, |zeta| below Z".

Against a refined structure (`mxeq truth`, Graeme's four-sweep small
molecule): the tenth of observations nearest the axis held 6.7 per cent beyond
5 sigma, against about 1 elsewhere. Leaving out |zeta| below 0.2 would remove
134 observations of 12259 and a fifth of the outliers beyond 5 sigma; below
0.3, 315 and a quarter -- no unique reflection lost either way, each measured
away from the axis in another sweep. Predicted from the scaled data; integrated
with the cut, the profile model is spared them as well.

Integrated with `--min-zeta 0.2` (Graeme, 21 October), it did as predicted:
the 134 observations below the cut gone, 42 of the outliers beyond 5 sigma
with them; every other observation's intensity the same (ratio 1.0000, 90 per
cent within 0.6 per cent). And the error model refitted without the near-axis
outliers, a 1.94 to 1.66, b 0.016 to 0.019: sigmas 12 per cent smaller, their
calibration against Fc^2 better (robust variance of z 0.81 to 1.01, the
weakest bins from 0.5 to 0.7) -- so 33 observations near 5 sigma crossed it,
their intensities unchanged. Counted in sigmas, outliers are a moving measure
when the sigmas move; against the first run's, 228 became 186. The default
stays DIALS's 0.05: with one sweep, a reflection left out near the axis is
not measured elsewhere, and completeness would pay; with several, 0.2.

## Several lattices, and neighbours masked

**Neighbours.** Each reflection's shoebox has the voxels inside any other
reflection's foreground marked Overlapped -- under that reflection's own
experiment and profile model, so another lattice's spots are masked as they
are -- left out of its background, kept in its foreground and flagged
`overlapped_bg` or `overlapped_fg` (bits 11 and 12, as DIALS's); a reflection
whose foreground is overlapped is not learned from. DIALS's 3d_threaded
integrator does this; its default, 3d, finds the overlaps and masks nothing.
On a single well-separated lattice nothing overlaps and nothing changes; on
two crystals of insulin, a sixth of each lattice's boxes meet another.
`--no-mask-neighbours` leaves them in. Which boxes meet: a hash of tiles of 32 pixels and 16
images, looked up on every thread. Keyed on the panel's pixels alone, a tile
held every reflection that fell there through the whole scan: on a ten-turn
scan of 2.5 million boxes the search took 178 s on one thread, a couple of
minutes before Graeme's 7.4 million began integrating; now 4 s on two.

**Lattices.** The experiments of one sweep -- on one image set and one scan --
are integrated in one pass over its images, each lattice with its own profile
model, estimated from its own spots, its own profile grid and reference
profiles, finalised apart, so that one lattice never borrows another's
average. Each experiment's profile model is written as its own profile block.
The same, row for row, as a run a lattice (`--each-alone`), but for the row
numbers and rounding in the fitted values. Several sweeps are integrated a run
a sweep, each its lattices in one pass and its own crystal-less experiment
carried, the runs joined in the list's order; postrefinement and
`--each-alone` a run an experiment. `docs/multi-lattice.md`.

**Overlaps fitted together** (the default since 6 November, Graeme;
`--no-fit-overlaps` fits each alone). A
reflection whose foreground another's overlaps, fitted alone, counts its
neighbour's photons in that overlap as its own. With `--fit-overlaps`, each
group of reflections whose foregrounds share a voxel -- of one lattice or
several, each under its own models, found among the neighbours above
(`foregrounds_meet`) and joined through every pair -- is fitted together on
its pixels (`fit_together`, src/reference.hh): the union of their measured
foregrounds as the background plus each reflection's scale times its own
lattice's profile, carried onto the pixels wherever its box reaches, by the
same weighted least squares as one alone -- the same start, weights, three
rounds and sandwich variance, a K by K solve where one alone divides, so that
one reflection fitted so is fitted exactly as alone (tested to 1e-9). A voxel
in several boxes takes the mean of their backgrounds, each box's background
error carried into every member's intensity through the voxels it reaches;
each member's intensity is its scale times its profile over its own whole
foreground, as alone. Where the profiles cannot be told apart, the members
keep their fits alone. Each member's SUMMED intensity is corrected too: the
neighbours' fitted counts inside its measured foreground taken off, and its
variance given what that adds -- the shares' own variance, less twice their
covariance with the counts summed, the shares fitted from the same pixels --
never below its variance with no signal: scaling may take the summed
intensities, and they held the neighbours' photons as the fits alone did.

On boxes made for it (tests/test_fit_together.cc): a weak spot beside one
eight times as strong, their 3-sigma foregrounds overlapping, 400 trials --
fitted alone 3198 where the same spot with no neighbour fits to 975.2;
together, 975.7, its deviations over sigma mean -0.01 and variance 0.92.
Summed, the same spot alone holds 4531; corrected, 974.9 against 975.6, its
deviations over sigma mean -0.02 and variance 1.03.

On Graeme's two crystals of insulin, ins2_27, merged at a multiplicity of 81:
some 1100 measurements had overlapped foregrounds. Fitted alone, they lay
+0.92 sigma from the mean of their equivalents, rms 3.79, 17.4 per cent
beyond 3 sigma -- and none was rejected as an outlier; fitted together,
+0.07 sigma, rms 1.06, 1.4 per cent. Under 0.1 per cent of the measurements,
each moving its reflection's merged mean by about a hundredth of a sigma at
that multiplicity: the merging statistics did not move. They will where
overlaps are many and multiplicity low.

In the run, the groups are found before any image is read; each member's box
is kept as it is fitted alone, and when a group's last is in, the group is
fitted together; the results are written over the fits alone once every fit
is in -- the device's arrive when their batch is collected -- a failure alone
uncounted where together it was fitted. Summation is untouched, and every
reflection outside a group is the same, byte for byte, as without the option
(python/tests/test_fit_overlaps.py, on the CPU and through the device's
batches). The one pass only, with neighbours masked: with `--two-pass`,
`--summation-only` or `--no-mask-neighbours`, each alone, said only where
`--fit-overlaps` was asked for by name. Each reflection fitted so is marked in
the column `profile.fitted_together`, and their number is in the summary,
`fitted_together`.

## What it writes

Every column DIALS' own `integrated.refl` has that this computes:
`miller_index`, `entering`, `panel`, `id`, `imageset_id`, `partial_id`, `bbox`,
`flags`, `d`, `s1`, `zeta`, `lp`, `qe`, `partiality`,
`intensity.sum.value/variance`, `intensity.prf.value/variance`,
`profile.correlation`, `background.mean`, `background.sum.value/variance`,
`num_pixels.foreground/background/background_used/valid`, `xyzcal.px/mm`,
`xyzobs.px.value/variance` and `xyzobs.mm.value/variance`. `lp`, `qe`, `d` and
`partiality` were each checked against DIALS' values for the same reflections.

Columns of this package's own:

* **`intensity.sum.variance_background`** and
  **`intensity.prf.variance_background`** -- each variance with no signal: the
  background's counts and its estimate's term; the fit's with weights b
  alone. Scaling builds each observation's variance on them and the model's
  intensity ("The fitted variance"; `docs/scaling.md`, "Variances from the
  model").

* **`xyzres.px.value`** and **`.variance`** -- the observed centre of mass less
  the prediction, in fast pixels, slow pixels and images. Both ends are in the
  frame the images are in, parallax included, so it is a plain difference. The
  centre is the UNCLIPPED one, which is not the centre `xyzobs.px` holds; its
  uncertainty is the one checked against spots at known positions. NaN where
  the reflection was not detected at three sigma, or its centre fell outside
  its own box. See the open questions for what it cannot tell you in z.
* **`profile.measured`** -- the fraction of the reflection's profile the
  detector recorded; one unless it crosses a masked pixel.
* **`profile.fitted_together`** -- 1 where the profile-fitted intensity is
  from a fit together with the reflections its foreground overlaps, and the
  summed intensity corrected for them (above); absent with
  `--no-fit-overlaps`.
* **`profile.failure`** -- why it was not profile fitted, 0 if it was; the codes
  are under "Why a reflection is not profile fitted".
* **`background.dispersion`** and **`background.dispersion_trimmed`**, with
  **`num_pixels.background_trimmed`**, under `--save-background-parameters`
  only, so that by default the table is what it was -- the background pixels'
  sample variance over their sample mean: about 1 on a flat background, Poisson
  on a photon counter, far more on a ramp such as a backstop shadow's edge. Over
  every valid background pixel, and trimmed of those beyond five Poisson
  standard deviations of the robust mean (a neighbour's spot, a hot pixel), with
  how many that leaves. NaN where it cannot be said. Measured; nothing is
  decided by it yet (`docs/backstop.md`).

### Flags

Named and numbered as in DIALS' Flags enum,
`dials/array_family/reflection_table.h`:

| flag | bit | set when |
| --- | --- | --- |
| `predicted` | 0 | always |
| `integrated_sum` | 8 | summation succeeded AND the foreground reached no masked pixel |
| `integrated_prf` | 9 | profile fitting succeeded and `profile.measured` is at least `--least-measured` |
| `foreground_includes_bad_pixels` | 14 | the foreground reached a masked pixel |
| `background_includes_bad_pixels` | 15 | the background did |
| `failed_during_summation` | 19 | with bit 14: the sum is missing part of the reflection |

A reflection whose foreground crosses a module gap is not flagged as summed,
because its sum is not its intensity. That is DIALS' convention, and it
matters: `dials.scale`'s default intensity needs `integrated_sum` and
`integrated_prf` together, so these reflections are left out of scaling. To
use their recovered profile-fitted intensities, run
`dials.scale intensity_choice=profile`.

### Saved shoeboxes

In DIALS' mask convention: `valid` 1, `background` 2, `foreground` 4, and a
voxel with no measurement is zero. Internally a bad pixel keeps its region bit
and loses only `valid`, which is what the fit needs to know a part is missing;
it is translated on writing, because DIALS never sets a region bit on an
invalid voxel and rejects a table that does.

## What it prints

Standard output is for results; warnings and errors go to standard error, and
both go to `mxi_integrate.log` in the working directory, in order. A run says
what profile model it used and where the images came from, how many
reflections it predicted and why any were not integrated, and how many
reference profiles it learned; then two tables, modelled on the summaries
`dials.integrate` prints and limited to what is measured here:

* **against resolution**, in shells of equal volume in reciprocal space:
  counts fully and partially recorded, summed and fitted; mean background;
  mean I/sigma by summation and by profile fitting; mean profile correlation;
  and RMSD XY;
* **overall, lowest shell and highest**: the same, with the counts whose
  foreground or background reached a masked pixel, and the Pearson and
  Spearman correlations between the summed and fitted intensities.

There are no overload or ice-ring columns, because nothing here detects either.
Thread counts, chunking and frames read are under `--timing`, with the phases.

Two numbers are defined so as to be read beside DIALS', and one is not:

* **RMSD XY** is the observed centre, `xyzobs.px`, against the prediction, over
  reflections integrated by summation and detected. On a 300 image insulin
  sweep it is 0.267 pixels where DIALS gives about 0.25. It is not built from
  `xyzres.px`, the unclipped centre, which is honest about its noise and so twice
  as scattered for weak spots -- 0.544 on the same data. That is the one to
  judge predicted positions by, and the wrong one to set beside DIALS'.
* **Partially recorded** counts reflections whose partiality is below 0.99. It is
  not DIALS' count, which is several times larger: DIALS splits a reflection
  crossing one of its job boundaries into separate partial rows, and counts
  reflections running off the ends of the scan.

With `--timing`, memory by what holds it (22 November, after a crowded 900
images -- c 200 A, sigma_m 0.17 degrees on 0.2 degree images -- peaked at 25 GB,
a third of it accounted for): the boxes open, the boxes held for fitting (a
single pass holds each until its reference profile is learned) and the boxes
held in overlap groups (until the group's last member is in), each at its
largest with how many, and the three together at their largest, beside the
process's peak; what is left is the images, the tables and what the allocator
keeps for reuse. A box counts its pixels, mask and background as allocated --
the held figure had left out the background. Sampled when a chunk's boxes have
opened and before each round of fitting. And the process at the sample with the
most resident memory: on macOS, the allocator's blocks in use, what it holds
free and the rest -- device buffers, which on unified memory are the process's
own, the program and mapped files; on Linux with mimalloc, what it has
committed, not all of it touched. A peak well above every sample came between
them, a moment's copies. (Graeme's crowded 900 images: 25 GB in one pass on the
GPU, the boxes 10 of it; 8.7 GB with --two-pass, at the same 29 s.)

## Time on long scans (14 October)

Graeme's 36000 images, 7.4 million reflections: 238.5 s on 32 Linux threads,
124.6 s on the M4 Max with Metal; learning profiles 112.2 s and 35.7, reading
frames 67.2 and 49.0, profile fitting 17.6 and 9.2. Two causes, both of the
scan's length and the threads' number, not of the work:

* **Learning profiles.** Each chunk of 64 frames learned into sixteen partial
  sets of profiles, one a block of threads, each a full copy of every cell,
  zeroed, then summed back: on 3600 degrees 9000 cells of 13^3, 2.5 GB copied
  563 times. Now the partial sets' cells are made as a reflection reaches one,
  and only those are summed back -- the same sums in the same order, the output
  the same to the bit. Insulin with 7500 cells (`--scan-blocks 300`): 4.7 s to
  2.0 and a peak of 1149 MB to 448, on one thread.
* **Reading frames.** Each chunk was read with H5Dread_chunk inside HDF5's
  global lock, so 32 threads queued behind one: 1000 thread-seconds of
  "fetching". Now the lock holds only the lookup (H5Dget_chunk_info_by_coord,
  the chunk's address, size and filter mask), and the bytes are read with
  pread on a descriptor of the reader's own, of the file the dataset is in --
  through an external link, often not the master -- from its user block's end.
  One descriptor a data file for the whole process, shared by every reader --
pread names its offset -- after a descriptor a reader, as first written, took
16 threads x 18 data files past macOS's 256 a process (Graeme). On one thread the two cost the same, warm (insulin 2.2 s direct, 2.6
  through HDF5); a 14.2 s to 2.8 once written here was a cold file cache;
  the frames, the spots and the integrated intensities the same to the bit.
  It is `read_chunk` in `src/nxmx_reader.cc`: H5Dread_chunk's arguments and
  result, the bytes read where HDF5 says they are, only on HDF5's default
  driver, H5Dread_chunk itself otherwise or with `MXI_READ_CHUNK=hdf5` in the
  environment; tests/test_read_chunk.py finds the same spots both ways.

**Opening shoeboxes.** Building a box and marking it with its neighbours'
foregrounds both run region_of, which took each face pixel through the
detector -- px_to_mm, parallax and all -- once for every box the pixel is in.
Now each panel's pixel centres in mm are a table, computed once a panel
geometry (pixel_mm_table, 16 bytes a pixel: about 70 MB for a 4M detector, 290
for a 16M), and epsilon_of's arithmetic from there one function both use: the
masks the same to the bit. The two crystals at 5 sigma: building 6.8 s to 5.3,
marking 0.75 to 0.54. Reusing a neighbour's foreground from its own box instead
of computing it again over where they meet, tried first, made ferritin's
opening slower, 10.3 s to 11.6 -- a serial gathering of millions of pairs a
chunk -- and was undone; `--timing` now splits opening into building and
marking (14 October).

**Background and summation** (15 October). `--timing` splits it: ferritin's
282 thread-seconds were the background fit 98 (a median of 5 iterations, 99 per
cent within 8) and the rest of integrate_shoebox 183 -- seven passes over each
box, the centroids each checking every pixel's mask again. Now the first pass
keeps the valid foreground's pixels, in the box's order, and the centroids go
over those alone; the foreground's counts are foreground_sum, the same pixels
in the same order. The same sums, every column the same; the rest of
integrate_shoebox 2.68 thread-seconds to 1.46 on insulin, 1.41 to 0.74 on the
two crystals.

Then the fit itself, and the copying for it: every background pixel copied out
as a double and read some five times, memory traffic on ferritin's
background-heavy boxes, where the passes' saving was only 183 thread-seconds
to 167. Now the background is a histogram of its counts (integers 0 to 4095) and
the fit and the dispersion go over the distinct values, each with how many
pixels hold it (glm_background_counted); any other value sends the box down the
pixel-by-pixel path. Not bit-identical: sums in another order, so the fit can
stop elsewhere within its tolerance -- the background mean to 1.1e-12, the
summed intensities to 1.8e-9 (near zero), the fitted intensities, flags and
integers unchanged. The two crystals: the fit 0.86 thread-seconds to 0.076, the
rest of integrate_shoebox 0.73 to 0.58.

And on a device's path the box's background array is no longer filled: the
device takes the background as one number, and integrate_shoebox wrote the
fitted mean into every voxel -- four bytes a voxel over tens of billions on
ferritin. IntegrateOptions::fill_background is off when fitting on a device
and not saving shoeboxes; learning, and a fit on the CPU, fill the array for
the boxes they read, by the option and not by the array's size (build_shoebox
makes it, of zeros: filled by its size, the first try left learning subtracting
nothing, and insulin's fitted intensities 12 per cent out -- caught by the
comparison with the build before). The same to the bit; on the emulated device
the rest of integrate_shoebox 0.56 thread-seconds, the CPU's path 1.46.

**A reader a worker, for the run's images** (15 October). Each frame reader
was a thread_local, kept for the thread's life. Integration's workers are new
threads each call, but the calling thread works in every call and lives
through every sweep of a run: it kept sweep 1's reader for sweeps 2, 3 and 4,
reading sweep 1's pixels where its frames existed and throwing where they did
not (Graeme, four sweeps: 'libc++abi: terminating'). Reproduced in /tmp/two: a
150-frame and a 300-frame master over insulin's data as two sweeps, the old
build 'frame 150 is outside every virtual mapping' in sweep 2. Now a reader a
worker for the run's images, made when first used; single-sweep integration
the same in every column. And an exception in a worker is carried back to the
calling thread and reported, not left to end the program unexplained.

**sigma_m, two estimators** (15 October). `--sigma-m-estimator basic` (the
default, as DIALS's) counts each image holding foreground once;
`extended` weights each by its counts, as DIALS's non-default estimator. On
insulin 0.1284 and 0.0835 degrees; the second is the rocking curve's width, but
the rotation profile's tails are heavy, and a box of 3 sigma at it loses 1.8
per cent of the counts: insulin merged worse with it (outstanding 63). sigma_b
is the total angle about s1, a per-axis width times root 2, as DIALS's: a
per-axis comparison finds 1.41 and should not suspect a bug.

## Conventions that caused bugs

Each of these was once wrong here. They are the ones to check first when
something disagrees.

* **Validity and region are separate bits.** A pixel is measured if and only
  if `mask & valid`. Testing `mask == 0` stopped meaning "not measured" the
  moment a bad pixel kept its region bit, and five places broke at once.
* **z is the array index,** image n at n - 1. A frame arrives numbered by its
  index in the file; `single_file_indices` in the `.expt` says which file index
  each scan image is.
* **A crystal's scan points are samples in a file and control points in a
  refinement.** A file holds A at the image boundaries, N + 1 for N images, and
  they are interpolated linearly, as DIALS does; a scan-varying refinement moves
  the control points of a spline and writes it back as N + 1 samples. Mixing
  the two once had predictions from any file re-smoothed, and a model refined
  twice written with five scan points for three hundred images.
* **An angle must be in the scan before the crystal is looked up at it.** The
  Ewald solver answers in whatever 2 pi interval its arithmetic lands in; a
  crystal looked up at -260 degrees on a scan from 0 to 180 is the crystal from
  the start of the scan.
* **Flags come from DIALS' source,** not from memory or from a table here:
  a guess once took bit 19 for an exclusion flag.
* **Fit on the pixels, not the grid,** and give the fitted variance its
  background term -- carried through the fit's weights, not as a sum carries
  it. That the fitted variance could not fall below about half the summed was
  wrong: equivalents' deviations say a weak reflection's is a quarter
  ("The fitted variance").

## The fitted variance

Judged by the deviations between equivalents -- one for sigma that are right
-- the weak reflections' fitted variance was too large, and so were their
sigma after scaling, in mxi's pipeline and DIALS's own (`docs/scaling.md`).
Integrating insulin's sweep with a crystal turned 3 degrees, every prediction
on bare background, the summed I/sigma had variance 1.12 to 1.25: summation's
sigma right, or a little small. Two things in the fit were not:

* **The background term.** The background's error is one number under every
  pixel; through the fit it moves the intensity by profile_sum sum(p/v) /
  sum(p^2/v), not by the m foreground pixels a sum carries it by. Taking
  summation's (m/n) I_bg overstated it by the square of their ratio. Carried
  through the weights, insulin's weak fitted deviations go from 0.58 and 0.71
  to 1.04 and 1.06, summation's being 1.04 and 1.02; the weakest fitted
  variance is a quarter of the summed, which is what the deviations say it
  achieves; scaled, the weakest sextile goes from 0.66 to 0.95.
* **The least variance of a pixel, 0.05 counts.** Two crystals of insulin
  (`docs/multi-lattice.md`) have a background of 0.016 to 0.034 counts a
  pixel, below it everywhere, so the floor, not the counts, set a weak
  reflection's weights and variance. Now 0.001, below any background met:
  insulin's, about 0.3, changes 17 variances of 20018. Scaled, the two
  crystals' weakest sextiles go from 0.26 and 0.58 to 0.42 and 0.80, the rest
  near one.
* **The weights apart from the variance (13 October).** 0.001 had set the
  fit's weights as well as its variance, and on a near-empty background --
  Graeme's small-molecule set -- a strong spot's tail pixels took fifty times
  the weight and pulled its fit about: R merge 0.036 to 0.069 (outstanding
  61). Now the weights on 0.05 (`--weight-floor`), robust, and the variance
  the fit's true one whatever the weights, sum(p^2 w^2 V) / sum(p^2 w)^2, V on
  0.001 (`--least-variance`) -- the same wherever the expected count passes
  0.05. The two crystals: the fitted intensities the 0.05 floor's to 1e-15,
  strong reflections' fitted/summed spread 0.32 per cent, weak sigma still
  calibrated, 0.76 to 1.06 by sextile. fit_profile, which had said why 0.05
  in its own comment, the same.

**The summed variance from counts expected, not counted.** Graeme's ten-turn
insulin, multiplicity 210: merged I/sigma -5.7 in the outer shell. Leslie's
equation 11 was taken with the counted foreground for I + I_bg; at a hundredth
of a count a pixel an empty foreground has I = -I_bg and next to no variance,
one count I > 0 and a variance of one, so each sigma moved with its own noise.
On the two crystals' bare background (a crystal turned 3 degrees): mean I
+0.011 counts, unbiased, but mean I/sigma -0.35, -0.53 at the edge, and the
inverse-variance weighted mean of 210 at -12.9 sigma -- merging's negative
intensities. With the expected counts, max(I, 0) + I_bg: mean I/sigma -0.07,
the weighted mean of 210 -1.9 sigma. The rest is the max(I, 0), a positive
fluctuation still raising its own variance; only a model's intensity, the
same for every observation of a reflection, removes it -- in scaling. DIALS
(summation.h) takes |I| + I_bg (1 + m/n): noise-dependent too, but evenly either
side of zero, so it does not lean a mean low as the counted form did. Insulin's
sweep: 877 variances of 21030 change, merged I/sigma 18.9 to 18.7.

**Variances from the model, in scaling.** Graeme's rerun was unmoved, digit for
digit: its weak intensities are profile fitted, and the fit's weights b +
max(I, 0) p make its variance move with its own noise the same way --
simulated at 0.005 to 0.5 counts a pixel, a weighted mean of 210 at -3 to
-18.6 sigma, worst for weak but real signal. No variance from an observation's
own pixels is free of it. So integration writes each observation's variance
with no signal -- `intensity.sum.variance_background`, gain I_bg and the
background estimate's term; `intensity.prf.variance_background`, the fit's
with weights b alone, gain b P^2 / sum(p^2) and the background's term carried
by P sum(p) / sum(p^2) -- and scaling (`docs/scaling.md`) builds each
variance on it and the model's intensity.

What remains is the weakest sextile of the weakest crystal: shoeboxes of a
handful of counts, where a variance taken from the fit's own noisy intensity
-- b + max(I, 0) p -- is least to be trusted. Taking it linear in I, which is
right on average, moved the weakest little and left the next too small, the
weights unsettled by negative intensities: not done. The device's fit
(fit_device.hh, fit_cuda.cu, fit_metal.metal) carries both changes; the
emulation matches the CPU, the CUDA and Metal kernels are not built here.

## Checking a run

`mxeq` compares two integrations and explains the differences:

| command | what for |
| --- | --- |
| `mxeq trend A B --value col` | where two runs disagree, binned against resolution, position, frame, intensity |
| `mxeq html A B -o report.html` | the same, drawn |
| `mxeq explain A B` | why observations went unpartnered; run it first when the match rate is low |
| `mxeq disagree A B -o out.refl` | only the reflections that disagree, for `dials.image_viewer` |
| `mxeq residuals A -o r.html` | how well positions were predicted, from `xyzres.px` |
| `mxeq lattice-map A [-o map.html]` | where indexed spots lie around their lattice points, in reciprocal space: offsets along the crystal's axes, and radially, along the rotation and across in each reflection's frame -- widths, tails beyond three widths, histograms, trends with resolution; with `-o`, a page of the histograms on a log scale against the Gaussian of the robust width, reciprocal-space maps of two offsets at once, and trends with resolution and image; from an indexed or refined file |
| `mxeq capture indexed.rflx integrated.rflx` | whether integration's boxes held the indexed strong spots: spots beginning before or ending after their box, passing it on the detector, and each spot's centroid less its prediction, by crossing time, resolution and strength ("The boxes against the spots" below) |
| `mxeq crossing scaled.rflx` | the error model's calibration by resolution and crossing time (1/\|zeta\|): whether its fractional term is smaller for reflections that cross the sphere slowly (docs/scaling.md, "Beam noise and the crossing time") |
| `mxeq profiles profiles.txt -o p.png` | the learned reference profiles, from `--save-profiles` |

Matching pairs observations, not reflections: Miller index and entering flag
group them and the frame separates them, since a sweep of several turns sees
each reflection many times. The `matched` count in every report should be close
to the smaller table's rows; if it is not, nothing downstream of it can be
trusted, and `mxeq explain` says why.

Before comparing, check that the model and the images are the same dataset.
Integrating one sweep's images with another's refined model gives numbers that
look entirely reasonable.

## Open questions

The whole list of open work, integration's among it, is `docs/outstanding.md`.

What is known not to be right yet, with what is known about each.

* **Gap-crossing reflections are 3 per cent low** where a tenth to a third is
  lost, judged by their clean equivalents. The likely cause is profile
  learning: a reflection that is itself truncated can still contribute to a
  reference profile.
* **A z residual oscillates along the scan and sits below zero** by about 0.1
  images, with a period of 180 degrees of rotation, when the models were
  refined against the spot finder's centres. Those depend on strength -- a weak
  spot shows the finder only its peak, a strong one its whole rocking curve,
  which has a tail toward earlier images -- so the fitted model sits between.
  `--postrefine` refits against the integrator's centres: on a 300 image sweep
  the offset over I/sigma of ten or more goes from -0.115 images to -0.006, flat
  along the scan. What remains is a dependence on strength, +0.018 images for
  the weakest to -0.036 for the strongest, which is the integrator's own centre
  on an asymmetric rocking curve. Whether post-refinement should be the default,
  and what it does to scaled intensities, is open.
* **For a thin spot, `xyzres.px` in z reports the foreground window,** which is
  placed on the prediction -- so it understates the prediction error in z, and
  most for the spots that ought to measure it best. On the detector it is
  sound.
* **The background is about one per cent high at low resolution.** The signal
  reaches beyond the foreground -- measured falling from 0.74 counts a pixel at
  the foreground's edge to 0.58 at two and a half radii -- and a guard ring at
  1.5 radii would exclude it for about fourteen per cent of the background
  pixels. Not built.
* **Overlapping reflections are masked, not resolved** (Leslie sections 6.3,
  6.7.1): each reflection's neighbours' foregrounds are kept out of its
  background and flagged ("Several lattices, and neighbours masked"); a
  foreground two reflections share is summed and fitted as one.

## The boxes against the spots: mxeq capture (29 November)

Graeme saw it in mxi-view on a clean data set: a strong low-resolution spot
appears on images before its integration box does. mxeq capture asks the
question of every spot: each indexed strong spot, its bounding box from spot
finding holding every pixel above the threshold, matched to its reflection in
the integrated table -- same experiment and Miller index, nearest in rotation --
and the two boxes compared, with the spot's centroid less its prediction.

Insulin, ins10_1's first 30 degrees: 1.2 per cent of spots began before their
box, 0.1 per cent ended after it; 4.3 per cent below 3.6 A and 4.2 per cent of
the strongest quarter began early, by 1.2 frames on average. The boxes sit on
their predictions (box centre less prediction +0.003 frames), but the centroid
less the prediction runs with the spot's strength -- +0.13, +0.09, -0.05, -0.16
frames from the weakest quarter to the strongest -- the same at every crossing
time, entering and exiting alike. Refinement fits the average: weak spots a
little late, strong ones early. The likely reading is a rocking curve with a
heavier tail on its early side: spot finding's threshold keeps a strong spot's
tails and only a weak one's peak, so the tail pulls a strong spot's centroid,
and its start, earlier. A tail in the direction of time rather than of geometry,
being the same for entering and exiting reflections; a box that misses it loses
signal in proportion to the intensity, which the error model's b then absorbs.

Graeme's case 3, the same protein as case 1 (248,645 spots): the overruns
symmetric, dz near zero throughout -- 13.2 per cent of the strongest quarter
began before their box and 14.4 per cent ended after it, 12.2 and 13.5 per cent
below 3.15 A. This crystal's rocking curve has heavier tails on both sides than
the mosaicity model allows, and boxes of three widths either side cut them off
for strong spots: the boxes too narrow. Its means, tens to hundreds of frames,
came from a few spot-finding boxes merged or streaked through many frames, so
the report gives the median overrun and sets aside spots deeper than twice their
box, counting them. The direct test is integrating again with a wider box, mxi
integrate --n-sigma 4 or 5, and running mxeq capture and mxeq crossing on the
result.

## The rocking width by resolution: mxi profile --bins (29 November)

Why are the boxes narrow at low resolution? Graeme suspected a real phenomenon,
and pointed to Nave (1998), Acta Cryst. D54, 848-853: of a crystal's
imperfections, an angular spread of mosaic blocks, omega, gives a rocking width
the same at every resolution, but a finite block size s broadens each
reciprocal-lattice point by about 1/s, a fixed size in reciprocal space, which
subtends the angle d/s -- a width growing with d, largest at low resolution. A
single sigma_M, as Kabsch's model and DIALS's have it, cannot follow that.

mxi profile --bins N fits sigma_M by Kabsch's likelihood separately in N bins of
resolution and of 1/|zeta|, with both the basic and the counts-weighted
likelihood, and Nave's model sigma_M(d)^2 = omega^2 + (d / s)^2 over the
resolution bins; and, since the widths come from spot finding's foreground, cut
at its threshold so that weak spots look narrower, a table of resolution against
the spot's strength, each cell fitted alone, so that resolution is compared at
equal strength.

Insulin (ins10_1, 30 degrees; refined.rflx, 11,673 spots): sigma_M
counts-weighted 0.041 degrees at 2.3 A to 0.095 at 6.8 A. At equal strength the
rise remains, 1.6 to 1.9 times from high resolution to low in every column --
the threshold accounts for a further 1.6 times across columns, but not for this.
In the third quarter of strength the width over d is near constant from 2.1 to
3.6 A, 0.023 degrees per A: Nave's d/s, with no omega to be seen, s about 2500 A
(0.25 micrometres); flattening beyond 4 A, real or the measurement's, not yet
known. Nave's two-parameter fit over all spots, omega 0.055 degrees and s 0.46
micrometres, fits poorly: the width falls faster than it at high resolution. So
one sigma_M is wrong at both ends: integration's 0.129 degrees (the basic
estimator, strength-weighted) makes the boxes narrow for low-resolution spots
and two to three times too wide for high-resolution ones, whose background then
adds noise to the weakest reflections. By 1/|zeta|, sigma_M falls from 0.100 to
0.061 degrees: near the axis spots are narrower than sigma_M / |zeta| -- perhaps
partly resolution in disguise.

Graeme's three crystals (29 November) agreed: at equal strength the width rises
towards low resolution in every one, 1.3 to 2.3 times; Nave's form fails in all
three the same way, its curvature the wrong way round -- the data fall steeply
at high resolution and flatten at low; and sigma_M falls with 1/|zeta|, 1.6 to
2.6 times from the fastest crossings to the slowest, where Kabsch's model, a
spot's width in rotation angle sigma_M / |zeta|, has it the same. A part of the
width that does not scale with 1/|zeta| would do that.

So the joint fit, also in --bins: the width in rotation angle (sigma_c(d) /
|zeta|)^2 + w0^2, the crystal's part free in each resolution bin and w0 fixed in
rotation angle, by the same likelihood (fit_joint_width, profile_model.hh),
coordinate descent with golden section; and the factor on the crystal's widths
by 1/|zeta| (fit_width_factor), with w0 zero and as fitted -- one in every bin
where the model holds. Tested with widths planted in two bins and a w0
(tests/test_profile_model.cc): all three recovered within 10 to 15 per cent, the
factor one at both ends with w0 and falling with 1/|zeta| without it.

Insulin: w0 0.071 degrees, about 0.7 of an image, the likelihood far better; the
factor by 1/|zeta| 1.185 to 0.760 with w0 zero, 1.103 to 0.952 with it -- most
of the trend, not all. The crystal's part, sigma_c, 0.020 degrees at 2.27 A to
0.074 at 6.8 A, 3.7 times where sigma_M alone gave 2.3; still falling faster
than Nave's d / s at high resolution, perhaps the threshold still, this fit not
being at equal strength.

Graeme's runs 1 and 3 (29 November) by the joint fit: w0 0.089 and 0.117
degrees; the factor by 1/|zeta| with w0 flat to within 6 and 7 per cent but for
the near-axis bin (0.96, 0.88), against 1.14 to 0.75 and 1.15 to 0.67 without;
sigma_c rising 2.8 and 8 times from high resolution to low. Collected at about
50 degrees a second in 0.1 degree images -- 2 ms an image -- w0 is 1.4 to 2.3
ms, 0.7 to 1.2 images, in all three crystals. Not prediction error: insulin's
strong spots scatter about their predictions in phi by 0.010 degrees (robust
sigma), growing with 1/|zeta| as a crystal's errors do, about 2 per cent of w0
squared. In the geometry every crystal and beam broadening -- angular mosaicity
about any axis, block size, cell variation, divergence, bandwidth -- scales with
1/|zeta|, but for angular spread about the spindle axis itself. So w0 is the
rotation's, the timing's or the image's: timing jitter scales with the rotation
speed, spindle jitter with neither speed nor image width, an effect tied to the
image with the image width -- two short collections, one at a fifth of the speed
and one in half-width images, tell them apart; an encoder captured at every
frame trigger would see spindle jitter directly.

## Integrating with the two-part width: --rotation-width (29 November, experimental)

mxi integrate --rotation-width two-part fits the two-part width to the indexed
spots as mxi profile --bins does (fit_rotation_width: the joint fit,
counts-weighted, over eight quantile bins of resolution), puts it on each
lattice's experiment (RotationWidth, geometry.hh), and sizes each reflection's
box, foreground and profile by its own width, sigma_eff = sqrt(sigma_c(d)^2 +
(|zeta| w0)^2) in eps3 units, sigma_c interpolated in d. Grids and masks stay in
units of the single sigma_M: kabsch_frame gives each frame an e3_zeta, zeta
sigma_M / sigma_eff, with which every eps3 is formed, and the box's rotation
extent and the partiality too; zeta itself stays for the geometry. With no model
e3_zeta is zeta and nothing changes (412 C++ tests as before). The device's fit
forms frames on the device, so with the option fitting is on the CPU for now.
--rotation-width widen uses the two parts but never narrower than sigma_M.

Insulin (30 degrees), single against two-part against widen: the error model's b
0.0190, 0.0169, 0.0171; the lowest shell's <I/sigma> 43.6, 44.1, 45.3 and Rmeas
0.026, 0.024, 0.024, its <I> 2 per cent up with two-part, the tails captured.
Two-part lost at high resolution -- <I> 9 per cent down from 2.8 to 2.0 A,
I/sigma 4 to 5 per cent, Rmeas a little up: its narrower boxes there cut signal,
the crystal's part at high resolution, fitted from spot finding's threshold-cut
pixels, being too small. Widen keeps the low-resolution gains and matches single
at every higher shell; overall <I/sigma> 17.5, 17.2, 17.8. So the widths at high
resolution want measuring from the integrated shoeboxes, uncut, before two-part
can narrow boxes with confidence; until then widen is the variant to try.

Case 3 with widen (Graeme, 29 November): integration and the crossing trend as
without it. There the single sigma_M is already 0.129 degrees, and widen only
widens: only fast low-resolution reflections, by at most a fifth; near the axis
the single sigma_M gives the wider box already. With the n_sigma 4 and 5 runs,
the second sign that the crossing excess is not the boxes' size.

mxeq crossing now reports bias as well as scatter -- each cell's strong
reflections' median deviation from their equivalents' mean, as a per cent of it
-- and --fully-measured keeps only reflections whose whole profile fell on valid
pixels. Insulin: --fully-measured keeps 98 per cent and the slope (+0.33 against
+0.31), so not spots lost in gaps or masks. But near the axis the strong sit
ABOVE their equivalents: +2.2 per cent in the slowest bin of the low shell,
rising +0.8 to +4.2 across the high one. Summed and profile-fitted both,
profile-fitted twice as much (-1.6 to +3.1 and -1.6 to +5.3 per cent, summed
-0.6 to +1.8 and +0.9 to +2.3): a part common to both, and a part of profile
fitting's own.

The two-part width removes profile fitting's part where its widths are right:
profile-fitted bias in the low shell +0.8, -0.1, -0.3, +0.6 per cent, flat to 1,
against -1.6 rising to +3.1 with the single sigma_M -- near the axis the spots
are narrower in eps3 than one sigma_M, and a profile too wide for its spot
biases the fit. In the high shell it overcorrects (+3.3 to -1.1), its widths
there too small, as before; widen leaves the bias as single's. The scatter near
the axis stays (SdF 1.15 against 1.16): bias and excess scatter are two things
there. So the widths at high resolution measured from the integrated shoeboxes,
uncut, are what the two-part width wants next.

## Widths measured from integrated shoeboxes: mxi profile --measured (29 November)

Graeme: capture still finds a tenth of the strongest spots running past their
boxes even with widen, so widths measured from integrated shoeboxes must allow
for the box cutting them. mxi profile --measured takes an integrated table with
shoeboxes (mxi integrate --n-sigma 6 --save-shoeboxes): each reflection above an
I/sigma (10 by default), fully recorded, every foreground pixel valid; every
image of its box, the foreground's counts less background summed with their sign
(box_profile -- spot finding's estimator clips each pixel at zero, which in wide
boxes turns background noise into tails); and the likelihood conditioned on the
box, each image's share of the model over the box's share (box_profile_nll),
floored so that one noisy tail image cannot decide it. The two-part width fitted
to that (fit_measured_width), the factor by 1/|zeta| (fit_measured_factor), and
the tails: the counts on images beyond 3 and 4 widths as a share of all, seen
and as the Gaussian cut to the same boxes has it (tail_fractions). Tested with
widths planted in boxes of no more than two widths either side, recovered within
10 to 15 per cent, and with heavy tails (15 per cent of a spot three times as
wide) told from a Gaussian.

Saved shoeboxes are large at wide n_sigma -- on insulin 180 kB a reflection at 6
against 28 kB at 3 -- and integration's peak memory with them about seven times
the raw boxes: a whole data set's will not fit. Widths are the crystal's and the
instrument's, so a wedge serves: --first-image and --last-image, and --min-zeta
to drop the deepest near-axis boxes.

Insulin, the first 30 images at n_sigma 5, 641 reflections: w0 0.089 degrees
(0.071 from spot finding's pixels) and the factor by 1/|zeta| flat with it, 0.96
to 1.03, against 1.16 to 0.81 without -- the width fixed in rotation angle
confirmed. But the crystal's part does not grow at low resolution: sigma_c 0.060
to 0.085 degrees from 6 to 2.7 A, 0.104 at 2.3 -- no block-size term; the
threefold rise from spot finding's pixels was the threshold, which the
equal-strength control did not remove, the threshold going by each pixel's peak
and the background, not a spot's total. And the profiles are heavy-tailed at
every resolution and crossing time: about 2 per cent of the counts beyond 3
widths, the Gaussian 0.3; 0.2 to 0.5 beyond 4, the Gaussian 0.01; a little more
for slow crossings (2.0 to 2.3 against 1.4 to 1.5). That accounts for capture
better than wider low-resolution widths did: a tail shows above threshold only
on a strong spot, and the strong spots are at low resolution. One crystal,
thirty images; Graeme's crystals to say how general.

## The rotation profile from the indexed spots: mxi profile --extents (29 November)

Graeme: the strong spot list alone has shown the model inadequate, so model what
it shows -- that a spot's extent stops at the threshold is a modelling problem,
and predicting each indexed spot's full extent would already be doing better.
Verified first: with mxi find --subtract-background every signal pixel carries
its local background b (shoebox_background), and the spot finder keeps a pixel
exactly when it is at least b + 3 sqrt(b) within the dispersion stage's region
-- on insulin none of 507,309 signal pixels below it, the faintest 1 per cent at
3.08; the rest of a spot's box is written as zero, known only to be below. So a
spot is a censored observation.

The model (spot_extent.hh): a Gaussian core in rotation angle, width
sqrt((sigma_c / |zeta|)^2 + w0^2) with sigma_c^2 = eta^2 + (k tan theta)^2, and
a tail, a share f of the spot r times as wide, its centre shift core widths off
the core's. For each spot the brightest pixel on each image of its extent, and
its b; the spot's amplitude in closed form, its peaks' excess over the model's
share within the extent; the likelihood Poisson for those peaks and, for the
image either side, the Poisson probability that the brightest pixel stayed below
b + 3 sqrt(b). The parameters fitted over the spots by coordinate descent; spots
at the ends of the scan, cut by the scan not the threshold, left out. The test
is each spot's extent predicted -- where the model's brightest pixel reaches the
threshold -- against its own, for four models: one Gaussian (today's), the
two-part core, with a symmetric tail, with the tail off centre. Tested with
spots planted from known models, Poisson peaks and extents found as spot finding
finds them: the parameters recovered, an early tail found early, and the extents
predicted better than by one Gaussian and about as well as by the truth.

Insulin (12,334 spots): one Gaussian, eta 0.087 degrees; the two-part core w0
0.099, eta 0.049; with a symmetric tail 29 per cent of the spot three times as
wide; with the tail off centre 27 per cent, 2.75 times as wide, 1.2 core widths
early -- the likelihood better than one Gaussian's by 1.6, 4.9 and 5.6 times ten
to the fifth. Spots beginning before their predicted extent and ending after it,
per cent: 15.8 and 0.6 with one Gaussian, 0.7 and 0.6 with the tail off centre;
of the strongest quarter 49.9 and 1.6, then 2.2 and 1.2; below 3.6 A 45.0 and
1.7, then 1.8 and 1.0. The two ends' mean miss 3.28 images, then 2.80, what
remains mostly a prediction a little wider than observed -- the safe side for a
box -- largest near the axis and for the weakest spots, whose ends counting at
the threshold decides. The early tail is what capture saw on insulin (twelve
early overruns to one late); case 3's overruns were symmetric, which the shift
allows.

# Where the time goes, and what a device would take

STATUS: a plan for a device at each stage, with how an experiment is judged;
then the measurements, in three parts -- integration, indexing and refinement.
Done: profile fitting on a device, `mxi integrate --gpu`, on Metal and on CUDA
-- the M4 Max's 16M integration 14.6 s against the CPU's 20.0. Tried and
removed: reading frames around HDF5's lock. Paused: background and summation
(item 47). The refinement target's port is designed here and not written; the
spot finder's GPU threshold, written and running on Metal and CUDA, is in
`docs/spots.md`. A discrete card is fed over PCIe, where Apple's shares the
CPU's memory: what that costs, on a Ryzen with an RTX 4060, is in "A card on
PCIe" near the end. The spot finder's threshold a row at a time on the
device, the default of `mxi find --gpu` on CUDA and Metal since 22 December, and
the chunk decompressed there, measured and left as a bench: "The threshold a row
at a time on the device", last. Within each
part the sections are as they were written: a
later one can overturn an earlier one, and says so.

## A device for each stage: what to try, and how to judge it

Each stage below gets the same question -- what would a device take here? --
answered by a measurement, including where the answer is no. The costs are the
MacBook's on the 16M sweep (3600 frames, 16 threads, the whole chain 59 s) and
one thread here on the 300 image sweep, `--timing` in both.

**How an experiment is judged.** A device path is kept only if, on the machine
it is for, it beats *every* CPU thread there, transfers included, on a data set
of production size; and if its answer is the CPU's -- byte for byte where the
arithmetic can be the same, within a stated tolerance where it cannot. Metal
has no double precision at all; the RTX 4060 runs double at a sixty-fourth of
single, which is ample for work that is light on memory and ruinous for work
that is not. So for each kernel the precision is a choice made per backend and
written down, and a Metal answer that differs from the CPU's is expected and
bounded, not a surprise. Every kernel is written as host-and-device functions
with a CPU emulation that tests it here, as the fused threshold is
(`docs/spots.md`); only the timing needs the hardware. An experiment that loses
is recorded as lost, with its numbers, and removed.

**CPU first where the CPU is doing something wrong.** Four of the largest costs
below are algorithms, not arithmetic, and a device comparison against them
would flatter the device: prediction's per-reflection cost, indexing's peak
search, scaling's error model and symmetry's subgroup naming. Those are fixed on
the CPU before their device experiments are run.

**Spot finding.** 14 s of the 59, on the GPU already. On Metal the threshold is
not the limit: reading from HDF5 is 39 per cent of the threads' time and
decompressing 16. On CUDA the kernels are, 8.9 ms a frame; the fused kernel is
written for that and waits for its first run (item 35). *To try:* decompressing
on the device -- the upload shrinks thirteen-fold, a 2.8 MB frame for 36, and
bitshuffle is a transpose a device does well -- which frees the host's threads
for reading on both backends.

**Indexing.** 1.4 s of the 59. On one thread here: the peak search 1.52 s, the
transform 0.94, choosing the basis 0.37 -- the peak search walks the whole
256^3 grid. *CPU first:* the peak search. *Then to try:* the transform and the
peak search together on the device, the grid never leaving it. A small prize for
one sweep; it matters where many sweeps are indexed.

**Refinement.** 1.8 s of the 59, 0.34 of it writing. The design below --
"Refinement" -- is for this: one reflection's residuals and Jacobian row are
independent of every other's, and `src/target.hh` and `src/derivatives_t.hh`
are written once and compiled at either precision for exactly this. The float32
measurements there say what Metal can do. *To try:* the target and its Jacobian
rows on the device, the normal equations accumulated there in blocks and
summed on the host in double -- scan-varying first, where the banded
Jacobian's rows are the work. Small for one sweep on a fast CPU; its case is the
many-sweep, many-parameter refinement.

**Integration.** 28.4 s of the 59 before one pass, and where a device has most
to take: per-box work, thousands of boxes a chunk, and on the Mac the frames
already in memory the GPU shares. On one thread here (21.6 s): prediction 8.2 s,
profile fitting 3.7, frame reading 3.0 (decompression 1.7 of it), learning
profiles 1.9, background and summation 1.7, opening shoeboxes 1.4, the profile
model 1.4. Within fitting: carrying the reference onto the pixels 2.5
thread-seconds, the least squares 1.0.

* **Prediction** was 95 us a reflection on one thread, and four times that with
  a scan-varying crystal -- item 36. It was the search, not the arithmetic: the
  resolution sphere enumerated to the Ewald limit and every crossing converged
  over a full turn, whatever the detector reached or the scan covered. Pruned
  on the CPU first, it went from 8.1 s to 0.09 with the same predictions, and
  there is nothing left in it for a device to take: no experiment.
* **Profile fitting** is geometry and small solves: `pixel_cells` for each box
  (no pixel value enters it), the accumulation over planes, and a least squares
  a box. *To try first of all the integration experiments*, since it is the
  largest phase left, self-contained, and its inputs -- a box's extent, s1, phi,
  its pixels and the local reference -- are compact. On CUDA in double: the
  geometry is light on memory, so the 1/64 rate costs little and the answer can
  be the CPU's to within the last digit of a transcendental; on Metal in float,
  with the boundary test's cases counted against the CPU's.
* **Learning profiles** is the same geometry the other way; it follows fitting's
  kernel.
* **Background and summation, and opening shoeboxes** -- the GLM is an
  iteration a box, the mask a geometry a voxel -- belong in the same device
  pipeline if fitting's experiment wins: a box's pixels would then go onto the
  device once, and everything done to them there.

**Symmetry.** 4.2 s of the 59: naming every subgroup 36 per cent, scoring
elements by ordered-map lookup 1.3 s (items 37 and 40). *CPU only:* both are
algorithms. No device experiment: there is not the work.

**Scaling.** 8.8 s of the 59 on one thread, and threaded it is still most of
the tail of the chain: on the MacBook with 16 threads each scaling pass spends
1.35 to 1.49 s in the three error-model refinements, 0.37 to 0.43 gathering the
observations, and only 0.19 to 0.22 in the three fits. So the normal equations
are not where a device would help, and none is proposed for them. Part of the
error model's cost was the threads: `for_each_block` made and joined them on
every call, dozens of calls a round; a persistent pool took sixteen threads on
one core from 1.46 s to 0.72 against one thread's 0.61, the same bytes (item
45). *CPU first:* what is left -- the golden-section search's sixty evaluations of
the deviations for each b, and gathering, which is serial. A device experiment
for the error model's deviations only if those still leave it dominant.

**The order.** Profile fitting on the device first (CUDA, compiled here, run on
the RTX 4060; then Metal); the refinement target; decompression on the device; the CPU fixes in indexing,
symmetry and scaling alongside, as they are cheaper and certain.

## The first experiment: profile fitting on the device

`mxi integrate -g` (or `--gpu`) fits profiles on the device in single
precision; the default stays the CPU's double. Verified on the CPU; the CUDA
kernel has run on an RTX 4060; the Metal kernel is written and not yet
compiled.

**What moves.** Carrying the reference onto a box's pixels -- the corners' Kabsch
coordinates, parallax included; each pixel's 25 subdivisions into the grid's
cells; each z-slice's plane weights and blended reference -- and the weighted
least squares. The local reference, interpolated between cells, stays on the
host: 1 per cent of the fit, and a few thousand floats a box to send. Boxes go
in batches of up to 4096 as one pass releases them; `--gpu` is for one pass.

**How it is written.** Each step is a function of one item in
`src/fit_device.hh`, compiled for host and device alike. `src/fit_cuda.cu`
spreads them over a block of 128 threads a box -- the corners in parallel, a
z-slice at a time the plane weights, the blended slice in shared memory and the
pixels, then the least squares as block reductions -- and recomputes a pixel's
cells each slice rather than keeping them, arithmetic being what a device has.
nvcc sees only that file and `fit_device.hh`. `--gpu-emulate` runs the same steps
in order on the CPU, and `--gpu` falls back to that, and says so, where there is
no device.

**Single precision against double**, on the 300 image sweep through the
emulation: the same 20020 reflections profile fitted, no flag different; the
difference a median of 9e-6 sigma, the 99th percentile 0.005, the largest 0.036;
25 above 0.01 sigma, none above 0.1; variances within 0.5 per cent. That is
float and the one departure from the CPU together -- no exact recomputation of a
subdivision near a cell boundary, which float could not make exact.
`python/tests/test_gpu_fit.py` holds it to thirty times looser, and fails with the
parallax correction taken out (a median of 0.35 sigma).

**First runs.** On the MacBook's 16M sweep `--gpu-emulate` took profile fitting
from 6.8 s to 44.5: the emulation runs the kernel's algorithm, which works out a
pixel's cells again for every z-slice -- cheap on a device, several times the
work on a CPU -- so it is for testing, and `--gpu` without a device now fits on
the CPU in double, not in the emulation. On a CUDA machine, a different data set,
the kernel ran and looked right, and was slightly slower than that machine's
CPU. `--timing` now splits the single-precision fit into preparing the local
references, packing the batch (now on every thread), and fitting -- on the device
its upload, its kernel and its download, from CUDA's own events -- to say which.

**Where the time went, on an RTX 4060** (1800 frames, 32 threads): of the
single-precision fit's 2.09 s, preparing the local references 0.35, packing
0.65, uploading 0.54, the kernel 0.46, downloading 0.005 -- three quarters of it
moving data, and the kernel the least of it. Preparing wrote every box's
background, four bytes a voxel, which the device takes as one number: now only
with `--save-shoeboxes`. The upload went from ordinary memory, which the driver
stages through pinned buffers in pieces: it goes through pinned memory now, and
`--timing` gives the bytes and the rate, since 0.38 GB was the most held at once
and not what went. Next, if the CPU's own fit on that machine says the device can
win at all: packing straight into pinned memory, the next batch packed while the
device fits this one; then the kernel -- a pixel's cells kept across slices, the
plane weights of every slice at once, faster reductions.

**Against the CPU on the same machine and data:** profile fitting 1.46 s on 32
threads in double (45.4 thread-seconds), against the device's 2.09 before the
changes above and its kernel's 0.46. So the most the device can take, every
transfer and all packing hidden behind the kernel, is some 0.9 s of a 7.4 s
integration -- a factor of two or three on the fit, an eighth of the whole. What
the same run shows larger: reading frames is 3.27 s of the 7.4, and fetching
from HDF5 43.6 thread-seconds of it, more than decompressing -- HDF5's one
lock, every thread's chunk read queued behind every other's. Reading around
the lock was tried and removed: it made a MacBook's integration slower (item 46).

**Metal**, where a Mac's GPU shares the CPU's memory: `src/fit_metal.metal`
transcribes `fit_device.hh`'s steps -- the shading language cannot include it,
wanting every pointer's address space and having no <cmath> -- into the same
threadgroup of 128 a box, and `src/fit_device_metal.cc` copies a batch into
shared buffers the GPU reads where they are, with nothing to cross a bus: the
0.54 s the RTX 4060 spent uploading has no counterpart. fit_batch.cc checks the
structs are the sizes the shader declares them. The MacBook's CPU is also the
weaker opponent: profile fitting was 35 per cent of its integration, against 20
on the 32 thread machine. Built with `-DMXI_METAL=ON` as the spot finder
is; `--timing` gives copying in, the kernel from the command buffer's own clock,
and reading back.

**On the M4 Max** (16M sweep, 3600 frames, 1082994 boxes): profile fitting 5.82 s
against the CPU's 7.08, the whole integration 18.9 s against 20.0 -- and CPU
time 2m41 against 4m19, 98 thread-seconds freed. The kernel was 3.83 s of it,
some 6 per cent of what the GPU can do, because it worked a pixel's 25
subdivisions into cells again for every z-slice, and ran each slice's plane
weights on one thread with the rest waiting. Both kernels now blend every
slice's reference at once into threadgroup memory -- each element with its own
slice's weights -- when the box's slices fit in 24 KB, and find a pixel's cells
once and walk them down its slices; deeper boxes keep a slice at a time. The
same sums in the same order: the emulation, given the same structure, is
byte-identical and seven times faster (35.7 s to 5.0 on one core here). And the
wall hardly moved because the GPU and CPU take turns -- fitting between chunks,
the threads idle while the device fits and the device idle while they read --
which overlapping them would remove.

**With a pixel's cells found once**, on the same M4 Max run: the kernel 3.83 s
to 1.75, profile fitting 5.82 to 3.69, the integration 18.9 s to 16.6 against
the CPU path's 20.0. Denser data, more spots on the same pixels, should favour it
further.

**The device and the CPU no longer take turns.** A batch is now started on the
device and not waited for: the threads go back to reading frames while it fits,
and its fits are collected when its slot is wanted again -- two slots, each
with its own buffers (and on CUDA its own pinned staging and stream), so the
next batch is packed while one fits -- or at the end, every one before the table
is written. `--timing` splits the CPU's side into preparing, packing, handing
over, and waiting for the device. Where there is no device,
`MXI_FIT_FAKE_DEVICE=1` pretends to be one, fitting a submitted batch by the
emulation, so that the integrator's path for a device runs here: it must give
`--gpu-emulate`'s table byte for byte. It did not at first -- the last call
returned before collecting when it had no boxes of its own, and 6089 fits were
lost -- and `python/tests/test_gpu_fit.py` now holds it to it.

**Overlapped, on the M4 Max:** the integration 14.6 s against the CPU path's
20.0, waiting for the device 0.21 s -- the kernel's 2.3 s run under reading
frames. What fitting still costs the wall is the CPU's side, 1.9 s: preparing
the local references 0.55, packing 0.52, handing over 0.86, of which 0.64 is one
thread copying the batch into the buffers the GPU reads. 39 GB pass for 1.08
million boxes, 36 KB a box, copied twice on the CPU; on Apple silicon the second
copy is not needed, the packing able to write into the GPU's buffers directly.
Past fitting, the wall's largest parts are reading frames (4.7 s, decompressing
40.7 thread-seconds of it), background and summation (3.0), opening shoeboxes
(1.75) and the profile model (1.2).

**Packed straight into the device's memory.** Packing now lays a batch out
first, then asks the device for its next slot's memory -- Metal's shared
buffers, CUDA's pinned staging -- and copies every box into it on every thread,
so that handing the batch over copies nothing more; the 0.64 s one thread spent
copying 39 GB on the M4 Max is gone, or should be. A batch the device cannot
take is packed into its own arrays as before. The pretended device offers memory
of its own per slot, so this path runs here too, byte-identical to the
emulation.

**On Linux with CUDA, a dense data set** (ferritin from i04, a 32 thread machine
and its RTX 4060, the whole chain timed step by step, wall and CPU):

| step | --gpu: wall | cpu | CPU only: wall | cpu |
| --- | --- | --- | --- | --- |
| find | 37.2 s | 350 s | 135.7 s | 1964 s |
| index | 10.1 | 14 | 10.2 | 14 |
| refine | 9.9 | 28 | 10.2 | 29 |
| integrate | 96.5 | 1609 | 106.0 | 2050 |
| symmetry | 17.0 | 17 | 17.3 | 17 |
| scale | 11.9 | 78 | 12.5 | 75 |
| the chain | 182.6 | | 291.9 | |

The spot finder's threshold on the GPU is the win: 3.7 times on the wall, the
CPU's work a sixth. Profile fitting on the GPU took 440 thread-seconds off
integration -- about what fitting costs -- and 10 s off its wall: the other 1600
thread-seconds are integration's other phases, still the CPU's. Which of them,
`--timing` on this data will say. And three steps use little of 32 threads:
symmetry 17 s on one core (items 37, 40), indexing on 1.4, refinement on 2.8.

**Integration on that machine, `--timing`** (6.2 million reflections, 3600
frames, 32 threads): 102.6 s with `--gpu`, 112.0 without. Profile fitting 21.8 s
against 29.5 -- the device's kernel 7.0 s, waited for 0.03, nearly idle. The
CPU's side of it is the cost, 21.2 s, packing 16.5 of that: 177 GB, 28.5 KB a
box, copied into pinned memory, then uploaded at 13.4 GB/s, about the 4060's
link. That is the volume of the data, five bytes a voxel; counts as 16 bits
and the mask -- geometry -- made on the device would send about two. Reading
frames is 35.6 s of the run, and fetching 35.7 thread-seconds of it, 1.00 times
the wall: one frame off the file at a time, some 10 ms each, the spot finder's
37 s on the same data the same. Whether that is HDF5's lock or the disk -- some
500 MB/s of compressed frames -- `cat` of the data files to /dev/null would
say. Opening shoeboxes (15.1 s) and background and summation (12.3 s) are the
CPU's, in parallel. The two runs fit 5776808 and 5776809 reflections: one of 6.2
million on the edge in single precision.

**Still to know:** whether the kernel agrees -- it should with the
emulation, up to the order of the block reductions' sums -- and whether it is
faster than every CPU thread on the machine, which is the test it must pass
(item 43). On a CUDA machine: build with `-DMXI_CUDA=ON`, run with and
without `--gpu`, compare the tables, and read `--timing`'s "profile fitting in
single precision" line.

## Integration

Profile fitting and reading frames, and whether a device is the way to make
them faster: measured each time before anything moved. With several lattices
in a sweep, a fit batch a lattice, each made on its own profile grid: on the
emulated device, two crystals of insulin in one pass give exactly what each
gives alone, and as many fitted as the CPU (`docs/multi-lattice.md`).

### What a device would buy, measured first

Profile fitting was 53 per cent of integrating a 3600 image Eiger 16M sweep --
the obvious thing to move. It was not the arithmetic that cost: 97 per cent of
it was carrying the reference profile onto the pixels, and nearly all of that
was one call to `epsilon_of` for every subdivision of every pixel, 8100 a box.
Computing it at the pixel corners and interpolating, with the subdivisions near
a cell boundary done exactly, was 4.8 times faster on the CPU and gave the same
answer. Fitting went from 35.8 seconds to 12.2.

Reading frames had the same shape: 5.62 reads a frame where two passes need 2,
from windows that discarded their boxes. Reading each frame once a pass took it
from 19.6 seconds to 11.0.

The run went from 67.7 seconds to 36.9 with no device. Where it stands now:

    reading frames (wall)    11.0 s   30 per cent   decompression 98 thread-s
    profile fitting          12.2 s   33 per cent   independent per reflection
    opening shoeboxes         4.3 s   12 per cent

Profile learning, which uses the same geometry, has since had the same change:
4.3 times faster a box, about two seconds less on that run.

Profile fitting is still the natural device workload -- one independent fit per
reflection, a few thousand voxels each, and a reference profile shared by
thousands -- but it is now a third of a much shorter run, and the case for
moving it should be made from a profile of this version, not the old one.
Reading is decompression on the CPU and would not move with it.

#### Measured again, with one pass over the images

On 1800 frames on a MacBook, 16 threads, one pass: 6.6 s, of which profile
fitting is 2.4 (36.5 per cent), reading frames 1.1, writing 0.7, the profile
model, background and summation, and opening shoeboxes about 0.45 each. Fitting,
split by `mxi integrate --timing` on the 300 image sweep: carrying the reference
profile onto the pixels 86 per cent of its thread-seconds, the least squares 14,
interpolating the reference 1. And of the carrying, a throwaway probe put 90 per
cent in `pixel_cells`: for each subdivision of each pixel -- 5 x 5 a pixel, some
10000 a box -- where it falls in the grid, from e1 and e2 interpolated between
the pixel's corners and computed exactly within a thousandth of a cell boundary.
Geometry alone: no pixel value enters it.

That is a device's kind of work -- independent across boxes and within them, its
inputs a box's extent, s1 and phi -- with two obstacles. Metal has no double
precision and the RTX 4060 runs it at a sixty-fourth of single, while the
geometry and its boundary test are written in double; in single a subdivision
near a boundary can land in the other cell, so a device's fit would differ from
the CPU's by that, and the byte-for-byte comparisons this code has been held to
would become tolerances. And fitting is a third of the run, so a device can take
at most that. Before a device: `pixel_cells` does twice some work it could do
once -- (e + span) / step and its floor, for the boundary test and again for the
cell -- recomputes the four bilinear weights for every pixel where they depend
only on the subdivision, and grows each pixel's cell list with vector pushes;
and a strong reflection's cells are computed twice, for learning and for
fitting. Those can be removed with the arithmetic unchanged, on the CPU, for
every platform.

Done, with the arithmetic unchanged and integrated.refl byte-identical: the
weights formed once a box, (e + span) / step once, the cells gathered in a
local array, `std::floor` replaced by an exact truncation (on baseline x86-64 it
is a libm call, and there were 540 million), and the arithmetic split from the
branches so that the compiler vectorises it. On one thread on the 300 image
sweep, carrying the profile onto the pixels went from 3.98 s to 2.16, profile
learning, which uses the same geometry, from 2.18 to 1.20, and the fit from 4.71
thread-seconds to 2.83. The corners' exact geometry, one call a pixel corner,
is now a quarter of what is left.

And a strong reflection's cells were computed twice, for learning and again for
fitting, from the same box, s1, phi and grid. In one pass the box learned from
is the box fitted, so its cells are kept with it: carrying the profile onto the
pixels went to 1.54 s, and the fit to 2.27 thread-seconds, 52 per cent less than
at the start, for 0.01 GB more held on the 300 image sweep. Byte-identical, in one
pass and in two, which computes them afresh.

## Indexing

The transform, the peak search and the refinement inside the macrocycles,
measured phase by phase with `mxi index --timing`.

### Where indexing's time actually goes

Measured with `mxi index --timing` on 78618 reflections of insulin, a 256^3
grid, one core:

    reciprocal points        0.008 s    0.1%
    max cell                 0.059 s    0.4%
    candidate vectors        6.676 s   50.2%
      the transform          3.213 s   24.2%
      the peak search        3.246 s   24.4%
      the rest of it         0.217 s    1.6%
    choose basis             4.097 s   30.8%
    fit and reduce           0.013 s    0.1%
    macrocycles              2.446 s   18.4%
    indexing total          13.304 s

**Both tables below were taken with a broken instrument** and the peak search
figures in them are about four times too large: the timer's closing assignment
had been placed inside the grid accessor, which the peak search calls some four
hundred and fifty million times, so every call read the clock. Corrected, on
the slower machine, the peak search is 0.598 s rather than 3.2 and the
transform and the basis search dominate. The tables are kept because the
reasoning built on them is instructive and because the correction is the point.

On another machine, same code and the same number of reflections:

    candidate vectors        3.843 s   78.8%
      the transform          2.783 s   57.1%
      the peak search        1.045 s   21.4%
    choose basis             0.183 s    3.8%
    macrocycles              0.788 s   16.2%
    indexing total           4.875 s

**The two runs disagree about which phase is largest**, and the disagreement is
not noise: `choose basis` is 3.8 per cent of one and 30.8 per cent of the
other, a factor of twenty-two, while the transform differs by fifteen per cent.

The reason is in the code. Choosing a basis scores every triple of candidate
vectors whose volume clears a degeneracy filter, so its cost is the number of
triples that clear it times the number of reflections. `--timing` reports the
count: 3743 of 4060 scored in the slow run, and something near 170 in the fast
one. How many survive depends on how nearly parallel the candidate vectors are,
which depends on the data. **The phase is data-dependent by more than an order
of magnitude and no single measurement of it means anything.**

The transform and the peak search are not: they are fixed work for a given grid
size, 16.7 million points either way, and they are 78.8 and 44.6 per cent of
the two runs. Those are the phases to attack.

What each is worth on the faster machine if it cost nothing:

    without the transform     2.33x
    without the peak search   1.27x
    without choose basis      1.04x
    without macrocycles       1.19x

#### What each phase is, as work

* **The transform**, a 256^3 complex FFT: 16.7 million points. A device library
  call -- cuFFT, or vDSP and MPS on Apple -- and milliseconds there. The one
  phase where the device version is someone else's code.
* **The peak search**: the modulus of 16.7 million voxels, then each compared
  with its twenty-six neighbours, then a sort. One thread per voxel, no
  communication, a reduction at the end. As good a fit for a device as exists.
* **Choosing the basis**: every triple of thirty candidate vectors scored
  against every reflection. Four thousand triples by seventy-eight thousand
  reflections, each independent. The same shape as the peak search and,
  measured here, the biggest single piece.
* **The macrocycles**: assignment, which is a pass over the reflections, and
  refinement, whose device port is designed in the rest of this document.

#### Threads before devices, and the transform is the one that matters

All of this is one core. From 4.875 s, with the peak search, the basis search
and the macrocycles threaded -- all three are embarrassingly parallel -- and
the transform treated two ways:

    4 threads, transform threads perfectly   1.28 s  3.8x
    4 threads, transform threads 2x only     1.97 s  2.5x
    8 threads, transform threads perfectly   0.68 s  7.2x
    8 threads, transform threads 2x only     1.72 s  2.8x

Threading everything except the transform hits a floor at about 1.7 s however
many cores are thrown at it, because the transform is 57 per cent of the run.
**Under a second needs the transform.** A threaded radix-2 will not get there
on its own; the realistic options are a library on the host -- vDSP, FFTW,
MKL -- or the device.

All of which is `std::thread` and no device, no memory transfers and no second
implementation to keep in step. The device is worth doing after that rather
than instead of it, and the honest comparison for any device backend is against
the threaded host version and not against this one.



An exploration, with the measurements that motivate it. Nothing here is
implemented yet.

### The transform, and the half of it that is not needed

With analytical derivatives in use the transform is the largest phase of
indexing, 42.5 per cent of a 1.069 second run. Two things are left in it.

**FFTW's own threading**, on where FFTW was built with it, as many threads as
the command's `-j` (once `--fft-threads`, before every command took one count
of threads, APS-24ID/mxi#1). Debian ships `libfftw3_omp` and Homebrew `libfftw3_threads`;
either will do and the build reports which it found, or says it found neither
and runs on one thread.

**A real-to-complex transform.** The grid is filled by adding 1.0 at each
reciprocal lattice point and nothing else, so its imaginary part is zero
everywhere. A complex-to-complex transform of real data does twice the
arithmetic and holds twice the memory for an output that is Hermitian
symmetric: `F(-k)` is the conjugate of `F(k)`, so half of the 16.7 million
points computed are a reflection of the other half.

`fftw_plan_dft_r2c_3d` computes the `n * n * (n/2 + 1)` that are independent.
The obstacle is not the transform, it is the peak search, which walks the full
cube and compares each point with its twenty-six neighbours. On the half grid
some of those neighbours are the conjugates of points on the other side, and
the wrapping that the search already does for periodicity would have to become
a wrapping that also conjugates. That is a change to the part of this code
where an error would be least visible -- a peak list that is subtly wrong still
indexes, as the FFTW sign convention showed -- so it wants the agreement test
extended to the peak list itself before it is attempted, not afterwards.

### Where the refinement inside indexing spends its time

With the transform handed to FFTW, the rounding instruction enabled and the
clock out of the peak search, refinement is what is left. On a fast machine it
is 47.7 per cent of indexing; measured here, split three ways:

    macrocycles                 2.462 s   37.5%
      copy and select           0.181 s    2.8%
      refinement                2.239 s   34.1%
      reassignment              0.035 s    0.5%
        the jacobian            1.888 s   28.7%
        the normal equations    0.111 s    1.7%

**The Jacobian is 84 per cent of refinement**, which is what the rest of this
document assumed and had not shown. The normal equations are five per cent, and
the remaining eleven is residuals, outlier rejection and the solve.

So the thing to move is the Jacobian, and it has the right shape: one thread
per reflection and parameter, no communication, the analytical derivatives
already written and already validated against finite differences.

Two things about its current form that a port should not inherit:

* it is allocated fresh every iteration -- ten vectors of 118797 doubles on
  this data, 9.5 MB freed and reallocated per iteration -- where one buffer
  reused across iterations would do, and on a device must;
* it is parameter-major, a vector per parameter over all reflections. That is
  the wrong way round for a device, where the reflection is the thread and the
  parameters of one reflection want to be adjacent.

Neither is worth changing on the host for its own sake without measuring what
the allocation costs. Both are worth knowing before writing the device version,
because the layout is the part that is expensive to change afterwards.

## Refinement

**One table, not three** (14 October). Refinement, symmetry and scaling each
held the table three times: as read; as the lattices' view of it, which
lattice_rows built by selecting every row whenever the experiments included a
crystal-less one -- always, since the sweep as imported is carried as one --
even with none of the rows its; and as rows_again's concatenation of that view
with no crystal-less rows, for writing. Now the crystal-less rows are taken
apart at reading, the rest moved into the view, and the view moved into the
table written; with no crystal-less rows, ids renumbered in place both ways.
Insulin replicated twentyfold, 420600 rows: symmetry's peak 1256 MB to 310,
its time 1.9 s to 1.1; scaling's 379 MB, with --d-min-auto 353 (Graeme's
36000 images: symmetry 21.9 GB and scaling 25.8 before). The output the same,
every column, the experiments, the identifiers. `--timing` gives each phase's
peak memory now, which found it.

**The Jacobian's memory** (14 October). The analytical Jacobian is kept an
observation at a time: only the parameters the observation's span holds -- at
most 36 crystal (four spline control points of nine), 6 detector, 2 beam --
each with its three derivatives, a kilobyte an observation (`SparseJacobian`).
It had been dense, a column a parameter the length of three residuals an
observation: on Graeme's 36000-image sweep, its scan-varying crystal thousands
of parameters of which a reflection touches thirty-six, refinement's peak was
82.7 GB against 2 to 26 GB for every other step. The normal matrix is formed
as before, from each observation's non-zeros; insulin's refined model is the
dense code's to the bit. The finite-difference path, for testing, stays dense.

The refinement target is where a device port was first designed, and the
design is here -- why the target is the thing to move, the shape of its work,
its precision in float32, the analytical derivatives it needs -- followed by
what scan-varying refinement and file input then turned out to cost on the
CPU. The port is designed and not written.

### It is the only thing worth moving

Measured on insulin, 13072 indexed reflections, single-threaded:

    one target evaluation        4.0 ms        0.31 us per reflection
    static refinement            0.62 s        15 parameters, 10 steps
    scan-varying, 9 points       5.22 s        87 parameters, 13 steps

A numerical Jacobian needs one evaluation per parameter plus one for the base,
so the scan-varying refinement does 88 x 13 = 1144 evaluations, about 15
million reflection-evaluations. Multiplying that out gives 4.58 s of the 5.22 s
measured, **88 per cent**; for the static case the same estimate comes to 106
per cent, which is to say everything and a little measurement noise.

There is no point accelerating anything else. The normal equations are 87 x 87,
the outlier rejection is a median, and the I/O happens once.

### The shape of the work

One reflection-evaluation is: build the reciprocal lattice point from the
setting matrix, solve the Ewald condition for the rotation angle, rotate,
intersect the panel plane, apply the parallax correction, subtract the
observation. Around a hundred flops and five to ten transcendentals -- `atan2`,
`acos`, `exp`, a `sin`/`cos` pair.

Every one of them is independent. The natural decomposition is two-dimensional,
one thread per (reflection, parameter): 13072 x 88 = 1.15 million for insulin,
and 11000 x 200 = 2.2 million for a four-sweep scan-varying l-cysteine. That is
enough parallelism to saturate anything.

**Do not materialise the Jacobian.** At 13072 x 3 x 87 doubles it is 27 MB per
iteration, and the only thing it is used for is `J^T W J` and `J^T W r`. Each
thread should accumulate its reflection's contribution into the normal matrix
directly, leaving a reduction over reflections of an 87 x 87 symmetric matrix --
3828 upper-triangle entries, small enough to hold in shared memory per
threadgroup and combine at the end.

### The B-spline makes the Jacobian banded

This is the part that connects to the choice of interpolation. A cubic
B-spline has local support: the setting matrix at scan position t depends on
exactly four control points. So a reflection's residual depends on 4 x 9 = 36
crystal parameters, not on all 9N of them, plus the 6 detector parameters.

At 9 control points that is 42 of 87 parameters per reflection, a saving of
half. At 30 control points it would be 42 of 276, a saving of six sevenths. An
interpolating spline would not have this property -- its global solve couples
every control point to every observation -- which is a concrete reason to
prefer the B-spline beyond its smoothness.

The banding is by scan position, so reflections sort naturally into bands by
image number, and a threadgroup covering one band touches a contiguous slice of
the parameter vector.

### Precision: measured, and the earlier estimate was wrong

Apple GPUs have no double precision at all. `src/target.hh` is the whole target
written once and templated on the scalar type, so the same code compiles at
both precisions -- which matters, because a separate float implementation
disagreeing with the double one could be the precision or could be a
transcription error, and the measurement could not tell them apart. Compiled
with `double` it reproduces `centroid_residual` to 5e-13 px; only then does the
`float` result mean anything.

**The residual survives float32.** Median difference 2.2e-4 px against
residuals of 0.32 px -- under a tenth of a per cent, random per reflection, and
averaging away over thirteen thousand of them.

**A finite-difference derivative does not.** Compared against the analytical
derivative, on real insulin:

    double, step 1e-6 relative          median error 4.4e-07     6.4 digits
    float,  step 1e-6 relative          median error 1.00        none at all
    float,  step 3e-4 (near sqrt eps)   median error 1.4e-02     1.8 digits

At the step the refinement uses, a float finite difference is entirely noise.
At the best step available to float it does not reach two digits, and its
ninety-ninth percentile is above five, meaning some entries have the wrong
sign.

#### The estimate that was wrong, and why

An earlier entry in this file claimed float32 would leave 4.1 digits in a
numerical derivative. The reasoning was: a 1e-6 relative parameter step changes
the residual by 1.5e-3 of its own size, float epsilon is 1.2e-7, so four digits
survive.

That compares the change against the *residual*. But the residual is a
difference of detector positions of order two thousand pixels, so its absolute
error in float32 is epsilon times the position, about 2.4e-4 px -- not epsilon
times the residual. The change being measured is 1.5e-3 x 0.32 px, about
5e-4 px. Signal and noise are the same size, which is exactly the 1.00 relative
error measured.

The general form of the mistake: **relative precision belongs to the quantity
the arithmetic is carried in, not to the quantity you are interested in.**

#### What follows

Analytical derivatives are not a nicety for a device port, they are a
precondition. That reverses the earlier plan, which had them fourth on the list
as an optimisation.

`tests/test_precision.cc` asserts the failure as well as the success, so that
nobody later assumes numerical differentiation would port as it stands.

#### The analytical derivative in float32: measured

`src/derivatives_t.hh` is the same treatment applied to the derivatives.
Compiled with `double` it reproduces `crystal_derivatives`,
`detector_derivatives` and `beam_derivatives` **bit for bit** -- the same
operations in the same order -- so the float number is not confounded by a
transcription difference.

    finite difference, float, step 1e-6    median relative error  1.00
    finite difference, float, step 3e-4    median relative error  1.4e-02
    analytical,        float               median relative error  1.3e-07

Seven orders of magnitude, and structural rather than lucky: an analytical
derivative never forms the difference of two nearly equal positions, so there
is no cancellation to spend the significance on. The ninety-ninth percentile is
1.2e-5 and the worst case 3.5e-2, the latter on the same near-tangential
reflections that trouble everything else.

So the whole target and its Jacobian can be computed in single precision. The
device port is not blocked on precision, provided the derivatives are
analytical -- which is the conclusion the earlier estimate had exactly
backwards.

### Analytical derivatives: written, and validated

`src/derivatives.hh` implements Appendix A of Waterman et al. (2016) for the
crystal parameters. They matter more for a device than for a CPU, and for a
reason that is not speed: a finite difference is a difference of two nearly
equal residuals, and on a float32 device some of the significance is spent on
the cancellation however carefully the step is chosen. Measured earlier, float32
leaves about four digits in a numerical derivative; an analytical one leaves
seven. They also remove the per-parameter factor entirely -- one evaluation per
reflection instead of forty-two.

The chain, with this code's parameterisation:

    dphi/dp   = -(R_phi dr0/dp . s1) / ((e x r_phi) . s0)      eqn (40)
    dr_phi/dp = (e x r_phi) dphi/dp + R_phi dr0/dp             eqn (46)
    dv/dp     = D dr_phi/dp                                    eqn (45)
    dX/dp     = (w du/dp - u dw/dp) / w^2                      eqn (43)

Refining the nine elements of A directly pays for itself here: since r0 = A h,
the derivative with respect to element A(i, j) is just h_j sitting in row i and
zero elsewhere. Through U and B it would be a chain through the metrical
matrix. And the derivative with respect to a B-spline control point is that
same vector times the control point's weight -- so `spline_weights` returns the
four indices and weights, and the banding falls out with no extra work.

**They are checked against central finite differences on the real refined
insulin geometry**, element by element, in `tests/test_derivatives.cc`: median
relative agreement below 1e-8 and the 99th percentile below 1e-5. That test is
the reason they are allowed to exist. A wrong analytical derivative does not
crash; it converges smoothly to the wrong answer and reports a small residual
doing it, so the numerical version stays in the tree as the oracle.

Detector and beam follow Appendix B. Neither the detector nor the beam appears
in r0, and the detector does not appear in s0 either, so `dphi` for a detector
parameter is exactly zero rather than merely small -- asserted, because a
nonzero value there would mean the chain rule had picked up a term that does
not exist.

One piece is not in the paper. DIALS measures its residual in millimetres and
radians; this code measures it in pixels and images, and the parallax
correction sits between the two, so the conversion is a 2x2 Jacobian rather
than a division by the pixel size. It is worth 7e-4 relative on the diagonal at
the corner of an Eiger2 panel, which is small and is a hundred times the
tolerance the derivatives are held to. `Panel::mm_to_px_jacobian` computes it
analytically, for the same reason as everything else here.

**The default since 14 October** (`mxi refine --numerical` for finite
differences). On insulin it reaches the same model
to five decimal places in detector distance and four in cell, six times faster;
on four sweeps of l-cysteine with about two hundred parameters, 12 s against
33 s.

#### Where the two Jacobians disagree, and why it is not the analytical one

Compared entry by entry over the whole Jacobian -- crystal, detector and beam,
static and scan-varying:

    median               1.5e-9 to 3.6e-8
    99th percentile      1.4e-2 to 1.5e-1
    grossly different    0.07 to 0.3 per cent of entries

The tail is not a gradual loss of accuracy. It is a small set of entries where
the two disagree completely, often in sign. Those are reflections where the
perturbation moves which Ewald root lies nearest the observation, so the finite
difference compares two different branches of the prediction and its value is
meaningless. **The analytical derivative is the correct one there.** That is
worth knowing beyond precision: it means the numerical path has been feeding
refinement a fraction of a per cent of invalid derivatives all along.

Still to do:

1. Port, accumulating the normal matrix on the device, exploiting the banding.
   `target.h` and `derivatives_t.h` are written to be compiled as they stand;
   what is missing is the dispatch, the reduction and the host side.
2. Check the normal matrix itself in float32. Every measurement so far is of a
   single reflection's contribution; accumulating thirteen thousand of them is
   a sum of positive quantities of widely differing size, which is a different
   question and deserves its own measurement rather than an assumption.

### The volume cutoff, and a guess it did not support

Eqn (40) divides by the volume of the parallelepiped formed by the rotation
axis, the reciprocal lattice vector and the beam, which vanishes for
reflections near the rotation axis. DIALS discards any below 0.05. Those are
the reflections with large Lorentz factors and genuinely ill determined phi,
and the analytical derivative makes the reason explicit rather than empirical:
the measured rotation-angle derivative per unit |h| is 3.9 times larger in the
smallest-volume quartile than the largest.

It is **not**, however, the four per cent of reflections whose forward and
reverse maps disagree under a scan-varying model, which is what this code had
previously guessed. Tested: at a cutoff of 0.05 the volume criterion removes
5.4 per cent of reflections and only 12 per cent of the disagreements, leaving
the rate essentially unchanged at 3.97 per cent. Nor is it the iteration count
in the forward map -- three, six and twelve passes all give 4.27 per cent -- nor
reflections whose two Ewald roots are close, which show the same 4.2 per cent as
those whose roots are ninety degrees apart. **That population is unexplained.**
Outlier rejection removes it and refinement then works, which is a workaround
rather than an answer.

### Scan-varying refinement, where the normal equations were the cost

The static case measured above, under "It is the only thing worth moving", is
not the command anyone actually runs. This is:

    mxi refine indexed.rflx --scan-varying 18

(the beam refined and the derivatives analytic, both the defaults now; when
this was measured they were `--beam` and `--analytic`).

Eighteen control points takes the parameter count from about ten to about a
hundred and seventy, and the normal equations are quadratic in it. Measured:

    the jacobian               1.791 s   23.5%
    the normal equations       4.848 s   63.6%
    total                      7.629 s

A scan-varying crystal is a cubic B-spline, so a reflection touches four
control points and no more: about forty of those hundred and seventy
parameters have a nonzero derivative and the rest are structurally zero. The
accumulation skipped the zeros in its outer index and not its inner one, so
each nonzero was multiplied against every parameter below it, and
`jacobian[b][row]` walked across a hundred and seventy separate heap
allocations -- one load per parameter, which is the worse half of the cost.

Gathering the nonzero entries of a row once and using them against each other:

    the normal equations       4.848 -> 1.517 s
    total                      7.629 -> 4.204 s

The order of accumulation is unchanged, ascending in both indices, so every sum
is formed from the same terms in the same sequence. The refined crystal,
detector and beam are identical, compared as written files rather than to a
tolerance.

That the sparsity was there to be used is a property of the model rather than
of the data, so it holds for any scan-varying refinement and the saving grows
with the number of control points.

#### The search for the nonzeros was itself linear in the parameters

Using the sparsity meant finding it, and the finding was done by reading every
entry of every column of the Jacobian for each row:

    for (a = 0; a < n; ++a) { ja = jacobian[a][row]; if (ja == 0) continue; ... }

That is O(n) per row however sparse the row is, and each probe lands in a
different heap allocation. At a hundred and seventy parameters it did not
matter. On ten full rotations of a crystal, where the scan-varying model runs
to thousands of parameters, it was 267 of the 291 seconds the refinement took.

The pattern does not need finding. `build_analytic_jacobian` knows which
parameters it is about to write -- four control points from the spline, six
detector, two beam -- so it records the span as it goes. The accumulation then
iterates thirty-six parameters instead of several thousand.

    control points      before      after
              18       1.748 s     1.134 s
              60       5.180 s     1.204 s
             120      10.602 s     1.573 s

Linear in the control points before, nearly flat after. The refined crystal and
detector are identical.

The finite-difference path records nothing, because it genuinely does not know
which parameters it touched, and falls back to the search. It is slower than
the analytical path by a much larger factor anyway.

#### The Jacobian threads at 1.29x, and that is an allocation

On sixteen cores, a scan-varying refinement of ten rotations:

    --jacobian-threads 1     the jacobian  17.714 s   (now -j 1)
    --jacobian-threads 16    the jacobian  13.722 s   (now -j 16)

The inner loop is one reflection per thread with nothing shared, so 1.29x is
not a threading problem. It is what surrounds the loop:

    jacobian->assign(n, std::vector<double>(observations.size() * 3, 0.0));

Parameters by reflections by three doubles, allocated and zeroed every
iteration. At a million reflections that is gigabytes of serial memory traffic
wrapped around a parallel inner loop, and no thread count touches it.

The fix is not to allocate it. Every entry is written once and read once, by
the accumulation that immediately follows, so the two can be fused: compute a
reflection's derivatives and accumulate them into the normal equations there
and then, and the array never exists. That removes the allocation, the traffic
in both directions, and the parameter-major layout already noted as wrong for a
device. It is what a device port has to do anyway, since gigabytes an iteration
is not a thing to move across a bus.

#### And then they were the only serial phase left

On a sixteen-core machine, with the Jacobian threaded and the sparsity used:

    read                       0.261 s   17.3%
    the jacobian               0.085 s    5.6%
    the normal equations       0.884 s   58.4%
    total                      1.513 s

The Jacobian is five per cent there and forty per cent on a single core, which
is not a statement about the Jacobian: it is threaded and the normal equations
were not. They are threaded now too, by the command's `-j` (once
`--normal-threads`).

It is a reduction, so care is needed. The observations are cut into blocks
fixed by the data -- two thousand observations a block, and the blocks' partial
`n` by `n` matrices under about 16 MB in all (231 kB apiece at a hundred and
seventy parameters) -- never by the thread count; each block accumulates into
its own partial, and the partials are added in block order. **Any number of
threads, one included, gives the same answer bit for bit**, and the test asks
exactly that of one, three and four.

It was not always so: the blocks had been cut by the thread count, so that a
threaded run and a serial one agreed only to about 1.6e-12 relative, and
`--normal-threads 1` had been the way to keep the serial sum. With one count
of threads for every command (`-j`, APS-24ID/mxi#1) an answer depending on it
would have been a property of the job's allocation; fixing the blocks by the
data removed both the dependence and the option.

### Refinement on its own is dominated by file I/O

`mxi refine --timing`, on 78618 reflections whose table carries shoeboxes:

    read                       0.293 s   28.7%
    build the target rows      0.032 s    3.1%
    the jacobian               0.251 s   24.5%
    the normal equations       0.111 s   10.9%
    the solve                  0.000 s    0.0%
    the trial residuals        0.110 s   10.7%
    outlier rejection          0.008 s    0.8%
    write                      0.130 s   12.7%
    total                      1.023 s

**Reading and writing are 41 per cent of it**, more than the Jacobian, and
nine tenths of that is pixel data refinement never looks at. The file is
100 MB, of which the shoebox column is 79. The same run on a table with the
shoeboxes stripped:

    read     0.293 -> 0.049 s
    write    0.130 -> 0.042 s
    total    1.023 -> 0.615 s

A third of the run was carrying shoeboxes from one file to another, and almost
none of it was the file. Measured against the floor:

    fread of the same 100 MB       0.055 s   at 1.8 GB/s
    memcpy of 100 MB               0.012 s
    read_reflections               0.310 s

The reader had

    std::string raw((std::istreambuf_iterator<char>(in)), {});

which goes through the stream one character at a time, regrowing the string as
it goes. Sized, resized and read in one go it is 0.148 s. The writer was
growing its output from empty to a hundred megabytes, doubling and copying
everything it had each time; reserved, 0.138 s.

    read      0.310 -> 0.148 s
    write     0.163 -> 0.138 s

A table read and written back is byte for byte what it was, which is the only
check worth making on a change to framing: values that survive a round trip
would survive most ways of getting the framing wrong.

Which is worth saying plainly: refinement's arithmetic is now a smaller part of
`mxi refine` than its file handling, and no amount of threading or device work
on the Jacobian will change that. The cheapest remaining second is in the
reader.

The solve is 0.000 s and that is not a broken timer: it is a Cholesky of a ten
by ten matrix, done a handful of times.

## A card on PCIe

13 November 2026, ferritin, Graeme: an M4 Max integrating in 49 s, a Ryzen 9950X
with an RTX 4060 in 106 s. The device's own work was not the difference: the CPU
never waited for it (0.04 s), and the GPU sat idle much of the run. Profile
fitting's CPU side was 26 s there against 8.5: the boxes copied into pinned
memory for the card, 200 GB in 18.5 s, then 15 s over the 4060's eight PCIe
lanes at 13.4 GB/s. On the M4 the GPU reads the CPU's memory; the same 200 GB is
packed in 2.7 s and the upload costs nothing.

The rest of the gap was memory: the desktop's some 45 GB/s, the M4 Max's several
hundred, and integration passes over its boxes several times. Fixed that day: a
decompressed frame buffer each frame, past what malloc keeps, a page fault a
page (38 million to 7); the boxes' values zeroed twice before being filled.
Integration 95 s. Growing CUDA's pinned and device buffers by half again, not to
each batch, changed nothing measurable. What would move it is structural --
boxes built where the device reads them, so no packing; counts as 16 bits --
`docs/outstanding.md` item 11.

## The threshold a row at a time on the device

21 December 2026, after the CPU's threshold went a row at a time (item 105):
the 16M sweep on the Ryzen 9 9950X in 16.3 s on 32 CPU threads, against 39.9
with `--gpu` on its RTX 4060. The card had become the slower way. Two things
cost it (item 35). The kernels, 8.9 ms a frame, sum every window pixel by
pixel: 49 loads a pixel for stage 0, 25 for stage 1, 121 for stage 2. And the
frame crosses eight PCIe lanes decompressed, 36 MB in 3.2 ms. The CPU's answer
to both was to stream: windows as running sums, a frame never whole. These are
the same two ideas on the device, for CUDA and for Metal, first verified bit for
bit on the CPU, then measured on both on 22 December: the walk is the default,
2.1 times the three kernels' speed on the Ryzen's 4060 and 2.4 on the M4 Max;
decoding on the device did not beat the CPU's threads on either, and is not
used. The parts below are in the order they were written: the guesses first,
"Measured on the M4 Max" and "On CUDA" what came of them.

**The walk** (`src/dext_walk.hh`; `--gpu`'s default now, `--gpu
--whole-frame` for the three kernels). One block a vertical
strip of 108 columns of output by 128 rows, one thread a column of it and of
10 halo columns either side. The thread walks down its column a row at a time
with its windows' column sums in registers -- stage 0's count, sum and sum of
squares over 7 rows, stage 2's background count and sum over 11 -- a row in,
a row out. The block publishes the sums to shared memory and each thread adds
its 7 or 11 neighbours along the row. The erosion is two bit histories in a
register. The work a pixel is constant in the windows' sizes: about 600 SASS
instructions a row-step, 3 barriers, 37 registers and 2.7 KB of shared memory
a block at 16 bits (48 and 5.2 KB at 32), no spills. Counting issue slots, a
16M frame is about 1 ms of a 4060 at perfect issue, against the three
kernels' 7.9 ms measured. A guess, not a measurement: barriers and latency
will cost some of it.

* Verified: `spots_dext_walk_*` run the kernel's phases thread by thread
  against `dext()` on 36 sizes that cross the strips every way, both pixel
  types and wrapping sums, every field the same; two deliberate errors in the
  kernel were each caught. The emulation matches on all 300 insulin frames too
  (547,192 signal pixels).
* The tests use the device's rounding intrinsics (`__fmul_rn` and the rest),
  which are never fused: nvcc's PTX for the walk has no `fma` at all.
* Wired: `mxi find --gpu` (at first behind `MXI_GPU_WALK=1`), both pixel types, in place of
  the three kernels or the fused one. `ctest -R dext_gpu` checks it against
  the CPU; `bench_dext_gpu` times it beside them, with the upload apart.

**Decompressing on the device** (`src/bslz4_device.hh`, `src/bslz4_cuda.cu`,
`bench_bslz4_gpu`). A bitshuffle chunk is a header and independent blocks of
8 KB of pixels. The host walks the size prefixes for an index (a few thousand
reads); on the device one warp takes one block, decodes its LZ4 into shared
memory and undoes the bit transpose into the frame. The warp parses each
sequence together, every lane reading the same bytes, and copies apart. A
back-reference that overlaps what it writes goes in pieces no longer than its
offset. The insulin frames compress 8.6 times and the 16M sweep's about 13
(10 GB in 3600 frames), so the upload on the 4060 would fall from 3.2 ms to
some 0.25. The kernel is 66 registers and 32 KB of shared memory a block of
four warps, 12 warps an SM on Ada: latency-bound, by choice, until measured.

* Verified: `spots_bslz4_device` decodes as `decompress::image()` for blocks
  of 8 elements to the largest a warp takes, last blocks cut short, raw tails
  of 1 to 7 elements, both pixel types; a damaged chunk refused or kept within
  the frame; all 300 insulin chunks the same.
* Not wired into `mxi find`: there the CPU also applies the detector's mask
  and the trusted range to the decompressed frame, which would have to move
  onto the device with it. `bench_bslz4_gpu master.nxs [frames]` times the
  two routes on real frames, and reads every device frame back and compares
  it before reporting a time.

**Found on the way, in the kernels as they are.**

* nvcc fuses the Poisson test's multiply and add, `mean + 3 * sqrt(mean)`,
  in `stage2`, `stage2_direct` and the fused kernel (`fma.rn.f32` in its PTX;
  nvcc's default is `--fmad=true`). The card rounds once where `dext()`
  rounds twice. A pixel whose count sits within an ulp of its threshold can
  fall the other way. Rare -- the 16M sweep's tables agreed -- and mended by
  the intrinsics, as in the walk, or `--fmad=false` for `dext_cuda.cu`.
* Nothing sets the CUDA scheduling flag, so every worker spins in
  `cudaStreamSynchronize` while its frame runs: the `--gpu` run's 865
  CPU-seconds against 40 of wall. `cudaDeviceScheduleBlockingSync` would give
  those cores back, at some latency a frame.

**What to run on the Ryzen**, each against the last:

```sh
cmake -S . -B build -DMXI_CUDA=ON && cmake --build build -j
ctest --test-dir build -R dext_gpu            # the walk against the CPU
build/bench_dext_gpu 4362 4148 20 8           # its kernel time and upload
build/bench_bslz4_gpu master.nxs 200          # decode on the card or the CPU
mxi find --gpu --whole-frame --timing imported.rflx    # the three kernels, 39.9 s
mxi find --gpu --timing imported.rflx                  # the walk: h5diff them
```

**On Metal** (21 December). The same two kernels in `dext_metal.metal`,
`dext_walk_u16` and `bslz4_decode`, transcribed as the three kernels there are
from CUDA's: 16 bits, as everything on Metal, and the tests written as the
kernels above write them, which agree with `dext.cc` under `-fno-fast-math`.
The walk is wired as on CUDA (a pipeline of 128 threads);
`bslz4_metal.cc` is the decoder's host, behind the same `bslz4_gpu.hh`, so
`bench_bslz4_gpu` builds for either. On unified memory there is no upload:
`mxi find` decodes into a buffer the GPU shares, so the decoder's question
on the Mac is its time against a CPU thread's -- item 35 had decompression at
16 per cent of the threads' time there -- and what the threads it frees are
worth.

No Metal compiler here, so three checks instead of one:

* The shader source type-checked as C++ through a shim of the MSL library
  (clean under `-Wall -Wextra`, as the existing kernels are), and the host
  side against Apple's metal-cpp headers with stubs for what Linux lacks.
* The kernels executed as written on the CPU: `tests/spots/metal_on_cpu`,
  a threadgroup as real threads, barriers as `std::barrier`, a SIMD group's
  prefix sums across its threads. Against `dext()` and `decompress::image()`:
  24 synthetic frames through the walk, 72 chunks through the decoder, and 4
  insulin frames through both -- all the same. A deliberate fault in the
  Metal walk failed 15 frames. The harness found one thing, its own: a
  `threadgroup` pointer it turned into a static shared by every SIMD group;
  the decoder indexes its threadgroup array directly now, which is valid
  Metal either way.
* `ctest -R dext_gpu` on the Mac runs the walk against the CPU with the
  rest; it is the first check by Apple's compiler.

**Measured on the M4 Max** (Graeme, 22 December), the 16M sweep of 3600
frames, 16 threads, 164173 spots every way:

| | wall | the threads' time |
| --- | --- | --- |
| CPU, a row at a time | 24.8 s | 343 thread-s decompressing and thresholding |
| `--gpu`, the three kernels | 14.3 s | 126 waiting on the GPU, 61 decompressing |
| `--gpu`, the walk | 5.85 s | 8.7 waiting on the GPU, 61.5 decompressing |

`h5diff` of the walk's table and the three kernels': the time stamps only.
`bench_dext_gpu` on the 16M frame: the walk's kernel 0.82 ms by the GPU's
clock, a frame 1.73 ms round trip, 1174 frames a second from 8 workers --
against 4.18 ms and 284 for the three kernels at their best (both tiles).
So **the walk is Metal's default** (`internal::default_walk()`), and
`--gpu --whole-frame` keeps the three kernels, which `ctest -R dext_gpu` and
`bench_dext_gpu` still run, by name. CUDA kept the three until the walk was
timed on a card ("On CUDA", below: now its default too).

With the walk, decompressing on the CPU is the limit: 69 per cent of the
threads' time, 17 ms a frame a thread with 16 at once (7.7 alone). The first
decoder on the GPU took 2.63 ms a frame by the GPU's clock: faster than a
thread, but the GPU is one device and the walk's 0.82 ms shares it, so not
yet a gain over 16 threads. Its parse read each LZ4 token from device memory,
a chain of dependent reads each waiting on a fetch. Now the SIMD group copies
the compressed block into threadgroup memory first, all lanes at once, and
parses from there; a block that compresses less than twice (over the 4 KB
stage; the 16M sweep's are 12 times) is declined and the frame left to the
CPU. `bench_bslz4_gpu master.nxs 200 16` decodes the same frames by 16
threads through the GPU and then on 16 CPU threads, wall against wall: the
number that decides whether `mxi find` should decode on the GPU.

It decided no, on Metal (Graeme, 22 December, the 16M sweep's first 200
frames, 16 workers): the GPU 333 frames a second, the CPU 1279. Staging made
one frame slower, not faster -- 3.37 ms against 2.63 -- so the dependent
reads were not the cost; the parse's serial chain and the transpose's byte
writes are the likelier, and not worth chasing. 16 CPU threads decode
faster than the walk thresholds (1174 frames a second from 8 workers), so on
the M4 Max the GPU is better spent on the threshold alone, and the frame
stays the CPU's to decompress. The decoder stays as a bench
(`bench_bslz4_gpu`), not called by `mxi find`: on CUDA the question is
different -- the 4060's 36 MB upload over eight PCIe lanes, 3.2 ms a frame,
against a 2.8 MB chunk -- and measured since, "On CUDA", below: a near tie,
not used either.

**What to run on the M4 Max**, each against the last:

```sh
cmake -S . -B build -DMXI_METAL=ON -DMETAL_CPP_DIR=... && cmake --build build -j
ctest --test-dir build -R dext_gpu            # the walk against the CPU
build/bench_dext_gpu 4362 4148 20 8           # beside the three kernels
build/bench_bslz4_gpu master.nxs 200 16       # the decoder against 16 threads
mxi find --gpu --whole-frame --timing imported.rflx    # the three kernels
mxi find --gpu --timing imported.rflx                  # the walk: h5diff them
mxi find --timing imported.rflx                        # the CPU, a row at a time
```

The rule (item 43): judged against every CPU thread on its machine -- 16.3 s
on the Ryzen -- and recorded if it loses. If the walk's kernel time falls under the upload's
3.2 ms, the upload is the limit, at some 310 frames a second, and decoding
on the card is next. Wiring that into `mxi find` means the pixel mask and the
trusted range on the device too.

### On CUDA (22 December)

Measured by Graeme on the Ryzen 9950X and its RTX 4060, the 16M sweep:

| | per frame (`bench_dext_gpu`) | 8 workers | `mxi find --gpu`, 3600 frames |
| --- | --- | --- | --- |
| the three kernels, at best | 12.25 ms (8.9 of kernels) | 109 frames/s | 39.9 s |
| the walk | 4.60 ms (1.16 of kernel) | 308 frames/s | 18.6 s |

The same 164173 spots from 6743635 signal pixels. So **the walk is CUDA's
default too**, both pixel types. `--whole-frame` chooses between them on the
GPU as it does on the CPU: `mxi find --gpu --whole-frame` runs the three
kernels, the reference (no environment variable: `MXI_GPU_WALK`, which
switched it while it was tried, is gone). `ctest -R dext_gpu` and
`bench_dext_gpu` still run both by name.

It does not beat the CPU on this machine: 18.6 s against 16.3 for 32 threads
a row at a time. The upload, 2.73 ms a frame at about 13 GB/s on eight PCIe
lanes, caps the card at some 368 frames a second, but the run made 197: the
32 threads spent 297 thread-s decompressing, 82 ms a frame each against
5.6 ms for one thread alone (`bench_bslz4_gpu`'s 16 CPU workers, 31 ms
each). Decompressing whole frames to memory is bound by the memory's
bandwidth here, which the row-at-a-time CPU path, whose rows stay in cache,
does not touch. On the card, `bench_bslz4_gpu` with 16 workers decoded 481
frames a second against the CPU's 516; decoding on the card, and running it
beside the CPU's workers, were considered and left alone -- too much
machinery for the gain. `--gpu` stays opt-in; the CPU is the default.

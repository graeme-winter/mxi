# The detector's modules where they are

STATUS: built, 1 January 2027. `mxi import`, `mxi refine` and `mxi process`
take `--metrology FILE`, which `mxi-modules` measures
(github.com/graeme-winter/mxi-diagnostics).

mxi has a detector as one flat panel, its modules on one grid of pixels with
gaps of whole pixels between them, as the master file says. The modules are
mounted to some hundredths of a millimetre of that. Sixteen crystals of
insulin, on one EIGER2 16M in one day, place 28 of its 32 modules: out by 0.14
pixels rms, 10 microns, beyond a trend they share; the gaps across 0.1 to 0.4
pixels wider than stated; and the right-hand modules turned by 0.3 to 0.9 mrad.
Refinement moves the one panel and can take up none of it.

```sh
mxi-modules */refined.rflx --metrology modules.json    # many data sets, one detector
mxi process master.nxs --metrology modules.json
mxi refine indexed.rflx --metrology modules.json       # or from refinement on
```

## The model

What belongs at a place P on the ideal grid, in pixels, is recorded, in the
module that holds P, at

    p = P + shift + turn x (P - centre)

with the module's own shift and turn about its centre, the turn positive from
fast towards slow: at a distance u along fast and v along slow from the centre,
turn x is (-turn v, turn u). That is observed less calculated, module by module,
which is how it is measured. A gap is half each neighbour's. Heights and tilts
of modules are not in it: fitted to the insulin they took 1 per cent off.

It is the last step from millimetres to pixels, after the parallax, and the
first from pixels to millimetres (`src/metrology.hh`; `Panel::mm_to_px`,
`px_to_mm` and the Jacobian in `src/geometry.cc`; the refinement target at either
precision, `src/target.hh`), so that indexing, refinement, prediction, the
profiles and integration have it, each pixel by its own module.

- The detector's entry in the experiments keeps it, as mxi_modules in the
  panel, and every step after carries it. DIALS has no such thing and does not
  read it: positions in pixels are still what was recorded, but its own
  predictions from the file will not have the modules. DIALS' way is two maps of
  offsets, a number each a pixel, beside the image set.
- `mxi refine --metrology` takes the place of any the file has. The observed
  positions in millimetres are made again, which refinement otherwise never
  does (`docs/conventions.md`): they are the model's reading of the pixels.
- **Not on the device**: with modules, `mxi integrate --gpu` says so and fits on
  the CPU (item 111 of `docs/outstanding.md`). `mxi find --gpu` is not touched.
- Without `--metrology` every step's output is byte for byte what it was (ins10,
  each column of each step's file).

## The file

JSON, `schema` "mxi-metrology/1": `image_size`; `count`, the modules along fast and
slow; `size` and `gap`, in pixels; and `modules`, each with `across` and `down` from 1,
`shift_px` (fast, slow) and `turn_mrad`. All of them must be there, and make up
the image. `placed` is whether a module was measured: one no spot reached is given
the trend the others share, and not nought, which would leave it out of step
with its neighbours. What else the file says -- e.s.d.s, spots, the data sets it was
made from -- is for whoever reads it. A detector of another size is refused.

It belongs to one detector, and to as long as nobody has moved a module: made
again after a repair, and judged by data that had no part in making it
(`mxi-modules A B C --test D E`).

## What it does

Insulin on I03's EIGER2 16M, 360 degrees at 201 mm, the modules placed by ten other
crystals of the day; `mxi refine`, before and after:

| | as it was | `--metrology` |
| --- | --- | --- |
| RMSD over what each used, x and y, pixels | 0.241, 0.290 | 0.139, 0.220 |
| reflections used | 165520 | 159039 |
| RMSD over the same 165520, pixels | 0.274, 0.303 | 0.211, 0.269 |
| median miss over the same, pixels | 0.293 | 0.180 |
| of the residual, what goes with place on the detector, pixels | 0.152, 0.136 | 0.038, 0.038 |
| RMSD in rotation, images | 0.209 | 0.202 |

More are rejected after because the limit is four times a smaller spread. The
cell moves by 0.01 per cent, and is no nearer cubic.

`mxi-qa`, which predicts from the file by code of its own, finds mxi's positions to
0.000 pixels with the modules as without.

ins10, 30 degrees, its modules placed by its own spots: RMSD 0.295, 0.230 pixels to
0.222, 0.149; the mean profile correlation 0.829 to 0.841; the merging
statistics the same -- R_meas 0.041, CC1/2 0.999. **Not shown yet**: that
intensities are better for it, on data with more to gain -- a large detector,
small spots, high resolution.

Tests: `tests/test_metrology.cc`, `python/tests/test_metrology.py`.

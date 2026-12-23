# mxi triage: what the data say of twinning

`mxi triage` is mxi's phenix.xtriage (Zwart, Grosse-Kunstleve & Adams; CCP4
newsletters 42 and 43, 2005), begun: what the scaled intensities say of
twinning, run after scaling.

```sh
mxi triage scaled.rflx
mxi triage scaled.rflx --d-min 3      # the twin tests to 3 A
```

Its methods are xtriage's where they are right, and its own where xtriage's
choice is a quirk or arbitrary: the conclusions should be xtriage's, the numbers
may differ a little (as mxi's do from DIALS's elsewhere); for xtriage's own
numbers, run xtriage. Each difference, and why, is listed below.

Every crystal's scaled observations are merged, as `mxi correlation` merges
them -- scaled, not outliers, partiality at least 0.4, cctbx's merging of
equivalents -- in the file's space group, Friedel mates together, the cell
regularised to the group. Its output is also in `mxi_triage.log`.

## The data used

As xtriage's, from its source (cctbx's mmtbx/scaling: data_statistics.py,
twin_analyses.py, absolute_scaling.py, twinning.h):

- **Prepared first**, as xtriage's wilson_scaling prepares them for its twin
  analysis: over d*^2 0.008 to 0.690, put on an absolute scale with the
  fall-off of an anisotropic Wilson model removed, its f2(s) left in -- the
  model fitted by maximum likelihood as `mxi symmetry` fits it (laue.hh),
  the reflections taken as P1's, all acentric, which matters little to the
  scale and B -- and its possible outliers removed: E^2 / eps by the kernel
  normalisation below, an outlier where its Wilson probability is below 1e-6
  or the chance that the largest of n is as large is below 0.1. Sharpened,
  the H test's strongest half is chosen across resolution, not from the low
  resolution that raw intensities favour.
- **The range**: 10 A to a limit chosen from the data's strength -- the data's
  whole range in 15 shells of equal volume; of those finer than 3.5 A, from
  low resolution, the last in which more than 85 per cent of the reflections
  possible have I > 3 sigma, before the first that has not; 3.5 A where none
  has (`--d-max`, `--d-min`).
- **Normalisation**: <I/eps> by a Gaussian kernel -- as wide as the d*^2 of
  the 50th reflection from low resolution, less the least -- at 23 Chebyshev
  nodes, a 13-term Chebyshev series fitted to its log; E^2 = I / (eps times
  that), as E^2 is defined.
- **Every E^2** for the moments and N(z), negative ones too; the positive only
  for the L test, which needs I1 + I2 above zero.

## Anisotropy

Reported first, before the twin tests (22 November): how the data fall off in
different directions, and how far they reach in each.

**The B tensor.** The anisotropic Wilson model the twin tests' data are
sharpened by -- k f2(s) exp(-h.beta.h), fitted by maximum likelihood over d*^2
0.008 to 0.690 (`laue.hh`) -- as the B tensor in A^2, B_cart = 2 B^-T beta B^-1
with B Busing and Levy's (s = B h, |s| = 1/d), so that a B of 20 in every
direction is an intensity falling as exp(-20 / 2d^2). The merged data are an
asymmetric unit, a wedge, and a tensor fitted to a wedge need not have the
crystal's symmetry -- cubic insulin's came out 28, 21 and 19 A^2 -- so it is
averaged over the point group, beta to R beta R^T, as xtriage constrains it. Its
principal values, the B along each principal direction, with the directions
against a*, b* and c*.

**The shape.** Principal values within 0.5 A^2, or 2 per cent of B iso, are
taken as one, their directions then arbitrary and not given: all three one is no
anisotropy, one line (cubic must be); two one is a unique axis and the plane
across it (tetragonal, trigonal and hexagonal must be); otherwise three
directions.

**How far the data reach.** Along each direction, the resolution at which the
merged mean I/sigma falls below 2, in shells of equal count of the reflections
within 30 degrees of it -- for the plane, within 30 degrees of the plane -- each
merged reflection standing for its symmetry equivalents and Friedel mates, so
that a direction pointing out of the asymmetric unit finds its own; and the same
over every direction, to compare. What users ask of anisotropy, which the B
tensor alone does not say.

**Its limit.** The fit takes negative intensities as zero, so where the data's
noise is comparable with their mean -- the steep directions, at high resolution
-- a noise floor flattens the fall-off and the anisotropy is underestimated: on
synthetic data with B 10, 20 and 40 A^2, the spread found was 30 with sigma
small, 25 with sigma 3, 15 with sigma 30. The reaches do not suffer from it.

On the 30 degree insulin set:

```
Anisotropy: none -- the Wilson model's B 22.6 A^2 in every direction (within 0.0 A^2); the data reach 1.63 A
  reach: where the merged mean I/sigma falls below 2
```

## Statistics that do not depend on twin laws

| | acentric untwinned | perfect twin | centric untwinned | perfect twin |
| --- | --- | --- | --- | --- |
| <I^2>/<I>^2 | 2.000 | 1.500 | 3.000 | 2.000 |
| <F>^2/<F^2> | 0.785 | 0.885 | 0.637 | 0.785 |
| <\|E^2-1\|> | 0.736 | 0.541 | 0.968 | 0.736 |

**N(z)**, the cumulative distribution of E^2 against Wilson's -- 1 - exp(-z)
acentric, erf(sqrt(z/2)) centric: twinning makes the acentric curve
sigmoidal.

**The L test** (Padilla & Yeates 2003): L = (E1^2 - E2^2) / (E1^2 + E2^2)
for each positive acentric reflection and a neighbour h + (dh, dk, dl), each
even, |dh|+|dk|+|dl| 2, 4 or 6 -- tried in an order drawn afresh for each
reflection, to the first measured, and none the lattice's own symmetry relates
to it. Untwinned, <|L|> 1/2 and <L^2> 1/3; perfectly twinned 3/8 and 1/5. Its
**multivariate Z score** is xtriage's: the distance of (<|L|>, <L^2>) from the
mean of some 1200 PDB data sets, (0.4851, 0.3164), by their covariance -- how
far from typical good data, not a test against the ideal values, so not
growing with the number of pairs: a test against the ideal values flags the
smallest departure of a large data set.

## Twin laws

The rotations the lattice's metric allows within 3 degrees' obliquity (Le
Page; `--max-delta`) beyond the space group's point group, one for each
coset, a two-fold where there is one -- merohedral where it keeps the cell's
metric exactly. For each, on the intensities as merged: **R obs**, sum |I1 -
I2| / sum |I1 + I2| over every reflection with a mate, centric too, each from
both sides (about 0.5 for unrelated intensities, small for equal ones); and
**the H test's twin fraction** (Yeates 1997), from the strongest half of the
acentric pairs by I1 + I2, <|H|> = 1/2 - alpha.

## The summary

As xtriage's (twin_results_interpretation): the intensity statistics are
abnormal where Z is 3.5 or more **and** <|L|> is below 1/2, as twinning moves
it; the data are called twinned only where they are and a twin law is
possible.

- Abnormal, a twin law possible: twinning could be why; the largest H-test
  fraction is given.
- A twin law's pairs nearly equal (H-test fraction over 0.4) while the
  statistics are not abnormal: a symmetry element missed, more likely than a
  twin.
- Abnormal with no twin law possible: something else.
- Z 3.5 or more with <|L|> 1/2 or more: a spread wider than good data's, which
  twinning never makes -- translational NCS can.
- Otherwise: no twinning is suspected.

## Where it differs from xtriage, and why

Chosen, as more nearly right:

- **eps divided out of E^2.** xtriage's normalised intensities leave it in, so
  that the acentric reflections on a rotation axis come out eps times too
  strong: a perfect twin in P 4 gives <I^2>/<I>^2 1.58 by its way, 1.5 by
  this.
- **Every E^2 in the moments and N(z).** xtriage keeps the positive only,
  which takes the weakest reflections out -- as twinning does -- and lowers
  N(z) at small z, the more the weaker the data.
- **The L test's neighbours.** None the lattice's own symmetry relates to the
  reflection: such pairs are not independent, and where a symmetry was missed
  they are equal, L 0, as if twinned. And each reflection's neighbours tried
  to the first measured, where xtriage draws one and gives up if it is
  missing: more pairs, no bias.
- **The range's limit at the first shell too weak.** xtriage takes the finest
  shell strong enough wherever it lies -- one beyond a weak shell by chance --
  and its loop leaves the last shell out.

Approximate here:

- **The Wilson fit before the twin tests**: `mxi symmetry`'s, the reflections
  taken as P1's; xtriage's knows each one's epsilon and centricity.
- **The H test's fraction**: from <|H|>; xtriage reports a fit to the
  cumulative distribution of H, the two agreeing to 0.001 on insulin.

Arbitrary:

- **The L test's draw of neighbours**: another random generator. The Z score,
  its covariance from real data sets small, magnifies the difference: <|L|>
  0.482 against 0.487 on insulin gave 2.34 against 0.63.
- **A twin law's name**: the same law, perhaps another member of its coset --
  -h,-l,-k here where xtriage writes -l,-k,-h for I 2 3, related by the
  three-fold.

Unexplained, so far: the centric <I^2>/<I>^2 on the same insulin data, 3.27
here against xtriage's 2.85, where the centric N(z) agreed -- a few of the
strongest centric reflections, not the bulk, and not outliers (xtriage removed
none). Their merging is the next place to look: xtriage merged mxi's
scaled.mtz itself. With 1.3.6 the 30 degree insulin set gives 2.88 over the range
it chooses, 10 to 2.21 A, and 2.98 to 1.70 A: xtriage to be run on the same file
again before looking further.

## Tested, and to come

Tested on intensities drawn as Wilson's statistics have them, where every
figure has a known value: untwinned, twinned at 0.3 and perfectly by a
merohedral law, and P 4 2 2 data taken as P 4 (`tests/test_triage.cc`); and
end to end, on scaled files of such intensities, merged as the command merges
them (`python/tests/test_triage.py`). Compared with xtriage on the same
insulin data, I 2 3 -- mxi's scaled.mtz given to it: the same range, 10 to
1.70 A; the acentric moments within 0.01; N(z) to the third figure; <|L|>
within 0.005; R obs 0.493 against 0.497; the same twin law; both untwinned --
all before the data's preparation was ported, which changes R obs and the H
test most; to compare again.

To come: the Britton plot and xtriage's maximum-likelihood twin fraction;
translational NCS from the Patterson; anisotropy corrected first; Wilson
statistics and outliers; the data's health -- low-resolution completeness,
ice rings, anomalous measurability.

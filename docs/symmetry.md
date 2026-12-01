# Symmetry

STATUS: `mxi symmetry` works on one sweep, on several of one crystal indexed
together, and on crystals indexed apart, brought to one setting by cosym first
(`docs/correlation.md`; `--no-cosym` to pool them as they are). For a small
molecule, `--small-molecule`: every space group with the Patterson group found,
centrosymmetric too ("Small molecules", below). Not yet: sweeps on much
different scales, which would want each normalised before they are pooled.
`docs/outstanding.md` has the whole list.

**Several sweeps** are pooled, as dials.symmetry takes them: every sweep's
observations, each placed in the rotation by its own sweep's scan, merged in P1
together, and every experiment reindexed alike. Each must have a crystal, and
their cells must agree to 2 per cent -- the lattice is the first's -- which
joint indexing gives them; otherwise refused, with the reason
(`docs/multi-sweep.md`).

`mxi symmetry` finds the Laue group and space group of one sweep's integrated
data and writes the data reindexed into them, as dials.symmetry does.

**The cell is made the group's**, as dials.symmetry leaves it: a = b = c and
every angle 90 degrees for cubic, a = b for tetragonal, alpha = gamma = 90 for
monoclinic, and so on. The real-space metric is averaged over the group's
rotations, (1/n) sum R^T G R, as cctbx's `average_unit_cell` does -- which needs
no table of crystal systems and holds in any setting -- and the crystal's
orientation kept: A = U B, U kept and B made anew from the averaged cell, at
every scan point too. On insulin, 77.905 A on every edge and 90 degrees, to
1e-13 at all 301 points. `reindex` does it, so `mxi scale --change-of-basis`
does too.

## Refinement in the group (1 December, graeme-winter/mxi#2)

The cell made the group's above is an average of a cell refined without the
group's constraints, and not the cell integration predicted from. A crystal
can now be refined in its group instead:

    mxi index strong.rflx --known-cell 78,78,78,90,90,90 --space-group I213
    mxi refine indexed.rflx                       # constrained to I 21 3
    mxi refine indexed.rflx --space-group P1      # not constrained

**Indexing.** `--space-group` (or `--known-space-group`, its older name,
which had used only the centring) takes the reduced cell the basis search
found to the group's reference setting, before the indices are assigned:
`group_setting` in `src/symmetry.cc` finds the lattice's symmetry within 5
degrees of obliquity, of its subgroups those whose Patterson group is the
group's, and their reference settings, as `mxi symmetry` does; with
`--known-cell`, of those and every permutation of their axes with signs that
keeps the Patterson group, the setting whose cell is nearest the one given --
its edges taken as given, so P 2 2 21 with a cell of 50, 60, 40 A has its
screw axis along the 40. The known cell must have the group's form. The
macrocycles then refine the crystal constrained to the group. On the insulin
sweep: b+c,a+c,a+b from the reduced cell, 77.989 A, 98.2 per cent indexed, as
in P 1.

**Refinement.** `mxi refine` constrains each crystal to the group its file
records (`space_group_hall`, in the crystal's own setting) -- P 1, as indexing
leaves a crystal without a group, constrains nothing, and is refined exactly as
before, bit for bit -- or, given `--space-group`, reindexes it into that
group's reference setting first (sweeps of one crystal taking one change of
basis where it fits them all). The cell is parameterised by the independent
components of the reciprocal metric G* that the group's rotations leave
unchanged, R G* R^T = G*: the image of the group's average over the six
components, as cctbx and DIALS constrain it, found from the rotations alone --
1 parameter for cubic, 2 for tetragonal, hexagonal and rhombohedral, 3 for
orthorhombic, 4 for monoclinic -- and the orientation by three small
rotations; at every scan-varying control point alike (`src/cell_constraint.hh`).
The Jacobian and the normal equations stay in the nine elements of A, where the
analytical derivatives are checked against the finite differences; they are
taken to the constrained parameters through dA/dp, analytical, which the tests
hold to finite differences of the step itself for every crystal family; each
step is made exactly, so the form is kept to rounding. A scan-varying crystal
is written as its samples at the scan points, each given the group's form, as
the spline's weighted sum of control points has it only to a part in a million.

On insulin (ins10_1, the reference chain's `strong.rflx`), scan-static:

    refined in   parameters   RMSD x, y (px)   z (images)   distance    cell
    P 1          17           0.299  0.238     0.247        170.059     67.463 67.521 67.471, 109.51 109.43 109.52
    I 21 3       12           0.501  0.427     0.252        170.278     77.9955

The constrained cell agrees with the cell from two-theta, 77.99264(4) A on
36 crystals, where P 1's is the volume of 77.91; the RMSDs are worse, and
the distance a fifth of a millimetre longer. The P 1 cell's 0.08 per cent of
anisotropy -- DIALS's P 1 cell has it too, 67.424 67.468 67.475 -- is the
freedom the issue expected to be taking up errors elsewhere in the model; what
it takes up is not yet known (`docs/outstanding.md`, item 14). Scan-varying,
constrained: a = b = c, 77.9954 to 77.9973 A over the scan, every angle 90.

## Running it

    mxi symmetry integrated.rflx      # symmetrized.rflx

or from and to the DIALS pair, as `docs/rflx.md` describes:

    mxi symmetry integrated.expt integrated.refl \
        --output-expt symmetrized.expt --output-refl symmetrized.refl

`--max-delta D` sets the lattice's tolerance in degrees of obliquity (2). It
prints what it merged and to what resolution, each symmetry element's score,
every subgroup's, the space groups judged by their absences, and the choice.

## How it works, and against dials.symmetry

1. **The lattice's symmetry**, by gemmi's implementation of Le Page's method,
   within 2 degrees; its subgroups, from the closures of every pair of
   rotations; each named in its reference setting by a search over short
   lattice vectors along the group's axes -- and for a group of one axis those
   it reverses or that lie perpendicular to it -- since gemmi names a group
   only in a tabulated setting.
2. **Each element and each subgroup scored** as Evans (2011) A1 and A2, read
   from dials.symmetry's source: elements counted as it counts them, 17 for
   m-3m; E(CC; S) and sigma(CC) estimated as it does. Intensities merged in P1
   and normalised as dials.symmetry's ml_aniso normalises them: an anisotropic
   Wilson model, E(I) = k f2(s) exp(-q.b) with q the six products of the
   indices, fitted by Wilson's maximum likelihood over cctbx's window, d*^2 from
   0.008 to 0.690, and the intensities divided by k and the exponential -- the
   atoms' own fall-off, f2, left in, so that the strong reflections still weigh
   most in a correlation. f2 is carbon's, nitrogen's and oxygen's mean, and
   nothing else of cctbx's protein model -- no solvent ripple, no content from
   a Matthews coefficient -- so a weak prior, near right for a small molecule
   too (Graeme's choice of the options, October 2026). It was quasi-
   normalisation by resolution shells, which flattened every resolution to one
   and gave the noisiest pairs the weight of the best: on a P 4_1 crystal, 43.6,
   43.6, 212 A, the identity's CC 0.776 where dials.symmetry has 0.95 on the
   same data, the 4-fold's 0.656, and P 1 chosen. Now 0.842 and 0.841, P 4/m by
   0.791 against 0.154, and P 4_1. The B fitted, 52, 54 and 84 A^2 along a*,
   b*, c*, is larger than dials.symmetry's 4 to 8, its protein model taking more
   of the fall-off as the atoms', so mxi's CCs lie between the shells' and
   dials.symmetry's. Insulin I 2 3, the small molecule P 4 2 2, as before. The
   Wilson outliers are still found from E^2 by shells, as dials.symmetry finds
   them.
3. **The space group** from the absences, among the chiral groups with that
   Patterson group -- or, with `--small-molecule`, every group with it,
   centrosymmetric, mirrors and glides too: consistent if what it forbids beyond
   its centring has mean I/sigma of 3 or less, and of those the one explaining
   most; a tie to the lowest number, the others reported as indistinguishable.
   With `--small-molecule` a tie goes first to the groups whose centre of
   symmetry agrees with mean |E^2-1| -- intensities over their shell's mean --
   nearer 0.968 (centrosymmetric) or 0.736 (not), the value reported, and said
   to be a weak guide outside 0.6 to 1.2, where Wilson's statistics do not hold.

On the 300 image sweep, integrated here:

                          here              dials.symmetry
    Patterson group       I m -3            I m -3
      likelihood          1.000             0.879
      NetZcc              9.42              6.79
      CC, CC-             0.99, 0.04        0.89, 0.18
    reindex operator      b+c,a+c,a+b       b+c,a+c,a+b
    space group           I 2 3             I 2 3
                          (I 21 3 indistinguishable by absences under I)

The candidates are the same Patterson groups with the same multiplicities as
dials.symmetry lists; monoclinic ones are named C 1 2/m 1, the reference
setting, where dials.symmetry gives I 1 2/m 1. mxi scale on symmetrized.expt
with no options gives merging statistics identical, and scaled.refl
byte-identical, to mxi scale given the space group and change of basis by hand.
The cell is written reindexed but not constrained: 77.93 77.90 77.89 A where
dials.symmetry reports 77.898 (before the cell was made the group's, and before
refinement in the group, below).

**Cosym only for crystals indexed apart** (13 October). Crystals indexed
together are in one setting, whatever refinement did after: their orientations
at the goniometer's datum agree. Each crystal's U, from A = U B, against the
first's; all within 5 degrees (`--same-orientation`), and cosym is not run.
It had been run whenever the crystals' A differed at all, and on Graeme's four
sweeps of one small-molecule crystal -- P 4 2 2, 6.85 6.85 6.92 A, a lattice all
but cubic -- it reindexed one by a false cubic rotation, -l,k,h, its cosines
0.42 and 0.40, and the symmetry came out P 4 3 2. Two half-sweeps of insulin,
refined apart: within 0.047 degrees, no cosym; the two insulin crystals of
ins2_27: cosym, as before.

**A monoclinic cell's axes, as the convention orders them** (13 October). Of
the settings that fit a monoclinic Patterson group, the one with the fewest
coefficients, then beta nearest 90, then beta not acute, then a no longer than
c -- cctbx's best cell, which dials.symmetry reports -- and only then the
fewest minus signs in the operator. Graeme's 6S0R: dials.symmetry's P 1 2/m 1,
50.287 183.849 109.941 A, beta 94.234; mxi had 110.075 183.899 50.214, the two
settings b,c,a and a,-c,b alike in coefficients and beta, and the tie-break on
minus signs taking the first (tests/test_lattice.cc). Choosing I 1 2/m 1 over C
1 2/m 1 when its beta is nearer 90 is another question, outstanding item 19.

**Any other lattice's axes in order of length** (20 October). Of the settings
with the fewest coefficients, those with a <= b <= c -- counted as the pairs of
axes out of order, lengths within half a per cent equal -- before the fewest
minus signs. Every permutation of an orthorhombic cell had tied, and the
first found won: a small molecule's 5.422 8.131 12.023 A, already in order,
reindexed c,a,b to 12.023 5.422 8.131 (Graeme). Now b,c,a from that file back
to 5.444 8.108 11.989, and a cell in order left as it is. Half a per cent,
because a refined cubic cell's edges differ in their hundredths: compared
exactly they outranked the minus signs, and insulin's b+c,a+c,a+b became
-b-c,a+b,a+c. A group's unique axis (tetragonal, hexagonal) has already decided
which permutations are candidates. Test: tests/test_lattice.cc.

## A dataset measured to the corner: two simplifications undone

On a sweep dials.symmetry called I m -3, mxi symmetry chose P -1: the true
three-folds scored CC 0.27 where dials.symmetry has 0.97. The lattice's rotations
were right -- they keep the cell's metric to 0.2 per cent, transposed they are
167 per cent off -- and the difference was in the data scored:

* **No resolution limit.** dials.symmetry scores to a limit from the data, the
  finer of CC half above 0.6 and <I>/<sigma> above 4 (1.68 A there); this scored
  to the detector's corner, 176220 reflections with mates merged where
  dials.symmetry kept 173252 with mates apart, most of them beyond the
  diffraction. Quasi-normalised -- as it then was -- noise weighed as much as
  signal in a correlation.
  Now the same limit, with dials.symmetry's other filters: observations with
  I/sigma below -5, and Wilson outliers of E^2 16 or more.
* **Friedel mates merged.** The identity then compared each reflection with
  itself and gave CC 1 exactly, and E(CC; S), the CC a true element is expected
  to reach, was set from that. With mates apart the identity compares I(h) with
  I(-h) and measures it: 0.987 on the 300 image sweep, where dials.symmetry has
  0.979.

A test plants m-3 in strong reflections to 3.5 A and pure noise beyond: without
the limit it finds P -1, as that sweep did, and with it I m -3. The 300 image
sweep still gives I m -3, b+c,a+c,a+b and I 2 3. The limits differ from
dials.symmetry's -- 1.85 A from <I>/<sigma> there, 2.46 in dials.symmetry, which
fits a curve where this takes the last shell above the threshold.

After the fix that sweep gives I m -3 at likelihood 0.998, from 1.71 A where
dials.symmetry used 1.68, E(CC; S) 0.871 against 0.879, and I 2 3.

## The indexing ambiguity

On that sweep dials.symmetry reindexed by a+b,a+c,-b-c and this by b+c,a+c,a+b.
In the conventional cell dials.symmetry's axes are these as (c, b, -a): a
four-fold about b, which is in the lattice's m-3m and not in the crystal's m-3.
The two tables are on opposite sides of the indexing ambiguity m-3 has in a
cubic lattice. For one sweep either is right and scales the same; symmetrized.refl
is not index for index the same as dials.symmetry's, and sweeps -- or a sweep
and a reference -- must be put on the same side before they are merged.

For several crystals that is done: `mxi symmetry` runs cosym (Gildea &
Winter, 2018; `src/cosym.cc`) before it pools experiments whose crystals are
not one model -- each crystal's intensities merged in P1 and normalised,
correlated with every other's under every rotation of the lattice, the
matrix's leading eigenvectors, and each crystal reindexed into the first's
setting. On two crystals of insulin it chose the same coset as dials.cosym
(`docs/multi-lattice.md`). `--no-cosym` pools them as they are. Sweeps of one
crystal, sharing one crystal model, are left as they are.

## A reference structure: --reference (27 November)

    mxi symmetry integrated.rflx --reference model.pdb      # or model.cif

A model of the crystal settles the ambiguity against the model itself, so that
crystals -- or structures, a ligand series say -- come out indexed as the model
is, and as each other, from the outset (Graeme, 27 November: for cases with an
indexing ambiguity and several structures). After the space group is chosen and
the data reindexed into its setting, the model is read (PDB, or mmCIF where the
name ends .cif or .mmcif, by gemmi), its cell checked against the data's --
edges within 3 per cent, angles within 2 degrees, or refused, saying both -- and
the data merged in P1 are correlated with the model's |F_calc|^2 (IT92 form
factors, by direct summation, hydrogens left out) under each of the lattice's
indexings: its rotations, one of each class the space group and Friedel's law
cannot tell apart, each named by its simplest member (k,h,-l, not -h-k,k,-l). Up
to 4000 reflections between 10 and 3 A, the data's finest if coarser, drawn the
same on every platform; intensities and |F_calc|^2 each over their mean in ten
shells. The best is chosen, and every crystal reindexed by it: after cosym, they
share one setting, and the reference picks that setting's indexing for all.

The model's space group is taken where it has the point group chosen and the
absences cannot tell it from that one -- P 61 for P 65, which the absences of
00l cannot separate -- else kept, saying which. The margin between the best
indexing's CC and the next is reported in standard errors, the difference over
sqrt(2 / n), and a warning given under 5. The summary records the indexing and
its correlation.

Refined 28 November on Graeme's twenty A71EV2AZ crystals against 9FGO, each
alone: every one chose h,k,l, by 0.15 to 0.65, but its CC ran from 0.28 to 0.75
with things that have nothing to do with the indexing -- the c axis (9FGO's is
78.93 A: the crystal at 78.10 agreed best, 0.75, the two at 76.7 some 0.15 below
what their B factors alone suggest) and the B factor with its anisotropy (B
along c* 15 to 30 A^2 below a* and b*; at one c the CC fell from 0.6 at B 32 to
0.28 at 63). So the data are now normalised for their anisotropy first, by the
same anisotropic Wilson model the scoring uses (normalise, laue.hh), the model's
|F_calc|^2 having none; the range is 10 to 3 A by default (--reference-d-max,
--reference-d-min) -- coarser the bulk solvent the model lacks decides the
agreement, finer the cell's differences and the B factors; and the warning is on
the margin's significance, where it had been on a CC under 0.3, which those
crystals showed varies for reasons apart from whether the choice is right.

Tested (tests/test_reference_model.cc) with a model in P 61 and data planted
under the other indexing: found as k,h,-l, correlation 1.000 against 0.286, and
the change of basis maps every index as the rotation does; data indexed as the
model keep h,k,l; P 6 2 2, which has the lattice's whole symmetry, offers one
indexing; a cell 8 per cent longer is refused. On real data it has yet to be
shown -- the A71EV2AZ crystals against 9FGO the case it was asked for.
Status (28 November): available, and under evaluation for robustness by Graeme.
After the changes above it worked better on the twenty crystals. On the three
best-matched sets the CC with 9FGO is about 0.63 pooled and about 0.58 for each
alone -- high for 4000 reflections, and consistent with Pointless in dimple's
run on the same data: [h,k,l] CC 0.467, [k,h,-l] 0.080, over 35,740 reflections
to 1.36 A, cell difference 0.8 A. The same shape; mxi's correlation higher for
the narrower range and the anisotropy taken out. What is still to be learned is
where it fails: models less like the crystal, twinned data, fewer and weaker
reflections, a cell further from the model's (docs/outstanding.md item 103).

## The resolution limit

The CC half limit is the scaling's own (`docs/scaling.md`): the tanh fit of
dials.estimate_resolution, at 0.6 as dials.symmetry sets it -- 2.14 A on the
300 image sweep. The <I>/<sigma> limit, above 4, is still the last of 20 shells
above it, where dials.symmetry fits a curve: 1.85 A there, against 2.46.


## Threads

Scoring the symmetry elements and naming the subgroups run on every thread,
`--threads N` to limit them: each element is scored into its own slot and each
subgroup named into its own, the table printed after in order, so the answer
is the same bits on any number of threads (`tests/test_laue.cc`). A reflection's
mates under an element are found by hash on the packed Miller index, and the
merge in P1 sums by hash and then sorts as the ordered map it was gave its
order -- each index's sums gathered in observation order either way. Before,
all of it ran on one thread with ordered-map lookups: on a dense ferritin data
set with 32 threads, 17 s on one core.

## Small molecules

Small molecules are in scope (Graeme, 13 November 2026). Their crystals need not
be chiral, so `mxi symmetry --small-molecule`, and `mxi process
--small-molecule`, consider every space group with the Patterson group found:
for R -3 m, R 3 2, R 3 m, R 3 c, R -3 m and R -3 c, where a macromolecule's
candidate is R 3 2 alone. Everything after symmetry works from the group's own
operations -- merging, centric flags, absences (glides too), the Friedel pairs,
which in a centrosymmetric group are one reflection -- and needed nothing new.

On Graeme's small molecule: 211 reflections a c-glide forbids, mean I/sigma
-0.31, so R 3 c or R -3 c; mean |E^2-1| 1.81, centrosymmetric, and R -3 c:H
recommended, R 3 c:H indistinguishable by absences. 1.81 is beyond both
reference values -- 188 unique reflections, 2.7% of them half the intensity, as
merged by gemmi in R -3 c with the absences removed, 1.73 however taken -- which
a small cell of high symmetry, its atoms on special positions, gives: so the
program says the statistic is a weak guide there.

The same crystal found the bug in naming rhombohedral groups
(reference_setting's axes to components of 3), and with all reflections centric,
mxi triage's L test, having no acentric pairs, had said no twinning was
suspected; it now says it cannot judge.

## The sigmas of unscaled data (24 November)

dials.symmetry corrects the sigmas of unscaled data before its Laue group
analysis -- sd' = 2 sqrt(sd^2 + (0.03 I)^2), the variance at least a tenth of
the original's, POINTLESS's "typical" SD factors -- and mxi symmetry had not. A
counting sigma is far below unscaled data's real error, so E(CC; S) from the
intensities, their variance over it plus the mean sigma^2, came out 0.999 where
DIALS's was 0.852 on the same data (Graeme's 9uoa
(proteindiffraction.org/project/9uoa), P 41 21 2, mxi's integration converted),
E(CC; S) 0.919 against 0.868, and every true element of P 4/m m m judged absent:
P 1 21 1 recommended. Now each observation's sigma is corrected as DIALS
corrects it, after the I/sigma cut and before merging in P1, for the Laue group
analysis alone and only for unscaled data (no inverse_scale_factor); the absence
tests keep the sigmas as they were, as DIALS's do. On 30 degrees of insulin the
intensities' estimate went from 0.999 to 0.984, I 2 3 as before.

Then understood (24 November): the reflections taken. dials.symmetry takes only
those integrated by summation as well as by profile fitting (402,452
observations of 9uoa); mxi took every profile-fitted one (425,950). Summation
fails where the foreground reaches a masked pixel -- 55,725 of 9uoa's
reflections, its backstop large -- and the profile fit of a spot so clipped can
be far out: (-3 5 12) measured 41 and 3919. A few hundred such values in 144,000
pairs ruled every element's CC: on E^2 by resolution shell the symmetry elements
correlated 0.05 to 0.07 (by rank 0.76 to 0.82), the Friedel pairs 0.45 -- and
with the backstop masked or not, whichever survived tipped the choice, P 1 21 1,
C 2 2 21. mxi symmetry now takes the same reflections as dials.symmetry, 402,452
observations, and finds P 4/m m m, likelihood 0.53 against C m m m's 0.20; P 41
21 2. The 20 IQR cut in each element's pairs, as DIALS's, mxi had already.
Merging and the outlier rejection before it, tried, made no difference here.

## Scaled in P1 first: --scale-p1 (25 November)

Four of 30 A71EV2AZ sweeps (an OpenBind trial of Enterovirus A71 2A protease,
space group P 61) came out monoclinic or triclinic when processed alone. Their
Laue class is 6/m: on a good sweep, o1324, the two-, three- and six-folds about
c each correlated 0.942 against the identity's 0.946, the two-folds across c
0.26, rightly absent. On o1323 the identity was 0.932 but the two-fold about c
0.859, the three-fold 0.705 and the six-fold 0.686; on o1332, 0.922 against
0.691, 0.623 and 0.641. Symmetry mates measured 120 and 60 degrees apart
disagreed where Friedel pairs did not: a sweep's systematic changes --
absorption, decay, damage, or, on o1328, a split crystal -- not the symmetry.

`--scale-p1` scales in P1 first, with mxi scale's model of scale and decay
through the sweep -- no absorption surface: in P1, where equivalents are fewest,
its harmonics are the least constrained part, and scale and decay alone are
robust (Graeme) -- and judges the symmetry on the scaled intensities, as
POINTLESS fits a scale and B per batch before scoring. It is for the judgement
alone: the scaling runs on a copy of the table, and the file written stays
unscaled, its flags as they were. And the P1 merge now takes a scaled table's
own scaled intensities (intensity.scale.value and its variance) wherever it has
them: it had taken the integrated ones, so a scaled file was judged on raw
intensities.

Correction (26 November): until then the P1 merge took intensity.scale.value as
the scaled intensity, and it is not -- as in DIALS it is the corrected intensity
before scaling, the scaled one being it over inverse_scale_factor -- so
--scale-p1 fitted its scales and never applied them, and the judgements above
with it were the plain ones. With them applied, on 9uoa every element's CC rises
(the four-fold 0.665 to 0.756, the two-folds about 0.70 to 0.77) and P 4/m m m's
likelihood from 0.530 to 0.885; insulin is I 2 3 either way. Whether it mends
the four A71EV2AZ sweeps is to be seen again: their trouble was a second
lattice, which scaling cannot mend.

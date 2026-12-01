// Indexing by three-dimensional Fourier transform.
//
// The idea, which goes back to Bricogne (1986): a set of reciprocal lattice
// points is a lattice plus noise, so the function
//
//     f(x) = sum_j exp(2 pi i r_j . x)
//
// is large wherever x is a real-space lattice vector, because every term is
// then in phase. Sampling f on a grid is a Fourier transform of the delta
// functions at the r_j, and its peaks are candidate real-space basis vectors.
// Three of them that are not coplanar define a cell; the right three are the
// ones under which most reflections get integer indices.
//
// Grid sizing is the part worth getting right, and it is fixed by two
// requirements rather than chosen:
//
//   * the real-space grid must reach beyond the largest cell edge, which caps
//     the reciprocal spacing at 1 / (2 * max_cell);
//   * the reciprocal grid must hold every point out to 1 / d_min without
//     aliasing, which floors the grid size at 4 * max_cell / d_min.
//
// For insulin at 3 Angstrom with a 100 Angstrom cell that is 134, so 256 is
// the next power of two and the real-space sampling comes out at 0.78
// Angstrom. Peak positions are then refined by centroid, because 0.78 Angstrom
// is far too coarse to be a cell edge.
//
// Multiple sweeps are indexed TOGETHER. Their reciprocal lattice points are
// pooled into one crystal frame -- each sweep keeps its own goniometer, scan
// and detector, so the pooling is exact, not an approximation. That is what
// guarantees a common basis across sweeps instead of several independently
// chosen lattices that then have to be reindexed onto one another. The price
// is a single UB and perfect goniometry, which is not true of any real
// multi-sweep experiment; refinement's first job is to break that constraint.

#pragma once

#include <cstddef>
#include <cstdint>
#include <optional>
#include <string>
#include <vector>

#include "expt.hh"
#include "geometry.hh"
#include "refine.hh"
#include "refl.hh"
#include "symmetry.hh"

namespace mxi {

//: Where the time went, in seconds. Filled in whether or not anyone asks,
//: because the cost of a clock is nothing beside what it settles: this was
//: about to be ported to a device on the assumption that the FFT dominated.
struct IndexTiming {
  double reciprocal_points = 0.0;
  double max_cell = 0.0;
  double candidate_vectors = 0.0; //: the whole of it
  double fft = 0.0;               //: the transform alone
  double peak_search = 0.0;       //: the modulus, the peaks, the sort
  double choose_basis = 0.0;
  double fit_and_reduce = 0.0;
  double macrocycles = 0.0; //: all of the below together
  double subset_copy = 0.0; //: copying the table and picking the strong half
  double refine = 0.0;      //: refinement proper
  double reassign = 0.0;    //: indices reassigned from the refined model
  //: Triples of candidate vectors actually scored, and how many were skipped
  //: as too nearly degenerate. The cost of choosing a basis is this count
  //: times the number of reflections, and the count depends on the data: the
  //: same code was 3.8 per cent of one run and 30.8 per cent of another.
  std::size_t triples_scored = 0;
  std::size_t triples_skipped = 0;
  double total = 0.0;
};

//: A cell the crystal is known to have, to choose the basis by (mxi_index
//: --unit-cell, as dials.index unit_cell=): only candidate bases whose reduced
//: cell matches it are eligible, and the usual rule chooses among them. The
//: cell as given, in the setting of `centring` (P, I, F, C, A, B, or R on
//: hexagonal axes: --space-group's, P without one), taken to its primitive cell
//: and reduced before comparing.
struct KnownCell {
  UnitCell cell;
  char centring = 'P';
  double length_tolerance = 0.1; //: relative, as dials.index's 0.1
  double angle_tolerance = 5.0;  //: degrees, as dials.index's 5
};
//: The known cell's reduced primitive cell, as the basis search reduces its
//: candidates.
UnitCell reduced_primitive(const KnownCell &known);
//: Whether a reduced cell matches a reduced known cell: the sorted edges each
//: within the length tolerance, the angles' sorted departures from 90 within
//: the angle tolerance -- insensitive to the order a reduction leaves them in.
bool cells_match(const UnitCell &cell, const UnitCell &target,
                 const KnownCell &known);

struct IndexOptions {
  // Zero means "work it out": d_min from the reflections' own resolution
  // range, max_cell from the nearest-neighbour spacing of the reciprocal
  // lattice points.
  double d_min = 0.0;
  double max_cell = 0.0;
  std::size_t grid = 0;
  //: How far from an integer a Miller index may fall and still count.
  double tolerance = 0.3;
  //: Candidate basis vectors taken from the peak list.
  std::size_t n_candidates = 30;
  //: Shortest real-space vector treated as a candidate, to keep the search
  //: away from the origin peak and its immediate neighbourhood.
  double min_cell = 3.0;
  //: Macrocycles of assign, refine, re-assign. One means assign once and
  //: stop, which is what this did originally and is not enough.
  std::int32_t macrocycles = 3;
  //: Refine the model on strong reflections only, then assign to all.
  //:
  //: This is the whole point of the macrocycle. A weak, marginally indexed
  //: population is internally consistent, so it does not produce outliers --
  //: it drags the model until it fits, after which nothing about it looks
  //: anomalous and no amount of outlier rejection will find it. Measured on
  //: insulin: refining on everything puts the detector 0.27 mm further away
  //: than DIALS and the cell 0.15 per cent large; refining on reflections with
  //: at least ten signal pixels reproduces DIALS to ten microns.
  bool refine_on_strong = true;
  //: Several sweeps: indexed with one matrix, which puts them in one basis,
  //: then the last macrocycle refining each sweep's crystal on its own,
  //: starting from that matrix, as DIALS's protocol has it -- no goniometer
  //: returns to quite the same place, and one matrix across four sweeps left
  //: the RMSDs high. False keeps one crystal throughout.
  bool split_sweeps = true;
  bool verbose = false;
  //: A cell to choose the basis by; none, the basis search's own choice.
  std::optional<KnownCell> known_cell;
  //: A space group the crystal is known to have (mxi index --space-group;
  //: graeme-winter/mxi#2), in its reference setting: the basis found taken
  //: to that setting -- of the lattice's symmetry, the subgroup whose
  //: Patterson group is the group's (group_setting, symmetry.hh), the one
  //: nearest known_cell where one is given -- before the macrocycles, which
  //: then refine the crystal constrained to it, as dials.index does with
  //: known_symmetry. None, the crystal in P 1 as before.
  std::optional<SpaceGroup> space_group;
  //: The obliquity, in degrees, within which the lattice may have the
  //: group's symmetry (Le Page): dials.index's 5.
  double space_group_max_delta = 5.0;
  //: The real-space grid search for the candidate basis vectors, in place of
  //: the three-dimensional FFT (Gildea et al. 2014; dials.index
  //: method=real_space_grid_search): needs the known cell, whose edge lengths
  //: leave only directions to search. The directions spaced `grid_step`
  //: degrees over a hemisphere; the best `grid_keep` vectors, none within
  //: `grid_collinear` degrees of a better one.
  bool real_space_grid = false;
  double grid_step = 1.15; //: degrees, as dials.index's 0.02 rad
  std::size_t grid_keep = 30;
  double grid_collinear = 5.0;
};

//: One macrocycle of indexing: refine the model on the strong reflections, then
//: index everything again with it. Recorded rather than printed, so the program
//: decides what to show; the library used to print these itself.
struct IndexCycle {
  std::size_t refined_on = 0; //: strong reflections the refinement drew on
  std::size_t rejected = 0;   //: of those, rejected as outliers
  std::size_t indexed = 0;    //: indexed after the cycle
  //: The cycle's refinement: RMS observed minus calculated, in pixels, pixels
  //: and images, over the reflections it kept. What DIALS reports, and what to
  //: set beside it.
  double rmsd_x = 0.0, rmsd_y = 0.0, rmsd_z = 0.0;
  //: RMS distance of the fractional Miller indices from the nearest integers,
  //: which has no unit: a measure of how well the lattice fits, not of where
  //: spots are predicted.
  double rmsd_index = 0.0;
  //: Whether the cycle refined each sweep's crystal apart.
  bool per_sweep = false;
};

//: A solution the basis search considered: its reduced cell, and how many
//: spots its lattice indexed (docs/output.md: dials.index's candidate table).
struct BasisCandidate {
  UnitCell cell;
  double volume = 0.0;
  std::size_t indexed = 0;
  bool chosen = false;
};

struct IndexResult {
  Crystal crystal;
  //: The best distinct cells the basis search considered, most indexed first.
  std::vector<BasisCandidate> considered;
  std::size_t n_indexed = 0;
  std::size_t n_total = 0;
  //: With a known cell: the most its matching bases indexed, as a fraction of
  //: the most any basis did -- well below one, the data's own lattice is not
  //: the cell given (mxi_index warns under a half). One without a known cell.
  double known_cell_share = 1.0;
  //: With a space group: the setting the crystal was taken to, from the
  //: reduced cell the basis search found; none, and nothing indexed, if the
  //: lattice has no such symmetry (symmetry_refused).
  std::optional<GroupSetting> setting;
  bool symmetry_refused = false;
  //: The reduced primitive cell before it was taken to the group's setting.
  UnitCell reduced_cell;
  double fraction_indexed() const {
    return n_total
               ? static_cast<double>(n_indexed) / static_cast<double>(n_total)
               : 0.0;
  }
  double rmsd_index = 0.0; // RMS distance of h from the nearest integer
  std::vector<Vec3> candidates;
  double d_min = 0.0;
  double max_cell = 0.0;
  std::size_t grid = 0;
  //: Reflections used to refine the model, as opposed to indexed by it.
  std::size_t n_refined_on = 0;
  std::int32_t cycles_run = 0;
  std::vector<IndexCycle> cycles;
  IndexTiming timing;
};

// Map every reflection into the crystal frame of its own experiment. The
// `id` column selects the experiment; a reflection whose id is out of range is
// an error rather than something to skip, because silently dropping data is
// how an indexer comes to report a confident answer from a third of the spots.
std::vector<Vec3> reciprocal_lattice_points(const ExperimentList &experiments,
                                            const Table &reflections);

// Estimate the largest real-space cell edge from the spacing of the
// reciprocal lattice points.
double estimate_max_cell(const std::vector<Vec3> &points);

//: DIALS's histogram rule for the largest cell from nearest-neighbour
//: distances, in direct space (A): those above 1 A, the longest 1 per cent
//: left out, binned about five to a bin; the far edge of the last bin above a
//: quarter of the tallest, times `multiplier` (1.3). 0 for too few.
double max_cell_from_neighbours(std::vector<double> direct,
                                double multiplier = 1.3);

//: The largest cell as dials.index's find_max_cell estimates it: spots in an
//: ice ring (hexagonal ice, DIALS's powder-ring filter, width 0.004 in d*^2)
//: and spots whose boxes overlap left out; each spot's nearest neighbour in
//: reciprocal space within its sweep, its 45 degree block and its entering or
//: exiting set; then max_cell_from_neighbours. `points` are the reflections'
//: reciprocal lattice points, in order.
//: For each of `members` (indices into points), the reciprocal of its
//: distance to the nearest other member -- coincident points (within 1e-4,
//: a reflection measured again) not counted -- in members' order; none for a
//: point with no neighbour. The max cell's nearest-neighbour analysis.
std::vector<double>
inverse_nearest_neighbours(const std::vector<Vec3> &points,
                           const std::vector<std::size_t> &members);

double estimate_max_cell_as_dials(const ExperimentList &experiments,
                                  const Table &reflections,
                                  const std::vector<Vec3> &points);

//: The same, comparing each point only with others in its own group.
//:
//: A reflection measured on turn n and again on turn n+1 is at the same place
//: in the crystal frame -- rotating s1 back by phi and by phi + 360 degrees
//: gives the same vector -- so on a sweep of ten full rotations every point
//: has nine near-copies of itself, separated only by the error in its
//: centroid. The nearest-neighbour spacing then measures that error rather
//: than the lattice: on a synthetic cubic lattice with a hundred-Angstrom
//: cell and a realistic 1e-4 scatter, the estimate came out at 11231
//: Angstroms.
//:
//: A distance floor cannot fix that, because the scatter and the lattice
//: spacing are not separated by a threshold that holds for every dataset --
//: the existing floor of 1e-4 sits exactly where the failure is worst.
//: Grouping does fix it, by construction: points from different turns are
//: never compared, so the copies cannot be found.
//:
//: `groups[i]` identifies the sweep and turn of `points[i]`; any labelling
//: works as long as repeated observations of one reflection get different
//: labels.
double estimate_max_cell(const std::vector<Vec3> &points,
                         const std::vector<std::int32_t> &groups);

//: Which sweep and angular block each reflection was measured in, for the
//: above.
//:
//: Blocks of `block_degrees`, not whole rotations. Grouping by rotation is not
//: enough, and the reason is the geometry rather than the data: over a full
//: turn every reciprocal lattice point crosses the Ewald sphere twice, once
//: entering and once leaving, at two values of phi that are generally far
//: apart -- and both observations rotate back to the SAME point in the crystal
//: frame. A single 360 degree sweep therefore already holds two copies of
//: everything, and ten rotations hold twenty.
//:
//: On ten rotations of a real crystal, grouping by turn removed the ten and
//: left the two, and the estimate was 811 Angstroms for a 90 Angstrom crystal.
//: Thirty degrees is comfortably smaller than the separation between a
//: reflection's two crossings, so a block holds each reflection once.
std::vector<std::int32_t> observation_groups(const ExperimentList &experiments,
                                             const Table &reflections,
                                             double block_degrees = 30.0);

//: The basis search's scale, from the reciprocal lattice points: d_min the
//: 95th percentile of |r| (unless given), the largest cell as dials.index's
//: find_max_cell (unless given), the FFT grid to sample them. Shared by
//: index() and the beam centre search (beam_search.hh), so that both find
//: the same candidates. False where either cannot be had.
struct SearchScale {
  double d_min = 0.0, max_cell = 0.0;
  std::size_t grid = 0;
};
bool search_scale(const ExperimentList &experiments, const Table &reflections,
                  const std::vector<Vec3> &points, const IndexOptions &options,
                  SearchScale *out);

// Candidate real-space basis vectors, strongest first.
std::vector<Vec3> find_candidate_vectors(const std::vector<Vec3> &points,
                                         const IndexOptions &options,
                                         double d_min, double max_cell,
                                         std::size_t grid);

//: Candidate real-space basis vectors by the real-space grid search: for
//: each edge length L of the known cell's reduced primitive cell, and each
//: direction u over a hemisphere `step` degrees apart, F = sum_j cos(2 pi
//: r_j . L u); the vectors sorted by F, those within `collinear` degrees of a
//: better one dropped, the best `keep` returned (Gildea et al. 2014, eq. 10).
std::vector<Vec3> real_space_grid_candidates(const std::vector<Vec3> &points,
                                             const KnownCell &known,
                                             double step, std::size_t keep,
                                             double collinear);

// Choose three of the candidates, reduce the resulting cell, and return it.
bool choose_basis(const std::vector<Vec3> &candidates,
                  const std::vector<Vec3> &points, double tolerance,
                  Crystal *crystal, std::size_t *n_indexed,
                  std::vector<BasisCandidate> *considered = nullptr,
                  const KnownCell *known = nullptr);

// Replace the basis by a reduced one describing the same lattice.
Mat3 reduce_basis(const Mat3 &real_space_rows);

// The whole thing. On success the crystal is set on every experiment in the
// list and `miller_index` is written into the table.
IndexResult index(ExperimentList &experiments, Table &reflections,
                  const IndexOptions &options = {});

//: Two crystals of one lattice: their reciprocal bases related by an integer
//: matrix of determinant +-1, to within a tenth in each element.
bool same_lattice(const Crystal &a, const Crystal &b);

//: What index_lattices found: one experiment a lattice, sharing the sweep's
//: beam and detector (beam_of, detector_of), each its own crystal; for each,
//: how many spots were left when it was looked for and how many it indexed;
//: why the search stopped; the joint refinement's result. No experiments if
//: no lattice was found.
//: A spot as near a second lattice's point as that lattice's own spots lie to
//: theirs -- within ambiguity_sigma of each lattice's RMS scatter, in
//: reciprocal space -- is ambiguous: left out, unindexed, so not refined
//: against, or given to the lattice it lies nearest in those units (Graeme:
//: leave out, but configurably).
enum class Ambiguous { Exclude, Closest };

struct LatticesResult {
  ExperimentList experiments;
  std::vector<std::size_t> found_in, indexed_of;
  //: How many of the lattices were given, known already: the first so many.
  std::size_t known = 0;
  std::size_t n_indexed = 0;
  std::size_t n_ambiguous = 0; //: indexed by more than one lattice
  //: Each lattice's RMS scatter, in reciprocal space (1/A): its indexed spots'
  //: distance from their own points, the yardstick of ambiguity.
  std::vector<double> scatter;
  std::string stopped;
  RefineResult refined;
};

//: Several lattices in one sweep, as dials.index finds them (max_lattices;
//: docs/multi-lattice.md): index the spots not yet indexed, take the lattice
//: and the spots it indexes, and again on what is left -- until max_lattices,
//: or a lattice of fewer than min_spots, or one found already; then all
//: refined together, one detector. Given `known` lattices -- found and
//: refined before -- the search starts after them, on the spots they do not
//: index, with `sweep`'s geometry, theirs. `reflections` gets each spot's
//: lattice as `id`, its Miller index, its flags and the table's identifiers; a
//: spot no lattice indexes keeps Miller index 0 0 0. One sweep for now.
LatticesResult index_lattices(const ExperimentList &sweep, Table &reflections,
                              const IndexOptions &options,
                              std::int32_t max_lattices, std::size_t min_spots,
                              Ambiguous ambiguous = Ambiguous::Exclude,
                              double ambiguity_sigma = 3.0,
                              const std::vector<Crystal> &known = {});

} // namespace mxi

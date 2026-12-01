// A crystal's cell constrained to its space group (graeme-winter/mxi#2):
// the parameterisation against finite differences of itself, the settings a
// group is found in, and refinement under it recovering a planted model with
// the group's form held exactly -- and changing nothing in P 1.

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <string>
#include <vector>

#include "../src/cell_constraint.hh"
#include "../src/expt.hh"
#include "../src/predict.hh"
#include "../src/refine.hh"
#include "../src/refl.hh"
#include "../src/symmetry.hh"
#include "check.hh"

namespace mxi {

namespace {

// A real-space cell in a general orientation.
Crystal crystal_of(double a, double b, double c, double alpha, double beta,
                   double gamma) {
  const double d = 3.14159265358979323846 / 180.0;
  const double ca = std::cos(alpha * d), cb = std::cos(beta * d),
               cg = std::cos(gamma * d), sg = std::sin(gamma * d);
  const double cy = (ca - cb * cg) / sg;
  const Mat3 r = rotation({0.3, -0.5, 0.81}, 0.7);
  return Crystal::from_real_space(
      r * Vec3{a, 0.0, 0.0}, r * Vec3{b * cg, b * sg, 0.0},
      r * Vec3{c * cb, c * cy, c * std::sqrt(1.0 - cb * cb - cy * cy)});
}

// The insulin geometry of test_refine.cc, with a crystal given.
Experiment experiment_with(const Crystal &crystal) {
  Experiment e;
  e.beam.direction = {0.0, 0.0, 1.0};
  e.beam.wavelength = 0.9537;
  Panel p;
  p.fast = {1.0, 0.0, 0.0};
  p.slow = {0.0, -1.0, 0.0};
  p.pixel_size[0] = p.pixel_size[1] = 0.075;
  p.image_size[0] = 4148;
  p.image_size[1] = 4362;
  p.origin = {-0.075 * 2074.0, 0.075 * 2181.0, -200.0};
  p.parallax = true;
  p.mu = 3.663;
  p.thickness = 0.45;
  e.detector.panels.push_back(p);
  e.goniometer.axis = {1.0, 0.0, 0.0};
  e.scan.first_image = 1;
  e.scan.last_image = 900;
  e.scan.osc_start = 0.0;
  e.scan.osc_width = 0.1;
  e.crystal = crystal;
  return e;
}

Table predicted_spots(const Experiment &truth, double d_min) {
  PredictOptions po;
  po.d_min = d_min;
  const std::vector<Prediction> predictions = predict(truth, po);
  Table t;
  t.nrows = predictions.size();
  Column &xyz = t.real_column("xyzobs.px.value", "vec3<double>", 3);
  Column &miller = t.int_column("miller_index", "cctbx::miller::index<>", 3);
  Column &panel = t.int_column("panel", "std::size_t", 1);
  Column &id = t.int_column("id", "int", 1);
  for (std::size_t i = 0; i < predictions.size(); ++i) {
    xyz.reals[i * 3 + 0] = predictions[i].px_fast;
    xyz.reals[i * 3 + 1] = predictions[i].px_slow;
    xyz.reals[i * 3 + 2] = predictions[i].z;
    miller.ints[i * 3 + 0] = predictions[i].h;
    miller.ints[i * 3 + 1] = predictions[i].k;
    miller.ints[i * 3 + 2] = predictions[i].l;
    panel.ints[i] = static_cast<std::int64_t>(predictions[i].panel);
    id.ints[i] = 0;
  }
  return t;
}

// A, distorted in every element: no group's form at all.
Mat3 distorted(const Mat3 &A) {
  Mat3 out = A;
  const double size = std::abs(A.m[0]) + std::abs(A.m[4]) + std::abs(A.m[8]);
  for (std::size_t k = 0; k < 9; ++k)
    out.m[k] += size * 1e-3 * std::sin(1.7 * static_cast<double>(k) + 0.3);
  return out;
}

UnitCell cell_of(const Mat3 &A) {
  Crystal c;
  c.A = A;
  return c.cell();
}

double largest_edge_difference(const UnitCell &a, const UnitCell &b) {
  return std::max(
      {std::abs(a.a - b.a), std::abs(a.b - b.b), std::abs(a.c - b.c)});
}

struct Family {
  const char *group;
  std::size_t parameters;
  Crystal crystal;
};

std::vector<Family> families() {
  return {
      {"P 1", 6, crystal_of(51.0, 62.0, 73.0, 81.0, 97.0, 104.0)},
      {"C 1 2 1", 4, crystal_of(71.0, 52.0, 63.0, 90.0, 107.0, 90.0)},
      {"P 21 21 21", 3, crystal_of(51.0, 62.0, 73.0, 90.0, 90.0, 90.0)},
      {"P 41 21 2", 2, crystal_of(78.0, 78.0, 37.0, 90.0, 90.0, 90.0)},
      {"P 61 2 2", 2, crystal_of(91.0, 91.0, 150.0, 90.0, 90.0, 120.0)},
      {"R 3", 2, crystal_of(100.0, 100.0, 300.0, 90.0, 90.0, 120.0)},
      {"I 21 3", 1, crystal_of(78.0, 78.0, 78.0, 90.0, 90.0, 90.0)},
  };
}

} // namespace

TEST(each_crystal_family_has_its_number_of_cell_parameters) {
  for (const Family &f : families()) {
    const CellConstraint c(SpaceGroup::from_name(f.group).rotations());
    check::equal(static_cast<std::int64_t>(c.cell_parameters()),
                 static_cast<std::int64_t>(f.parameters), f.group);
    check::is_true(c.constrains() == (f.parameters < 6), f.group);
    // The crystal made for the family has its form already.
    check::is_true(c.misfit(f.crystal.A) < 1e-12,
                   std::string(f.group) + ": the planted cell has its form");
  }
}

TEST(the_constrained_derivatives_are_the_finite_differences_of_the_step) {
  // dA/dp is what refinement projects its normal equations through; moved()
  // is how it then steps. A derivative that does not match the step is the
  // silent failure refine.hh warns of, so each is held to the other, every
  // family, every parameter, every element.
  for (const Family &f : families()) {
    const CellConstraint c(SpaceGroup::from_name(f.group).rotations());
    const Mat3 A = c.symmetrise(f.crystal.A);
    const std::vector<Mat3> exact = c.derivatives(A);
    check::equal(static_cast<std::int64_t>(exact.size()),
                 static_cast<std::int64_t>(c.parameters()), f.group);
    double worst = 0.0, size = 0.0;
    for (std::size_t p = 0; p < c.parameters(); ++p) {
      std::vector<double> shift(c.parameters(), 0.0);
      const double h = 1e-6;
      shift[p] = h;
      const Mat3 plus = c.moved(A, shift.data());
      shift[p] = -h;
      const Mat3 minus = c.moved(A, shift.data());
      for (std::size_t k = 0; k < 9; ++k) {
        const double numeric = (plus.m[k] - minus.m[k]) / (2.0 * h);
        worst = std::fmax(worst, std::abs(numeric - exact[p].m[k]));
        size = std::fmax(size, std::abs(exact[p].m[k]));
      }
    }
    check::is_true(size > 0.0, f.group);
    check::is_true(worst < 1e-7 * size, std::string(f.group) +
                                            ": dA/dp agrees with the step, " +
                                            std::to_string(worst / size));
    // And a step of nothing is no step: moved(A, 0) is A.
    const std::vector<double> none(c.parameters(), 0.0);
    const Mat3 same = c.moved(A, none.data());
    for (std::size_t k = 0; k < 9; ++k)
      check::close(same.m[k], A.m[k], 1e-15, f.group);
  }
}

TEST(a_constrained_step_keeps_the_groups_form_exactly) {
  for (const Family &f : families()) {
    const CellConstraint c(SpaceGroup::from_name(f.group).rotations());
    Mat3 A = c.symmetrise(distorted(f.crystal.A));
    check::is_true(c.misfit(A) < 1e-14, std::string(f.group) + ": symmetrised");
    for (std::int32_t step = 0; step < 50; ++step) {
      std::vector<double> shift(c.parameters());
      for (std::size_t p = 0; p < shift.size(); ++p)
        shift[p] = 1e-3 * std::sin(0.37 * static_cast<double>(step * 7 + p));
      A = c.moved(A, shift.data());
    }
    check::is_true(c.misfit(A) < 1e-14,
                   std::string(f.group) + ": fifty steps later");
  }
  // Cubic: a = b = c and every angle 90, to the last bit the cell reports.
  const CellConstraint cubic(SpaceGroup::from_name("I 21 3").rotations());
  const UnitCell u = cell_of(
      cubic.symmetrise(distorted(crystal_of(78.0, 78.0, 78.0, 90, 90, 90).A)));
  check::close(u.a, u.b, 1e-11, "a = b");
  check::close(u.b, u.c, 1e-11, "b = c");
  check::close(u.alpha, 90.0, 1e-9, "alpha");
  check::close(u.beta, 90.0, 1e-9, "beta");
  check::close(u.gamma, 90.0, 1e-9, "gamma");
}

TEST(a_body_centred_cube_found_from_its_reduced_cell_in_I_21_3) {
  // mxi index's case: the basis search's reduced primitive cell, 67.5 A and
  // 109.47 deg, taken to I 21 3 -- b+c,a+c,a+b, the 78 A cube.
  const Crystal cube = crystal_of(78.0, 78.0, 78.0, 90.0, 90.0, 90.0);
  Crystal primitive = cube;
  primitive_basis('I').apply(primitive);
  // A little noise, as a refined P 1 cell has.
  primitive.A = distorted(primitive.A);
  const UnitCell p = primitive.cell();
  check::close(p.alpha, 109.47, 0.5, "the primitive cell is the rhombohedron");
  const UnitCell known{78.0, 78.0, 78.0, 90.0, 90.0, 90.0};
  const SpaceGroup group = SpaceGroup::from_name("I213");
  const std::optional<GroupSetting> s = group_setting(primitive, group, &known);
  check::is_true(s.has_value(), "a setting found");
  check::is_true(s->misfit < 0.01, "near the group's form");
  check::close(s->cell.a, 78.0, 0.5, "a");
  check::close(s->cell.alpha, 90.0, 0.5, "alpha");
  // Applied: every reflection of the primitive lattice has integral indices
  // in the new basis, obeying the I centring.
  for (const Miller &h : {Miller{1, 0, 0}, Miller{0, 1, 0}, Miller{2, -1, 3}}) {
    const Miller n = s->cb.apply(h);
    check::is_true((n[0] + n[1] + n[2]) % 2 == 0, "h + k + l even");
  }
  // Without the known cell, the same lattice and form.
  const std::optional<GroupSetting> alone = group_setting(primitive, group);
  check::is_true(alone.has_value() && alone->misfit < 0.01, "alone too");
  // A group the lattice lacks: none.
  check::is_true(!group_setting(primitive, SpaceGroup::from_name("P 6 2 2")),
                 "a cube is not hexagonal");
  // Not the reference setting: none.
  check::is_true(!group_setting(primitive, SpaceGroup::from_name("I 1 2 1")),
                 "I 1 2 1 refused");
}

TEST(a_known_cell_decides_which_axis_a_screw_lies_along) {
  // P 2 2 21 with its 21 along the 40 A edge: the reference setting would
  // order the axes as it likes; the known cell, 50, 60, 40, puts c on the 40.
  const Crystal truth = crystal_of(50.0, 60.0, 40.0, 90.0, 90.0, 90.0);
  const UnitCell known{50.0, 60.0, 40.0, 90.0, 90.0, 90.0};
  for (const char *axes : {"a,b,c", "b,c,a", "c,a,b", "-a,c,b"}) {
    Crystal given = truth;
    ChangeOfBasis::parse(axes).apply(given);
    given.A = distorted(given.A);
    const std::optional<GroupSetting> s =
        group_setting(given, SpaceGroup::from_name("P 2 2 21"), &known);
    check::is_true(s.has_value(), axes);
    check::close(s->cell.a, 50.0, 0.2, std::string(axes) + ": a");
    check::close(s->cell.b, 60.0, 0.2, std::string(axes) + ": b");
    check::close(s->cell.c, 40.0, 0.2, std::string(axes) + ": c");
  }
}

TEST(a_centred_crystal_taken_to_another_group_by_way_of_its_primitive_cell) {
  // A crystal already in a centred group's setting, I 2 3, taken to another
  // group of its lattice, I 21 3, by way of its primitive cell: an integral
  // change of basis between the two.
  Crystal x = crystal_of(78.0, 78.0, 78.0, 90.0, 90.0, 90.0);
  x.space_group_hall = SpaceGroup::from_name("I 2 3").hall();
  const std::optional<GroupSetting> s =
      group_setting(x, SpaceGroup::from_name("I 21 3"));
  check::is_true(s.has_value(), "found");
  for (double v : s->cb.M.m)
    check::close(v, std::round(v), 1e-9, "integral: " + s->cb_text);
  check::close(std::abs(s->cb.M.determinant()), 1.0, 1e-9, "unimodular");
  check::is_true(same_group(SpaceGroup::from_name("I 2 3").hall(), " I 2 2 3"),
                 "same_group reads Hall symbols in any spelling");
}

TEST(refinement_in_its_group_recovers_a_tetragonal_cell_with_its_form) {
  Crystal truth_crystal = crystal_of(78.0, 78.0, 37.0, 90.0, 90.0, 90.0);
  truth_crystal.space_group_hall = SpaceGroup::from_name("P 41 21 2").hall();
  const Experiment truth = experiment_with(truth_crystal);
  const Table t = predicted_spots(truth, 2.5);
  check::is_true(t.nrows > 1000, "enough predictions");

  ExperimentList list;
  Experiment start = truth;
  start.crystal->A = distorted(start.crystal->A * 1.001);
  start.detector.panels[0].origin += Vec3{0.1, -0.1, 0.3};
  list.experiments.push_back(start);

  RefineOptions options;
  options.outlier_sigma = 0.0;
  options.analytic = true;
  options.symmetry = true;
  const RefineResult r = refine(list, t, options);
  // Two of cell, three of orientation, six of detector.
  check::equal(static_cast<std::int64_t>(r.n_parameters), 11, "parameters");
  check::is_true(r.rmsd_x < 0.01 && r.rmsd_y < 0.01, "residuals to nothing");
  const UnitCell u = list[0].crystal->cell();
  check::close(u.a, u.b, 1e-9, "a = b exactly");
  check::close(u.alpha, 90.0, 1e-9, "alpha");
  check::close(u.beta, 90.0, 1e-9, "beta");
  check::close(u.gamma, 90.0, 1e-9, "gamma");
  check::is_true(largest_edge_difference(u, truth.crystal->cell()) < 1e-3,
                 "the planted cell recovered");
  check::close((list[0].detector[0].origin - truth.detector[0].origin).norm(),
               0.0, 1e-3, "and the detector");

  // The finite differences reach the same answer through the same map.
  ExperimentList numeric;
  numeric.experiments.push_back(start);
  RefineOptions by_differences = options;
  by_differences.analytic = false;
  refine(numeric, t, by_differences);
  check::is_true(largest_edge_difference(numeric[0].crystal->cell(), u) < 1e-6,
                 "numerical and analytical agree");
}

TEST(a_scan_varying_cubic_crystal_keeps_its_form_at_every_scan_point) {
  Crystal truth_crystal = crystal_of(78.0, 78.0, 78.0, 90.0, 90.0, 90.0);
  truth_crystal.space_group_hall = SpaceGroup::from_name("I 21 3").hall();
  Experiment truth = experiment_with(truth_crystal);
  // A crystal that turns a tenth of a degree and grows a little over the
  // scan, its cell cubic throughout.
  const std::size_t points = 5;
  for (std::size_t i = 0; i < points; ++i) {
    const double f = static_cast<double>(i) / static_cast<double>(points - 1);
    truth.crystal->A_points.push_back(
        rotation({0.2, 0.9, -0.39}, Scan::radians(0.10 * f)) *
        truth.crystal->A * (1.0 - 2e-4 * f));
  }
  const Table t = predicted_spots(truth, 2.5);

  ExperimentList list;
  Experiment start = truth;
  start.crystal->A_points.clear();
  start.crystal->A = distorted(start.crystal->A);
  list.experiments.push_back(start);
  RefineOptions options;
  options.analytic = true;
  options.symmetry = true;
  options.detector = false;
  const TwoPassRefinement two = refine_in_two_passes(list, t, options, points);
  check::is_true(two.varied, "the scan-varying pass ran");
  // Four of crystal at each of five control points.
  check::equal(static_cast<std::int64_t>(two.varying_pass.n_parameters), 20,
               "parameters");
  const CellConstraint cubic(SpaceGroup::from_name("I 21 3").rotations());
  for (const Mat3 &A : list[0].crystal->A_points)
    check::is_true(cubic.misfit(A) < 1e-14, "each control point cubic");
  check::is_true(two.varying_pass.rmsd_x < 0.02, "fitted");

  sample_constrained_crystals(list);
  const Crystal &x = *list[0].crystal;
  check::is_true(x.A_points_are_samples, "samples now");
  check::equal(static_cast<std::int64_t>(x.A_points.size()), 901,
               "one at each image boundary");
  for (const Mat3 &A : x.A_points) {
    const UnitCell u = cell_of(A);
    check::close(u.a, u.b, 1e-9, "a = b at every scan point");
    check::close(u.b, u.c, 1e-9, "b = c at every scan point");
    check::close(u.alpha, 90.0, 1e-9, "alpha at every scan point");
  }
  // The growth recovered: the last scan point's edge 2e-4 shorter in
  // reciprocal space, so longer in real space.
  const double first = cell_of(x.A_points.front()).a;
  const double last = cell_of(x.A_points.back()).a;
  check::close(last / first - 1.0, 2e-4, 2e-5, "the planted growth");
}

TEST(nothing_changes_in_P_1_with_or_without_symmetry) {
  // Acceptance for #2: P 1 refined as before, bit for bit.
  const Crystal truth_crystal = crystal_of(78.0, 78.0, 78.0, 90, 90, 90);
  const Experiment truth = experiment_with(truth_crystal);
  const Table t = predicted_spots(truth, 3.0);
  Experiment start = truth;
  start.crystal->A = distorted(start.crystal->A);
  ExperimentList with, without;
  with.experiments.push_back(start);
  without.experiments.push_back(start);
  RefineOptions options;
  options.analytic = true;
  RefineOptions constrained = options;
  constrained.symmetry = true;
  const RefineResult a = refine(without, t, options);
  const RefineResult b = refine(with, t, constrained);
  check::equal(static_cast<std::int64_t>(a.n_parameters),
               static_cast<std::int64_t>(b.n_parameters), "parameters");
  for (std::size_t k = 0; k < 9; ++k)
    check::is_true(with[0].crystal->A.m[k] == without[0].crystal->A.m[k],
                   "A identical");
  check::is_true(a.rmsd_x == b.rmsd_x && a.iterations == b.iterations,
                 "the same fit");
}

} // namespace mxi

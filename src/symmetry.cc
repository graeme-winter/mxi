#include "symmetry.hh"

#include <cctype>
#include <cmath>
#include <cstdint>
#include <stdexcept>

#include <gemmi/symmetry.hpp>

namespace mxi {

struct SpaceGroup::Impl {
  const gemmi::SpaceGroup *group = nullptr;
  gemmi::GroupOps ops;
  gemmi::ReciprocalAsu asu;
  explicit Impl(const gemmi::SpaceGroup *g)
      : group(g), ops(g->operations()), asu(g) {}
};

SpaceGroup SpaceGroup::from_name(const std::string &name) {
  const gemmi::SpaceGroup *g = gemmi::find_spacegroup_by_name(name);
  if (g == nullptr)
    throw std::runtime_error("no space group called '" + name + "'");
  SpaceGroup out;
  out.impl_ = std::make_shared<const Impl>(g);
  return out;
}

SpaceGroup SpaceGroup::from_hall(const std::string &hall) {
  // An .expt's Hall symbol may carry a leading space, " P 1"; gemmi's table
  // may or may not match it verbatim, so the operators are compared instead.
  const gemmi::GroupOps ops = gemmi::symops_from_hall(hall.c_str());
  const gemmi::SpaceGroup *g = gemmi::find_spacegroup_by_ops(ops);
  if (g == nullptr)
    throw std::runtime_error("no tabulated space group has the Hall symbol '" +
                             hall + "'");
  SpaceGroup out;
  out.impl_ = std::make_shared<const Impl>(g);
  return out;
}

std::string SpaceGroup::name() const { return impl_->group->xhm(); }
std::string SpaceGroup::hall() const {
  return std::string(" ") + impl_->group->hall;
}
std::string SpaceGroup::laue() const { return impl_->group->laue_str(); }
std::int32_t SpaceGroup::number() const { return impl_->group->number; }
std::size_t SpaceGroup::order() const { return impl_->ops.sym_ops.size(); }

Miller SpaceGroup::unique(const Miller &hkl) const {
  const auto a = impl_->asu.to_asu(hkl, impl_->ops);
  return {a.first[0], a.first[1], a.first[2]};
}

bool SpaceGroup::friedel_plus(const Miller &hkl) const {
  if (impl_->ops.is_reflection_centric(hkl))
    return true;
  return impl_->asu.to_asu(hkl, impl_->ops).second % 2 == 1;
}

bool SpaceGroup::absent(const Miller &hkl) const {
  return impl_->ops.is_systematically_absent(hkl);
}

bool SpaceGroup::centrosymmetric() const {
  return impl_->ops.is_centrosymmetric();
}

bool SpaceGroup::reference_setting() const {
  return impl_->group->is_reference_setting();
}

bool SpaceGroup::centric(const Miller &hkl) const {
  return impl_->ops.is_reflection_centric(hkl);
}

namespace {

//: One axis of a change of basis, "b+c" or "-1/2a+1/2b+1/2c", as coefficients
//: of the old a, b and c.
std::array<double, 3> parse_axis(const std::string &text) {
  std::array<double, 3> out{0.0, 0.0, 0.0};
  std::size_t i = 0;
  bool any = false;
  while (i < text.size()) {
    while (i < text.size() && std::isspace(static_cast<unsigned char>(text[i])))
      ++i;
    if (i == text.size())
      break;
    double sign = 1.0;
    if (text[i] == '+' || text[i] == '-') {
      sign = text[i] == '-' ? -1.0 : 1.0;
      ++i;
    } else if (any) {
      throw std::runtime_error("expected + or - in '" + text + "'");
    }
    double coefficient = 1.0;
    const std::size_t start = i;
    while (i < text.size() &&
           (std::isdigit(static_cast<unsigned char>(text[i])) ||
            text[i] == '.' || text[i] == '/' || text[i] == '*'))
      ++i;
    if (i > start) {
      std::string number = text.substr(start, i - start);
      if (!number.empty() && number.back() == '*')
        number.pop_back();
      const std::size_t slash = number.find('/');
      coefficient = slash == std::string::npos
                        ? std::stod(number)
                        : std::stod(number.substr(0, slash)) /
                              std::stod(number.substr(slash + 1));
    }
    if (i == text.size() ||
        (text[i] != 'a' && text[i] != 'b' && text[i] != 'c'))
      throw std::runtime_error("expected a, b or c in '" + text + "'");
    out[static_cast<std::size_t>(text[i] - 'a')] += sign * coefficient;
    ++i;
    any = true;
  }
  if (!any)
    throw std::runtime_error("an empty axis in a change of basis");
  return out;
}

} // namespace

ChangeOfBasis ChangeOfBasis::parse(const std::string &text) {
  ChangeOfBasis cb;
  std::size_t start = 0;
  for (std::size_t j = 0; j < 3; ++j) {
    const std::size_t comma = text.find(',', start);
    if ((j < 2) == (comma == std::string::npos))
      throw std::runtime_error("a change of basis has three axes: '" + text +
                               "'");
    const std::array<double, 3> axis = parse_axis(
        text.substr(start, j < 2 ? comma - start : std::string::npos));
    for (std::size_t i = 0; i < 3; ++i)
      cb.M.m[i * 3 + j] = axis[i];
    start = comma + 1;
  }
  bool ok = false;
  (void)cb.M.inverse(&ok);
  if (!ok || std::abs(cb.M.determinant()) < 1e-9)
    throw std::runtime_error("'" + text +
                             "' is not a change of basis: singular");
  return cb;
}

Miller ChangeOfBasis::apply(const Miller &hkl) const {
  Miller out{};
  for (std::size_t j = 0; j < 3; ++j) {
    double v = 0.0;
    for (std::size_t i = 0; i < 3; ++i)
      v += M.m[i * 3 + j] * hkl[i];
    const double r = std::round(v);
    if (std::abs(v - r) > 1e-6)
      throw std::runtime_error(
          "reindexed to a fractional index: the new cell is "
          "not a supercell of the old");
    out[j] = static_cast<std::int32_t>(r);
  }
  return out;
}

void ChangeOfBasis::apply(Crystal &crystal) const {
  const Mat3 t = M.inverse().transpose();
  crystal.A = crystal.A * t;
  for (Mat3 &a : crystal.A_points)
    a = a * t;
}

std::string describe(const ChangeOfBasis &cb) {
  std::string out;
  const char axis[3] = {'a', 'b', 'c'};
  for (std::size_t j = 0; j < 3; ++j) {
    std::string term;
    for (std::size_t i = 0; i < 3; ++i) {
      const auto k = static_cast<std::int32_t>(std::lround(cb.M(i, j)));
      if (k == 0)
        continue;
      if (k < 0)
        term += '-';
      else if (!term.empty())
        term += '+';
      if (std::abs(k) != 1)
        term += std::to_string(std::abs(k));
      term += axis[i];
    }
    out += (j ? "," : "") + (term.empty() ? std::string("0") : term);
  }
  return out;
}

namespace {
// The measure mxi symmetry pools sweeps by: the edges' relative differences
// and the angles' differences over 90 degrees, the largest.
double cell_difference(const UnitCell &a, const UnitCell &b) {
  return std::max(
      {std::fabs(b.a / a.a - 1.0), std::fabs(b.b / a.b - 1.0),
       std::fabs(b.c / a.c - 1.0), std::fabs(b.alpha - a.alpha) / 90.0,
       std::fabs(b.beta - a.beta) / 90.0, std::fabs(b.gamma - a.gamma) / 90.0});
}
} // namespace

LatticeAlignment align_lattice(const Crystal &reference, const Crystal &other,
                               double accept) {
  const UnitCell want = reference.cell();
  LatticeAlignment best;
  best.cb.M = Mat3::identity();
  best.worst = cell_difference(want, other.cell());
  best.identity = true;
  if (best.worst <= accept)
    return best; // in the setting already: left alone
  std::int32_t m[9];
  for (std::int32_t code = 0; code < 19683; ++code) { // 3^9
    std::int32_t rest = code;
    for (std::int32_t k = 0; k < 9; ++k) {
      m[k] = rest % 3 - 1;
      rest /= 3;
    }
    const std::int64_t det =
        static_cast<std::int64_t>(m[0]) * (m[4] * m[8] - m[5] * m[7]) -
        static_cast<std::int64_t>(m[1]) * (m[3] * m[8] - m[5] * m[6]) +
        static_cast<std::int64_t>(m[2]) * (m[3] * m[7] - m[4] * m[6]);
    if (det != 1)
      continue;
    ChangeOfBasis cb;
    for (std::size_t k = 0; k < 9; ++k)
      cb.M.m[k] = static_cast<double>(m[k]);
    Crystal trial = other;
    cb.apply(trial);
    const double d = cell_difference(want, trial.cell());
    // Strictly nearer, by more than rounding: the identity kept on a tie.
    if (d < best.worst - 1e-9) {
      best.cb = cb;
      best.worst = d;
      best.identity = false;
    }
  }
  return best;
}

void reindex_experiment(ExperimentList &experiments, Table &reflections,
                        std::size_t index, const ChangeOfBasis &cb) {
  Experiment &e = experiments[index];
  if (e.crystal)
    cb.apply(*e.crystal);
  if (!reflections.has("miller_index") || !reflections.has("id"))
    return;
  const Column &id = reflections.at("id");
  Column miller = reflections.at("miller_index");
  for (std::size_t i = 0; i < reflections.nrows; ++i) {
    if (id.ints[i] != static_cast<std::int64_t>(index))
      continue;
    const Miller h{static_cast<std::int32_t>(miller.ints[i * 3]),
                   static_cast<std::int32_t>(miller.ints[i * 3 + 1]),
                   static_cast<std::int32_t>(miller.ints[i * 3 + 2])};
    if (h[0] == 0 && h[1] == 0 && h[2] == 0)
      continue;
    const Miller n = cb.apply(h);
    for (std::size_t k = 0; k < 3; ++k)
      miller.ints[i * 3 + k] = n[k];
  }
  reflections.set("miller_index", std::move(miller));
}

void reindex(ExperimentList &experiments, Table &reflections,
             const ChangeOfBasis &cb, const SpaceGroup &group) {
  for (Experiment &e : experiments) {
    if (!e.crystal)
      continue;
    cb.apply(*e.crystal);
    e.crystal->space_group_hall = group.hall();
    regularise_cell(*e.crystal, group);
  }
  if (!reflections.has("miller_index"))
    return;
  Column miller = reflections.at("miller_index");
  for (std::size_t i = 0; i < reflections.nrows; ++i) {
    const Miller h{static_cast<std::int32_t>(miller.ints[i * 3]),
                   static_cast<std::int32_t>(miller.ints[i * 3 + 1]),
                   static_cast<std::int32_t>(miller.ints[i * 3 + 2])};
    if (h[0] == 0 && h[1] == 0 && h[2] == 0)
      continue;
    const Miller n = cb.apply(h);
    for (std::size_t k = 0; k < 3; ++k)
      miller.ints[i * 3 + k] = n[k];
  }
  reflections.set("miller_index", std::move(miller));
}

} // namespace mxi

// ---- lattice symmetry --------------------------------------------------

#include <algorithm>
#include <set>

#include <gemmi/twin.hpp>

namespace mxi {

namespace {

Rotation from_gemmi(const gemmi::Op::Rot &r) {
  Rotation out{};
  for (std::int32_t i = 0; i < 3; ++i)
    for (std::int32_t j = 0; j < 3; ++j)
      out[static_cast<std::size_t>(i * 3 + j)] = r[i][j] / gemmi::Op::DEN;
  return out;
}

// The upper-triangular B with B^T B = G, by Cholesky.
Mat3 cholesky_upper(const Mat3 &g) {
  const auto at = [&](std::int32_t i, std::int32_t j) {
    return g.m[static_cast<std::size_t>(i * 3 + j)];
  };
  const double r00 = std::sqrt(at(0, 0));
  const double r01 = at(0, 1) / r00, r02 = at(0, 2) / r00;
  const double r11 = std::sqrt(at(1, 1) - r01 * r01);
  const double r12 = (at(1, 2) - r01 * r02) / r11;
  const double r22 = std::sqrt(at(2, 2) - r02 * r02 - r12 * r12);
  return {r00, r01, r02, 0.0, r11, r12, 0.0, 0.0, r22};
}

// A, its cell averaged over the rotations, its orientation kept.
Mat3 regularised(const Mat3 &A, const std::vector<Rotation> &rotations) {
  const Mat3 real = A.inverse(); // rows: a, b, c
  const Mat3 g = real * real.transpose();
  Mat3 sum{0, 0, 0, 0, 0, 0, 0, 0, 0};
  for (const Rotation &r : rotations) {
    Mat3 R;
    for (std::size_t k = 0; k < 9; ++k)
      R.m[k] = static_cast<double>(r[k]);
    const Mat3 term = R.transpose() * g * R;
    for (std::size_t k = 0; k < 9; ++k)
      sum.m[k] += term.m[k];
  }
  for (std::size_t k = 0; k < 9; ++k)
    sum.m[k] /= static_cast<double>(rotations.size());
  const Mat3 b_old = cholesky_upper(A.transpose() * A);
  const Mat3 U = A * b_old.inverse();
  return U * cholesky_upper(sum.inverse());
}

Rotation multiply(const Rotation &a, const Rotation &b) {
  Rotation out{};
  for (std::int32_t i = 0; i < 3; ++i)
    for (std::int32_t j = 0; j < 3; ++j) {
      std::int32_t v = 0;
      for (std::int32_t k = 0; k < 3; ++k)
        v += a[static_cast<std::size_t>(i * 3 + k)] *
             b[static_cast<std::size_t>(k * 3 + j)];
      out[static_cast<std::size_t>(i * 3 + j)] = v;
    }
  return out;
}

const Rotation kIdentity{1, 0, 0, 0, 1, 0, 0, 0, 1};

std::vector<Rotation> closure(const std::vector<Rotation> &generators) {
  std::set<Rotation> group{kIdentity};
  std::vector<Rotation> frontier{kIdentity};
  while (!frontier.empty()) {
    std::vector<Rotation> next;
    for (const Rotation &a : frontier)
      for (const Rotation &g : generators) {
        const Rotation p = multiply(a, g);
        if (group.insert(p).second)
          next.push_back(p);
      }
    frontier.swap(next);
  }
  std::vector<Rotation> out(group.begin(), group.end());
  std::stable_partition(out.begin(), out.end(),
                        [](const Rotation &r) { return r == kIdentity; });
  return out;
}

gemmi::UnitCell to_gemmi(const UnitCell &c) {
  return gemmi::UnitCell(c.a, c.b, c.c, c.alpha, c.beta, c.gamma);
}

std::string axis_text(const std::array<std::int32_t, 3> &v) {
  std::string out;
  const char *names = "abc";
  for (std::int32_t i = 0; i < 3; ++i) {
    const std::int32_t c = v[static_cast<std::size_t>(i)];
    if (c == 0)
      continue;
    if (c < 0)
      out += "-";
    else if (!out.empty())
      out += "+";
    if (std::abs(c) != 1)
      out += std::to_string(std::abs(c)) + "*";
    out += names[i];
  }
  return out;
}

} // namespace

Miller apply(const Rotation &r, const Miller &h) {
  Miller out{};
  for (std::int32_t j = 0; j < 3; ++j)
    out[static_cast<std::size_t>(j)] =
        r[static_cast<std::size_t>(0 * 3 + j)] * h[0] +
        r[static_cast<std::size_t>(1 * 3 + j)] * h[1] +
        r[static_cast<std::size_t>(2 * 3 + j)] * h[2];
  return out;
}

std::vector<Rotation> lattice_symmetry(const UnitCell &cell, double max_delta) {
  const gemmi::GroupOps ops =
      gemmi::find_lattice_symmetry(to_gemmi(cell), 'P', max_delta);
  std::vector<Rotation> out;
  for (const gemmi::Op &op : ops.sym_ops)
    out.push_back(from_gemmi(op.rot));
  std::stable_partition(out.begin(), out.end(),
                        [](const Rotation &r) { return r == kIdentity; });
  return out;
}

std::vector<std::vector<Rotation>>
subgroups(const std::vector<Rotation> &group) {
  std::set<std::vector<Rotation>> seen;
  for (std::size_t i = 0; i < group.size(); ++i)
    for (std::size_t j = i; j < group.size(); ++j) {
      std::vector<Rotation> g = closure({group[i], group[j]});
      std::vector<Rotation> key = g;
      std::sort(key.begin(), key.end());
      seen.insert(key);
    }
  std::vector<std::vector<Rotation>> out;
  for (const std::vector<Rotation> &key : seen) {
    std::vector<Rotation> g = key;
    std::stable_partition(g.begin(), g.end(),
                          [](const Rotation &r) { return r == kIdentity; });
    out.push_back(std::move(g));
  }
  std::sort(out.begin(), out.end(),
            [](const auto &a, const auto &b) { return a.size() > b.size(); });
  return out;
}

std::optional<Setting> reference_setting(const std::vector<Rotation> &rotations,
                                         const UnitCell &cell) {
  // The Patterson group in the given (primitive) basis: rotations, inversion.
  gemmi::GroupOps base;
  base.cen_ops.push_back({0, 0, 0});
  for (const Rotation &r : rotations) {
    gemmi::Op op = gemmi::Op::identity();
    for (std::int32_t i = 0; i < 3; ++i)
      for (std::int32_t j = 0; j < 3; ++j)
        op.rot[i][j] = r[static_cast<std::size_t>(i * 3 + j)] * gemmi::Op::DEN;
    base.sym_ops.push_back(op);
    gemmi::Op inverted = op;
    inverted.rot = op.negated_rot();
    base.sym_ops.push_back(inverted);
  }
  // Direct-space lattice vectors, components -3..3, where a conventional axis
  // can lie: along a rotation axis, which some rotation fixes. A group with
  // a single axis -- cyclic -- has its conventional a and b perpendicular to
  // it, where no rotation of the group fixes them: a two-fold reverses them,
  // and for a three- or six-fold they are found by the cell's metric.
  //
  // Not -2..2, as it was: a rhombohedral lattice's three-fold, the hexagonal
  // c, is the sum of three vectors of the rhombohedral cell, and in a reduced
  // cell it can need a 3 -- on Graeme's small molecule (13 November) it was
  // [2,-1,-3], so R -3 m and R -3 had no c to be found along, scored best
  // and could not be named: mxi symmetry stopped.
  const gemmi::UnitCell metric = to_gemmi(cell);
  const auto cartesian = [&](const std::array<std::int32_t, 3> &v) {
    return metric.orth.mat.multiply(gemmi::Vec3(v[0], v[1], v[2]));
  };
  std::vector<std::array<std::int32_t, 3>> all;
  constexpr std::int32_t kReach = 3;
  for (std::int32_t x = -kReach; x <= kReach; ++x)
    for (std::int32_t y = -kReach; y <= kReach; ++y)
      for (std::int32_t z = -kReach; z <= kReach; ++z)
        if (x != 0 || y != 0 || z != 0)
          all.push_back({x, y, z});
  const auto image = [](const Rotation &r,
                        const std::array<std::int32_t, 3> &v) {
    std::array<std::int32_t, 3> out{};
    for (std::int32_t i = 0; i < 3; ++i)
      out[static_cast<std::size_t>(i)] =
          r[static_cast<std::size_t>(i * 3)] * v[0] +
          r[static_cast<std::size_t>(i * 3 + 1)] * v[1] +
          r[static_cast<std::size_t>(i * 3 + 2)] * v[2];
    return out;
  };
  std::vector<std::array<std::int32_t, 3>> candidates, fixed_axes;
  for (const auto &v : all)
    for (const Rotation &r : rotations)
      if (r != kIdentity && image(r, v) == v) {
        candidates.push_back(v);
        fixed_axes.push_back(v);
        break;
      }
  // Do the fixed vectors span space? If not, the group has one axis.
  bool spans = false;
  for (std::size_t i = 0; i < fixed_axes.size() && !spans; ++i)
    for (std::size_t j = i + 1; j < fixed_axes.size() && !spans; ++j) {
      const gemmi::Vec3 a = cartesian(fixed_axes[i]),
                        b = cartesian(fixed_axes[j]);
      if (a.cross(b).length() > 1e-6 * a.length() * b.length())
        spans = true;
    }
  // With an axis of order three or more, the conventional a and b lie
  // perpendicular to it, and need not be fixed by any rotation of the group:
  // in P -3 1 m the two-folds lie between them, along [1 -1 0] and its
  // equivalents, and the group went unnamed, printed "?" (Graeme, 25
  // November, o1333 of A71EV2AZ). So the vectors perpendicular to such an
  // axis are candidates too, as for a group of one axis below.
  if (spans) {
    const auto order = [&](const Rotation &r) {
      Rotation p = r;
      for (std::int32_t k = 1; k <= 6; ++k) {
        if (p == kIdentity)
          return k;
        Rotation q{};
        for (std::size_t i = 0; i < 3; ++i)
          for (std::size_t j = 0; j < 3; ++j)
            for (std::size_t l = 0; l < 3; ++l)
              q[i * 3 + j] += p[i * 3 + l] * r[l * 3 + j];
        p = q;
      }
      return 0;
    };
    for (const Rotation &r : rotations) {
      if (r == kIdentity || order(r) < 3)
        continue;
      for (const auto &v : all)
        if (image(r, v) == v) {
          const gemmi::Vec3 axis = cartesian(v);
          for (const auto &u : all) {
            const gemmi::Vec3 c = cartesian(u);
            if (std::abs(c.dot(axis)) < 0.035 * c.length() * axis.length() &&
                std::find(candidates.begin(), candidates.end(), u) ==
                    candidates.end())
              candidates.push_back(u);
          }
          break;
        }
      break;
    }
  }
  if (rotations.size() <= 1) {
    candidates = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}; // P -1: the cell as it is
  } else if (!spans && !fixed_axes.empty()) {
    const gemmi::Vec3 axis = cartesian(fixed_axes.front());
    for (const auto &v : all) {
      bool reversed = false;
      for (const Rotation &r : rotations) {
        const auto rv = image(r, v);
        if (rv[0] == -v[0] && rv[1] == -v[1] && rv[2] == -v[2])
          reversed = true;
      }
      const gemmi::Vec3 c = cartesian(v);
      const bool perpendicular =
          std::abs(c.dot(axis)) < 0.035 * c.length() * axis.length();
      if (reversed || perpendicular)
        candidates.push_back(v);
    }
  }

  const std::size_t want = base.sym_ops.size();
  std::optional<Setting> best;
  std::int32_t best_cost = 1 << 30;
  double best_beta = 1e9;
  std::int32_t best_negatives = 1 << 30;
  std::int32_t best_order =
      1 << 30; // monoclinic: acute beta, then a > c, count against
  for (const auto &u : candidates)
    for (const auto &v : candidates)
      for (const auto &w : candidates) {
        const std::int32_t det = u[0] * (v[1] * w[2] - v[2] * w[1]) -
                                 v[0] * (u[1] * w[2] - u[2] * w[1]) +
                                 w[0] * (u[1] * v[2] - u[2] * v[1]);
        if (det <= 0 || det > 4)
          continue;
        std::int32_t cost = 0;
        for (std::int32_t i = 0; i < 3; ++i)
          cost += std::abs(u[static_cast<std::size_t>(i)]) +
                  std::abs(v[static_cast<std::size_t>(i)]) +
                  std::abs(w[static_cast<std::size_t>(i)]);
        std::int32_t negatives = 0;
        for (std::int32_t i = 0; i < 3; ++i)
          negatives += (u[static_cast<std::size_t>(i)] < 0) +
                       (v[static_cast<std::size_t>(i)] < 0) +
                       (w[static_cast<std::size_t>(i)] < 0);
        if (cost > best_cost)
          continue;
        // M: columns the new axes. The operators move by cob = M^-1.
        gemmi::Op m = gemmi::Op::identity();
        for (std::int32_t i = 0; i < 3; ++i) {
          m.rot[i][0] = u[static_cast<std::size_t>(i)] * gemmi::Op::DEN;
          m.rot[i][1] = v[static_cast<std::size_t>(i)] * gemmi::Op::DEN;
          m.rot[i][2] = w[static_cast<std::size_t>(i)] * gemmi::Op::DEN;
        }
        gemmi::GroupOps ops = base;
        ops.change_basis_backward(m);
        bool integral = true;
        for (const gemmi::Op &op : ops.sym_ops)
          for (std::int32_t i = 0; i < 3 && integral; ++i)
            for (std::int32_t j = 0; j < 3; ++j)
              if (op.rot[i][j] % gemmi::Op::DEN != 0)
                integral = false;
        if (!integral)
          continue;
        const char centring = ops.find_centering();
        const gemmi::SpaceGroup *found = nullptr;
        for (const gemmi::SpaceGroup &sg : gemmi::spacegroup_tables::main) {
          if (!sg.is_reference_setting() || sg.hall[0] != '-' ||
              sg.hall[1] != centring)
            continue;
          const gemmi::GroupOps ref = sg.operations();
          if (ref.sym_ops.size() * ref.cen_ops.size() !=
              want * ops.cen_ops.size())
            continue;
          if (ops.is_same_as(ref)) {
            found = &sg;
            break;
          }
        }
        if (!found)
          continue;
        const std::string text =
            axis_text(u) + "," + axis_text(v) + "," + axis_text(w);
        const ChangeOfBasis cb = ChangeOfBasis::parse(text);
        Crystal c;
        // Only the metric matters here: beta of the new cell, for monoclinic.
        const gemmi::UnitCell g = to_gemmi(cell);
        c.A = Mat3{g.frac.mat[0][0], g.frac.mat[1][0], g.frac.mat[2][0],
                   g.frac.mat[0][1], g.frac.mat[1][1], g.frac.mat[2][1],
                   g.frac.mat[0][2], g.frac.mat[1][2], g.frac.mat[2][2]};
        cb.apply(c);
        // beta nearest 90 decides only for monoclinic, one two-fold; for any
        // other group it chose a permutation of a triclinic cell's axes.
        const bool monoclinic = rotations.size() == 2;
        const UnitCell made = c.cell();
        const double beta = monoclinic ? std::abs(made.beta - 90.0) : 0.0;
        // The convention's own order for a monoclinic cell, after beta
        // nearest 90: beta not acute, then a no longer than c -- cctbx's best
        // cell, which DIALS reports. A tie-break on minus signs alone had
        // taken b,c,a over a,-c,b for Graeme's 6S0R, a and c swapped.
        // Any other lattice: the axes in order of length, a <= b <= c, as
        // cctbx's best cell and DIALS report -- counted as the pairs out of
        // order. Without it every permutation of an orthorhombic cell tied, and
        // the first found won: a small molecule's 5.42 8.13 12.02 A, already
        // in order, reindexed c,a,b to 12.02 5.42 8.13 (Graeme, 20 October).
        // A group's own unique axis (tetragonal, hexagonal) has already
        // decided which permutations are candidates; this decides the rest.
        // Lengths within half a per cent count as equal: a refined cubic cell's
        // edges differ in their hundredths, and an exact comparison let that
        // outrank the fewest minus signs (insulin's b+c,a+c,a+b had become
        // -b-c,a+b,a+c).
        const auto inversions = [&] {
          const double l[3] = {made.a, made.b, made.c};
          std::int32_t k = 0;
          for (std::int32_t x = 0; x < 3; ++x)
            for (std::int32_t y = x + 1; y < 3; ++y)
              k += l[x] > l[y] * 1.005 ? 1 : 0;
          return k;
        };
        const std::int32_t order = monoclinic
                                       ? (made.beta < 90.0 - 1e-6 ? 2 : 0) +
                                             (made.a > made.c + 1e-6 ? 1 : 0)
                                       : inversions();
        // Fewest coefficients; then, for monoclinic, beta nearest 90 and the
        // order above; then the fewest negative signs, so that the operator
        // reads as DIALS' do.
        const bool same_beta = std::abs(beta - best_beta) <= 1e-6;
        const bool better =
            cost < best_cost ||
            (cost == best_cost &&
             (beta < best_beta - 1e-6 ||
              (same_beta &&
               (order < best_order ||
                (order == best_order && negatives < best_negatives)))));
        if (better) {
          best_cost = cost;
          best_beta = beta;
          best_negatives = negatives;
          best_order = order;
          Setting s{SpaceGroup::from_hall(std::string(" ") + found->hall), cb,
                    text};
          best = std::move(s);
        }
      }
  return best;
}

UnitCell reindexed_cell(const UnitCell &cell, const ChangeOfBasis &cb) {
  const gemmi::UnitCell g = to_gemmi(cell);
  gemmi::Vec3 axes[3];
  for (std::int32_t j = 0; j < 3; ++j)
    axes[j] = g.orth.mat.multiply(
        gemmi::Vec3(cb.M.m[static_cast<std::size_t>(0 * 3 + j)],
                    cb.M.m[static_cast<std::size_t>(1 * 3 + j)],
                    cb.M.m[static_cast<std::size_t>(2 * 3 + j)]));
  const auto angle = [](const gemmi::Vec3 &a, const gemmi::Vec3 &b) {
    return std::acos(std::fmax(-1.0, std::fmin(1.0, a.cos_angle(b)))) * 180.0 /
           std::acos(-1.0);
  };
  return UnitCell{axes[0].length(),        axes[1].length(),
                  axes[2].length(),        angle(axes[1], axes[2]),
                  angle(axes[0], axes[2]), angle(axes[0], axes[1])};
}

double d_spacing(const UnitCell &cell, const Miller &hkl) {
  return to_gemmi(cell).calculate_d(gemmi::Miller{hkl[0], hkl[1], hkl[2]});
}

std::vector<SpaceGroup> space_groups_with_patterson(const SpaceGroup &patterson,
                                                    bool proper_only) {
  gemmi::GroupOps target = gemmi::symops_from_hall(patterson.hall().c_str());
  std::vector<SpaceGroup> out;
  for (const gemmi::SpaceGroup &sg : gemmi::spacegroup_tables::main) {
    if (!sg.is_reference_setting())
      continue;
    // Macromolecules are chiral, so their crystals are in groups of proper
    // rotations only (the Sohncke groups), as dials.symmetry assumes: a
    // centrosymmetric group is its own Patterson group, and would otherwise
    // be offered for every crystal of a centric Laue class.
    const gemmi::GroupOps full = sg.operations();
    bool proper = true;
    for (const gemmi::Op &op : full.sym_ops)
      if (op.det_rot() < 0)
        proper = false;
    if (proper_only && !proper)
      continue;
    gemmi::GroupOps ops = full.derive_symmorphic();
    ops.add_inversion();
    if (ops.is_same_as(target))
      out.push_back(SpaceGroup::from_hall(std::string(" ") + sg.hall));
  }
  std::stable_sort(out.begin(), out.end(),
                   [](const SpaceGroup &a, const SpaceGroup &b) {
                     return a.number() < b.number();
                   });
  return out;
}

std::vector<std::array<std::int32_t, 9>> SpaceGroup::rotations() const {
  std::vector<std::array<std::int32_t, 9>> out;
  for (const gemmi::Op &op : impl_->ops.sym_ops)
    out.push_back(from_gemmi(op.rot));
  return out;
}

void regularise_cell(Crystal &crystal, const SpaceGroup &group) {
  const std::vector<Rotation> rotations = group.rotations();
  if (rotations.size() <= 1)
    return; // P 1: nothing to impose
  crystal.A = regularised(crystal.A, rotations);
  for (Mat3 &a : crystal.A_points)
    a = regularised(a, rotations);
}

std::vector<Rotation> rotations_of_hall(const std::string &hall) {
  const gemmi::GroupOps ops = gemmi::symops_from_hall(hall.c_str());
  std::vector<Rotation> out;
  for (const gemmi::Op &op : ops.sym_ops)
    out.push_back(from_gemmi(op.rot));
  std::stable_partition(out.begin(), out.end(),
                        [](const Rotation &r) { return r == kIdentity; });
  return out;
}

bool same_group(const std::string &hall_a, const std::string &hall_b) {
  return gemmi::symops_from_hall(hall_a.c_str())
      .is_same_as(gemmi::symops_from_hall(hall_b.c_str()));
}

char centring_of_hall(const std::string &hall) {
  return gemmi::symops_from_hall(hall.c_str()).find_centering();
}

ChangeOfBasis primitive_basis(char centring) {
  switch (centring) {
  case 'P':
    return ChangeOfBasis::parse("a,b,c");
  case 'I':
    return ChangeOfBasis::parse(
        "-1/2a+1/2b+1/2c,1/2a-1/2b+1/2c,1/2a+1/2b-1/2c");
  case 'F':
    return ChangeOfBasis::parse("1/2b+1/2c,1/2a+1/2c,1/2a+1/2b");
  case 'C':
    return ChangeOfBasis::parse("1/2a-1/2b,1/2a+1/2b,c");
  case 'A':
    return ChangeOfBasis::parse("a,1/2b-1/2c,1/2b+1/2c");
  case 'B':
    return ChangeOfBasis::parse("1/2a-1/2c,b,1/2a+1/2c");
  case 'R': // obverse, on hexagonal axes
  case 'H':
    return ChangeOfBasis::parse(
        "2/3a+1/3b+1/3c,-1/3a+1/3b+1/3c,-1/3a-2/3b+1/3c");
  default:
    throw std::runtime_error(std::string("no primitive cell for centring '") +
                             centring + "'");
  }
}

namespace {

// A change of basis in DIALS' notation, its coefficients fractions where
// they are -- a centred cell's primitive one has halves.
std::string describe_any(const ChangeOfBasis &cb) {
  bool integral = true;
  for (double v : cb.M.m)
    integral = integral && std::abs(v - std::round(v)) < 1e-9;
  if (integral)
    return describe(cb);
  std::string out;
  const char axis[3] = {'a', 'b', 'c'};
  for (std::size_t j = 0; j < 3; ++j) {
    std::string term;
    for (std::size_t i = 0; i < 3; ++i) {
      const double v = cb.M(i, j);
      if (std::abs(v) < 1e-9)
        continue;
      term += v < 0 ? "-" : (term.empty() ? "" : "+");
      const double x = std::abs(v);
      if (std::abs(x - 1.0) > 1e-9) {
        bool done = false;
        for (std::int32_t d : {2, 3, 4, 6}) {
          const double n = x * d;
          if (std::abs(n - std::round(n)) < 1e-9) {
            term += std::to_string(std::lround(n)) + "/" + std::to_string(d);
            done = true;
            break;
          }
        }
        if (!done)
          term += std::to_string(x);
      }
      term += axis[i];
    }
    out += (j ? "," : "") + (term.empty() ? std::string("0") : term);
  }
  return out;
}

// The 24 permutations of the axes with signs that keep their handedness.
std::vector<Mat3> signed_permutations() {
  std::vector<Mat3> out{Mat3::identity()};
  const std::int32_t perms[6][3] = {{0, 1, 2}, {1, 2, 0}, {2, 0, 1},
                                    {1, 0, 2}, {0, 2, 1}, {2, 1, 0}};
  for (const auto &p : perms)
    for (std::int32_t signs = 0; signs < 8; ++signs) {
      Mat3 m{0, 0, 0, 0, 0, 0, 0, 0, 0};
      for (std::int32_t j = 0; j < 3; ++j)
        m(static_cast<std::size_t>(p[j]), static_cast<std::size_t>(j)) =
            (signs >> j) & 1 ? -1.0 : 1.0;
      if (m.determinant() > 0.0 && !(m.m == Mat3::identity().m))
        out.push_back(m);
    }
  return out;
}

} // namespace

std::optional<GroupSetting> group_setting(const Crystal &crystal,
                                          const SpaceGroup &group,
                                          const UnitCell *known,
                                          double max_delta) {
  if (!group.reference_setting())
    return std::nullopt;
  // From the crystal's own setting to a primitive cell of its lattice.
  const ChangeOfBasis to_primitive =
      primitive_basis(centring_of_hall(crystal.space_group_hall));
  Crystal primitive = crystal;
  primitive.A_points.clear();
  to_primitive.apply(primitive);
  const UnitCell cell = primitive.cell();

  // The group's Patterson group: its rotations, centring and inversion.
  gemmi::GroupOps target =
      gemmi::symops_from_hall(group.hall().c_str()).derive_symmorphic();
  target.add_inversion();
  const std::size_t proper = target.sym_ops.size() / 2;
  const std::vector<Mat3> permutations =
      known ? signed_permutations() : std::vector<Mat3>{Mat3::identity()};

  std::optional<GroupSetting> best;
  for (const std::vector<Rotation> &sub :
       subgroups(lattice_symmetry(cell, max_delta))) {
    if (sub.size() != proper)
      continue;
    const std::optional<Setting> s = reference_setting(sub, cell);
    if (!s ||
        !gemmi::symops_from_hall(s->group.hall().c_str()).is_same_as(target))
      continue;
    for (const Mat3 &P : permutations) {
      gemmi::Op op = gemmi::Op::identity();
      for (std::int32_t i = 0; i < 3; ++i)
        for (std::int32_t j = 0; j < 3; ++j)
          op.rot[i][j] =
              static_cast<std::int32_t>(std::lround(P(
                  static_cast<std::size_t>(i), static_cast<std::size_t>(j)))) *
              gemmi::Op::DEN;
      gemmi::GroupOps moved = target;
      moved.change_basis_backward(op);
      if (!moved.is_same_as(target))
        continue;
      GroupSetting g{ChangeOfBasis{}, "", group, UnitCell{}, 0.0, 0.0};
      g.cb.M = to_primitive.M * s->cb.M * P;
      Crystal c = crystal;
      c.A_points.clear();
      g.cb.apply(c);
      g.cell = c.cell();
      Crystal r = c;
      regularise_cell(r, group);
      g.misfit = cell_difference(g.cell, r.cell());
      g.from_known = known ? cell_difference(*known, g.cell) : 0.0;
      // Nearest the known cell, by more than rounding; then the best fit of
      // the group's form; the first found -- the identity, the reference
      // setting's own choice -- on a tie.
      const bool better = !best || g.from_known < best->from_known - 1e-9 ||
                          (std::abs(g.from_known - best->from_known) <= 1e-9 &&
                           g.misfit < best->misfit - 1e-9);
      if (better) {
        g.cb_text = describe_any(g.cb);
        best = std::move(g);
      }
    }
  }
  return best;
}

} // namespace mxi

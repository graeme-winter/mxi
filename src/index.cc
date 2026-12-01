#include "index.hh"

#include <gemmi/symmetry.hpp>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <map>
#include <numbers>
#include <numeric>
#include <tuple>
#include <unordered_map>

#include "fft.hh"
#include "output.hh"
#include "parallel.hh"
#include "refine.hh"

namespace mxi {

namespace {

// Wall clock in seconds. Wall rather than CPU: the question is how long
// someone waits, and a thread count that changes the answer is part of it.
//: The last transform and peak search, in seconds. A file-scope pair rather
//: than a return value because find_candidate_vectors is on a public header
//: and its signature is not worth changing to answer one question about where
//: four seconds go.
std::size_t g_triples_scored = 0;
std::size_t g_triples_skipped = 0;
double g_known_share = 1.0;
double g_last_fft_seconds = 0.0;
double g_last_peak_seconds = 0.0;

double now_seconds() {
  return std::chrono::duration<double>(
             std::chrono::steady_clock::now().time_since_epoch())
      .count();
}

} // namespace

std::vector<Vec3> reciprocal_lattice_points(const ExperimentList &experiments,
                                            const Table &reflections) {
  const Column &xyz = reflections.at("xyzobs.px.value");
  const bool has_id = reflections.has("id");
  const bool has_panel = reflections.has("panel");

  std::vector<Vec3> out;
  out.reserve(reflections.nrows);
  for (std::size_t i = 0; i < reflections.nrows; ++i) {
    const std::size_t id =
        has_id ? static_cast<std::size_t>(
                     std::max<std::int64_t>(0, reflections.at("id").integer(i)))
               : 0;
    if (id >= experiments.size()) {
      throw ReflError("reflection " + std::to_string(i) +
                      " has experiment id " + std::to_string(id) +
                      " but there are only " +
                      std::to_string(experiments.size()) + " experiments");
    }
    const std::size_t panel =
        has_panel ? static_cast<std::size_t>(reflections.at("panel").integer(i))
                  : 0;
    out.push_back(reciprocal_lattice_point(experiments[id], panel,
                                           xyz.real(i, 0), xyz.real(i, 1),
                                           xyz.real(i, 2)));
  }
  return out;
}

std::vector<std::int32_t> observation_groups(const ExperimentList &experiments,
                                             const Table &reflections,
                                             double block_degrees) {
  std::vector<std::int32_t> groups(reflections.nrows, 0);
  if (!reflections.has("xyzobs.px.value"))
    return groups;
  const Column &obs = reflections.at("xyzobs.px.value");
  const bool has_id = reflections.has("id");
  for (std::size_t i = 0; i < reflections.nrows; ++i) {
    std::size_t which = 0;
    if (has_id) {
      const std::int64_t id = reflections.at("id").integer(i);
      if (id >= 0 && static_cast<std::size_t>(id) < experiments.size()) {
        which = static_cast<std::size_t>(id);
      }
    }
    const Scan &scan = experiments[which].scan;
    const double phi = Scan::degrees(scan.phi_from_z(obs.real(i, 2)));
    // Which angular block, counted from zero. A sweep shorter than one block
    // puts everything in one group and nothing changes.
    const double width = block_degrees > 0.0 ? block_degrees : 30.0;
    const std::int32_t block =
        static_cast<std::int32_t>(std::floor(phi / width));
    groups[i] = static_cast<std::int32_t>(which) * 100000 + block;
  }
  return groups;
}

double estimate_max_cell(const std::vector<Vec3> &points,
                         const std::vector<std::int32_t> &groups) {
  if (points.size() < 4)
    return 0.0;
  if (groups.size() != points.size())
    return estimate_max_cell(points);
  const std::size_t sample = std::min<std::size_t>(500, points.size());
  const std::size_t step = std::max<std::size_t>(1, points.size() / sample);
  constexpr double kCoincident = 1e-4;

  std::vector<double> nearest;
  for (std::size_t i = 0; i < points.size(); i += step) {
    double best = 1e30;
    for (std::size_t j = 0; j < points.size(); ++j) {
      if (i == j || groups[i] != groups[j])
        continue;
      const double d = (points[i] - points[j]).norm_squared();
      if (d > kCoincident * kCoincident && d < best)
        best = d;
    }
    if (best < 1e29)
      nearest.push_back(std::sqrt(best));
  }
  if (nearest.empty())
    return 0.0;
  std::nth_element(nearest.begin(), nearest.begin() + nearest.size() / 2,
                   nearest.end());
  const double median = nearest[nearest.size() / 2];
  if (!(median > 0.0))
    return 0.0;
  return 1.5 / median;
}

double estimate_max_cell(const std::vector<Vec3> &points) {
  if (points.size() < 4)
    return 0.0;
  // The nearest-neighbour distance between reciprocal lattice points is, for a
  // well-sampled lattice, the shortest reciprocal cell edge -- so its
  // reciprocal is the longest real-space edge. The median is used rather than
  // the minimum because a handful of near-coincident spots (a split peak, two
  // lattices) would otherwise set the cell for the whole dataset.
  //
  // Sampled rather than exhaustive: this is O(sample * n), and the median of a
  // few hundred nearest-neighbour distances is as good as the median of tens
  // of thousands for a number that only has to be roughly right.
  const std::size_t sample = std::min<std::size_t>(500, points.size());
  const std::size_t step = std::max<std::size_t>(1, points.size() / sample);

  // Coincident points are skipped, and this is not a guard against bad data --
  // it is a property of the input. Pooling several sweeps of one crystal puts
  // the same reflection, measured at different goniometer settings, at the
  // same place in the crystal frame. That is the whole point of measuring more
  // than one sweep. Counting those pairs makes the nearest-neighbour spacing
  // vanish and the estimated cell diverge: on two sweeps of insulin it came
  // out at 9e15 Angstrom and no candidate vectors were found at all.
  //
  // The floor corresponds to a ten-thousand Angstrom cell, which is an order
  // of magnitude beyond anything this will ever see, so nothing real is lost.
  constexpr double kCoincident = 1e-4;

  std::vector<double> nearest;
  for (std::size_t i = 0; i < points.size(); i += step) {
    double best = 1e30;
    for (std::size_t j = 0; j < points.size(); ++j) {
      if (i == j)
        continue;
      const double d = (points[i] - points[j]).norm_squared();
      if (d > kCoincident * kCoincident && d < best)
        best = d;
    }
    if (best < 1e29)
      nearest.push_back(std::sqrt(best));
  }
  if (nearest.empty())
    return 0.0;
  std::nth_element(nearest.begin(), nearest.begin() + nearest.size() / 2,
                   nearest.end());
  const double median = nearest[nearest.size() / 2];
  if (!(median > 0.0))
    return 0.0;
  // A margin, because the estimate is a lower bound on the cell: a lattice
  // seen at less than full sampling gives neighbours further apart than the
  // true cell spacing, never closer.
  return 1.5 / median;
}

double max_cell_from_neighbours(std::vector<double> direct, double multiplier) {
  // dials/algorithms/indexing/nearest_neighbor.py, NeighborAnalysis.
  direct.erase(std::remove_if(direct.begin(), direct.end(),
                              [](double d) { return !(d > 1.0); }),
               direct.end());
  std::sort(direct.begin(), direct.end());
  direct.resize(static_cast<std::size_t>(
      std::floor(0.99 * static_cast<double>(direct.size()))));
  const std::size_t slots = direct.size() / 5;
  if (slots < 1 || direct.size() <= 10)
    return 0.0;
  // flex.histogram: slots of equal width from the least value to the greatest,
  // the greatest in the last.
  const double lo = direct.front(), hi = direct.back();
  const double width = (hi - lo) / static_cast<double>(slots);
  if (!(width > 0.0))
    return multiplier * hi;
  std::vector<double> count(slots, 0.0);
  for (double d : direct) {
    std::size_t k = static_cast<std::size_t>((d - lo) / width);
    count[std::min(k, slots - 1)] += 1.0;
  }
  const double tallest = *std::max_element(count.begin(), count.end());
  std::size_t last = 0;
  for (std::size_t k = 0; k < slots; ++k)
    if (count[k] > 0.25 * tallest)
      last = k;
  return multiplier * (lo + static_cast<double>(last + 1) * width);
}

namespace {

// d*^2 of every reflection of hexagonal ice not absent in P 63/m m c, to
// d_min, as DIALS's PowderRingFilter makes its rings.
std::vector<double> ice_rings(double d_min) {
  const double a = 4.498, c = 7.338;
  const double half = 0.002; // DIALS's width 0.004, halved
  const double limit = 1.0 / (d_min * d_min) + half;
  const gemmi::GroupOps ops =
      gemmi::find_spacegroup_by_number(194)->operations();
  const std::int32_t hmax =
      static_cast<std::int32_t>(std::ceil(a * std::sqrt(limit))) + 1;
  const std::int32_t lmax =
      static_cast<std::int32_t>(std::ceil(c * std::sqrt(limit))) + 1;
  std::vector<double> rings;
  for (std::int32_t h = -hmax; h <= hmax; ++h)
    for (std::int32_t k = -hmax; k <= hmax; ++k)
      for (std::int32_t l = 0; l <= lmax; ++l) {
        if (h == 0 && k == 0 && l == 0)
          continue;
        const double ds2 = 4.0 / 3.0 * (h * h + h * k + k * k) / (a * a) +
                           static_cast<double>(l * l) / (c * c);
        if (ds2 > limit || ops.is_systematically_absent({h, k, l}))
          continue;
        rings.push_back(ds2);
      }
  std::sort(rings.begin(), rings.end());
  rings.erase(
      std::unique(rings.begin(), rings.end(),
                  [](double x, double y) { return std::fabs(x - y) < 1e-12; }),
      rings.end());
  return rings;
}

} // namespace

// Each point's nearest neighbour among `members`, by a grid of cells: every
// cell within Chebyshev distance k searched before any beyond, and the search
// stopped once the best found is within k cells -- nothing unsearched can be
// nearer. Coincident points (a reflection seen twice) are not neighbours.
//
// The cells' points held together in one array, sorted by cell, each cell's
// first found by an index -- a dense one where the grid is a few cells a point,
// else a hash (points nearly in a plane make the cells small and the grid
// huge) -- and only each shell's own cells visited, the points shared among
// the threads, each its own slot. The neighbours, and so the distances and
// their order, are exactly those of the std::map and whole-cube search this
// replaced, which had taken 10 of a 13 second indexing run on 428 349 spots
// (Graeme): tested against every pair (tests/test_index_neighbours.cc).
std::vector<double>
inverse_nearest_neighbours(const std::vector<Vec3> &points,
                           const std::vector<std::size_t> &members) {
  std::vector<double> direct;
  const std::size_t n = members.size();
  if (n < 2)
    return direct;
  Vec3 lo = points[members[0]], hi = lo;
  for (std::size_t m : members) {
    const Vec3 &p = points[m];
    lo = Vec3{std::min(lo.x, p.x), std::min(lo.y, p.y), std::min(lo.z, p.z)};
    hi = Vec3{std::max(hi.x, p.x), std::max(hi.y, p.y), std::max(hi.z, p.z)};
  }
  // The cells about a point apiece: each span floored at a thousandth of the
  // widest, not at 1e-9 -- points nearly in a plane (a thin wedge of a sweep)
  // had made the cells minute against their spacing, and each search hundreds
  // of shells deep. Any size finds the nearest exactly; this one, quickly.
  const Vec3 span = hi - lo;
  const double widest = std::max({span.x, span.y, span.z});
  const double floor_at = std::max(widest * 1e-3, 1e-9);
  const double volume = std::max(span.x, floor_at) *
                        std::max(span.y, floor_at) * std::max(span.z, floor_at);
  const double h = std::cbrt(volume / static_cast<double>(n)) + 1e-12;
  const auto index = [&](double v, double origin) {
    return static_cast<std::int64_t>(std::floor((v - origin) / h));
  };
  const std::int64_t nx = index(hi.x, lo.x) + 1, ny = index(hi.y, lo.y) + 1,
                     nz = index(hi.z, lo.z) + 1;
  const auto key = [&](std::int64_t x, std::int64_t y, std::int64_t z) {
    return (x * ny + y) * nz + z;
  };

  // The members sorted by cell: each cell's points [start, end) of `sorted`.
  std::vector<std::int64_t> cell_of(n);
  for (std::size_t i = 0; i < n; ++i) {
    const Vec3 &p = points[members[i]];
    cell_of[i] = key(index(p.x, lo.x), index(p.y, lo.y), index(p.z, lo.z));
  }
  std::vector<std::size_t> order(n);
  std::iota(order.begin(), order.end(), 0);
  std::stable_sort(
      order.begin(), order.end(),
      [&](std::size_t a, std::size_t b) { return cell_of[a] < cell_of[b]; });
  std::vector<std::size_t> sorted(n);
  for (std::size_t i = 0; i < n; ++i)
    sorted[i] = members[order[i]];
  const double cells = static_cast<double>(nx) * static_cast<double>(ny) *
                       static_cast<double>(nz);
  const bool dense = cells <= 4.0 * static_cast<double>(n) + 1024.0;
  std::vector<std::uint32_t> first; // dense: cell -> start; nz*ny*nx + 1
  std::unordered_map<std::int64_t, std::pair<std::uint32_t, std::uint32_t>>
      spans;
  if (dense) {
    first.assign(static_cast<std::size_t>(cells) + 1, 0);
    for (std::size_t i = 0; i < n; ++i)
      ++first[static_cast<std::size_t>(cell_of[order[i]]) + 1];
    for (std::size_t c = 1; c < first.size(); ++c)
      first[c] += first[c - 1];
  } else {
    spans.reserve(n);
    for (std::size_t i = 0; i < n;) {
      std::size_t j = i;
      while (j < n && cell_of[order[j]] == cell_of[order[i]])
        ++j;
      spans[cell_of[order[i]]] = {static_cast<std::uint32_t>(i),
                                  static_cast<std::uint32_t>(j)};
      i = j;
    }
  }
  const auto range =
      [&](std::int64_t c) -> std::pair<std::uint32_t, std::uint32_t> {
    if (dense)
      return {first[static_cast<std::size_t>(c)],
              first[static_cast<std::size_t>(c) + 1]};
    const auto it = spans.find(c);
    return it == spans.end() ? std::pair<std::uint32_t, std::uint32_t>{0, 0}
                             : it->second;
  };

  constexpr double kCoincident = 1e-4;
  const std::int64_t reach = std::max({nx, ny, nz});
  std::vector<double> best_of(n, 1e300);
  for_each_block(kParallelBlocks, [&](std::size_t b) {
    for (std::size_t i = block_begin(n, kParallelBlocks, b);
         i < block_begin(n, kParallelBlocks, b + 1); ++i) {
      const std::size_t m = members[i];
      const Vec3 &p = points[m];
      const std::int64_t cx = index(p.x, lo.x), cy = index(p.y, lo.y),
                         cz = index(p.z, lo.z);
      double best = 1e300;
      const auto visit = [&](std::int64_t x, std::int64_t y, std::int64_t z) {
        if (x < 0 || y < 0 || z < 0 || x >= nx || y >= ny || z >= nz)
          return;
        const auto [s, e] = range(key(x, y, z));
        for (std::uint32_t t = s; t < e; ++t) {
          const std::size_t o = sorted[t];
          if (o == m)
            continue;
          const double d = (points[o] - p).norm();
          if (d > kCoincident && d < best)
            best = d;
        }
      };
      for (std::int64_t k = 0; k <= reach; ++k) {
        // The shell at Chebyshev distance k: its whole z range where x or y
        // is on the shell, else its two z faces.
        for (std::int64_t x = cx - k; x <= cx + k; ++x)
          for (std::int64_t y = cy - k; y <= cy + k; ++y) {
            if (std::abs(x - cx) == k || std::abs(y - cy) == k) {
              for (std::int64_t z = cz - k; z <= cz + k; ++z)
                visit(x, y, z);
            } else {
              visit(x, y, cz - k);
              if (k > 0)
                visit(x, y, cz + k);
            }
          }
        if (best <= static_cast<double>(k) * h)
          break;
      }
      best_of[i] = best;
    }
  });
  for (std::size_t i = 0; i < n; ++i)
    if (best_of[i] < 1e299)
      direct.push_back(1.0 / best_of[i]);
  return direct;
}

double estimate_max_cell_as_dials(const ExperimentList &experiments,
                                  const Table &reflections,
                                  const std::vector<Vec3> &points) {
  const std::size_t n = points.size();
  if (n < 4 || !reflections.has("xyzobs.px.value"))
    return 0.0;
  std::vector<char> keep(n, 1);

  // Ice rings, as DIALS's ice_rings_selection.
  double d_min = 1e300;
  for (const Vec3 &p : points)
    if (p.norm() > 0.0)
      d_min = std::min(d_min, 1.0 / p.norm());
  if (d_min < 1e299) {
    const std::vector<double> rings = ice_rings(d_min);
    for (std::size_t i = 0; i < n; ++i) {
      const double ds2 = points[i].norm_squared();
      const auto at = std::lower_bound(rings.begin(), rings.end(), ds2 - 0.002);
      if (at != rings.end() && std::fabs(*at - ds2) < 0.002)
        keep[i] = 0;
    }
  }

  // Overlapping boxes, as find_overlaps with no border: two boxes of one
  // experiment and panel whose pixel and frame ranges intersect.
  // Each reflection's experiment and panel read once: looked up by column
  // name for each pair of boxes in the overlap test, they had cost seconds
  // on 428 349 spots (Graeme's).
  std::vector<std::size_t> ids(n, 0), panels(n, 0);
  if (reflections.has("id")) {
    const Column &c = reflections.at("id");
    for (std::size_t i = 0; i < n; ++i) {
      const std::int64_t id = c.integer(i);
      ids[i] = id > 0 && static_cast<std::size_t>(id) < experiments.size()
                   ? static_cast<std::size_t>(id)
                   : 0;
    }
  }
  if (reflections.has("panel")) {
    const Column &c = reflections.at("panel");
    for (std::size_t i = 0; i < n; ++i)
      panels[i] = static_cast<std::size_t>(c.integer(i));
  }
  const auto id_of = [&](std::size_t i) { return ids[i]; };
  const auto panel_of = [&](std::size_t i) { return panels[i]; };
  if (reflections.has("bbox")) {
    const Column &b = reflections.at("bbox");
    std::vector<std::size_t> order(n);
    std::iota(order.begin(), order.end(), 0);
    std::sort(order.begin(), order.end(), [&](std::size_t x, std::size_t y) {
      return b.ints[x * 6 + 4] < b.ints[y * 6 + 4];
    });
    std::vector<std::size_t> active;
    for (std::size_t i : order) {
      const std::int64_t *bi = &b.ints[i * 6];
      active.erase(std::remove_if(active.begin(), active.end(),
                                  [&](std::size_t j) {
                                    return b.ints[j * 6 + 5] <= bi[4];
                                  }),
                   active.end());
      for (std::size_t j : active) {
        const std::int64_t *bj = &b.ints[j * 6];
        // The boxes' extents first: a few integers, and almost every pair
        // fails them.
        if (bi[0] < bj[1] && bj[0] < bi[1] && bi[2] < bj[3] && bj[2] < bi[3] &&
            id_of(i) == id_of(j) && panel_of(i) == panel_of(j)) {
          keep[i] = 0;
          keep[j] = 0;
        }
      }
      active.push_back(i);
    }
  }

  // Groups: experiment, 45 degree block from its first spot, entering or not.
  const Column &obs = reflections.at("xyzobs.px.value");
  std::vector<double> phi(n, 0.0);
  std::vector<double> first(experiments.size(), 1e300);
  std::vector<std::int32_t> entering(n, 0);
  for (std::size_t i = 0; i < n; ++i) {
    if (!keep[i])
      continue;
    const Experiment &e = experiments[id_of(i)];
    phi[i] = Scan::degrees(e.scan.phi_from_z(obs.real(i, 2)));
    first[id_of(i)] = std::min(first[id_of(i)], phi[i]);
    const Vec3 s1 =
        e.detector[panel_of(i)].lab_coord_px(obs.real(i, 0), obs.real(i, 1));
    const Vec3 s0 = e.beam.direction * -1.0;
    entering[i] = s1.dot(e.goniometer.lab_axis().cross(s0)) < 0.0 ? 1 : 0;
  }
  std::map<std::tuple<std::size_t, std::int64_t, std::int32_t>,
           std::vector<std::size_t>>
      groups;
  for (std::size_t i = 0; i < n; ++i)
    if (keep[i])
      groups[{id_of(i),
              static_cast<std::int64_t>(
                  std::floor((phi[i] - first[id_of(i)]) / 45.0)),
              entering[i]}]
          .push_back(i);
  std::vector<double> direct;
  for (const auto &[g, members] : groups) {
    const std::vector<double> these =
        inverse_nearest_neighbours(points, members);
    direct.insert(direct.end(), these.begin(), these.end());
  }
  return max_cell_from_neighbours(std::move(direct));
}

namespace {

struct Peak {
  Vec3 position;
  double height = 0.0;
};

} // namespace

std::vector<Vec3> find_candidate_vectors(const std::vector<Vec3> &points,
                                         const IndexOptions &options,
                                         double d_min, double max_cell,
                                         std::size_t grid) {
  const std::size_t n = grid;
  // The reciprocal grid as dials.index's fft3d makes it: a spacing of
  // 1 / (2.5 max_cell), and no point beyond the grid's own reach, n/2 steps --
  // which on a capped grid is a resolution limit of 5 max_cell / n, as fft3d's.
  // It was 1 / (2 max_cell), and the points beyond the reach wrapped round onto
  // the far side of the grid: on a cell of 43.6, 43.6, 212 A, c* was 2.7 steps
  // of the grid, every point rounded to its nearest node smeared it out with
  // the aliased ones, and no candidate had any c in it at all.
  const double spacing = 1.0 / (2.5 * max_cell);
  const double q_max =
      std::min(1.0 / d_min, 0.5 * static_cast<double>(n) * spacing);

  std::vector<std::complex<double>> f(n * n * n,
                                      std::complex<double>(0.0, 0.0));
  std::size_t used = 0;
  for (const Vec3 &r : points) {
    if (r.norm() > q_max)
      continue;
    // Nearest grid point, wrapped. Wrapping is not a nicety: the transform is
    // periodic, so a point placed at index -3 belongs at n-3 and anywhere else
    // is a different reflection.
    std::int64_t index[3];
    bool ok = true;
    for (std::int32_t k = 0; k < 3; ++k) {
      const std::int64_t g =
          std::lround(r[static_cast<std::size_t>(k)] / spacing);
      if (std::abs(g) > static_cast<std::int64_t>(n) / 2) {
        ok = false;
        break;
      }
      index[k] =
          (g + static_cast<std::int64_t>(n)) % static_cast<std::int64_t>(n);
    }
    if (!ok)
      continue;
    f[(static_cast<std::size_t>(index[0]) * n +
       static_cast<std::size_t>(index[1])) *
          n +
      static_cast<std::size_t>(index[2])] += 1.0;
    ++used;
  }
  if (used < 10)
    return {};

  const double t_fft = now_seconds();
  fft3d(f, n, +1);
  g_last_fft_seconds = now_seconds() - t_fft;

  // Peak search on the modulus. A grid point is a peak if it is at least as
  // large as all twenty-six of its neighbours; ties are broken by taking the
  // first, which only matters for exactly flat regions that are not peaks.
  const double real_spacing = 1.0 / (static_cast<double>(n) * spacing);
  const auto position = [&](std::int64_t i, std::int64_t j, std::int64_t k) {
    const auto wrap = [&](std::int64_t v) {
      return v > static_cast<std::int64_t>(n) / 2
                 ? v - static_cast<std::int64_t>(n)
                 : v;
    };
    return Vec3{static_cast<double>(wrap(i)) * real_spacing,
                static_cast<double>(wrap(j)) * real_spacing,
                static_cast<double>(wrap(k)) * real_spacing};
  };

  std::vector<double> modulus(f.size());
  const double t_peaks = now_seconds();
  for (std::size_t i = 0; i < f.size(); ++i)
    modulus[i] = std::abs(f[i]);

  const std::int64_t ln = static_cast<std::int64_t>(n);
  const auto at = [&](std::int64_t i, std::int64_t j,
                      std::int64_t k) -> double {
    const auto w = [&](std::int64_t v) { return ((v % ln) + ln) % ln; };
    return modulus[(static_cast<std::size_t>(w(i)) * n +
                    static_cast<std::size_t>(w(j))) *
                       n +
                   static_cast<std::size_t>(w(k))];
  };

  std::vector<Peak> peaks;
  for (std::int64_t i = 0; i < ln; ++i) {
    for (std::int64_t j = 0; j < ln; ++j) {
      for (std::int64_t k = 0; k < ln; ++k) {
        const double v = at(i, j, k);
        if (v <= 0.0)
          continue;
        const Vec3 x = position(i, j, k);
        const double length = x.norm();
        if (length < options.min_cell || length > max_cell)
          continue;
        bool best = true;
        for (std::int64_t di = -1; di <= 1 && best; ++di) {
          for (std::int64_t dj = -1; dj <= 1 && best; ++dj) {
            for (std::int64_t dk = -1; dk <= 1; ++dk) {
              if (!di && !dj && !dk)
                continue;
              if (at(i + di, j + dj, k + dk) > v) {
                best = false;
                break;
              }
            }
          }
        }
        if (!best)
          continue;
        // Centroid over the immediate neighbourhood. The grid step is around
        // 0.8 Angstrom, which is an eighth of the smallest cell edge worth
        // finding, so an uncentroided peak is not a usable basis vector.
        Vec3 centre{0.0, 0.0, 0.0};
        double weight = 0.0;
        for (std::int64_t di = -1; di <= 1; ++di) {
          for (std::int64_t dj = -1; dj <= 1; ++dj) {
            for (std::int64_t dk = -1; dk <= 1; ++dk) {
              const double w = at(i + di, j + dj, k + dk);
              centre += position(i + di, j + dj, k + dk) * w;
              weight += w;
            }
          }
        }
        peaks.push_back({weight > 0.0 ? centre / weight : x, v});
      }
    }
  }

  std::sort(peaks.begin(), peaks.end(),
            [](const Peak &a, const Peak &b) { return a.height > b.height; });

  // A peak and its negation describe the same lattice vector, and so do two
  // peaks a fraction of a grid step apart. Keep the stronger of each.
  //
  // And a peak an approximate integer multiple of a stronger one kept adds no
  // direction a basis needs -- dials.index's is_approximate_integer_multiple:
  // within 5 degrees of parallel, a length ratio within 0.2 of a whole number
  // -- so it is dropped, longer or shorter. Unfiltered, on a cell of 43.6,
  // 43.6, 212 A, the 30 candidates were a, b, 2a to 6a and their sums, all in
  // one plane, and c's peak never among them. The stronger is kept, never the
  // shorter in its place: the transform has peaks at fractions of a lattice
  // vector too, and a/2 for a, tried, gave every other data set a cell too
  // small.
  const auto multiple = [](const Vec3 &u, const Vec3 &v) {
    const double lu = u.norm(), lv = v.norm();
    if (!(lu > 0.0) || !(lv > 0.0))
      return false;
    const double cosine = std::abs(u.dot(v)) / (lu * lv);
    if (cosine < std::cos(5.0 * 3.14159265358979323846 / 180.0))
      return false;
    const double ratio = std::max(lu, lv) / std::min(lu, lv);
    return std::abs(std::round(ratio) - ratio) < 0.2;
  };
  std::vector<Vec3> out;
  for (const Peak &p : peaks) {
    bool skip = false;
    for (const Vec3 &kept : out) {
      const double tolerance = 0.5 * real_spacing + 0.02 * kept.norm();
      if ((p.position - kept).norm() < tolerance ||
          (p.position + kept).norm() < tolerance) {
        skip = true;
        break;
      }
      if (multiple(p.position, kept)) {
        skip = true;
        break;
      }
    }
    if (skip)
      continue;
    out.push_back(p.position);
    if (out.size() >= options.n_candidates)
      break;
  }
  g_last_peak_seconds = now_seconds() - t_peaks;
  return out;
}

// Count reflections whose fractional indices are all within `tolerance` of an
// integer, and accumulate the squared miss for the RMS.
static std::size_t score_basis(const Mat3 &real_rows,
                               const std::vector<Vec3> &points,
                               double tolerance, double *sum_squared) {
  std::size_t count = 0;
  double total = 0.0;
  for (const Vec3 &r : points) {
    // h = M r, M having the real-space basis vectors as its rows, because
    // h_i is the dot product of the i-th real vector with the scattering
    // vector. No matrix inversion is needed anywhere in the scoring loop.
    const Vec3 h = real_rows * r;
    double worst = 0.0;
    double miss = 0.0;
    for (std::size_t k = 0; k < 3; ++k) {
      // rint, not round. They differ only on an exact tie at .5, which is
      // outside every tolerance used here -- a tolerance of 0.5 or more would
      // accept every reflection -- so the result cannot change. The cost does:
      // round has round-half-away-from-zero semantics that no instruction
      // implements, so it compiles to a sequence, while rint is the hardware
      // rounding instruction where there is one. Measured at 3.51 against 1.22
      // nanoseconds a value, and there are three of them per reflection per
      // triple scored.
      const double d = h[k] - std::rint(h[k]);
      worst = max_finite(worst, std::abs(d)); // never NaN: one instruction
      miss += d * d;
    }
    if (worst < tolerance) {
      ++count;
      total += miss;
    }
  }
  if (sum_squared)
    *sum_squared = total;
  return count;
}

Mat3 reduce_basis(const Mat3 &real_space_rows) {
  // Repeatedly shorten one basis vector by a multiple of another. This is
  // Buerger reduction by the obvious greedy route rather than Niggli's
  // algorithm: it reaches a reduced cell for everything encountered here and
  // is twenty lines rather than two hundred. It does not guarantee the Niggli
  // setting, so it is a reduction and should not be described as more.
  Vec3 v[3] = {real_space_rows.row(0), real_space_rows.row(1),
               real_space_rows.row(2)};
  for (std::int32_t pass = 0; pass < 100; ++pass) {
    bool changed = false;
    for (std::size_t i = 0; i < 3; ++i) {
      for (std::size_t j = 0; j < 3; ++j) {
        if (i == j)
          continue;
        const double denominator = v[j].norm_squared();
        if (denominator <= 0.0)
          continue;
        const double multiple = std::round(v[i].dot(v[j]) / denominator);
        if (multiple == 0.0)
          continue;
        const Vec3 shortened = v[i] - v[j] * multiple;
        if (shortened.norm_squared() < v[i].norm_squared() - 1e-9) {
          v[i] = shortened;
          changed = true;
        }
      }
    }
    // Keep them in increasing length, which makes the output stable between
    // runs and puts a and c where a reader expects them.
    std::sort(v, v + 3, [](const Vec3 &a, const Vec3 &b) {
      return a.norm_squared() < b.norm_squared();
    });
    if (!changed)
      break;
  }
  // Sign convention. A reduced cell should have all three angles acute or all
  // three obtuse -- Niggli's type I and type II -- and which of the two is
  // reachable is a property of the lattice, not a choice. Negating one vector
  // flips the sign of two of the three dot products, so the right combination
  // of signs always reaches it.
  //
  // Without this the cell comes out mixed, as 67.45 67.45 67.08 with angles
  // 109.5 70.7 70.9, which describes the same lattice as all-obtuse 109.45 but
  // compares equal to nothing and looks wrong to every reader.
  Mat3 best = Mat3::from_rows(v[0], v[1], v[2]);
  std::int32_t best_score = -1;
  for (std::int32_t mask = 0; mask < 8; ++mask) {
    Vec3 w[3] = {v[0], v[1], v[2]};
    for (std::int32_t k = 0; k < 3; ++k) {
      if (mask & (1 << k))
        w[static_cast<std::size_t>(k)] = -w[static_cast<std::size_t>(k)];
    }
    const Mat3 candidate = Mat3::from_rows(w[0], w[1], w[2]);
    // A left-handed basis indexes as well as a right-handed one and is still
    // wrong, so it is not a candidate at all.
    if (candidate.determinant() <= 0.0)
      continue;
    const double bc = w[1].dot(w[2]);
    const double ac = w[0].dot(w[2]);
    const double ab = w[0].dot(w[1]);
    const std::int32_t positive = (bc > 0) + (ac > 0) + (ab > 0);
    // Three of one kind is a proper reduced cell; two is worse than three and
    // better than a mixture with no majority.
    const std::int32_t score = positive == 3 || positive == 0 ? 2 : 0;
    if (score > best_score) {
      best_score = score;
      best = candidate;
    }
  }
  return best;
}

std::vector<Vec3> real_space_grid_candidates(const std::vector<Vec3> &points,
                                             const KnownCell &known,
                                             double step, std::size_t keep,
                                             double collinear) {
  // The known cell's edge lengths, primitive and reduced, each once.
  const UnitCell cell = reduced_primitive(known);
  std::vector<double> lengths;
  for (double l : {cell.a, cell.b, cell.c}) {
    bool seen = false;
    for (double m : lengths)
      seen = seen || std::fabs(l - m) < 0.01 * m;
    if (!seen)
      lengths.push_back(l);
  }
  // Directions evenly over the hemisphere z > 0, a Fibonacci lattice: about
  // 2 pi / step^2 of them. cos is even, so the other half adds nothing.
  const double s = step * std::numbers::pi / 180.0;
  const std::size_t n = std::max<std::size_t>(
      64, static_cast<std::size_t>(2.0 * std::numbers::pi / (s * s)));
  const double golden = std::numbers::pi * (3.0 - std::sqrt(5.0));
  std::vector<Vec3> directions(n);
  for (std::size_t i = 0; i < n; ++i) {
    const double z =
        1.0 - (static_cast<double>(i) + 0.5) / static_cast<double>(n);
    const double r = std::sqrt(std::fmax(0.0, 1.0 - z * z));
    const double phi = golden * static_cast<double>(i);
    directions[i] = Vec3{r * std::cos(phi), r * std::sin(phi), z};
  }
  // F at every direction and length: the dot products r_j . u once a
  // direction, every length from them.
  const std::size_t nl = lengths.size();
  std::vector<double> f(n * nl, 0.0);
  for_each_index(n, [&](std::size_t i) {
    const Vec3 &u = directions[i];
    double *out = &f[i * nl];
    for (const Vec3 &p : points) {
      const double d =
          2.0 * std::numbers::pi * (p.x * u.x + p.y * u.y + p.z * u.z);
      for (std::size_t k = 0; k < nl; ++k)
        out[k] += std::cos(d * lengths[k]);
    }
  });
  // Sorted by F; a vector within `collinear` of a better one is the same
  // direction seen again, its neighbour on the grid or another length.
  std::vector<std::size_t> order(n * nl);
  for (std::size_t i = 0; i < order.size(); ++i)
    order[i] = i;
  std::sort(order.begin(), order.end(),
            [&](std::size_t x, std::size_t y) { return f[x] > f[y]; });
  const double cos_limit = std::cos(collinear * std::numbers::pi / 180.0);
  std::vector<Vec3> kept;
  std::vector<Vec3> kept_unit;
  for (std::size_t o : order) {
    if (kept.size() >= keep)
      break;
    const Vec3 &u = directions[o / nl];
    bool near = false;
    for (const Vec3 &v : kept_unit)
      near = near || std::fabs(u.x * v.x + u.y * v.y + u.z * v.z) > cos_limit;
    if (near)
      continue;
    kept_unit.push_back(u);
    kept.push_back(u * lengths[o % nl]);
  }
  return kept;
}

UnitCell reduced_primitive(const KnownCell &known) {
  const UnitCell &u = known.cell;
  const double d = std::numbers::pi / 180.0;
  const double ca = std::cos(u.alpha * d), cb = std::cos(u.beta * d),
               cg = std::cos(u.gamma * d), sg = std::sin(u.gamma * d);
  const Vec3 a{u.a, 0.0, 0.0};
  const Vec3 b{u.b * cg, u.b * sg, 0.0};
  const double cy = (ca - cb * cg) / sg;
  const Vec3 c{u.c * cb, u.c * cy,
               u.c * std::sqrt(std::fmax(0.0, 1.0 - cb * cb - cy * cy))};
  // The centred cell's primitive basis, as mxi_symmetry takes centred input to
  // its primitive cell.
  Vec3 p[3] = {a, b, c};
  switch (known.centring) {
  case 'I':
    p[0] = (b + c - a) * 0.5, p[1] = (a + c - b) * 0.5,
    p[2] = (a + b - c) * 0.5;
    break;
  case 'F':
    p[0] = (b + c) * 0.5, p[1] = (a + c) * 0.5, p[2] = (a + b) * 0.5;
    break;
  case 'C':
    p[0] = (a - b) * 0.5, p[1] = (a + b) * 0.5;
    break;
  case 'A':
    p[1] = (b - c) * 0.5, p[2] = (b + c) * 0.5;
    break;
  case 'B':
    p[0] = (a - c) * 0.5, p[2] = (a + c) * 0.5;
    break;
  case 'R':
    p[0] = (a * 2.0 + b + c) * (1.0 / 3.0), p[1] = (b + c - a) * (1.0 / 3.0),
    p[2] = (c - a - b * 2.0) * (1.0 / 3.0);
    break;
  default:
    break;
  }
  Crystal crystal;
  crystal.A = reduce_basis(Mat3::from_rows(p[0], p[1], p[2])).inverse();
  return crystal.cell();
}

bool cells_match(const UnitCell &cell, const UnitCell &target,
                 const KnownCell &known) {
  double x[3] = {cell.a, cell.b, cell.c}, y[3] = {target.a, target.b, target.c};
  std::sort(x, x + 3);
  std::sort(y, y + 3);
  for (std::int32_t i = 0; i < 3; ++i)
    if (std::fabs(x[i] - y[i]) > known.length_tolerance * y[i])
      return false;
  double p[3] = {std::fabs(cell.alpha - 90.0), std::fabs(cell.beta - 90.0),
                 std::fabs(cell.gamma - 90.0)};
  double q[3] = {std::fabs(target.alpha - 90.0), std::fabs(target.beta - 90.0),
                 std::fabs(target.gamma - 90.0)};
  std::sort(p, p + 3);
  std::sort(q, q + 3);
  for (std::int32_t i = 0; i < 3; ++i)
    if (std::fabs(p[i] - q[i]) > known.angle_tolerance)
      return false;
  return true;
}

bool choose_basis(const std::vector<Vec3> &candidates,
                  const std::vector<Vec3> &points, double tolerance,
                  Crystal *crystal, std::size_t *n_indexed,
                  std::vector<BasisCandidate> *considered,
                  const KnownCell *known) {
  const std::size_t n = candidates.size();
  if (n < 3)
    return false;
  // Every triple scored, then chosen as dials.index's filtering ranker
  // (ModelRankFilter) chooses: those indexing at least 90 per cent of what the
  // best indexes, and of them the smallest cell; on a tie, the more indexed.
  //
  // It was the most indexed that won, volume only breaking exact ties. But a
  // supercell's lattice holds every point of the true one and more, so within
  // the tolerance it takes in noise and a second lattice's spots too, and
  // indexed a little more: a cell of 43.6, 43.6, 212 A was given as 61.6,
  // 61.6, 212. Volume against count as dials.index's weighted ranker weighs
  // them -- tried first -- chose worse: not every candidate is a lattice
  // vector, and a small cell of spurious ones indexing a fifth of the spots
  // won on volume. The 90 per cent shuts those out and lets the true cell
  // beside its supercell through.
  struct Triple {
    std::size_t count;
    double volume;
    Mat3 rows;
  };
  std::vector<Triple> triples;
  for (std::size_t a = 0; a < n; ++a) {
    for (std::size_t b = a + 1; b < n; ++b) {
      for (std::size_t c = b + 1; c < n; ++c) {
        const Mat3 rows =
            Mat3::from_rows(candidates[a], candidates[b], candidates[c]);
        const double volume = std::abs(rows.determinant());
        // Near-coplanar triples have a tiny volume and index everything
        // badly while scoring plausibly, so they are rejected on geometry
        // before they are scored.
        const double scale =
            candidates[a].norm() * candidates[b].norm() * candidates[c].norm();
        if (volume < 0.05 * scale) {
          ++g_triples_skipped;
          continue;
        }
        ++g_triples_scored;
        const std::size_t count = score_basis(rows, points, tolerance, nullptr);
        if (count > 0)
          triples.push_back({count, volume, rows});
      }
    }
  }
  if (triples.empty())
    return false;
  // A known cell: only the triples whose reduced cell matches it eligible, the
  // usual rule choosing among them; none matching, no basis.
  if (known) {
    std::size_t all_most = 0;
    for (const Triple &t : triples)
      all_most = std::max(all_most, t.count);
    const UnitCell target = reduced_primitive(*known);
    std::vector<Triple> matching;
    for (const Triple &t : triples) {
      Crystal c;
      c.A = reduce_basis(t.rows).inverse();
      if (cells_match(c.cell(), target, *known))
        matching.push_back(t);
    }
    if (matching.empty()) {
      g_known_share = 0.0;
      return false;
    }
    std::size_t matched_most = 0;
    for (const Triple &t : matching)
      matched_most = std::max(matched_most, t.count);
    g_known_share = all_most > 0 ? static_cast<double>(matched_most) /
                                       static_cast<double>(all_most)
                                 : 1.0;
    triples.swap(matching);
  }
  std::size_t most = 0;
  for (const Triple &t : triples)
    most = std::max(most, t.count);
  const double floor = 0.9 * static_cast<double>(most);
  const Triple *best = nullptr;
  for (const Triple &t : triples) {
    if (static_cast<double>(t.count) < floor)
      continue;
    if (!best || t.volume < best->volume * (1.0 - 1e-6) ||
        (t.volume <= best->volume * (1.0 + 1e-6) && t.count > best->count))
      best = &t;
  }
  const std::size_t best_count = best->count;
  const Mat3 best_rows = best->rows;
  const Mat3 reduced = reduce_basis(best_rows);
  // Reduction must not lose reflections. If it does, the reduction found a
  // different lattice and the unreduced basis is the safer answer.
  const std::size_t after = score_basis(reduced, points, tolerance, nullptr);
  const Mat3 chosen = after >= best_count ? reduced : best_rows;

  crystal->A = chosen.inverse();
  if (n_indexed)
    *n_indexed = std::max(best_count, after);

  // The solutions considered, for the reader: the best by count, each
  // reduced, the same cell from another triple counted once, ten at most.
  if (considered) {
    considered->clear();
    std::vector<const Triple *> order;
    for (const Triple &t : triples)
      order.push_back(&t);
    std::sort(order.begin(), order.end(), [](const Triple *x, const Triple *y) {
      return x->count != y->count ? x->count > y->count : x->volume < y->volume;
    });
    const auto cell_of = [](const Mat3 &rows) {
      Crystal c;
      c.A = rows.inverse();
      return c.cell();
    };
    const auto same = [](const UnitCell &x, const UnitCell &y) {
      const double lengths[3][2] = {{x.a, y.a}, {x.b, y.b}, {x.c, y.c}};
      const double angles[3][2] = {
          {x.alpha, y.alpha}, {x.beta, y.beta}, {x.gamma, y.gamma}};
      // Loosely: the candidates are the transform's vectors before any
      // refinement, the same lattice from two triples differing by a per cent.
      for (const auto &l : lengths)
        if (std::fabs(l[0] - l[1]) > 0.02 * std::max(l[0], l[1]))
          return false;
      for (const auto &a : angles)
        if (std::fabs(a[0] - a[1]) > 2.5)
          return false;
      return true;
    };
    const UnitCell chosen_cell = cell_of(chosen);
    for (const Triple *t : order) {
      if (considered->size() >= 10)
        break;
      const UnitCell cell = cell_of(reduce_basis(t->rows));
      bool seen = false;
      for (const BasisCandidate &b : *considered)
        seen = seen || same(b.cell, cell);
      if (seen)
        continue;
      considered->push_back(
          {cell, t->volume, t->count, same(cell, chosen_cell)});
    }
  }
  return true;
}

namespace {

// Least squares fit of A to the reflections that currently index, solving
// r = A h for A. The normal equations are 3x3: A = (sum r h^T)(sum h h^T)^-1,
// so this costs one pass over the data and one small inverse.
//
// It matters more than it looks. The basis vectors out of the transform are
// peak centroids on a grid whose step is around 0.8 Angstrom, good to a few
// parts in a thousand, and a few parts in a thousand is a tenth of an index
// out at the edge of the detector. Fitting to the data is what turns a
// lattice that is recognisably right into one that is numerically right.
bool refit(const std::vector<Vec3> &points, double tolerance, Mat3 *A,
           std::size_t *n_used) {
  const Mat3 rows = A->inverse();
  double rh[9] = {0, 0, 0, 0, 0, 0, 0, 0, 0};
  double hh[9] = {0, 0, 0, 0, 0, 0, 0, 0, 0};
  std::size_t used = 0;

  for (const Vec3 &r : points) {
    const Vec3 f = rows * r;
    Vec3 h;
    double worst = 0.0;
    for (std::size_t k = 0; k < 3; ++k) {
      h[k] = std::round(f[k]);
      worst = std::fmax(worst, std::abs(f[k] - h[k]));
    }
    if (worst >= tolerance)
      continue;
    if (h.norm_squared() == 0.0)
      continue;
    for (std::size_t i = 0; i < 3; ++i) {
      for (std::size_t j = 0; j < 3; ++j) {
        rh[i * 3 + j] += r[i] * h[j];
        hh[i * 3 + j] += h[i] * h[j];
      }
    }
    ++used;
  }
  if (used < 10)
    return false;

  Mat3 sum_rh, sum_hh;
  for (std::size_t i = 0; i < 9; ++i) {
    sum_rh.m[i] = rh[i];
    sum_hh.m[i] = hh[i];
  }
  bool ok = false;
  const Mat3 inverse = sum_hh.inverse(&ok);
  // A rank-deficient h h^T means the indexed reflections lie in a plane, so
  // one direction of the cell is unconstrained. Refusing is the only honest
  // response; fitting anyway would produce a confident cell with an invented
  // third axis.
  if (!ok)
    return false;
  *A = sum_rh * inverse;
  if (n_used)
    *n_used = used;
  return true;
}

} // namespace

bool search_scale(const ExperimentList &experiments, const Table &reflections,
                  const std::vector<Vec3> &points, const IndexOptions &options,
                  SearchScale *out) {
  double d_min = options.d_min;
  if (d_min <= 0.0) {
    // The resolution of the data itself, taken at the 95th percentile of
    // |r| rather than the maximum: a few outliers at the corner of the
    // detector should not set the grid size for everything.
    std::vector<double> lengths;
    lengths.reserve(points.size());
    for (const Vec3 &r : points)
      lengths.push_back(r.norm());
    if (lengths.empty())
      return false;
    std::sort(lengths.begin(), lengths.end());
    const double q =
        lengths[static_cast<std::size_t>(0.95 * (lengths.size() - 1))];
    d_min = q > 0.0 ? 1.0 / q : 0.0;
  }
  if (!(d_min > 0.0))
    return false;
  double max_cell = options.max_cell;
  if (max_cell <= 0.0) {
    // Grouped by sweep and turn, so that a reflection measured again on the
    // next rotation is not mistaken for a neighbour of itself.
    // As dials.index's find_max_cell: the margin above the nearest-neighbour
    // spacing is what lets the search consider a cell larger than the true
    // one, and DIALS's -- the edge of the histogram's peak, times 1.3 --
    // where the median times 1.5 here let a supercell in, with a second
    // lattice in the data adding near neighbours.
    max_cell = estimate_max_cell_as_dials(experiments, reflections, points);
  }
  if (!(max_cell > 0.0))
    return false;
  std::size_t grid = options.grid;
  if (grid == 0) {
    grid = next_power_of_two(
        static_cast<std::size_t>(std::ceil(5.0 * max_cell / d_min)));
    grid = std::min<std::size_t>(std::max<std::size_t>(grid, 64), 256);
  }
  out->d_min = d_min;
  out->max_cell = max_cell;
  out->grid = grid;
  return true;
}

IndexResult index(ExperimentList &experiments, Table &reflections,
                  const IndexOptions &options) {
  IndexResult result;
  const double t_total = now_seconds();
  const double t_points = now_seconds();
  const std::vector<Vec3> points =
      reciprocal_lattice_points(experiments, reflections);
  result.timing.reciprocal_points = now_seconds() - t_points;
  result.n_total = points.size();
  if (points.size() < 10)
    return result;

  const double t_max_cell = now_seconds();
  SearchScale scale;
  if (!search_scale(experiments, reflections, points, options, &scale))
    return result;
  result.timing.max_cell = now_seconds() - t_max_cell;
  const double d_min = scale.d_min, max_cell = scale.max_cell;
  const std::size_t grid = scale.grid;

  result.d_min = d_min;
  result.max_cell = max_cell;
  result.grid = grid;

  const double t_candidates = now_seconds();
  // The real-space grid search where asked, the known cell's lengths leaving
  // only directions to search; the three-dimensional FFT otherwise.
  if (options.real_space_grid && options.known_cell)
    result.candidates = real_space_grid_candidates(
        points, *options.known_cell, options.grid_step, options.grid_keep,
        options.grid_collinear);
  else
    result.candidates =
        find_candidate_vectors(points, options, d_min, max_cell, grid);
  result.timing.candidate_vectors = now_seconds() - t_candidates;
  result.timing.fft = g_last_fft_seconds;
  result.timing.peak_search = g_last_peak_seconds;
  if (options.verbose) {
    mxi::print("  %zu candidate basis vectors\n", result.candidates.size());
    for (std::size_t i = 0; i < result.candidates.size(); ++i)
      mxi::print("    |v| = %8.3f\n", result.candidates[i].norm());
  }

  const double t_choose = now_seconds();
  g_triples_scored = 0;
  g_triples_skipped = 0;
  g_known_share = 1.0;
  std::size_t n_indexed = 0;
  if (!choose_basis(result.candidates, points, options.tolerance,
                    &result.crystal, &n_indexed, &result.considered,
                    options.known_cell ? &*options.known_cell : nullptr)) {
    result.known_cell_share = g_known_share;
    return result;
  }
  result.known_cell_share = g_known_share;
  result.timing.choose_basis = now_seconds() - t_choose;
  result.timing.triples_scored = g_triples_scored;
  result.timing.triples_skipped = g_triples_skipped;
  const double t_fit = now_seconds();

  // Fit, reduce, fit again. The first fit pulls the transform's peak centroids
  // onto the data; reduction then changes basis, which is exact and needs no
  // refitting, but the reassignment it implies can bring in reflections that
  // were outside tolerance before, so a second round is worth its cost.
  // Tighten as it converges. Fitting at the acceptance tolerance throughout
  // lets reflections that are a quarter of an index out -- misindexed, or
  // from a second lattice -- pull the basis with the same weight as ones that
  // are spot on. Each round rejects more, and because the basis improves each
  // time, the reflections that survive are the ones that belong.
  const double schedule[] = {options.tolerance, options.tolerance * 0.5,
                             options.tolerance * 0.25,
                             options.tolerance * 0.15};
  for (double tolerance : schedule) {
    std::size_t used = 0;
    Mat3 trial = result.crystal.A;
    if (!refit(points, tolerance, &trial, &used))
      break;
    result.crystal.A = trial;
    if (options.verbose) {
      mxi::print("  fit at tol %.3f: %zu reflections\n", tolerance, used);
    }
  }
  if (options.verbose) {
    const UnitCell u = result.crystal.cell();
    mxi::print("  after fit:   %.3f %.3f %.3f  %.2f %.2f %.2f  V=%.0f\n", u.a,
               u.b, u.c, u.alpha, u.beta, u.gamma, u.volume());
  }
  const Mat3 reduced = reduce_basis(result.crystal.A.inverse());
  if (options.verbose) {
    Crystal t;
    t.A = reduced.inverse();
    const UnitCell u = t.cell();
    mxi::print("  after reduce:%.3f %.3f %.3f  %.2f %.2f %.2f  V=%.0f\n", u.a,
               u.b, u.c, u.alpha, u.beta, u.gamma, u.volume());
  }
  // Accept the reduction on the invariant that actually holds -- the cell
  // volume -- and not on the number of reflections indexed.
  //
  // The count is basis-dependent and therefore useless for this comparison.
  // Acceptance asks whether every fractional index is within tolerance of an
  // integer, and a unimodular change of basis mixes the three components: a
  // reflection sitting at (0.2, 0.2, 0.2) in one basis can be at (0.4, 0, 0.2)
  // in another that describes exactly the same lattice. An earlier version
  // guarded the reduction with this count and duly rejected a cell of
  // 67.11 67.47 67.47, 109.56 109.23 109.29 -- which is the right answer -- in
  // favour of the unreduced 67.47 77.92 77.87 it started from.
  const double volume_before =
      std::abs(result.crystal.A.inverse().determinant());
  const double volume_after = std::abs(reduced.determinant());
  if (volume_before > 0.0 &&
      std::abs(volume_after - volume_before) < 1e-6 * volume_before) {
    result.crystal.A = reduced.inverse();
  }
  for (double tolerance : schedule) {
    Mat3 trial = result.crystal.A;
    if (!refit(points, tolerance, &trial, nullptr))
      break;
    result.crystal.A = trial;
  }
  result.reduced_cell = result.crystal.cell();

  // A space group given: the crystal in its setting, the group recorded, its
  // cell made to have the group's form, before the indices are assigned --
  // they are then the group's, centred lattices' absences and all -- and the
  // macrocycles refine it constrained to the group (graeme-winter/mxi#2).
  if (options.space_group) {
    const std::optional<GroupSetting> setting =
        group_setting(result.crystal, *options.space_group,
                      options.known_cell ? &options.known_cell->cell : nullptr,
                      options.space_group_max_delta);
    if (!setting) {
      result.symmetry_refused = true;
      result.n_indexed = 0;
      return result;
    }
    setting->cb.apply(result.crystal);
    result.crystal.space_group_hall = options.space_group->hall();
    regularise_cell(result.crystal, *options.space_group);
    result.setting = setting;
  }

  for (Experiment &e : experiments)
    e.crystal = result.crystal;

  // Each reflection's experiment, for indices assigned through its own sweep's
  // crystal once the sweeps have been refined apart.
  std::vector<std::size_t> experiment_of(reflections.nrows, 0);
  if (reflections.has("id"))
    for (std::size_t i = 0; i < reflections.nrows; ++i) {
      const std::int64_t id = reflections.at("id").integer(i);
      if (id > 0 && static_cast<std::size_t>(id) < experiments.size())
        experiment_of[i] = static_cast<std::size_t>(id);
    }
  bool split = false;

  // Assign indices under the current model. Returns how many took.
  const auto assign = [&](const std::vector<Vec3> &rlp) {
    Column &miller =
        reflections.int_column("miller_index", "cctbx::miller::index<>", 3);
    const Mat3 shared_rows = result.crystal.A.inverse();
    std::vector<Mat3> rows_of;
    if (split)
      for (const Experiment &e : experiments)
        rows_of.push_back(e.crystal ? e.crystal->A.inverse() : shared_rows);
    double sum_squared = 0.0;
    std::size_t count = 0;
    for (std::size_t i = 0; i < rlp.size(); ++i) {
      const Mat3 &rows = split ? rows_of[experiment_of[i]] : shared_rows;
      const Vec3 h = rows * rlp[i];
      double worst = 0.0;
      double miss = 0.0;
      std::int64_t hkl[3];
      for (std::size_t k = 0; k < 3; ++k) {
        const double rounded = std::round(h[k]);
        hkl[k] = static_cast<std::int64_t>(rounded);
        const double d = h[k] - rounded;
        worst = max_finite(worst, std::abs(d)); // never NaN: one instruction
        miss += d * d;
      }
      if (worst >= options.tolerance || (!hkl[0] && !hkl[1] && !hkl[2]))
        continue;
      for (std::size_t k = 0; k < 3; ++k)
        miller.ints[i * 3 + k] = hkl[k];
      sum_squared += miss;
      ++count;
    }
    result.n_indexed = count;
    result.rmsd_index =
        count ? std::sqrt(sum_squared / static_cast<double>(count)) : 0.0;
  };

  assign(points);

  // Macrocycles: refine on the strong reflections, then assign to all again
  // under the improved model. The reciprocal lattice points move when the
  // detector does, so they are recomputed every cycle rather than reused.
  result.timing.fit_and_reduce = now_seconds() - t_fit;
  const double t_cycles = now_seconds();
  for (std::int32_t cycle = 0; cycle < options.macrocycles; ++cycle) {
    const double t_subset = now_seconds();
    Table subset = reflections;
    std::size_t n_strong = reflections.nrows;
    if (options.refine_on_strong) {
      // Strength measured against this dataset's own median rather than an
      // absolute count, so it travels between detectors and spot finders.
      const char *column = reflections.has("n_signal") ? "n_signal"
                           : reflections.has("intensity.sum.value")
                               ? "intensity.sum.value"
                               : nullptr;
      if (column) {
        std::vector<double> values;
        for (std::size_t i = 0; i < reflections.nrows; ++i) {
          const Column &v = reflections.at(column);
          values.push_back(v.integral ? static_cast<double>(v.integer(i))
                                      : v.real(i));
        }
        std::vector<double> sorted = values;
        std::nth_element(sorted.begin(), sorted.begin() + sorted.size() / 2,
                         sorted.end());
        const double threshold = sorted[sorted.size() / 2];
        Column &m =
            subset.int_column("miller_index", "cctbx::miller::index<>", 3);
        const Column &original = reflections.at("miller_index");
        n_strong = 0;
        for (std::size_t i = 0; i < reflections.nrows; ++i) {
          if (values[i] < threshold)
            continue;
          for (std::size_t k = 0; k < 3; ++k) {
            m.ints[i * 3 + k] = original.integer(i, k);
          }
          if (original.integer(i, 0) || original.integer(i, 1) ||
              original.integer(i, 2)) {
            ++n_strong;
          }
        }
      }
    }

    result.timing.subset_copy += now_seconds() - t_subset;

    const double t_refine = now_seconds();
    RefineOptions refinement;
    refinement.outlier_sigma = 3.0;
    refinement.macrocycles = 2;
    // Analytical derivatives. They are validated against the finite
    // differences elsewhere and are the whole reason that code exists;
    // indexing had been using finite differences all along, which costs one
    // full residual evaluation per parameter per iteration instead of one
    // pass, and which no amount of threading the analytical path could help
    // because the analytical path was never called.
    refinement.analytic = true;
    // With several sweeps the last cycle refines each sweep's crystal apart,
    // from the one matrix the cycles before refined together.
    const bool per_sweep = options.split_sweeps && experiments.size() > 1 &&
                           cycle + 1 == options.macrocycles;
    refinement.shared_crystal = !per_sweep;
    // Constrained to the crystal's group, where one was given; P 1 as ever.
    refinement.symmetry = true;
    const RefineResult r = refine(experiments, subset, refinement);
    result.timing.refine += now_seconds() - t_refine;
    if (r.n_used == 0)
      break;
    result.n_refined_on = n_strong;
    result.cycles_run = cycle + 1;
    if (experiments[0].crystal)
      result.crystal = *experiments[0].crystal;
    split = per_sweep;

    const double t_reassign = now_seconds();
    assign(reciprocal_lattice_points(experiments, reflections));
    result.timing.reassign += now_seconds() - t_reassign;
    IndexCycle record;
    record.refined_on = n_strong;
    record.rejected = r.n_rejected;
    record.indexed = result.n_indexed;
    record.rmsd_x = r.rmsd_x;
    record.rmsd_y = r.rmsd_y;
    record.rmsd_z = r.rmsd_z;
    record.rmsd_index = result.rmsd_index;
    record.per_sweep = per_sweep;
    result.cycles.push_back(record);
  }

  // One crystal for every sweep, unless the last cycle gave each its own.
  if (!split)
    for (Experiment &e : experiments)
      e.crystal = result.crystal;
  result.timing.macrocycles = now_seconds() - t_cycles;
  result.timing.total = now_seconds() - t_total;
  return result;
}

// Two crystals of one lattice: the reciprocal bases related by an integer
// matrix of determinant +-1 -- the same lattice in another basis -- to within
// a tenth in each element.
bool same_lattice(const Crystal &a, const Crystal &b) {
  const Mat3 m = a.A.inverse() * b.A;
  Mat3 r;
  for (std::int32_t k = 0; k < 9; ++k) {
    r.m[k] = std::round(m.m[k]);
    if (std::fabs(m.m[k] - r.m[k]) > 0.1)
      return false;
  }
  return std::fabs(std::fabs(r.determinant()) - 1.0) < 1e-6;
}

// Several lattices in one sweep, as dials.index finds them (max_lattices;
// docs/multi-lattice.md): index the spots not yet indexed, take the lattice and
// the spots it indexes, and again on what is left -- until max_lattices, or a
// lattice of fewer than min_spots, or one found already. Then all the lattices
// refined together: one experiment a lattice, sharing the sweep's beam and
// detector, refined once for them all, each its own crystal. A spot is its
// lattice's experiment's; one no lattice indexes stays as mxi has it, its
// Miller index 0 0 0, until sweeps are carried through (stage 2).
LatticesResult index_lattices(const ExperimentList &sweep, Table &reflections,
                              const IndexOptions &options,
                              std::int32_t max_lattices, std::size_t min_spots,
                              Ambiguous ambiguous, double ambiguity_sigma,
                              const std::vector<Crystal> &known) {
  LatticesResult result;
  if (sweep.size() != 1)
    throw std::runtime_error(
        "several lattices: one sweep at a time for now, not " +
        std::to_string(sweep.size()));
  const std::size_t n = reflections.nrows;
  std::vector<std::int32_t> lattice_of(n, -1);
  std::vector<std::int64_t> hkl(3 * n, 0);
  std::vector<Crystal> found;
  ExperimentList models = sweep; // as the latest lattice left them
  // Lattices known already -- found before, and refined: each spot one
  // indexes within the tolerance set aside for it, the nearest where two do;
  // the search for more then on what is left, with the geometry they refined
  // (docs/multi-lattice.md: a lattice missed at first, recovered).
  if (!known.empty()) {
    const Column &xyz = reflections.at("xyzobs.px.value");
    const bool has_panel = reflections.has("panel");
    for (std::size_t i = 0; i < n; ++i) {
      const std::size_t panel =
          has_panel
              ? static_cast<std::size_t>(reflections.at("panel").integer(i))
              : 0;
      const Vec3 r = reciprocal_lattice_point(models[0], panel, xyz.real(i, 0),
                                              xyz.real(i, 1), xyz.real(i, 2));
      double best = options.tolerance;
      for (std::size_t l = 0; l < known.size(); ++l) {
        const Vec3 h = known[l].A.inverse() * r;
        const double hs[3] = {h.x, h.y, h.z};
        double off = 0.0;
        bool zero = true;
        std::int64_t rounded[3];
        for (std::int32_t k = 0; k < 3; ++k) {
          rounded[k] = std::llround(hs[k]);
          off =
              std::max(off, std::fabs(hs[k] - static_cast<double>(rounded[k])));
          zero = zero && rounded[k] == 0;
        }
        if (zero || off > best)
          continue;
        best = off;
        lattice_of[i] = static_cast<std::int32_t>(l);
        std::copy(rounded, rounded + 3,
                  hkl.begin() + static_cast<std::int64_t>(3 * i));
      }
    }
    for (std::size_t l = 0; l < known.size(); ++l) {
      found.push_back(known[l]);
      result.found_in.push_back(n);
      result.indexed_of.push_back(static_cast<std::size_t>(std::count(
          lattice_of.begin(), lattice_of.end(), static_cast<std::int32_t>(l))));
    }
    result.known = known.size();
  }
  for (std::int32_t l = static_cast<std::int32_t>(found.size());
       l < max_lattices; ++l) {
    std::vector<std::size_t> rows;
    for (std::size_t i = 0; i < n; ++i)
      if (lattice_of[i] < 0)
        rows.push_back(i);
    if (rows.size() < min_spots) {
      result.stopped = "only " + std::to_string(rows.size()) + " spots left";
      break;
    }
    Table remaining = select_rows(reflections, rows);
    ExperimentList trial = models;
    trial[0].crystal.reset();
    const IndexResult r = index(trial, remaining, options);
    if (r.n_indexed < min_spots || !trial[0].crystal) {
      result.stopped =
          "none in the " + std::to_string(rows.size()) + " spots left";
      break;
    }
    bool again = false;
    for (const Crystal &c : found)
      again = again || same_lattice(c, *trial[0].crystal);
    if (again) {
      result.stopped = "one found already, in the " +
                       std::to_string(rows.size()) + " spots left";
      break;
    }
    const Column &m = remaining.at("miller_index");
    std::size_t got = 0;
    for (std::size_t k = 0; k < rows.size(); ++k) {
      if (m.integer(k, 0) == 0 && m.integer(k, 1) == 0 && m.integer(k, 2) == 0)
        continue;
      lattice_of[rows[k]] = l;
      for (std::size_t j = 0; j < 3; ++j)
        hkl[3 * rows[k] + j] = m.integer(k, j);
      ++got;
    }
    found.push_back(*trial[0].crystal);
    models = trial;
    result.found_in.push_back(rows.size());
    result.indexed_of.push_back(got);
  }
  if (found.empty())
    return result;

  ExperimentList joint;
  joint.image_template = sweep.image_template;
  joint.source = sweep.source;
  if (joint.source.is_object() && joint.source["experiment"].is_array() &&
      !joint.source["experiment"].as_array().empty()) {
    const json::Value first = joint.source["experiment"].as_array()[0];
    json::Array copies(found.size(), first);
    json::Object document = joint.source.as_object();
    document["experiment"] = json::Value(std::move(copies));
    joint.source = json::Value(std::move(document));
  }
  for (std::size_t l = 0; l < found.size(); ++l) {
    Experiment e = models[0];
    e.crystal = found[l];
    e.identifier = l == 0 ? sweep[0].identifier : new_identifier();
    joint.experiments.push_back(std::move(e));
  }
  joint.beam_of.assign(found.size(), 0);
  joint.detector_of.assign(found.size(), 0);
  // The table's map from id to identifier, every lattice's.
  reflections.identifiers.clear();
  for (std::size_t l = 0; l < joint.size(); ++l)
    reflections.identifiers[l] = joint[l].identifier;

  // Every spot assigned again, globally, now that every lattice is known: the
  // search gave the first lattice its spots by the indexing tolerance with the
  // others' still among them, and a fifth of another lattice's spots fall
  // within 0.3 of an index of its points by chance -- taken from that lattice,
  // and fitted by the first. So, as dials.index assigns several crystals'
  // indices: each spot to the lattice whose integer indices it lies nearest,
  // within the tolerance; each lattice's scatter from its own; the ambiguous
  // left out or given to the nearer; all refined together; three times.
  const Column &xyz = reflections.at("xyzobs.px.value");
  const bool has_panel = reflections.has("panel");
  RefineOptions refining;
  refining.shared_crystal = false; // each lattice its own
  refining.symmetry = true;        // each to its group, if it has one
  for (std::int32_t cycle = 0; cycle < 3; ++cycle) {
    std::vector<Vec3> points(n);
    for (std::size_t i = 0; i < n; ++i) {
      const std::size_t panel =
          has_panel
              ? static_cast<std::size_t>(reflections.at("panel").integer(i))
              : 0;
      points[i] = reciprocal_lattice_point(joint[0], panel, xyz.real(i, 0),
                                           xyz.real(i, 1), xyz.real(i, 2));
    }
    std::vector<Mat3> inverse;
    for (const Experiment &e : joint.experiments)
      inverse.push_back(e.crystal->A.inverse());
    // Lattice l's indices for a spot, how far from integers (in index units,
    // the larger of the three), and how far in reciprocal space.
    struct Fit {
      std::int64_t h[3] = {0, 0, 0};
      double index_off = 1e9, distance = 1e9;
    };
    const auto fit = [&](std::size_t l, const Vec3 &r) {
      Fit f;
      const Vec3 h = inverse[l] * r;
      const double hs[3] = {h.x, h.y, h.z};
      bool zero = true;
      f.index_off = 0.0;
      for (std::int32_t k = 0; k < 3; ++k) {
        f.h[k] = std::llround(hs[k]);
        f.index_off = std::max(f.index_off,
                               std::fabs(hs[k] - static_cast<double>(f.h[k])));
        zero = zero && f.h[k] == 0;
      }
      if (zero) {
        f.index_off = 1e9;
        return f;
      }
      const Vec3 at{static_cast<double>(f.h[0]), static_cast<double>(f.h[1]),
                    static_cast<double>(f.h[2])};
      f.distance = (joint[l].crystal->A * at - r).norm();
      return f;
    };
    // Each spot to the lattice it lies nearest, within the tolerance.
    for (std::size_t i = 0; i < n; ++i) {
      lattice_of[i] = -1;
      double best = options.tolerance;
      for (std::size_t l = 0; l < joint.size(); ++l) {
        const Fit f = fit(l, points[i]);
        if (f.index_off <= best) {
          best = f.index_off;
          lattice_of[i] = static_cast<std::int32_t>(l);
          std::copy(f.h, f.h + 3,
                    hkl.begin() + static_cast<std::int64_t>(3 * i));
        }
      }
      if (lattice_of[i] < 0)
        std::fill(hkl.begin() + static_cast<std::int64_t>(3 * i),
                  hkl.begin() + static_cast<std::int64_t>(3 * i + 3), 0);
    }
    // Each lattice's scatter, from its own spots.
    std::vector<double> scatter(joint.size(), 0.0);
    std::vector<std::size_t> counted(joint.size(), 0);
    for (std::size_t i = 0; i < n; ++i) {
      if (lattice_of[i] < 0)
        continue;
      const std::size_t l = static_cast<std::size_t>(lattice_of[i]);
      const double d = fit(l, points[i]).distance;
      scatter[l] += d * d;
      ++counted[l];
    }
    for (std::size_t l = 0; l < joint.size(); ++l)
      scatter[l] = counted[l]
                       ? std::sqrt(scatter[l] / static_cast<double>(counted[l]))
                       : 0.0;
    result.scatter = scatter;
    // The ambiguous: within ambiguity_sigma of each lattice's own scatter of a
    // second lattice's point, as well as their own. Left out, unindexed, so
    // that refinement pulls neither model towards it; or kept with the
    // lattice nearest in index units, as assigned above.
    result.n_ambiguous = 0;
    if (joint.size() > 1)
      for (std::size_t i = 0; i < n; ++i) {
        if (lattice_of[i] < 0)
          continue;
        std::int32_t near = 0;
        for (std::size_t l = 0; l < joint.size(); ++l)
          if (scatter[l] > 0.0 &&
              fit(l, points[i]).distance <= ambiguity_sigma * scatter[l])
            ++near;
        if (near < 2)
          continue;
        ++result.n_ambiguous;
        if (ambiguous == Ambiguous::Exclude) {
          lattice_of[i] = -1;
          std::fill(hkl.begin() + static_cast<std::int64_t>(3 * i),
                    hkl.begin() + static_cast<std::int64_t>(3 * i + 3), 0);
        }
      }
    Column &id = reflections.modify_int_column("id", "int", 1);
    Column &m = reflections.modify_int_column("miller_index",
                                              "cctbx::miller::index<>", 3);
    std::size_t indexed = 0;
    for (std::size_t i = 0; i < n; ++i) {
      id.ints[i] = lattice_of[i] < 0 ? 0 : lattice_of[i];
      for (std::size_t j = 0; j < 3; ++j)
        m.ints[3 * i + j] = hkl[3 * i + j];
      indexed += lattice_of[i] >= 0;
    }
    result.n_indexed = indexed;
    set_indexed_flags(reflections);
    result.refined = refine(joint, reflections, refining);
  }
  set_indexed_flags(reflections);
  result.experiments = std::move(joint);
  return result;
}

} // namespace mxi

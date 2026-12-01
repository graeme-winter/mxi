#include "refine.hh"

#include "parallel.hh"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <optional>
#include <set>
#include <stdexcept>
#include <thread>

#include "cell_constraint.hh"
#include "derivatives.hh"
#include "predict.hh"
#include "symmetry.hh"

namespace mxi {

// Where refinement's time goes. File scope rather than a return value because
// refine() is on a public header and its signature is not worth changing for
// this. Placed by position, not by pattern: the last timer added by pattern
// landed inside a lambda that runs four hundred and fifty million times.
//: Threads for the Jacobian. Zero means hardware_concurrency, one means none.
//: A knob because a machine running several of these at once wants fewer, and
//: because a threading change that cannot be turned off cannot be measured
//: against the version without it.
double g_observations_seconds = 0.0;
double g_solve_seconds = 0.0;
double g_outlier_seconds = 0.0;
double g_residual_seconds = 0.0;
double g_jacobian_seconds = 0.0;
double g_normal_seconds = 0.0;

namespace {
double now_seconds() {
  return std::chrono::duration<double>(
             std::chrono::steady_clock::now().time_since_epoch())
      .count();
}
} // namespace

Residual centroid_residual(const Experiment &e, std::size_t panel,
                           std::int32_t h, std::int32_t k, std::int32_t l,
                           double px_fast, double px_slow, double z) {
  Residual out;
  if (!e.crystal)
    return out;
  if (panel >= e.detector.size())
    return out;

  // The setting matrix at the observation's own scan position. DIALS predicts
  // scan-varying reflections iteratively, solving for the frame and then
  // re-evaluating A there; using the observed z instead is an approximation
  // whose error is dA/dz times the residual in z, which is a third of an image
  // out of hundreds. It is second order and it is not free -- it means this
  // residual is not exactly DIALS' residual for a scan-varying model.
  const Vec3 r0 =
      e.setting_at(z) * Vec3{static_cast<double>(h), static_cast<double>(k),
                             static_cast<double>(l)};
  const Intersections cross = ewald_intersections(e, r0);
  if (!cross.any)
    return out;

  // Which of the two roots. Taking the nearer to the observed angle is what
  // makes this robust to a model that is still far out: the alternative, using
  // the `entering` flag, assumes the flag was computed under a model close
  // enough to be trusted, which at the start of refinement it is not.
  const double phi_obs = e.scan.phi_from_z(z);
  const double two_pi = 2.0 * 3.14159265358979323846;
  double best = 0.0;
  double best_gap = 1e30;
  for (std::int32_t i = 0; i < 2; ++i) {
    double gap = std::fmod(cross.phi[i] - phi_obs, two_pi);
    if (gap > 0.5 * two_pi)
      gap -= two_pi;
    if (gap < -0.5 * two_pi)
      gap += two_pi;
    if (std::abs(gap) < best_gap) {
      best_gap = std::abs(gap);
      best = phi_obs + gap;
    }
  }

  const Vec3 s1 = e.beam.s0() + e.goniometer.rotation_at(best) * r0;
  const auto hit =
      e.detector[panel].intersect(s1, e.goniometer.offset_at(best));
  if (!hit)
    return out;

  out.valid = true;
  out.dx = px_fast - hit->first;
  out.dy = px_slow - hit->second;
  out.dz = z - e.scan.z_from_phi(best);
  return out;
}

namespace {

// One reflection, reduced to what the target function needs. Named TargetRow
// rather than Observation because geometry.h already has an Observation and
// the two would be ambiguous at namespace scope.
struct TargetRow {
  //: Which row of the reflection table this came from, so that what the
  //: refinement used can be reported back.
  std::size_t row = 0;
  std::size_t experiment = 0;
  std::size_t panel = 0;
  std::int32_t h = 0, k = 0, l = 0;
  double px_fast = 0.0, px_slow = 0.0, z = 0.0;
  double weight[3] = {1.0, 1.0, 1.0};
  bool active = true;
};

std::vector<TargetRow> gather(const ExperimentList &experiments,
                              const Table &reflections,
                              const RefineOptions &options,
                              std::size_t *ill_conditioned = nullptr) {
  std::vector<TargetRow> out;
  if (!reflections.has("miller_index"))
    return out;
  const Column &miller = reflections.at("miller_index");
  const Column &xyz = reflections.at("xyzobs.px.value");
  const bool has_id = reflections.has("id");
  const bool has_panel = reflections.has("panel");
  const bool has_var = reflections.has("xyzobs.px.variance");

  // Strength threshold, measured against this dataset's own median so it
  // travels between detectors and spot finders.
  double threshold = -1.0;
  const char *strength = reflections.has("n_signal") ? "n_signal"
                         : reflections.has("intensity.sum.value")
                             ? "intensity.sum.value"
                             : nullptr;
  if (options.strong_only && strength) {
    const Column &v = reflections.at(strength);
    std::vector<double> values;
    for (std::size_t i = 0; i < reflections.nrows; ++i) {
      values.push_back(v.integral ? static_cast<double>(v.integer(i))
                                  : v.real(i));
    }
    std::nth_element(values.begin(), values.begin() + values.size() / 2,
                     values.end());
    threshold = values[values.size() / 2];
  }

  for (std::size_t i = 0; i < reflections.nrows; ++i) {
    if (threshold >= 0.0) {
      const Column &v = reflections.at(strength);
      const double value =
          v.integral ? static_cast<double>(v.integer(i)) : v.real(i);
      if (value < threshold)
        continue;
    }
    if (!options.exclude_rows.empty() &&
        std::binary_search(options.exclude_rows.begin(),
                           options.exclude_rows.end(), i))
      continue;
    TargetRow o;
    o.row = i;
    o.h = static_cast<std::int32_t>(miller.integer(i, 0));
    o.k = static_cast<std::int32_t>(miller.integer(i, 1));
    o.l = static_cast<std::int32_t>(miller.integer(i, 2));
    if (!o.h && !o.k && !o.l)
      continue;
    o.experiment = has_id ? static_cast<std::size_t>(std::max<std::int64_t>(
                                0, reflections.at("id").integer(i)))
                          : 0;
    if (o.experiment >= experiments.size())
      continue;
    o.panel = has_panel
                  ? static_cast<std::size_t>(reflections.at("panel").integer(i))
                  : 0;
    o.px_fast = xyz.real(i, 0);
    o.px_slow = xyz.real(i, 1);
    o.z = xyz.real(i, 2);
    if (has_var && !options.unit_weights) {
      const Column &v = reflections.at("xyzobs.px.variance");
      for (std::size_t k = 0; k < 3; ++k) {
        const double variance = v.real(i, k);
        // A zero variance would carry infinite weight and silently decide the
        // refinement on its own, so it falls back to unit weight instead.
        o.weight[k] = variance > 0.0 ? 1.0 / variance : 1.0;
      }
    }
    o.weight[2] *= options.z_weight;

    // The rotation angle has to be determined by the data before it is worth
    // fitting. Measured on the geometry as it stands, not on the refined one:
    // the volume moves very little under refinement, and recomputing it each
    // macrocycle would let the set of reflections churn.
    if (options.min_volume > 0.0 && o.experiment < experiments.size()) {
      const PredictionState state = prediction_state(
          experiments[o.experiment], o.panel, o.h, o.k, o.l, o.z);
      if (!state.valid || std::abs(state.volume) < options.min_volume) {
        if (ill_conditioned != nullptr)
          ++*ill_conditioned;
        continue;
      }
    }
    out.push_back(o);
  }
  return out;
}

// The parameter vector is laid out as: the crystal blocks first (one, or one
// per experiment), then six detector parameters for each distinct detector,
// then two beam parameters for each distinct beam -- distinct as the
// experiment list shares them (ExperimentList::detector_group), so that a
// sweep's lattices refine its one detector, not one each
// (docs/multi-lattice.md).
//: The parameters one reflection can touch, as up to three ranges. Empty
//: ranges mean the model does not have that part.
struct ParameterSpan {
  std::uint32_t crystal_low = 0, crystal_high = 0;
  std::uint32_t detector_low = 0, detector_high = 0;
  std::uint32_t beam_low = 0, beam_high = 0;
  std::uint32_t offset_low = 0, offset_high = 0;
};

// The analytical Jacobian, an observation at a time: only the parameters its
// span holds -- at most 36 crystal (four spline control points of nine), 6
// detector and 2 beam -- each with its three derivatives. Dense, a column a
// parameter the length of three residuals an observation, it took 82.7 GB on
// Graeme's 36000-image sweep, whose scan-varying crystal runs to thousands of
// parameters of which a reflection touches thirty-six; a kilobyte an
// observation here.
struct SparseJacobian {
  static constexpr std::size_t kCrystal = 36, kDetector = 6, kBeam = 2,
                               kOffset = 2,
                               kSlots = kCrystal + kDetector + kBeam + kOffset;
  std::vector<double> value; // observation x slot x 3
  std::vector<ParameterSpan> span;

  //: The three derivatives of observation i for parameter p, or null where p
  //: is outside its span.
  double *slot(std::size_t i, std::size_t p) {
    const ParameterSpan &sp = span[i];
    std::size_t at;
    if (p >= sp.crystal_low && p < sp.crystal_high)
      at = p - sp.crystal_low;
    else if (p >= sp.detector_low && p < sp.detector_high)
      at = kCrystal + (p - sp.detector_low);
    else if (p >= sp.beam_low && p < sp.beam_high)
      at = kCrystal + kDetector + (p - sp.beam_low);
    else if (p >= sp.offset_low && p < sp.offset_high)
      at = kCrystal + kDetector + kBeam + (p - sp.offset_low);
    else
      return nullptr;
    return &value[(i * kSlots + at) * 3];
  }
  double get(std::size_t p, std::size_t row) const {
    double *q = const_cast<SparseJacobian *>(this)->slot(row / 3, p);
    return q ? q[row % 3] : 0.0;
  }
};

struct Layout {
  bool crystal = false, detector = false, beam = false, offset = false;
  bool shared_crystal = true;
  std::size_t n_experiments = 0;
  std::size_t crystal_blocks = 0;
  //: Each experiment's detector block and beam block, numbered from 0 in the
  //: order first met, and how many experiments share each: a block of one
  //: belongs to its experiment, a block of several to them all.
  std::vector<std::size_t> detector_block, beam_block;
  std::vector<std::size_t> detector_members, beam_members;
  //: Each lattice's sample offset: its own, as each crystal sits in its own
  //: place in the beam -- several on one sweep each with their own amplitude
  //: and phase (Graeme, 22 October). An experiment with no crystal has none:
  //: no reflections would hold it.
  static constexpr std::size_t kNoOffset = static_cast<std::size_t>(-1);
  std::vector<std::size_t> offset_block, offset_members;
  std::size_t n_detectors() const { return detector_members.size(); }
  std::size_t n_beams() const { return beam_members.size(); }
  std::size_t n_offsets() const { return offset_members.size(); }

  void set_sharing(const ExperimentList &experiments) {
    n_experiments = experiments.size();
    const auto number = [&](auto group_of, std::vector<std::size_t> &block,
                            std::vector<std::size_t> &members) {
      block.assign(n_experiments, 0);
      members.clear();
      std::vector<std::size_t> seen;
      for (std::size_t e = 0; e < n_experiments; ++e) {
        const std::size_t g = group_of(e);
        const auto at = std::find(seen.begin(), seen.end(), g);
        if (at == seen.end()) {
          seen.push_back(g);
          members.push_back(0);
        }
        block[e] = static_cast<std::size_t>(
            std::find(seen.begin(), seen.end(), g) - seen.begin());
        ++members[block[e]];
      }
    };
    number([&](std::size_t e) { return experiments.detector_group(e); },
           detector_block, detector_members);
    number([&](std::size_t e) { return experiments.beam_group(e); }, beam_block,
           beam_members);
    offset_block.assign(n_experiments, kNoOffset);
    offset_members.clear();
    for (std::size_t e = 0; e < n_experiments; ++e)
      if (experiments[e].crystal) {
        offset_block[e] = offset_members.size();
        offset_members.push_back(1);
      }
  }

  //: Control points per crystal block -- each sweep its own, as its scan's
  //: width gives -- and where each block starts, one past the last at the end.
  std::vector<std::size_t> points_of;
  std::vector<std::size_t> start_of{0};

  void set_points(const std::vector<std::size_t> &points) {
    points_of = points;
    start_of.assign(1, 0);
    for (std::size_t p : points)
      start_of.push_back(start_of.back() + 9 * p);
  }
  std::size_t crystal_size() const { return start_of.back(); }
  std::size_t block_of(std::size_t experiment) const {
    return shared_crystal ? 0 : experiment;
  }
  //: The experiment's crystal's control points: 1 for a static crystal, and
  //: 1 where no crystal is refined.
  std::size_t points_at(std::size_t experiment) const {
    return points_of.empty() ? 1 : points_of[block_of(experiment)];
  }
  std::size_t size() const {
    return crystal_size() + (detector ? 6 * n_detectors() : 0) +
           (beam ? 2 * n_beams() : 0) + (offset ? 2 * n_offsets() : 0);
  }
  std::size_t crystal_at(std::size_t experiment) const {
    return start_of[block_of(experiment)];
  }
  std::size_t detector_at(std::size_t experiment) const {
    return crystal_size() + 6 * detector_block[experiment];
  }
  std::size_t beam_at(std::size_t experiment) const {
    return crystal_size() + (detector ? 6 * n_detectors() : 0) +
           2 * beam_block[experiment];
  }
  std::size_t offset_at(std::size_t experiment) const {
    return crystal_size() + (detector ? 6 * n_detectors() : 0) +
           (beam ? 2 * n_beams() : 0) + 2 * offset_block[experiment];
  }

  // Which experiment a parameter belongs to, or -1 for one shared by all.
  // With a scan-varying model there can be two hundred parameters, and a
  // numerical Jacobian that re-evaluated every reflection for each of them
  // would be quadratic in the number of sweeps for no reason: a crystal
  // parameter of sweep two cannot move a reflection of sweep three.
  std::int64_t owner(std::size_t p) const {
    if (p < crystal_size()) {
      if (shared_crystal)
        return -1;
      return static_cast<std::int64_t>(
          std::upper_bound(start_of.begin(), start_of.end(), p) -
          start_of.begin() - 1);
    }
    // A detector's or a beam's: its experiment's if it has one, all of them
    // (-1) if several share it.
    const auto sole = [&](const std::vector<std::size_t> &block,
                          const std::vector<std::size_t> &members,
                          std::size_t b) -> std::int64_t {
      if (members[b] != 1)
        return -1;
      for (std::size_t e = 0; e < block.size(); ++e)
        if (block[e] == b)
          return static_cast<std::int64_t>(e);
      return -1;
    };
    std::size_t q = p - crystal_size();
    if (detector && q < 6 * n_detectors())
      return sole(detector_block, detector_members, q / 6);
    if (detector)
      q -= 6 * n_detectors();
    if (beam && q < 2 * n_beams())
      return sole(beam_block, beam_members, q / 2);
    if (beam)
      q -= 2 * n_beams();
    return sole(offset_block, offset_members, q / 2);
  }
};

// Two directions perpendicular to the goniometer's axis, in the frame the scan
// turns: the sample offset's parameters are its components along them.
void offset_basis(const Goniometer &g, Vec3 *u, Vec3 *v) {
  const Vec3 a = g.axis.normalized();
  const Vec3 ref =
      std::fabs(a.z) < 0.9 ? Vec3{0.0, 0.0, 1.0} : Vec3{1.0, 0.0, 0.0};
  *u = a.cross(ref).normalized();
  *v = a.cross(*u);
}

// Apply a parameter shift to a copy of the models. Shifts are always applied
// to the state at the start of the step, never accumulated, so a rejected
// Levenberg step leaves nothing behind.
void apply(const ExperimentList &base, const Layout &layout,
           const std::vector<double> &shift, ExperimentList *out) {
  *out = base;
  for (std::size_t i = 0; i < out->size(); ++i) {
    Experiment &e = (*out)[i];
    if (layout.crystal && e.crystal) {
      const std::size_t at = layout.crystal_at(i);
      if (layout.points_at(i) < 2) {
        for (std::size_t k = 0; k < 9; ++k)
          e.crystal->A.m[k] += shift[at + k];
      } else {
        for (std::size_t c = 0; c < layout.points_at(i); ++c) {
          for (std::size_t k = 0; k < 9; ++k) {
            e.crystal->A_points[c].m[k] += shift[at + c * 9 + k];
          }
        }
      }
    }
    if (layout.detector) {
      const std::size_t at = layout.detector_at(i);
      const double panel_shift[6] = {shift[at],     shift[at + 1],
                                     shift[at + 2], shift[at + 3],
                                     shift[at + 4], shift[at + 5]};
      // perturb_panel lives beside its own derivative, so the two cannot
      // drift apart. A derivative that does not match how the model actually
      // moves is a silent failure: the refinement takes confident steps in a
      // direction that means nothing.
      for (Panel &p : e.detector.panels)
        p = perturb_panel(p, panel_shift);
    }
    if (layout.beam) {
      const std::size_t at = layout.beam_at(i);
      const double beam_shift[2] = {shift[at], shift[at + 1]};
      e.beam = perturb_beam(e.beam, beam_shift);
    }
    if (layout.offset && e.crystal) {
      const std::size_t at = layout.offset_at(i);
      Vec3 u, v;
      offset_basis(e.goniometer, &u, &v);
      e.goniometer.sample_offset =
          e.goniometer.sample_offset + u * shift[at] + v * shift[at + 1];
    }
  }
}

// `only` restricts evaluation to one experiment, leaving the rest of `out`
// alone. Used for the numerical Jacobian, where a parameter of one sweep
// cannot move another sweep's reflections.
double residuals_of(const ExperimentList &experiments,
                    const std::vector<TargetRow> &observations,
                    std::vector<double> *out, std::int64_t only = -1) {
  if (only < 0)
    out->assign(observations.size() * 3, 0.0);
  double total = 0.0;
  for (std::size_t i = 0; i < observations.size(); ++i) {
    const TargetRow &o = observations[i];
    if (!o.active)
      continue;
    if (only >= 0 && o.experiment != static_cast<std::size_t>(only))
      continue;
    const Residual r =
        centroid_residual(experiments[o.experiment], o.panel, o.h, o.k, o.l,
                          o.px_fast, o.px_slow, o.z);
    if (!r.valid)
      continue;
    (*out)[i * 3 + 0] = r.dx;
    (*out)[i * 3 + 1] = r.dy;
    (*out)[i * 3 + 2] = r.dz;
    total += o.weight[0] * r.dx * r.dx + o.weight[1] * r.dy * r.dy +
             o.weight[2] * r.dz * r.dz;
  }
  return total;
}

// The Jacobian of the residual, analytically. The residual is observed minus
// calculated, so every entry is the NEGATIVE of the derivative of the
// prediction -- which matches what the finite-difference branch produces,
// since it differences the residual and not the prediction.
//: How many threads to build the Jacobian with. One below a threshold, where
//: the work is smaller than the cost of starting threads.
//: Blocks the normal equations are summed in: fixed by the data -- a block a
//: two thousand observations, and the partial matrices under about 16 MB in
//: all (at a hundred and seventy parameters 231 kB apiece) -- never by the
//: threads, so that the sum is the same on any number of them, each block's
//: partial added in block order. Cut by the thread count, a threaded sum had
//: differed from a serial one in its last bits, and --normal-threads 1 had
//: been the way to avoid it; with one count of threads for every command (-j,
//: APS-24ID/mxi#1) the answer no longer depends on it.
std::size_t normal_block_count(std::size_t observations, std::size_t n) {
  const std::size_t by_work = observations / 2000;
  const std::size_t by_memory =
      n * n > 0
          ? std::max<std::size_t>(1, (16u << 20) / (n * n * sizeof(double)))
          : 1;
  return std::max<std::size_t>(1,
                               std::min({by_work, by_memory, kParallelBlocks}));
}

//: Threads for the Jacobian: the command's (-j/--threads, parallel.hh), but
//: none below a few thousand reflections, where they cost more than they
//: save. Each reflection writes its own entries alone, so the Jacobian is the
//: same on any number.
std::size_t jacobian_thread_count(std::size_t observations) {
  const std::size_t by_work = observations / 2000;
  return std::max<std::size_t>(1, std::min(parallel_threads(), by_work));
}

void build_analytic_jacobian(const ExperimentList &experiments,
                             const std::vector<TargetRow> &observations,
                             const Layout &layout, SparseJacobian *jacobian) {
  jacobian->value.assign(observations.size() * SparseJacobian::kSlots * 3, 0.0);
  jacobian->span.assign(observations.size(), ParameterSpan{});
  std::vector<ParameterSpan> *span = &jacobian->span;
  // Which parameters each reflection can touch, recorded as it is written
  // rather than discovered afterwards by reading every entry of the column.
  //
  // With a scan-varying model the crystal parameters run to thousands and a
  // reflection touches thirty-six of them, so a search costs a hundred times
  // what the arithmetic does -- and each probe lands in a different heap
  // block. On ten rotations of a real crystal that search was 267 of the 291
  // seconds a refinement took.
  if (span != nullptr)
    span->assign(observations.size(), ParameterSpan{});

  // One reflection per unit of work. Every thread writes only the three
  // entries belonging to its own reflection, in every parameter's row, so no
  // two threads touch the same double and no locking is needed. The rows are
  // sized above, before any thread starts, because resizing a vector another
  // thread is reading from is not something a lock would fix.
  //
  // The reduction into the normal equations is NOT threaded: it is five per
  // cent of refinement, it sums into one small matrix, and a parallel sum in
  // a different order would change the last bits of the answer for nothing.
  const std::size_t threads = jacobian_thread_count(observations.size());
  const auto chunk = [&](std::size_t from, std::size_t to) {
    for (std::size_t i = from; i < to; ++i) {
      const TargetRow &o = observations[i];
      if (!o.active)
        continue;
      const Experiment &e = experiments[o.experiment];
      const PredictionState s =
          prediction_state(e, o.panel, o.h, o.k, o.l, o.z);
      if (!s.valid || s.volume == 0.0)
        continue;

      // The residual is in pixels and images; the derivatives are in
      // millimetres and radians. The parallax correction sits between the two,
      // so the conversion is a 2x2 Jacobian rather than a division by the pixel
      // size.
      const Panel &p = e.detector[o.panel];
      double J[4];
      // At the spot as predicted: from the centre of diffraction, where there
      // is an offset.
      p.mm_to_px_jacobian(s.v.x / s.v.z * (1.0 - s.w.z) + s.w.x,
                          s.v.y / s.v.z * (1.0 - s.w.z) + s.w.y, J);
      const double per_image =
          e.scan.osc_width != 0.0 ? 1.0 / Scan::radians(e.scan.osc_width) : 0.0;

      const auto place = [&](std::size_t parameter, const CentroidDerivative &d,
                             double weight) {
        const double dpx_fast = weight * (J[0] * d.dX + J[1] * d.dY);
        const double dpx_slow = weight * (J[2] * d.dX + J[3] * d.dY);
        const double dz = weight * d.dphi * per_image;
        double *q = jacobian->slot(i, parameter);
        q[0] = -dpx_fast;
        q[1] = -dpx_slow;
        q[2] = -dz;
      };

      if (layout.crystal && e.crystal) {
        const auto d = crystal_derivatives(s, o.h, o.k, o.l);
        const std::size_t at = layout.crystal_at(o.experiment);
        if (layout.points_at(o.experiment) < 2) {
          if (span != nullptr) {
            (*span)[i].crystal_low = static_cast<std::uint32_t>(at);
            (*span)[i].crystal_high = static_cast<std::uint32_t>(at + 9);
          }
          for (std::size_t k = 0; k < 9; ++k)
            place(at + k, d[k], 1.0);
        } else {
          // Only four control points are touched. This is the banding, and it
          // is the reason the B-spline was chosen over an interpolating spline.
          const SplineWeights w = spline_weights(e, o.z);
          if (span != nullptr && w.count > 0) {
            std::size_t low = at + w.index[0] * 9;
            std::size_t high = low + 9;
            for (std::size_t c = 1; c < w.count; ++c) {
              low = std::min(low, at + w.index[c] * 9);
              high = std::max(high, at + w.index[c] * 9 + 9);
            }
            // A span rather than a list: the support of a cubic B-spline is
            // four consecutive control points, so the span is thirty-six
            // parameters and iterating it costs the same as iterating a list
            // would. If the support were ever not consecutive this stays
            // correct and only iterates a little wider.
            if (high - low > SparseJacobian::kCrystal)
              throw std::logic_error("a reflection's spline span exceeds the "
                                     "sparse Jacobian's crystal slots");
            (*span)[i].crystal_low = static_cast<std::uint32_t>(low);
            (*span)[i].crystal_high = static_cast<std::uint32_t>(high);
          }
          for (std::size_t c = 0; c < w.count; ++c) {
            for (std::size_t k = 0; k < 9; ++k) {
              const std::size_t parameter = at + w.index[c] * 9 + k;
              const double dpx_fast =
                  w.weight[c] * (J[0] * d[k].dX + J[1] * d[k].dY);
              const double dpx_slow =
                  w.weight[c] * (J[2] * d[k].dX + J[3] * d[k].dY);
              const double dz = w.weight[c] * d[k].dphi * per_image;
              // Accumulated, not assigned: the padding repeats a control point
              // at the ends of the scan and both contributions are real.
              double *q = jacobian->slot(i, parameter);
              q[0] -= dpx_fast;
              q[1] -= dpx_slow;
              q[2] -= dz;
            }
          }
        }
      }
      if (layout.detector) {
        const auto d = detector_derivatives(s, p);
        const std::size_t at = layout.detector_at(o.experiment);
        if (span != nullptr) {
          (*span)[i].detector_low = static_cast<std::uint32_t>(at);
          (*span)[i].detector_high = static_cast<std::uint32_t>(at + 6);
        }
        for (std::size_t k = 0; k < 6; ++k)
          place(at + k, d[k], 1.0);
      }
      if (layout.beam) {
        const auto d = beam_derivatives(s, e.beam);
        const std::size_t at = layout.beam_at(o.experiment);
        if (span != nullptr) {
          (*span)[i].beam_low = static_cast<std::uint32_t>(at);
          (*span)[i].beam_high = static_cast<std::uint32_t>(at + 2);
        }
        for (std::size_t k = 0; k < 2; ++k)
          place(at + k, d[k], 1.0);
      }
      if (layout.offset) {
        // The ray leaves from d = S R(phi) c, not the origin: in the panel's
        // homogeneous coordinates the spot moves by w - w_z v / v_z, w = D d --
        // exactly, linear in c -- and the angle not at all, as where the
        // crystal sits does not change when it diffracts.
        const std::size_t at = layout.offset_at(o.experiment);
        if (span != nullptr) {
          (*span)[i].offset_low = static_cast<std::uint32_t>(at);
          (*span)[i].offset_high = static_cast<std::uint32_t>(at + 2);
        }
        Vec3 u, v;
        offset_basis(e.goniometer, &u, &v);
        const Mat3 turn =
            e.goniometer.setting * rotation(e.goniometer.axis, s.phi);
        for (std::size_t k = 0; k < 2; ++k) {
          const Vec3 w = s.D * (turn * (k == 0 ? u : v));
          CentroidDerivative d;
          d.dX = w.x - w.z * s.v.x / s.v.z;
          d.dY = w.y - w.z * s.v.y / s.v.z;
          place(at + k, d, 1.0);
        }
      }
    }
  };

  if (threads <= 1) {
    chunk(0, observations.size());
    return;
  }
  std::vector<std::thread> pool;
  pool.reserve(threads - 1);
  const std::size_t each = (observations.size() + threads - 1) / threads;
  for (std::size_t t = 1; t < threads; ++t) {
    const std::size_t from = std::min(t * each, observations.size());
    const std::size_t to = std::min(from + each, observations.size());
    if (from < to)
      pool.emplace_back(chunk, from, to);
  }
  // This thread takes the first chunk rather than waiting for the others.
  chunk(0, std::min(each, observations.size()));
  for (std::thread &t : pool)
    t.join();
}

std::vector<double> step_sizes(const ExperimentList &experiments,
                               const Layout &layout) {
  std::vector<double> step(layout.size(), 0.0);
  for (std::size_t i = 0; i < experiments.size(); ++i) {
    if (layout.crystal && experiments[i].crystal) {
      const std::size_t at = layout.crystal_at(i);
      const std::size_t n = 9 * layout.points_at(i);
      // Scaled to the matrix itself: the elements of A are around 1/60 for a
      // protein and 1/5 for a small molecule, and one absolute step cannot
      // suit both.
      double scale = 0.0;
      for (double v : experiments[i].crystal->A.m)
        scale = std::fmax(scale, std::abs(v));
      for (std::size_t k = 0; k < n; ++k)
        step[at + k] = 1e-6 * std::fmax(scale, 1e-6);
    }
    if (layout.detector) {
      const std::size_t at = layout.detector_at(i);
      for (std::size_t k = 0; k < 3; ++k)
        step[at + k] = 1e-4; // mm
      for (std::size_t k = 3; k < 6; ++k)
        step[at + k] = 1e-6; // radians
    }
    if (layout.beam) {
      const std::size_t at = layout.beam_at(i);
      step[at] = step[at + 1] = 1e-7;
    }
    if (layout.offset && experiments[i].crystal) {
      const std::size_t at = layout.offset_at(i);
      step[at] = step[at + 1] = 1e-4; // mm
    }
  }
  return step;
}

double robust_spread(std::vector<double> values) {
  if (values.empty())
    return 0.0;
  std::nth_element(values.begin(), values.begin() + values.size() / 2,
                   values.end());
  const double median = values[values.size() / 2];
  std::vector<double> deviation;
  deviation.reserve(values.size());
  for (double v : values)
    deviation.push_back(std::abs(v - median));
  std::nth_element(deviation.begin(), deviation.begin() + deviation.size() / 2,
                   deviation.end());
  // Scaled so it is comparable with a standard deviation for normal data.
  return 1.4826 * deviation[deviation.size() / 2];
}

} // namespace

namespace {

// The constraint on a crystal's cell its space group makes, or none: P 1 and
// P -1, or a group whose Hall symbol is not understood -- refined as nine
// elements of A, as before.
std::optional<CellConstraint> constraint_of(const Crystal &crystal) {
  std::vector<Rotation> rotations;
  try {
    rotations = rotations_of_hall(crystal.space_group_hall);
  } catch (const std::exception &) {
    return std::nullopt;
  }
  CellConstraint c(rotations);
  if (!c.constrains())
    return std::nullopt;
  return c;
}

// The crystals constrained to their groups (RefineOptions::symmetry), each
// crystal block's -- its representative experiment's crystal -- and the
// columns of the map from the parameters fitted to the nine elements of A of
// each control point: T, n x m, block diagonal. An unconstrained parameter is
// a column of one; a constrained control point's nine elements of A take
// parameters() columns of dA/dp. The normal equations, summed in A as they
// always were, become T^T N T and T^T b; the shift found is then made by
// CellConstraint::moved, exactly, not through T.
struct ConstrainedColumn {
  std::size_t at = 0;    //: the first full parameter it maps to
  std::size_t count = 1; //: how many: 1, or the 9 elements of A
  std::array<double, 9> value{1, 0, 0, 0, 0, 0, 0, 0, 0};
};
struct Constraints {
  std::vector<std::optional<CellConstraint>> of_block;
  bool any = false;
  //: Built each iteration at the models of the step's start.
  std::vector<ConstrainedColumn> columns;
  //: [block][control point]: the first column of its parameters.
  std::vector<std::vector<std::size_t>> first;

  void set(const ExperimentList &experiments, const Layout &layout,
           bool symmetry) {
    of_block.assign(layout.crystal_blocks, std::nullopt);
    any = false;
    if (!symmetry || !layout.crystal)
      return;
    for (std::size_t b = 0; b < layout.crystal_blocks; ++b) {
      const std::size_t e = layout.shared_crystal ? 0 : b;
      if (e < experiments.size() && experiments[e].crystal)
        of_block[b] = constraint_of(*experiments[e].crystal);
      any = any || of_block[b].has_value();
    }
  }

  //: The experiment holding block b's crystal.
  static std::size_t holder(const Layout &layout, std::size_t b) {
    return layout.shared_crystal ? 0 : b;
  }

  void build(const ExperimentList &experiments, const Layout &layout) {
    columns.clear();
    first.assign(layout.crystal_blocks, {});
    const std::size_t n = layout.size();
    std::size_t p = 0;
    while (p < n) {
      if (p < layout.crystal_size()) {
        const std::size_t b = static_cast<std::size_t>(
            std::upper_bound(layout.start_of.begin(), layout.start_of.end(),
                             p) -
            layout.start_of.begin() - 1);
        if (of_block[b]) {
          const Crystal &x = *experiments[holder(layout, b)].crystal;
          const std::size_t points = layout.points_of[b];
          for (std::size_t c = 0; c < points; ++c) {
            const Mat3 &A = points < 2 ? x.A : x.A_points[c];
            first[b].push_back(columns.size());
            for (const Mat3 &d : of_block[b]->derivatives(A)) {
              ConstrainedColumn col;
              col.at = layout.start_of[b] + 9 * c;
              col.count = 9;
              col.value = d.m;
              columns.push_back(col);
            }
          }
          p = layout.start_of[b + 1];
          continue;
        }
      }
      ConstrainedColumn col;
      col.at = p;
      columns.push_back(col);
      ++p;
    }
  }

  //: T^T N T and T^T b, N n x n and symmetric.
  void reduce(const std::vector<double> &normal, const std::vector<double> &rhs,
              std::size_t n, std::vector<double> *reduced_normal,
              std::vector<double> *reduced_rhs) const {
    const std::size_t m = columns.size();
    std::vector<double> nt(n * m, 0.0); // N T, row major
    for (std::size_t a = 0; a < n; ++a)
      for (std::size_t beta = 0; beta < m; ++beta) {
        const ConstrainedColumn &c = columns[beta];
        double v = 0.0;
        for (std::size_t i = 0; i < c.count; ++i)
          v += normal[a * n + c.at + i] * c.value[i];
        nt[a * m + beta] = v;
      }
    reduced_normal->assign(m * m, 0.0);
    reduced_rhs->assign(m, 0.0);
    for (std::size_t alpha = 0; alpha < m; ++alpha) {
      const ConstrainedColumn &c = columns[alpha];
      for (std::size_t i = 0; i < c.count; ++i)
        (*reduced_rhs)[alpha] += c.value[i] * rhs[c.at + i];
      for (std::size_t beta = 0; beta < m; ++beta) {
        double v = 0.0;
        for (std::size_t i = 0; i < c.count; ++i)
          v += c.value[i] * nt[(c.at + i) * m + beta];
        (*reduced_normal)[alpha * m + beta] = v;
      }
    }
  }

  //: The models moved by a step in the fitted parameters: the unconstrained
  //: ones as apply() moves them, each constrained control point by moved().
  void step(const ExperimentList &base, const Layout &layout,
            const std::vector<double> &solution, ExperimentList *out) const {
    std::vector<double> shift(layout.size(), 0.0);
    for (std::size_t alpha = 0; alpha < columns.size(); ++alpha)
      if (columns[alpha].count == 1)
        shift[columns[alpha].at] = solution[alpha];
    apply(base, layout, shift, out);
    for (std::size_t i = 0; i < out->size(); ++i) {
      Experiment &e = (*out)[i];
      if (!e.crystal)
        continue;
      const std::size_t b = layout.shared_crystal ? 0 : i;
      if (b >= of_block.size() || !of_block[b])
        continue;
      const Crystal &from = *base[i].crystal;
      const std::size_t points = layout.points_of[b];
      for (std::size_t c = 0; c < points; ++c) {
        const double *p = &solution[first[b][c]];
        if (points < 2)
          e.crystal->A = of_block[b]->moved(from.A, p);
        else
          e.crystal->A_points[c] = of_block[b]->moved(from.A_points[c], p);
      }
    }
  }
};

} // namespace

RefineResult refine(ExperimentList &experiments, const Table &reflections,
                    const RefineOptions &options) {
  RefineResult result;
  std::size_t ill_conditioned = 0;
  const double t_observations = now_seconds();
  std::vector<TargetRow> observations =
      gather(experiments, reflections, options, &ill_conditioned);
  g_observations_seconds += now_seconds() - t_observations;
  if (observations.size() < 20)
    return result;

  Layout layout;
  layout.crystal = options.crystal;
  layout.detector = options.detector;
  layout.beam = options.beam;
  layout.offset = options.sample_offset;
  layout.shared_crystal = options.shared_crystal;
  layout.set_sharing(experiments);
  layout.crystal_blocks =
      options.crystal ? (options.shared_crystal ? 1 : experiments.size()) : 0;
  {
    // Each crystal block its own control points: the experiment's own count
    // where one is given, else scan_points.
    std::vector<std::size_t> points(
        layout.crystal_blocks, std::max<std::size_t>(1, options.scan_points));
    for (std::size_t b = 0; b < layout.crystal_blocks; ++b) {
      const std::size_t e = layout.shared_crystal ? 0 : b;
      if (e < options.scan_points_of.size())
        points[b] = std::max<std::size_t>(1, options.scan_points_of[e]);
    }
    layout.set_points(points);
  }

  result.n_parameters = layout.size();

  // Each crystal constrained to its group (options.symmetry): made to have
  // the group's form before anything is seeded or tied to it, so that the
  // constrained parameters start from a model they can describe.
  Constraints constraints;
  constraints.set(experiments, layout, options.symmetry);
  if (constraints.any) {
    for (std::size_t i = 0; i < experiments.size(); ++i) {
      Experiment &e = experiments[i];
      const std::size_t b = layout.shared_crystal ? 0 : i;
      if (!e.crystal || b >= constraints.of_block.size() ||
          !constraints.of_block[b])
        continue;
      e.crystal->A = constraints.of_block[b]->symmetrise(e.crystal->A);
      for (Mat3 &a : e.crystal->A_points)
        a = constraints.of_block[b]->symmetrise(a);
    }
  }

  // Seed the control points from the static matrix, so a scan-varying run
  // starts exactly where a static one would and can only improve on it.
  //
  // The points a scan-varying refinement moves are CONTROL POINTS of its
  // spline. A crystal read from a file holds SAMPLES instead, so those are
  // replaced whatever their number, and the flag cleared: left set, the writer
  // took the control points for samples and wrote them out untouched -- five
  // scan points for a 300 image scan, which DIALS cannot read, from refining a
  // scan-varying model a second time.
  // Each experiment by its own count.
  //
  // A static refinement of the crystal refines A, so A must be what predicts.
  // A scan-varying crystal predicts from its points instead, and refining A
  // beneath them moved nothing: given a scan-varying model, the static pass
  // refined only the detector and the beam, from an RMSD it had not earned. So
  // a crystal refined static becomes static, as it does in DIALS. Refining
  // only the detector or the beam keeps a scan-varying crystal as it is.
  if (options.crystal) {
    for (std::size_t i = 0; i < experiments.size(); ++i) {
      Experiment &e = experiments[i];
      if (!e.crystal)
        continue;
      const std::size_t points = layout.points_at(i);
      if (points > 1) {
        if (e.crystal->A_points_are_samples ||
            e.crystal->A_points.size() != points) {
          e.crystal->A_points.assign(points, e.crystal->A);
          e.crystal->A_points_are_samples = false;
        }
      } else {
        e.crystal->A_points.clear();
        e.crystal->A_points_are_samples = false;
      }
    }
  }

  const std::size_t n = layout.size();
  if (n == 0)
    return result;
  if (constraints.any) {
    constraints.build(experiments, layout);
    result.n_parameters = constraints.columns.size();
  }

  // The tie of the scan-varying control points to the static crystal they
  // start from (options.crystal_restraint): each crystal block once, its
  // anchor the static A, its scale a ninth of |A| summed over the elements.
  struct Anchor {
    std::size_t experiment, at, points;
    Mat3 A;
    double scale;
  };
  std::vector<Anchor> anchors;
  if (options.crystal && options.crystal_restraint > 0.0) {
    std::set<std::size_t> seen;
    for (std::size_t i = 0; i < experiments.size(); ++i) {
      const Experiment &e = experiments[i];
      const std::size_t points = layout.points_at(i);
      if (!e.crystal || points < 2 || !seen.insert(layout.crystal_at(i)).second)
        continue;
      double size = 0.0;
      for (std::size_t k = 0; k < 9; ++k)
        size += std::abs(e.crystal->A.m[k]);
      if (size > 0.0)
        anchors.push_back(
            {i, layout.crystal_at(i), points, e.crystal->A, size / 9.0});
    }
  }
  const auto restraint_of = [&](const ExperimentList &list) {
    double r = 0.0;
    for (const Anchor &a : anchors)
      for (std::size_t c = 0; c < a.points; ++c)
        for (std::size_t k = 0; k < 9; ++k) {
          const double d =
              (list[a.experiment].crystal->A_points[c].m[k] - a.A.m[k]) /
              a.scale;
          r += options.crystal_restraint * d * d;
        }
    return r;
  };

  // A shared crystal must start from one crystal, or the first shift would be
  // applied to several different starting matrices and mean different things
  // for each.
  if (options.crystal && options.shared_crystal && experiments[0].crystal) {
    for (Experiment &e : experiments)
      e.crystal = experiments[0].crystal;
  }

  std::vector<double> residual;
  double lambda = 1e-3;

  for (std::int32_t macro = 0; macro < std::max(1, options.macrocycles);
       ++macro) {
    double previous = residuals_of(experiments, observations, &residual) +
                      restraint_of(experiments);

    for (std::int32_t iteration = 0; iteration < options.max_iterations;
         ++iteration) {
      const std::vector<double> step = step_sizes(experiments, layout);

      // Numerical Jacobian: one forward difference per parameter. Central
      // differences would cost twice as much for an accuracy the Gauss-Newton
      // step does not need, since the step is recomputed every iteration.
      const double t_jacobian = now_seconds();
      std::vector<std::vector<double>> jacobian(n); // finite differences
      SparseJacobian sparse;                        // the analytical one
      // Empty unless the analytical path fills it; the finite-difference path
      // has no idea which parameters it touched, so the accumulation falls
      // back to searching the whole column there.
      std::vector<ParameterSpan> span;
      ExperimentList trial;
      if (options.analytic) {
        build_analytic_jacobian(experiments, observations, layout, &sparse);
        span = sparse.span;
      } else {
        std::vector<double> shift(n, 0.0);
        std::vector<double> moved(residual.size());
        for (std::size_t p = 0; p < n; ++p) {
          std::fill(shift.begin(), shift.end(), 0.0);
          shift[p] = step[p];
          apply(experiments, layout, shift, &trial);
          const std::int64_t only = layout.owner(p);
          moved = residual;
          residuals_of(trial, observations, &moved, only);
          jacobian[p].resize(moved.size());
          for (std::size_t i = 0; i < moved.size(); ++i) {
            // d(residual)/d(parameter); residual is observed minus calculated,
            // so this is the negative of the derivative of the prediction.
            jacobian[p][i] = (moved[i] - residual[i]) / step[p];
          }
        }
      }

      g_jacobian_seconds += now_seconds() - t_jacobian;
      const double t_normal = now_seconds();
      std::vector<double> normal(n * n, 0.0);
      std::vector<double> rhs(n, 0.0);
      // The nonzero entries of one row of the Jacobian, gathered once and
      // then used against each other.
      //
      // A scan-varying crystal is a cubic B-spline, so a reflection touches
      // four control points and no more: with eighteen of them, about forty of
      // the hundred and seventy parameters have a nonzero derivative and the
      // rest are structurally zero. The loop this replaces skipped the zeros
      // in its outer index but not its inner one, so each nonzero was
      // multiplied against every parameter below it, most of them zero -- and
      // `jacobian[b][row]` walks across a hundred and seventy separate heap
      // allocations, one load per parameter, which is the worse half of the
      // cost.
      //
      // The order of accumulation is unchanged -- a ascending, b ascending
      // within it -- so every sum is formed from the same terms in the same
      // sequence and the result is bit for bit what it was.
      // One chunk of observations into one matrix, then the chunks summed.
      const auto accumulate = [&](std::size_t from, std::size_t to,
                                  std::vector<double> *into_normal,
                                  std::vector<double> *into_rhs) {
        std::vector<std::size_t> nonzero;
        std::vector<double> value;
        nonzero.reserve(n);
        value.reserve(n);
        for (std::size_t i = from; i < to; ++i) {
          if (!observations[i].active)
            continue;
          for (std::size_t k = 0; k < 3; ++k) {
            const std::size_t row = i * 3 + k;
            const double w = observations[i].weight[k];
            nonzero.clear();
            value.clear();
            const auto take = [&](std::size_t from, std::size_t to) {
              for (std::size_t a = from; a < to; ++a) {
                const double ja =
                    options.analytic ? sparse.get(a, row) : jacobian[a][row];
                if (ja == 0.0)
                  continue;
                nonzero.push_back(a);
                value.push_back(ja);
              }
            };
            if (span.empty()) {
              take(0, n);
            } else {
              // In ascending order of parameter index, which the layout
              // guarantees: crystal, then detector, then beam, then the
              // sample offset. The accumulation below relies on it, and on
              // the sums being formed in the same order as before. (Without
              // the offset's span here its entries never reached the normal
              // matrix, and every step was refused.)
              const ParameterSpan &sp = span[i];
              take(sp.crystal_low, sp.crystal_high);
              take(sp.detector_low, sp.detector_high);
              take(sp.beam_low, sp.beam_high);
              take(sp.offset_low, sp.offset_high);
            }
            for (std::size_t x = 0; x < nonzero.size(); ++x) {
              const std::size_t a = nonzero[x];
              const double wja = w * value[x];
              (*into_rhs)[a] -= wja * residual[row];
              double *row_a = &(*into_normal)[a * n];
              for (std::size_t y = 0; y <= x; ++y) {
                row_a[nonzero[y]] += wja * value[y];
              }
            }
          }
        }
      };

      // In blocks fixed by the data (normal_block_count), each block's partial
      // kept apart and added in block order: the same sum on any number of
      // threads, serial included, bit for bit.
      const std::size_t blocks = normal_block_count(observations.size(), n);
      if (blocks <= 1) {
        accumulate(0, observations.size(), &normal, &rhs);
      } else {
        std::vector<std::vector<double>> partial_normal(
            blocks - 1, std::vector<double>(n * n, 0.0));
        std::vector<std::vector<double>> partial_rhs(
            blocks - 1, std::vector<double>(n, 0.0));
        const std::size_t total = observations.size();
        for_each_block(blocks, [&](std::size_t b) {
          const std::size_t from = block_begin(total, blocks, b);
          const std::size_t to = block_begin(total, blocks, b + 1);
          if (b == 0)
            accumulate(from, to, &normal, &rhs);
          else
            accumulate(from, to, &partial_normal[b - 1], &partial_rhs[b - 1]);
        });
        for (std::size_t b = 0; b + 1 < blocks; ++b) {
          for (std::size_t a = 0; a < n * n; ++a)
            normal[a] += partial_normal[b][a];
          for (std::size_t a = 0; a < n; ++a)
            rhs[a] += partial_rhs[b][a];
        }
      }
      for (std::size_t a = 0; a < n; ++a) {
        for (std::size_t b = a + 1; b < n; ++b)
          normal[a * n + b] = normal[b * n + a];
      }
      // The tie: W / s^2 on each control point element's diagonal, and its
      // pull back towards the static A, -W (A - A_static) / s^2.
      for (const Anchor &a : anchors)
        for (std::size_t c = 0; c < a.points; ++c)
          for (std::size_t k = 0; k < 9; ++k) {
            const std::size_t p = a.at + c * 9 + k;
            const double w = options.crystal_restraint / (a.scale * a.scale);
            normal[p * n + p] += w;
            rhs[p] -= w * (experiments[a.experiment].crystal->A_points[c].m[k] -
                           a.A.m[k]);
          }

      // A crystal constrained to its group: the equations in the parameters
      // fitted, T^T N T and T^T b, T at the models of this step's start.
      // Without one, the equations as they were, untouched.
      std::size_t m = n;
      if (constraints.any) {
        constraints.build(experiments, layout);
        std::vector<double> reduced_normal, reduced_rhs;
        constraints.reduce(normal, rhs, n, &reduced_normal, &reduced_rhs);
        normal.swap(reduced_normal);
        rhs.swap(reduced_rhs);
        m = constraints.columns.size();
      }

      g_normal_seconds += now_seconds() - t_normal;

      bool stepped = false;
      for (std::int32_t attempt = 0; attempt < 8; ++attempt) {
        const double t_solve = now_seconds();
        std::vector<double> damped = normal;
        for (std::size_t a = 0; a < m; ++a)
          damped[a * m + a] *= (1.0 + lambda);
        std::vector<double> solution = rhs;
        const bool solved = solve_spd(damped.data(), solution.data(), m);
        g_solve_seconds += now_seconds() - t_solve;
        if (!solved) {
          lambda *= 10.0;
          continue;
        }
        // The sign: residual is observed minus calculated, and the Jacobian is
        // of the residual, so the normal equations already solve for the shift
        // that reduces it. Negating here was the first thing that made this
        // diverge smoothly.
        // Each damping attempt evaluates the residual again, so this is the
        // cost of the line search rather than of the step.
        const double t_residual = now_seconds();
        if (constraints.any)
          constraints.step(experiments, layout, solution, &trial);
        else
          apply(experiments, layout, solution, &trial);
        std::vector<double> trial_residual;
        const double value =
            residuals_of(trial, observations, &trial_residual) +
            restraint_of(trial);
        g_residual_seconds += now_seconds() - t_residual;
        if (value < previous) {
          experiments = trial;
          residual = trial_residual;
          lambda = std::fmax(lambda * 0.3, 1e-9);
          const double improvement =
              (previous - value) / std::fmax(previous, 1e-30);
          previous = value;
          stepped = true;
          ++result.iterations;
          if (improvement < options.convergence) {
            result.converged = true;
          }
          break;
        }
        lambda *= 10.0;
      }
      if (!stepped || result.converged)
        break;
    }
    result.converged = false;

    // Outlier rejection between macrocycles, never inside one: rejecting while
    // the model is still moving throws away reflections for being far from a
    // prediction that was wrong.
    const double t_outlier = now_seconds();
    std::size_t rejected_this_cycle = 0;
    if (options.outlier_sigma > 0.0 && macro + 1 < options.macrocycles) {
      // Each experiment's spread from its own residuals, as dials.refine's
      // outlier rejection takes them, separate_experiments on. Pooled, the
      // long sweeps set the threshold and a sweep that starts worse -- shorter,
      // at another goniometer setting -- lost most of its spots: Graeme's
      // 120 degree kappa sweep kept 474 of some 3400 beside three 350 degree
      // sweeps, its detector distance then free to slide 0.4 mm with its cell.
      // One experiment: the same spreads as before.
      std::size_t n_experiments = 0;
      for (const auto &o : observations)
        n_experiments = std::max(n_experiments, o.experiment + 1);
      std::vector<std::vector<double>> dx(n_experiments), dy(n_experiments),
          dz(n_experiments);
      for (std::size_t i = 0; i < observations.size(); ++i) {
        if (!observations[i].active)
          continue;
        const std::size_t e = observations[i].experiment;
        dx[e].push_back(residual[i * 3 + 0]);
        dy[e].push_back(residual[i * 3 + 1]);
        dz[e].push_back(residual[i * 3 + 2]);
      }
      std::vector<double> sx(n_experiments), sy(n_experiments),
          sz(n_experiments);
      for (std::size_t e = 0; e < n_experiments; ++e) {
        sx[e] = robust_spread(dx[e]);
        sy[e] = robust_spread(dy[e]);
        sz[e] = robust_spread(dz[e]);
      }
      std::size_t rejected = 0;
      for (std::size_t i = 0; i < observations.size(); ++i) {
        if (!observations[i].active)
          continue;
        const std::size_t e = observations[i].experiment;
        const bool bad = (sx[e] > 0 && std::abs(residual[i * 3 + 0]) >
                                           options.outlier_sigma * sx[e]) ||
                         (sy[e] > 0 && std::abs(residual[i * 3 + 1]) >
                                           options.outlier_sigma * sy[e]) ||
                         (sz[e] > 0 && std::abs(residual[i * 3 + 2]) >
                                           options.outlier_sigma * sz[e]);
        if (bad) {
          observations[i].active = false;
          ++rejected;
        }
      }
      result.n_rejected += rejected;
      rejected_this_cycle = rejected;
    }
    g_outlier_seconds += now_seconds() - t_outlier;

    // The cycle's RMSD over the reflections it kept -- computed always now,
    // where it used to be computed only to be printed.
    {
      double sx = 0, sy = 0, sz = 0;
      std::size_t count = 0;
      for (std::size_t i = 0; i < observations.size(); ++i) {
        if (!observations[i].active)
          continue;
        sx += residual[i * 3 + 0] * residual[i * 3 + 0];
        sy += residual[i * 3 + 1] * residual[i * 3 + 1];
        sz += residual[i * 3 + 2] * residual[i * 3 + 2];
        ++count;
      }
      RefineCycle record;
      record.rejected = rejected_this_cycle;
      record.reflections = count;
      if (count) {
        record.rmsd_x = std::sqrt(sx / static_cast<double>(count));
        record.rmsd_y = std::sqrt(sy / static_cast<double>(count));
        record.rmsd_z = std::sqrt(sz / static_cast<double>(count));
      }
      result.cycles.push_back(record);
    }
  }

  // Keep the static matrix consistent with the scan-varying one, taking the
  // middle of the scan. Otherwise `A` is whatever it was before the control
  // points moved, and every cell reported from it is stale -- which is how a
  // refinement comes to print a cell it does not believe.
  for (std::size_t i = 0; i < experiments.size(); ++i) {
    Experiment &e = experiments[i];
    if (e.crystal && e.crystal->scan_varying()) {
      e.crystal->A = e.crystal->A_at(0.5);
      // The spline's weighted sum of control points, each of the group's
      // form, is not quite: the middle made to have it.
      const std::size_t b = layout.shared_crystal ? 0 : i;
      if (constraints.any && b < constraints.of_block.size() &&
          constraints.of_block[b])
        e.crystal->A = constraints.of_block[b]->symmetrise(e.crystal->A);
    }
  }

  result.n_ill_conditioned = ill_conditioned;
  result.rows_used.clear();
  result.rows_rejected.clear();
  for (const TargetRow &o : observations) {
    if (o.active) {
      result.rows_used.push_back(o.row);
    } else {
      result.rows_rejected.push_back(o.row);
    }
  }

  double sx = 0, sy = 0, sz = 0;
  std::size_t count = 0;
  for (std::size_t i = 0; i < observations.size(); ++i) {
    if (!observations[i].active)
      continue;
    sx += residual[i * 3 + 0] * residual[i * 3 + 0];
    sy += residual[i * 3 + 1] * residual[i * 3 + 1];
    sz += residual[i * 3 + 2] * residual[i * 3 + 2];
    ++count;
  }
  result.n_used = count;
  if (count) {
    result.rmsd_x = std::sqrt(sx / static_cast<double>(count));
    result.rmsd_y = std::sqrt(sy / static_cast<double>(count));
    result.rmsd_z = std::sqrt(sz / static_cast<double>(count));
  }

  return result;
}

JacobianComparison compare_jacobians(const ExperimentList &experiments,
                                     const Table &reflections,
                                     const RefineOptions &options) {
  JacobianComparison out;
  std::size_t ill_conditioned = 0;
  std::vector<TargetRow> observations =
      gather(experiments, reflections, options, &ill_conditioned);
  if (observations.empty())
    return out;

  Layout layout;
  layout.crystal = options.crystal;
  layout.detector = options.detector;
  layout.beam = options.beam;
  layout.offset = options.sample_offset;
  layout.shared_crystal = options.shared_crystal;
  layout.set_sharing(experiments);
  layout.crystal_blocks =
      options.crystal ? (options.shared_crystal ? 1 : experiments.size()) : 0;
  {
    // Each crystal block its own control points: the experiment's own count
    // where one is given, else scan_points.
    std::vector<std::size_t> points(
        layout.crystal_blocks, std::max<std::size_t>(1, options.scan_points));
    for (std::size_t b = 0; b < layout.crystal_blocks; ++b) {
      const std::size_t e = layout.shared_crystal ? 0 : b;
      if (e < options.scan_points_of.size())
        points[b] = std::max<std::size_t>(1, options.scan_points_of[e]);
    }
    layout.set_points(points);
  }
  const std::size_t n = layout.size();
  if (n == 0)
    return out;

  ExperimentList base = experiments;
  for (std::size_t i = 0; i < base.size(); ++i) {
    Experiment &e = base[i];
    const std::size_t points = layout.points_at(i);
    if (points > 1 && e.crystal && e.crystal->A_points.size() != points)
      e.crystal->A_points.assign(points, e.crystal->A);
  }

  SparseJacobian analytic;
  build_analytic_jacobian(base, observations, layout, &analytic);

  std::vector<double> residual;
  residuals_of(base, observations, &residual);
  const std::vector<double> step = step_sizes(base, layout);

  std::vector<double> relative;
  std::vector<double> shift(n, 0.0);
  ExperimentList trial;
  for (std::size_t p = 0; p < n; ++p) {
    std::fill(shift.begin(), shift.end(), 0.0);
    shift[p] = step[p];
    apply(base, layout, shift, &trial);
    std::vector<double> plus = residual;
    residuals_of(trial, observations, &plus, layout.owner(p));
    std::fill(shift.begin(), shift.end(), 0.0);
    shift[p] = -step[p];
    apply(base, layout, shift, &trial);
    std::vector<double> minus = residual;
    residuals_of(trial, observations, &minus, layout.owner(p));

    for (std::size_t i = 0; i < plus.size(); ++i) {
      const double numeric = (plus[i] - minus[i]) / (2.0 * step[p]);
      const double exact = analytic.get(p, i);
      const double size = std::fmax(std::abs(numeric), std::abs(exact));
      // Entries where both are essentially zero say nothing about agreement.
      if (size < 1e-3)
        continue;
      relative.push_back(std::abs(numeric - exact) / size);
    }
  }
  if (relative.empty())
    return out;
  std::sort(relative.begin(), relative.end());
  out.compared = relative.size();
  out.median_relative = relative[relative.size() / 2];
  out.percentile_99 = relative[relative.size() * 99 / 100];
  out.percentile_999 = relative[relative.size() * 999 / 1000];
  out.worst_relative = relative.back();
  for (double v : relative) {
    if (v > 0.5)
      ++out.grossly_different;
  }
  return out;
}

void sample_constrained_crystals(ExperimentList &experiments) {
  for (Experiment &e : experiments) {
    if (!e.crystal || !e.crystal->scan_varying() ||
        e.crystal->A_points_are_samples)
      continue;
    const std::optional<CellConstraint> c = constraint_of(*e.crystal);
    if (!c)
      continue;
    const std::int64_t images = e.scan.num_images();
    std::vector<Mat3> samples;
    for (std::int64_t k = 0; k <= images; ++k) {
      // As the writer places them: t exactly one at the scan's end.
      const double t =
          images > 0 ? static_cast<double>(k) / static_cast<double>(images)
                     : 0.0;
      samples.push_back(c->symmetrise(e.crystal->A_at(t)));
    }
    e.crystal->A_points = std::move(samples);
    e.crystal->A_points_are_samples = true;
    e.crystal->A = c->symmetrise(e.crystal->A);
  }
}

void set_indexed_flags(Table &reflections) {
  if (!reflections.has("miller_index"))
    return;
  const Column &miller = reflections.at("miller_index");
  // Modified, not replaced: the strong bit dials.find_spots set has to survive.
  Column &flags = reflections.modify_int_column("flags", "std::size_t", 1);
  for (std::size_t i = 0; i < reflections.nrows; ++i) {
    const bool indexed = miller.integer(i, 0) != 0 ||
                         miller.integer(i, 1) != 0 || miller.integer(i, 2) != 0;
    // Cleared as well as set: a reflection that was indexed on an earlier pass
    // and is not any more must stop claiming to be.
    if (indexed) {
      flags.ints[i] |= flag::kIndexed;
    } else {
      flags.ints[i] &= ~flag::kIndexed;
    }
  }
}

void set_refinement_flags(const RefineResult &result, Table &reflections) {
  Column &flags = reflections.modify_int_column("flags", "std::size_t", 1);
  for (std::size_t i = 0; i < reflections.nrows; ++i) {
    flags.ints[i] &= ~flag::kUsedInRefinement;
  }
  for (std::size_t i = 0; i < reflections.nrows; ++i) {
    flags.ints[i] &= ~flag::kCentroidOutlier;
  }
  for (std::size_t row : result.rows_used) {
    if (row < reflections.nrows)
      flags.ints[row] |= flag::kUsedInRefinement;
  }
  for (std::size_t row : result.rows_rejected) {
    if (row < reflections.nrows)
      flags.ints[row] |= flag::kCentroidOutlier;
  }
}

void add_observed_columns(const ExperimentList &experiments,
                          Table &reflections) {
  if (!reflections.has("xyzobs.px.value"))
    return;
  const Column &xyz = reflections.at("xyzobs.px.value");
  const bool has_variance = reflections.has("xyzobs.px.variance");
  const bool has_id = reflections.has("id");
  const bool has_panel = reflections.has("panel");

  Column &mm = reflections.real_column("xyzobs.mm.value", "vec3<double>", 3);
  Column &mm_variance =
      reflections.real_column("xyzobs.mm.variance", "vec3<double>", 3);
  for (std::size_t i = 0; i < reflections.nrows; ++i) {
    const std::size_t id =
        has_id ? static_cast<std::size_t>(
                     std::max<std::int64_t>(0, reflections.at("id").integer(i)))
               : 0;
    if (id >= experiments.size())
      continue;
    const Experiment &e = experiments[id];
    const std::size_t panel =
        has_panel ? static_cast<std::size_t>(reflections.at("panel").integer(i))
                  : 0;
    if (panel >= e.detector.size())
      continue;
    const Panel &p = e.detector[panel];

    const double px_fast = xyz.real(i, 0);
    const double px_slow = xyz.real(i, 1);
    const double z = xyz.real(i, 2);

    // Millimetres through the parallax-corrected mapping, not a division by
    // the pixel size: on a real Eiger the two differ in the fourth digit, and
    // DIALS uses the corrected one.
    const auto position = p.px_to_mm(px_fast, px_slow);
    const double phi = e.scan.phi_from_z(z);
    mm.reals[i * 3 + 0] = position.first;
    mm.reals[i * 3 + 1] = position.second;
    mm.reals[i * 3 + 2] = phi;

    if (has_variance) {
      // The same factors, squared. A variance in pixels becomes one in
      // millimetres and a variance in images becomes one in radians.
      const Column &v = reflections.at("xyzobs.px.variance");
      const double width = Scan::radians(e.scan.osc_width);
      mm_variance.reals[i * 3 + 0] =
          v.real(i, 0) * p.pixel_size[0] * p.pixel_size[0];
      mm_variance.reals[i * 3 + 1] =
          v.real(i, 1) * p.pixel_size[1] * p.pixel_size[1];
      mm_variance.reals[i * 3 + 2] = v.real(i, 2) * width * width;
    }
  }
}

void add_reciprocal_columns(const ExperimentList &experiments,
                            Table &reflections) {
  if (!reflections.has("xyzobs.px.value"))
    return;
  const Column &xyz = reflections.at("xyzobs.px.value");
  const bool has_id = reflections.has("id");
  const bool has_panel = reflections.has("panel");

  Column &s1_column = reflections.real_column("s1", "vec3<double>", 3);
  Column &rlp_column = reflections.real_column("rlp", "vec3<double>", 3);
  Column &entering = reflections.int_column("entering", "bool", 1);
  Column &imageset = reflections.int_column("imageset_id", "int", 1);

  for (std::size_t i = 0; i < reflections.nrows; ++i) {
    const std::size_t id =
        has_id ? static_cast<std::size_t>(
                     std::max<std::int64_t>(0, reflections.at("id").integer(i)))
               : 0;
    if (id >= experiments.size())
      continue;
    const Experiment &e = experiments[id];
    const std::size_t panel =
        has_panel ? static_cast<std::size_t>(reflections.at("panel").integer(i))
                  : 0;
    if (panel >= e.detector.size())
      continue;
    const Panel &p = e.detector[panel];

    const double px_fast = xyz.real(i, 0);
    const double px_slow = xyz.real(i, 1);
    const double z = xyz.real(i, 2);
    const auto position = p.px_to_mm(px_fast, px_slow);

    // The scattering vector the observation implies, of the same length as the
    // incident beam because the scattering is elastic.
    const Vec3 lab = p.lab_coord_mm(position.first, position.second);
    const double length = lab.norm();
    if (!(length > 0.0))
      continue;
    const Vec3 s0 = e.beam.s0();
    const Vec3 s1 = lab * (s0.norm() / length);
    for (std::size_t k = 0; k < 3; ++k)
      s1_column.reals[i * 3 + k] = s1[k];

    // And the reciprocal lattice point it came from, rotated back into the
    // crystal's frame at the start of the scan.
    const Vec3 rlp = reciprocal_lattice_point(e, panel, px_fast, px_slow, z);
    for (std::size_t k = 0; k < 3; ++k)
      rlp_column.reals[i * 3 + k] = rlp[k];

    // Entering or exiting the Ewald sphere. Part of a reflection's identity,
    // not a detail: the same Miller index can be recorded both ways in one
    // scan, and a join on the index alone would merge them.
    //
    // The sign is GREATER than zero, the opposite of the test as usually
    // written, because s0 here points from the source towards the sample and
    // dxtbx's beam direction points the other way -- the same convention
    // difference that once cost 2.1 inverse Angstroms of residual. Determined
    // against DIALS' own flags rather than reasoned about: 13760 of 13766
    // agreed, the rest having a triple product within rounding of zero.
    entering.ints[i] = s1.dot(e.goniometer.lab_axis().cross(s0)) > 0.0 ? 1 : 0;
    imageset.ints[i] = static_cast<std::int64_t>(id);
  }
}

std::vector<std::size_t> update_predictions(const ExperimentList &experiments,
                                            Table &reflections) {
  std::vector<std::size_t> unpredicted;
  if (!reflections.has("miller_index"))
    return unpredicted;
  const Column &miller = reflections.at("miller_index");
  const Column &xyz = reflections.at("xyzobs.px.value");
  const bool has_id = reflections.has("id");
  const bool has_panel = reflections.has("panel");

  Column &cal = reflections.real_column("xyzcal.px", "vec3<double>", 3);
  Column &cal_mm = reflections.real_column("xyzcal.mm", "vec3<double>", 3);
  for (std::size_t i = 0; i < reflections.nrows; ++i) {
    const std::int32_t h = static_cast<std::int32_t>(miller.integer(i, 0));
    const std::int32_t k = static_cast<std::int32_t>(miller.integer(i, 1));
    const std::int32_t l = static_cast<std::int32_t>(miller.integer(i, 2));
    if (!h && !k && !l)
      continue;
    const std::size_t id =
        has_id ? static_cast<std::size_t>(
                     std::max<std::int64_t>(0, reflections.at("id").integer(i)))
               : 0;
    if (id >= experiments.size())
      continue;
    const std::size_t panel =
        has_panel ? static_cast<std::size_t>(reflections.at("panel").integer(i))
                  : 0;
    const Residual r =
        centroid_residual(experiments[id], panel, h, k, l, xyz.real(i, 0),
                          xyz.real(i, 1), xyz.real(i, 2));
    if (!r.valid) {
      unpredicted.push_back(i);
      continue;
    }
    cal.reals[i * 3 + 0] = xyz.real(i, 0) - r.dx;
    cal.reals[i * 3 + 1] = xyz.real(i, 1) - r.dy;
    cal.reals[i * 3 + 2] = xyz.real(i, 2) - r.dz;
    // The same prediction in the units DIALS refines in.
    const Panel &p = experiments[id].detector[panel];
    const auto mm = p.px_to_mm(cal.reals[i * 3 + 0], cal.reals[i * 3 + 1]);
    cal_mm.reals[i * 3 + 0] = mm.first;
    cal_mm.reals[i * 3 + 1] = mm.second;
    cal_mm.reals[i * 3 + 2] =
        experiments[id].scan.phi_from_z(cal.reals[i * 3 + 2]);
  }
  return unpredicted;
}

TwoPassRefinement refine_in_two_passes(ExperimentList &experiments,
                                       const Table &reflections,
                                       RefineOptions options,
                                       std::size_t scan_points,
                                       bool hold_detector) {
  return refine_in_two_passes(
      experiments, reflections, options,
      std::vector<std::size_t>(experiments.size(), scan_points), hold_detector);
}

TwoPassRefinement
refine_in_two_passes(ExperimentList &experiments, const Table &reflections,
                     RefineOptions options,
                     const std::vector<std::size_t> &scan_points_of,
                     bool hold_detector) {
  TwoPassRefinement out;
  options.scan_points = 1;
  options.scan_points_of.clear();
  out.static_pass = refine(experiments, reflections, options);
  const bool any_varying =
      std::any_of(scan_points_of.begin(), scan_points_of.end(),
                  [](std::size_t p) { return p > 1; });
  if (any_varying && out.static_pass.n_used > 0) {
    options.scan_points = 1;
    options.scan_points_of = scan_points_of;
    // The detector is held where the static pass put it.
    //
    // A scan-varying crystal and a refinable detector distance are
    // degenerate: the cell scales with the distance, and a crystal free at
    // every control point can pay for a smaller residual by moving the
    // detector. Measured on 1800 images of insulin, eighteen control points:
    // the distance drifts 0.27 mm and the cell volume falls 0.59 per cent,
    // for five thousandths of a pixel. Holding the detector keeps the volume
    // within 0.04 per cent of what DIALS reports and costs 0.005 px.
    //
    // There is nothing scan-varying about a detector in any case. It does
    // not move during a sweep, so letting it move while the crystal is free
    // only gives crystal drift somewhere else to go.
    if (hold_detector && options.detector) {
      options.detector = false;
      out.detector_held = true;
    }
    // The static pass's outliers stay out: the scan-varying pass starts from
    // the static answer on the static pass's reflections, and only its own
    // rejection adds to them.
    options.exclude_rows = out.static_pass.rows_rejected;
    std::sort(options.exclude_rows.begin(), options.exclude_rows.end());
    out.varying_pass = refine(experiments, reflections, options);
    for (std::size_t row : options.exclude_rows)
      out.varying_pass.rows_rejected.push_back(row);
    out.varying_pass.n_rejected += options.exclude_rows.size();
    out.varied = true;
  }
  return out;
}

} // namespace mxi

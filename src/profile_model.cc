#include "profile_model.hh"

#include "parallel.hh"

#include <algorithm>
#include <cinttypes>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <map>
#include <memory>
#include <mutex>
#include <string>
#include <vector>

namespace mxi {

bool spot_angular_variance(const Experiment &e, const Shoebox &box,
                           const Vec3 &s1, double *variance) {
  if (box.panel < 0 ||
      static_cast<std::size_t>(box.panel) >= e.detector.size()) {
    return false;
  }
  const Panel &p = e.detector[static_cast<std::size_t>(box.panel)];
  const double length = s1.norm();
  if (!(length > 0.0))
    return false;
  const Vec3 direction = s1 / length;

  double weight = 0.0;
  double weighted = 0.0;
  for (std::int32_t z = 0; z < box.nz(); ++z) {
    for (std::int32_t y = 0; y < box.ny(); ++y) {
      for (std::int32_t x = 0; x < box.nx(); ++x) {
        const std::size_t at = box.at(x, y, z);
        // Any pixel the spot finder marked, not only the foreground, less the
        // shoebox's background, as Kabsch section 3.1 step (v) says. DIALS does
        // not subtract it, and carries a note saying so -- but its spot finder,
        // and mxi_find by default, write a background of zero, so there it is
        // the same; under mxi_find --subtract-background the background is the
        // threshold's local mean, and the width is the spot's, not the spot's
        // and its background's.
        if ((box.mask[at] & shoebox_mask::kValid) == 0)
          continue;
        const double count = static_cast<double>(box.data[at]) -
                             static_cast<double>(box.background[at]);
        if (!(count > 0.0))
          continue;

        // The direction of the ray that would have landed in the middle of
        // this pixel, through the SAME px-to-mm mapping the s1 it is compared
        // against was built with, parallax and all. Mixing the two conventions
        // displaces every pixel radially by about half a pixel, which showed
        // up as a systematic 0.44 sigma offset in eps2 and nowhere else.
        const auto mm = p.px_to_mm(static_cast<double>(box.bbox[0] + x) + 0.5,
                                   static_cast<double>(box.bbox[2] + y) + 0.5);
        const Vec3 lab = p.lab_coord_mm(mm.first, mm.second);
        const double n = lab.norm();
        if (!(n > 0.0))
          continue;

        double cosine = (lab / n).dot(direction);
        cosine = std::fmax(-1.0, std::fmin(1.0, cosine));
        const double angle = std::acos(cosine);
        weight += count;
        weighted += count * angle * angle;
      }
    }
  }
  // One count has no spread, and the sample variance of a single observation
  // is not zero, it is undefined.
  if (!(weight > 1.0))
    return false;
  *variance = weighted / (weight - 1.0);
  return true;
}

double compute_zeta(const Experiment &e, const Vec3 &s1) {
  const Vec3 axis = e.goniometer.lab_axis();
  const Vec3 e1 = s1.cross(e.beam.s0());
  const double length = e1.norm();
  if (!(length > 0.0))
    return 0.0;
  return axis.dot(e1 / length);
}

double recorded_fraction(double delta, double zeta, double sigma,
                         double oscillation) {
  const double spread = sigma / std::fabs(zeta);
  if (!(spread > 0.0) || !(oscillation > 0.0))
    return 0.0;
  const double scale = std::sqrt(2.0) * spread;
  const double upper = std::erf((delta + 0.5 * oscillation) / scale);
  const double lower = std::erf((delta - 0.5 * oscillation) / scale);
  // A density in delta: it integrates to one over delta, which is what makes
  // the product of these a likelihood rather than a product of fractions.
  return (upper - lower) / (2.0 * oscillation);
}

std::vector<RangeSample> range_samples(const Experiment &e, const Shoebox &box,
                                       double phi_calculated, double zeta) {
  std::vector<RangeSample> out;
  const double width = Scan::radians(e.scan.osc_width);
  const std::uint8_t wanted = shoebox_mask::kValid | shoebox_mask::kForeground;
  for (std::int32_t z = 0; z < box.nz(); ++z) {
    // An image counts if it holds any pixel the spot finder marked as valid
    // foreground, whatever its value. Requiring positive counts as well is a
    // different criterion; on these tables it selects the same images, but it
    // is not what DIALS asks.
    bool marked = false;
    double counts = 0.0;
    for (std::int32_t y = 0; y < box.ny(); ++y) {
      for (std::int32_t x = 0; x < box.nx(); ++x) {
        const std::size_t at = box.at(x, y, z);
        if (box.mask[at] == wanted) {
          marked = true;
          counts += std::fmax(static_cast<double>(box.data[at]) -
                                  static_cast<double>(box.background[at]),
                              0.0);
        }
      }
    }
    if (!marked)
      continue;
    // The centre of this image, in radians.
    const double image = static_cast<double>(box.bbox[4] + z) + 0.5;
    const double centre =
        Scan::radians(e.scan.osc_start) +
        (image - static_cast<double>(e.scan.z_offset)) * width;
    out.push_back({phi_calculated - centre, zeta, counts});
  }
  return out;
}

double reflecting_range(const std::vector<RangeSample> &samples,
                        double oscillation, double min_zeta, bool weighted) {
  std::vector<RangeSample> used;
  for (const RangeSample &s : samples) {
    if (std::fabs(s.zeta) >= min_zeta)
      used.push_back(s);
  }
  if (used.size() < 2)
    return 0.0;

  // Each evaluation sums over every sample -- some million of insulin's, an
  // erf and a log each -- some fifty times in the search: 0.69 s on one
  // thread of an M4 Max, the most of the profile model (Graeme, 14
  // November). In the fixed blocks of for_each_block, each block's sum then
  // the blocks' in order: the same on any number of threads, and differing
  // from the one thread's sum it replaced in the last bits only.
  std::vector<double> partial(kParallelBlocks);
  const auto negative_log_likelihood = [&](double sigma) {
    for_each_block(kParallelBlocks, [&](std::size_t block) {
      double total = 0.0;
      const std::size_t a = block_begin(used.size(), kParallelBlocks, block);
      const std::size_t b =
          block_begin(used.size(), kParallelBlocks, block + 1);
      for (std::size_t i = a; i < b; ++i) {
        const RangeSample &s = used[i];
        const double r = recorded_fraction(s.delta, s.zeta, sigma, oscillation);
        // A sample the model says is impossible would take the whole sum to
        // infinity; floored so that one such sample cannot decide the answer
        // on its own.
        total -= (weighted ? s.counts : 1.0) * std::log(std::fmax(r, 1e-300));
      }
      partial[block] = total;
    });
    double total = 0.0;
    for (const double t : partial)
      total += t;
    return total;
  };

  // Golden section on a one-dimensional problem, which needs no derivative and
  // cannot overshoot. Bracketed from a hundredth of a degree to two degrees:
  // outside that range the answer is not a mosaicity.
  double low = Scan::radians(0.001);
  double high = Scan::radians(2.0);
  const double phi = 0.5 * (std::sqrt(5.0) - 1.0);
  double b = high - phi * (high - low);
  double c = low + phi * (high - low);
  double fb = negative_log_likelihood(b);
  double fc = negative_log_likelihood(c);
  for (std::int32_t i = 0; i < 200 && (high - low) > 1e-12; ++i) {
    if (fb < fc) {
      high = c;
      c = b;
      fc = fb;
      b = high - phi * (high - low);
      fb = negative_log_likelihood(b);
    } else {
      low = b;
      b = c;
      fb = fc;
      c = low + phi * (high - low);
      fc = negative_log_likelihood(c);
    }
  }
  return Scan::degrees(0.5 * (low + high));
}

KabschFrame kabsch_frame(const Experiment &e, const Vec3 &s1) {
  KabschFrame out;
  const Vec3 s0 = e.beam.s0();
  const Vec3 cross = s1.cross(s0);
  const double length = cross.norm();
  if (!(length > 0.0) || !(s1.norm() > 0.0))
    return out;
  out.e1 = cross / length;
  const Vec3 second = s1.cross(out.e1);
  const double second_length = second.norm();
  if (!(second_length > 0.0))
    return out;
  out.e2 = second / second_length;
  const Vec3 third = s1 + s0;
  const double third_length = third.norm();
  if (!(third_length > 0.0))
    return out;
  out.e3 = third / third_length;
  out.s1 = s1;
  out.zeta = e.goniometer.lab_axis().dot(out.e1);
  out.e3_zeta = out.zeta;
  if (e.rotation_width.active()) {
    const double d = 1.0 / (s1 - s0).norm();
    out.e3_zeta = out.zeta * e.rotation_width.sigma_ref /
                  e.rotation_width.sigma_eff(d, out.zeta);
  }
  out.valid = true;
  return out;
}

Epsilon epsilon_of(const Experiment &e, const KabschFrame &frame,
                   const Panel &p, double px_fast, double px_slow,
                   double phi_image, double phi_calculated) {
  (void)e;
  if (!frame.valid)
    return Epsilon{};
  const auto mm = p.px_to_mm(px_fast, px_slow);
  return epsilon_at_mm(frame, p, mm.first, mm.second, phi_image,
                       phi_calculated);
}

Epsilon epsilon_at_mm(const KabschFrame &frame, const Panel &p, double mm_fast,
                      double mm_slow, double phi_image, double phi_calculated) {
  Epsilon out;
  if (!frame.valid)
    return out;
  const double length = frame.s1.norm();
  const Vec3 lab = p.lab_coord_mm(mm_fast, mm_slow);
  const double lab_length = lab.norm();
  if (!(lab_length > 0.0))
    return out;
  // The diffracted beam that would have gone through this pixel, of the same
  // length as the reflection's own: the scattering is elastic.
  const Vec3 s_prime = lab * (length / lab_length);
  const Vec3 difference = s_prime - frame.s1;
  // Divided by |s1| to turn a distance in reciprocal space into an angle, and
  // reported in degrees, as Kabsch writes it.
  out.e1 = Scan::degrees(frame.e1.dot(difference) / length);
  out.e2 = Scan::degrees(frame.e2.dot(difference) / length);
  out.e3 = Scan::degrees(frame.e3_zeta * (phi_image - phi_calculated));
  return out;
}

const std::vector<std::pair<double, double>> &pixel_mm_table(const Panel &p) {
  // Each thread remembers the last panel it asked for and its table: the key
  // made and the lock taken only when a thread first meets a panel. Taken on
  // every call, as first written, 16 threads building boxes queued on the lock
  // -- ferritin's opening 10.3 s to 17.0 (Graeme).
  thread_local const Panel *last_panel = nullptr;
  thread_local const std::vector<std::pair<double, double>> *last_table =
      nullptr;
  if (last_panel == &p && last_table != nullptr)
    return *last_table;
  static std::mutex lock;
  static std::map<std::string,
                  std::unique_ptr<std::vector<std::pair<double, double>>>>
      tables;
  // The geometry px_to_mm depends on, exactly (hexadecimal floats).
  char key[512];
  std::snprintf(key, sizeof key,
                "%a %a %a|%a %a %a|%a %a %a|%a %a|%" PRId64 " %" PRId64
                "|%d %a %a",
                p.origin.x, p.origin.y, p.origin.z, p.fast.x, p.fast.y,
                p.fast.z, p.slow.x, p.slow.y, p.slow.z, p.pixel_size[0],
                p.pixel_size[1], static_cast<std::int64_t>(p.image_size[0]),
                static_cast<std::int64_t>(p.image_size[1]), p.parallax ? 1 : 0,
                p.mu, p.thickness);
  const std::lock_guard<std::mutex> held(lock);
  auto &slot = tables[key];
  if (!slot) {
    const auto w =
        static_cast<std::size_t>(std::max<std::int64_t>(p.image_size[0], 0));
    const auto h =
        static_cast<std::size_t>(std::max<std::int64_t>(p.image_size[1], 0));
    auto table =
        std::make_unique<std::vector<std::pair<double, double>>>(w * h);
    for_each_index(h, [&](std::size_t y) {
      for (std::size_t x = 0; x < w; ++x)
        (*table)[y * w + x] = p.px_to_mm(static_cast<double>(x) + 0.5,
                                         static_cast<double>(y) + 0.5);
    });
    slot = std::move(table);
  }
  last_panel = &p;
  last_table = slot.get();
  return *slot;
}

Capture capture_fractions(const Experiment &e,
                          const std::vector<Shoebox> &boxes,
                          const std::vector<Vec3> &s1,
                          const std::vector<double> &phi_calculated,
                          double sigma_d, double sigma_m) {
  Capture out;
  double inside[4] = {0.0, 0.0, 0.0, 0.0};
  double in_detector[4] = {0.0, 0.0, 0.0, 0.0};
  double in_rotation[4] = {0.0, 0.0, 0.0, 0.0};
  double total = 0.0;
  const double width = Scan::radians(e.scan.osc_width);
  const std::size_t n = std::min(boxes.size(), s1.size());

  for (std::size_t i = 0; i < n && i < phi_calculated.size(); ++i) {
    const Shoebox &box = boxes[i];
    if (box.panel < 0 ||
        static_cast<std::size_t>(box.panel) >= e.detector.size()) {
      continue;
    }
    const Panel &p = e.detector[static_cast<std::size_t>(box.panel)];
    const KabschFrame frame = kabsch_frame(e, s1[i]);
    if (!frame.valid)
      continue;
    ++out.n_spots;

    for (std::int32_t z = 0; z < box.nz(); ++z) {
      const double image = static_cast<double>(box.bbox[4] + z) + 0.5;
      const double phi = Scan::radians(e.scan.osc_start) +
                         (image - static_cast<double>(e.scan.z_offset)) * width;
      for (std::int32_t y = 0; y < box.ny(); ++y) {
        for (std::int32_t x = 0; x < box.nx(); ++x) {
          const std::size_t at = box.at(x, y, z);
          if ((box.mask[at] & shoebox_mask::kValid) == 0)
            continue;
          const double count = static_cast<double>(box.data[at]) -
                               static_cast<double>(box.background[at]);
          if (!(count > 0.0))
            continue;
          const Epsilon eps = epsilon_of(
              e, frame, p, static_cast<double>(box.bbox[0] + x) + 0.5,
              static_cast<double>(box.bbox[2] + y) + 0.5, phi,
              phi_calculated[i]);
          total += count;
          for (std::int32_t k = 0; k < 4; ++k) {
            const double limit = static_cast<double>(k + 1);
            const bool on_detector = std::fabs(eps.e1) <= limit * sigma_d &&
                                     std::fabs(eps.e2) <= limit * sigma_d;
            const bool in_rotation_range = std::fabs(eps.e3) <= limit * sigma_m;
            if (on_detector)
              in_detector[k] += count;
            if (in_rotation_range)
              in_rotation[k] += count;
            if (on_detector && in_rotation_range)
              inside[k] += count;
          }
        }
      }
    }
  }
  out.counts = total;
  if (total > 0.0) {
    for (std::int32_t k = 0; k < 4; ++k) {
      out.fraction[k] = inside[k] / total;
      out.detector[k] = in_detector[k] / total;
      out.rotation[k] = in_rotation[k] / total;
    }
  }
  return out;
}

double beam_divergence(const Experiment &e, const std::vector<Shoebox> &boxes,
                       const std::vector<Vec3> &s1, std::size_t *n_used) {
  double total = 0.0;
  std::size_t used = 0;
  const std::size_t n = std::min(boxes.size(), s1.size());
  for (std::size_t i = 0; i < n; ++i) {
    double variance = 0.0;
    if (!spot_angular_variance(e, boxes[i], s1[i], &variance))
      continue;
    total += variance;
    ++used;
  }
  if (n_used != nullptr)
    *n_used = used;
  if (used == 0)
    return 0.0;
  return Scan::degrees(std::sqrt(total / static_cast<double>(used)));
}

namespace {

// Golden section of f over [low, high]; no derivative, no overshoot. To a
// millionth of the bracket -- widths to far better than they are known; a
// fixed 1e-12 radians took a hundred evaluations a search, and the joint
// fit's hundreds of searches over a million samples minutes (Graeme's run 3,
// 29 November: a long pause).
template <typename F> double golden_minimum(F f, double low, double high) {
  const double tolerance = 1e-6 * (high - low);
  const double phi = 0.5 * (std::sqrt(5.0) - 1.0);
  double b = high - phi * (high - low), c = low + phi * (high - low);
  double fb = f(b), fc = f(c);
  for (std::int32_t i = 0; i < 100 && (high - low) > tolerance; ++i) {
    if (fb < fc) {
      high = c;
      c = b;
      fc = fb;
      b = high - phi * (high - low);
      fb = f(b);
    } else {
      low = b;
      b = c;
      fb = fc;
      c = low + phi * (high - low);
      fc = f(c);
    }
  }
  return 0.5 * (low + high);
}

// One sample's negative log-likelihood, its width in phi
// sqrt((sigma_c / |zeta|)^2 + w0^2), as the sigma recorded_fraction takes:
// |zeta| times that width.
double sample_nll(const RangeSample &s, double sigma_c, double w0,
                  double oscillation, bool weighted) {
  const double z = std::fabs(s.zeta);
  const double sigma = std::sqrt(sigma_c * sigma_c + z * z * w0 * w0);
  const double r = recorded_fraction(s.delta, s.zeta, sigma, oscillation);
  return -(weighted ? s.counts : 1.0) * std::log(std::fmax(r, 1e-300));
}

// The sum of term(k) over k in [0, n), in the fixed blocks of for_each_block:
// the same on any number of threads.
template <typename F> double block_sum(std::size_t n, F term) {
  std::vector<double> partial(kParallelBlocks);
  for_each_block(kParallelBlocks, [&](std::size_t block) {
    double sum = 0.0;
    const std::size_t a = block_begin(n, kParallelBlocks, block);
    const std::size_t e = block_begin(n, kParallelBlocks, block + 1);
    for (std::size_t k = a; k < e; ++k)
      sum += term(k);
    partial[block] = sum;
  });
  double sum = 0.0;
  for (const double p : partial)
    sum += p;
  return sum;
}

} // namespace

JointWidthFit fit_joint_width(const std::vector<RangeSample> &samples,
                              const std::vector<std::size_t> &bin,
                              std::size_t bins, double oscillation,
                              bool weighted) {
  JointWidthFit out;
  std::vector<std::vector<std::size_t>> members(bins);
  for (std::size_t k = 0; k < samples.size(); ++k)
    if (bin[k] < bins)
      members[bin[k]].push_back(k);
  out.sigma_c.assign(bins, 0.0);
  for (std::size_t b = 0; b < bins; ++b) {
    std::vector<RangeSample> part;
    for (std::size_t k : members[b])
      part.push_back(samples[k]);
    out.sigma_c[b] = reflecting_range(part, oscillation, 0.0, weighted);
  }
  const auto total = [&](const std::vector<double> &sc, double w0) {
    return block_sum(samples.size(), [&](std::size_t k) {
      return bin[k] < bins
                 ? sample_nll(samples[k], sc[bin[k]], w0, oscillation, weighted)
                 : 0.0;
    });
  };
  out.nll_without = total(out.sigma_c, 0.0);
  const double ceiling = Scan::radians(2.0);
  double previous = out.nll_without;
  for (out.rounds = 1; out.rounds <= 30; ++out.rounds) {
    out.w0 = golden_minimum([&](double w) { return total(out.sigma_c, w); },
                            0.0, ceiling);
    // Each bin's crystal width is independent of the others given w0: one
    // bin to a block, the same answer on any number of threads.
    for_each_block(bins, [&](std::size_t b) {
      out.sigma_c[b] = golden_minimum(
          [&](double sc) {
            double sum = 0.0;
            for (std::size_t k : members[b])
              sum += sample_nll(samples[k], sc, out.w0, oscillation, weighted);
            return sum;
          },
          Scan::radians(0.0005), ceiling);
    });
    const double now = total(out.sigma_c, out.w0);
    out.nll_with = now;
    if (std::fabs(previous - now) <= 1e-9 * std::fabs(now))
      break;
    previous = now;
  }
  return out;
}

double fit_width_factor(const std::vector<RangeSample> &samples,
                        const std::vector<double> &sigma_c, double w0,
                        double oscillation, bool weighted) {
  return golden_minimum(
      [&](double f) {
        return block_sum(samples.size(), [&](std::size_t k) {
          return sample_nll(samples[k], f * sigma_c[k], w0, oscillation,
                            weighted);
        });
      },
      0.1, 5.0);
}

bool fit_rotation_width(const std::vector<RangeSample> &samples,
                        const std::vector<double> &sample_d,
                        double osc_width_deg, double sigma_ref_deg,
                        RotationWidth *out, std::size_t bins) {
  if (bins < 2 || samples.size() != sample_d.size() ||
      samples.size() < bins * 50 || !(sigma_ref_deg > 0.0))
    return false;
  std::vector<std::size_t> order(samples.size());
  for (std::size_t k = 0; k < order.size(); ++k)
    order[k] = k;
  std::stable_sort(
      order.begin(), order.end(),
      [&](std::size_t a, std::size_t b) { return sample_d[a] < sample_d[b]; });
  std::vector<std::size_t> bin(samples.size());
  for (std::size_t r = 0; r < order.size(); ++r)
    bin[order[r]] = r * bins / order.size();
  const JointWidthFit fit =
      fit_joint_width(samples, bin, bins, Scan::radians(osc_width_deg), true);
  RotationWidth width;
  for (std::size_t b = 0; b < bins; ++b) {
    const std::size_t lo = order.size() * b / bins,
                      hi = order.size() * (b + 1) / bins;
    width.d.push_back(sample_d[order[lo + (hi - lo) / 2]]);
    width.sigma_c.push_back(Scan::degrees(fit.sigma_c[b]));
  }
  width.w0 = Scan::degrees(fit.w0);
  width.sigma_ref = sigma_ref_deg;
  *out = width;
  return true;
}

bool box_profile(const Experiment &e, const Shoebox &box, double phi_c,
                 double zeta, BoxProfile *out) {
  BoxProfile p;
  p.zeta = zeta;
  const double width = Scan::radians(e.scan.osc_width);
  bool any = false;
  for (std::int32_t z = 0; z < box.nz(); ++z) {
    double counts = 0.0;
    for (std::int32_t y = 0; y < box.ny(); ++y) {
      for (std::int32_t x = 0; x < box.nx(); ++x) {
        const std::size_t at = box.at(x, y, z);
        if ((box.mask[at] & shoebox_mask::kForeground) == 0)
          continue;
        if ((box.mask[at] & shoebox_mask::kValid) == 0)
          return false;
        any = true;
        counts += static_cast<double>(box.data[at]) -
                  static_cast<double>(box.background[at]);
      }
    }
    const double image = static_cast<double>(box.bbox[4] + z) + 0.5;
    const double centre =
        Scan::radians(e.scan.osc_start) +
        (image - static_cast<double>(e.scan.z_offset)) * width;
    p.lo.push_back(centre - 0.5 * width - phi_c);
    p.hi.push_back(centre + 0.5 * width - phi_c);
    p.counts.push_back(counts);
    p.total += counts;
  }
  if (!any || !(p.total > 0.0))
    return false;
  *out = p;
  return true;
}

namespace {
double gaussian_cdf(double x) { return 0.5 * std::erfc(-x / std::sqrt(2.0)); }
} // namespace

double box_profile_nll(const BoxProfile &p, double width) {
  if (!(width > 0.0) || p.lo.empty())
    return 0.0;
  const double box =
      gaussian_cdf(p.hi.back() / width) - gaussian_cdf(p.lo.front() / width);
  const double inside = std::fmax(box, 1e-300);
  double sum = 0.0;
  for (std::size_t z = 0; z < p.counts.size(); ++z) {
    const double share =
        gaussian_cdf(p.hi[z] / width) - gaussian_cdf(p.lo[z] / width);
    sum -= p.counts[z] * std::log(std::fmax(share / inside, 1e-5));
  }
  return sum;
}

namespace {
double measured_width(const BoxProfile &p, double sigma_c, double w0) {
  const double z = std::fabs(p.zeta);
  return std::sqrt(sigma_c * sigma_c / (z * z) + w0 * w0);
}
} // namespace

JointWidthFit fit_measured_width(const std::vector<BoxProfile> &profiles,
                                 const std::vector<std::size_t> &bin,
                                 std::size_t bins) {
  JointWidthFit out;
  std::vector<std::vector<std::size_t>> members(bins);
  for (std::size_t k = 0; k < profiles.size(); ++k)
    if (bin[k] < bins)
      members[bin[k]].push_back(k);
  const double floor_width = Scan::radians(0.0005),
               ceiling = Scan::radians(2.0);
  const auto bin_nll = [&](std::size_t b, double sc, double w0) {
    double sum = 0.0;
    for (std::size_t k : members[b])
      sum += box_profile_nll(profiles[k], measured_width(profiles[k], sc, w0));
    return sum;
  };
  const auto fit_bins = [&](double w0) {
    for_each_block(bins, [&](std::size_t b) {
      out.sigma_c[b] = golden_minimum(
          [&](double sc) { return bin_nll(b, sc, w0); }, floor_width, ceiling);
    });
  };
  const auto total = [&](double w0) {
    return block_sum(profiles.size(), [&](std::size_t k) {
      return bin[k] < bins
                 ? box_profile_nll(
                       profiles[k],
                       measured_width(profiles[k], out.sigma_c[bin[k]], w0))
                 : 0.0;
    });
  };
  out.sigma_c.assign(bins, 0.0);
  fit_bins(0.0);
  out.nll_without = total(0.0);
  double previous = out.nll_without;
  for (out.rounds = 1; out.rounds <= 30; ++out.rounds) {
    out.w0 = golden_minimum([&](double w) { return total(w); }, 0.0, ceiling);
    fit_bins(out.w0);
    const double now = total(out.w0);
    out.nll_with = now;
    if (std::fabs(previous - now) <= 1e-9 * std::fabs(now))
      break;
    previous = now;
  }
  return out;
}

double fit_measured_factor(const std::vector<BoxProfile> &profiles,
                           const std::vector<double> &sigma_c, double w0) {
  return golden_minimum(
      [&](double f) {
        return block_sum(profiles.size(), [&](std::size_t k) {
          return box_profile_nll(
              profiles[k], measured_width(profiles[k], f * sigma_c[k], w0));
        });
      },
      0.1, 5.0);
}

TailFractions tail_fractions(const std::vector<BoxProfile> &profiles,
                             const std::vector<double> &width) {
  TailFractions out;
  double all = 0.0, truncated = 0.0;
  for (std::size_t k = 0; k < profiles.size(); ++k) {
    const BoxProfile &p = profiles[k];
    const double w = width[k];
    if (!(w > 0.0) || p.lo.empty())
      continue;
    const double box =
        gaussian_cdf(p.hi.back() / w) - gaussian_cdf(p.lo.front() / w);
    if (!(box > 0.0))
      continue;
    truncated += box < 0.99 ? 1.0 : 0.0;
    for (std::size_t z = 0; z < p.counts.size(); ++z) {
      const double centre = std::fabs(0.5 * (p.lo[z] + p.hi[z]));
      const double share =
          (gaussian_cdf(p.hi[z] / w) - gaussian_cdf(p.lo[z] / w)) / box;
      if (centre > 3.0 * w) {
        out.observed3 += p.counts[z];
        out.model3 += share * p.total;
      }
      if (centre > 4.0 * w) {
        out.observed4 += p.counts[z];
        out.model4 += share * p.total;
      }
    }
    all += p.total;
  }
  if (all > 0.0) {
    out.observed3 /= all;
    out.model3 /= all;
    out.observed4 /= all;
    out.model4 /= all;
  }
  out.truncated = profiles.empty() ? 0.0 : truncated / profiles.size();
  return out;
}

} // namespace mxi

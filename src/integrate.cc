#include "integrate.hh"

#include "refl.hh"
#include <chrono>
#include <cstdint>

#include <algorithm>
#include <cmath>
#include <limits>

namespace mxi {

double quantum_efficiency(const Panel &panel, const Vec3 &s1) {
  if (!(panel.mu > 0.0) || !(panel.thickness > 0.0))
    return 1.0;
  const double length = s1.norm();
  if (!(length > 0.0))
    return 1.0;
  const Vec3 normal = panel.fast.cross(panel.slow).normalized();
  const double cosine = std::fabs((s1 / length).dot(normal));
  if (!(cosine > 0.0))
    return 1.0;
  return 1.0 - std::exp(-panel.mu * panel.thickness / cosine);
}

double resolution(const Crystal &crystal, std::int32_t h, std::int32_t k,
                  std::int32_t l) {
  // A rather than A_at: the static cell is what the column holds, even for a
  // scan-varying crystal.
  const Vec3 q =
      crystal.A * Vec3{static_cast<double>(h), static_cast<double>(k),
                       static_cast<double>(l)};
  const double length = q.norm();
  if (!(length > 0.0))
    return 0.0;
  return 1.0 / length;
}

double partiality(const Scan &scan, double phi, double zeta, double sigma_m,
                  std::int32_t z_first, std::int32_t z_last) {
  const double spread = Scan::radians(sigma_m) / std::fabs(zeta);
  if (!(spread > 0.0))
    return 1.0;
  const double a = scan.phi_from_z(static_cast<double>(z_first));
  const double b = scan.phi_from_z(static_cast<double>(z_last));
  const double lo = std::fmin(a, b);
  const double hi = std::fmax(a, b);
  const double scale = std::sqrt(2.0) * spread;
  const double fraction =
      0.5 * (std::erf((hi - phi) / scale) - std::erf((lo - phi) / scale));
  return std::fmax(0.0, std::fmin(1.0, fraction));
}

double lorentz_polarization(const Beam &beam, const Goniometer &goniometer,
                            const Vec3 &s1) {
  const Vec3 s0 = beam.s0();
  const double s1_length = s1.norm();
  const double s0_length = s0.norm();
  if (!(s1_length > 0.0) || !(s0_length > 0.0))
    return 0.0;
  const Vec3 m2 = goniometer.lab_axis();

  const double lorentz =
      std::fabs(s1.dot(m2.cross(s0))) / (s1_length * s0_length);

  const Vec3 u = s1 / s1_length;
  const double p = beam.polarization_fraction;
  const double to_normal = u.dot(beam.polarization_normal);
  const double to_beam = u.dot(s0 / s0_length);
  const double polarization = (1.0 - p) +
                              (2.0 * p - 1.0) * to_normal * to_normal +
                              p * to_beam * to_beam;
  if (!(polarization > 0.0))
    return 0.0;
  return lorentz / polarization;
}

std::int64_t summation_flags(const IntegratedReflection &r) {
  std::int64_t f = 0;
  if (r.n_foreground_bad > 0) {
    f |= flag::kForegroundIncludesBadPixels | flag::kFailedDuringSummation;
  } else if (r.valid) {
    f |= flag::kIntegratedSum;
  }
  if (r.n_background_bad > 0)
    f |= flag::kBackgroundIncludesBadPixels;
  if (r.n_overloaded > 0)
    f |= flag::kOverloaded;
  if (r.n_background_overlapped > 0)
    f |= flag::kOverlappedBg;
  if (r.n_foreground_overlapped > 0)
    f |= flag::kOverlappedFg;
  return f;
}

IntegratedReflection integrate_shoebox(Shoebox *box,
                                       const IntegrateOptions &options) {
  IntegratedReflection out;
  if (box == nullptr || box->data.size() != box->size())
    return out;
  if (box->mask.size() != box->size())
    return out;

  // One pass over the box: its pixels classified, the background's values
  // kept for the fit, and the valid foreground's pixels kept -- position and
  // count, in the box's own order -- for the centroids after, which had each
  // gone over the whole box again checking its mask: seven passes, two thirds
  // of background and summation on ferritin (183 of 282 thread-seconds). The
  // same pixels in the same order, so the same sums. Buffers a thread's own,
  // not made and freed a box.
  struct Foreground {
    std::int32_t x, y, z;
    double count;
  };
  thread_local std::vector<double> background_values;
  // The background as a histogram of its counts, where they are the small
  // integers a photon counter gives: the fit and the dispersion over the
  // distinct values, not every pixel (glm_background_counted). A count that is
  // not one -- negative, fractional, or from kDense up -- sends the box down
  // the pixel-by-pixel path instead.
  constexpr std::size_t kDense = 4096;
  thread_local std::vector<std::uint32_t> histogram(kDense, 0);
  std::size_t histogram_top = 0, n_background_pixels = 0;
  bool by_pixel = false;
  thread_local std::vector<Foreground> foreground;
  background_values.clear();
  foreground.clear();
  double foreground_sum = 0.0;
  std::size_t n_foreground = 0;
  std::size_t n_valid = 0;
  const std::int32_t nx = box->nx(), ny = box->ny();
  std::int32_t px = 0, py = 0, pz = 0; // the pixel i is, kept in step
  for (std::size_t i = 0; i < box->size();
       ++i, (++px == nx ? (px = 0, (++py == ny ? (py = 0, ++pz) : 0)) : 0)) {
    const std::uint8_t m = box->mask[i];
    if ((m & shoebox_mask::kValid) == 0) {
      // Counted before it is skipped: a bad pixel keeps its region bit, so
      // this is where it is known which region lost a measurement.
      if (m & shoebox_mask::kForeground)
        ++out.n_foreground_bad;
      else if (m & shoebox_mask::kBackground)
        ++out.n_background_bad;
      if (m & shoebox_mask::kOverloaded) {
        ++out.n_overloaded;
        if (m & shoebox_mask::kForeground)
          ++out.n_foreground_overloaded;
      }
      continue;
    }
    ++n_valid;
    if (m & shoebox_mask::kForeground) {
      foreground_sum += static_cast<double>(box->data[i]);
      foreground.push_back({px, py, pz, static_cast<double>(box->data[i])});
      ++n_foreground;
      if (m & shoebox_mask::kOverlapped)
        ++out.n_foreground_overlapped;
    } else if (m & shoebox_mask::kBackground) {
      // A neighbour's foreground is no part of this background.
      if (m & shoebox_mask::kOverlapped)
        ++out.n_background_overlapped;
      else {
        ++n_background_pixels;
        const float v = box->data[i];
        const auto k = static_cast<std::size_t>(v);
        if (!by_pixel && v >= 0.0f && v < static_cast<float>(kDense) &&
            static_cast<float>(k) == v) {
          ++histogram[k];
          histogram_top = std::max(histogram_top, k);
        } else {
          by_pixel = true;
        }
      }
    }
  }
  // Each value once, with how many pixels hold it; the histogram cleared for
  // the thread's next box.
  thread_local std::vector<std::pair<double, double>> counted;
  counted.clear();
  if (n_background_pixels > 0) {
    for (std::size_t k = 0; k <= histogram_top; ++k) {
      if (histogram[k] != 0 && !by_pixel)
        counted.emplace_back(static_cast<double>(k),
                             static_cast<double>(histogram[k]));
      histogram[k] = 0;
    }
  }
  if (by_pixel) {
    // As before: every background pixel's value, in the box's order.
    for (std::size_t i = 0; i < box->size(); ++i) {
      const std::uint8_t m = box->mask[i];
      if ((m & shoebox_mask::kValid) == 0 || (m & shoebox_mask::kForeground) ||
          !(m & shoebox_mask::kBackground) || (m & shoebox_mask::kOverlapped))
        continue;
      background_values.push_back(static_cast<double>(box->data[i]));
    }
  }
  out.n_foreground = n_foreground;
  out.n_background = n_background_pixels;
  out.n_valid = n_valid;

  if (n_background_pixels < options.min_background) {
    out.too_few_background = true;
    return out;
  }
  const auto fit_start = std::chrono::steady_clock::now();
  const BackgroundResult background =
      by_pixel ? glm_background(background_values, options.background)
               : glm_background_counted(counted, options.background);
  out.background_seconds = std::chrono::duration<double>(
                               std::chrono::steady_clock::now() - fit_start)
                               .count();
  out.background_iterations = background.iterations;
  if (!background.valid) {
    out.background_failed = true;
    return out;
  }

  // The background's dispersion, over every pixel and trimmed of those beyond
  // five Poisson standard deviations of the robust mean (plus one count, so
  // that at a low mean the band does not cut a Poisson tail): the sample
  // variance over the sample mean of each set.
  {
    const auto dispersion = [](double sum, double sum_sq, double count) {
      if (!(count > 1.0) || !(sum > 0.0))
        return std::numeric_limits<double>::quiet_NaN();
      const double mean = sum / count;
      const double variance = (sum_sq - sum * mean) / (count - 1.0);
      return variance / mean;
    };
    const double band = 5.0 * std::sqrt(std::max(background.mean, 0.0)) + 1.0;
    double s = 0.0, s2 = 0.0, ts = 0.0, ts2 = 0.0;
    std::size_t kept = 0;
    if (by_pixel) {
      for (const double v : background_values) {
        s += v;
        s2 += v * v;
        if (std::abs(v - background.mean) <= band) {
          ts += v;
          ts2 += v * v;
          ++kept;
        }
      }
    } else {
      for (const auto &[v, k] : counted) {
        s += k * v;
        s2 += k * v * v;
        if (std::abs(v - background.mean) <= band) {
          ts += k * v;
          ts2 += k * v * v;
          kept += static_cast<std::size_t>(k);
        }
      }
    }
    out.background_dispersion =
        dispersion(s, s2, static_cast<double>(n_background_pixels));
    out.background_dispersion_trimmed =
        dispersion(ts, ts2, static_cast<double>(kept));
    out.n_background_trimmed = kept;
  }

  const double m = static_cast<double>(n_foreground);
  const double n = static_cast<double>(n_background_pixels);
  out.background_mean = background.mean;
  out.background_sum = background.mean * m;
  // The uncertainty in the background estimate, propagated to the foreground:
  // the (m/n) I_bg term of Leslie equation 11, written as a variance on the
  // summed background so it can be reported on its own.
  out.background_sum_variance = options.gain * (m / n) * out.background_sum;

  // The observed centre of mass, over the foreground only and with the
  // background taken off. Over the whole box instead it is 0.15 to 0.19 pixels
  // away from DIALS', because the rim contributes its own noise with no signal
  // in it.
  //
  // Negative excesses are dropped rather than allowed to pull the centroid
  // about: a background-subtracted pixel below zero is noise, and on a weak
  // reflection there are enough of them to move the answer a long way.
  {
    double weight = 0.0, mf = 0.0, ms = 0.0, mz = 0.0;
    for (const Foreground &f : foreground) {
      const double w = f.count - background.mean;
      if (!(w > 0.0))
        continue;
      weight += w;
      mf += w * (static_cast<double>(box->bbox[0] + f.x) + 0.5);
      ms += w * (static_cast<double>(box->bbox[2] + f.y) + 0.5);
      mz += w * (static_cast<double>(box->bbox[4] + f.z) + 0.5);
    }
    if (weight > 0.0) {
      out.centroid_valid = true;
      out.centroid_fast = mf / weight;
      out.centroid_slow = ms / weight;
      out.centroid_z = mz / weight;
      double sf = 0.0, ss = 0.0, sz = 0.0;
      for (const Foreground &f : foreground) {
        const double w = f.count - background.mean;
        if (!(w > 0.0))
          continue;
        const double df =
            static_cast<double>(box->bbox[0] + f.x) + 0.5 - out.centroid_fast;
        const double ds =
            static_cast<double>(box->bbox[2] + f.y) + 0.5 - out.centroid_slow;
        const double dz =
            static_cast<double>(box->bbox[4] + f.z) + 0.5 - out.centroid_z;
        // The Poisson variance of this pixel's COUNT, not its excess over
        // the background. The centroid is sum(w x) / W with w = c - b, so
        // its variance is sum((x - xbar)^2 var(c)) / W^2, and var(c) is c:
        // the background photons are as noisy as the signal ones. Using w
        // here made the uncertainty of a weak reflection on a background
        // come out far too small, and independent of the background
        // altogether.
        const double count = f.count;
        // And a count is not AT its pixel's centre but somewhere in the
        // pixel, uniformly, which is a variance of 1/12 of a pixel squared
        // on each axis -- and of an image squared along the scan. Without
        // it a spot whose counts share one coordinate, all on a single
        // image say, has every (x - xbar) zero and a variance of nothing,
        // and its pull came out at 1e12.
        constexpr double kQuantisation = 1.0 / 12.0;
        sf += count * (df * df + kQuantisation);
        ss += count * (ds * ds + kQuantisation);
        sz += count * (dz * dz + kQuantisation);
      }
      // The variance of the MEAN: the second moment of the distribution
      // divided by the weight in it, which is the standard quantity and goes
      // to zero as a spot gets stronger.
      //
      // Propagated from the Poisson noise on each count, so it grows with
      // the background and not only with the signal.
      out.centroid_variance_fast = sf / (weight * weight);
      out.centroid_variance_slow = ss / (weight * weight);
      out.centroid_variance_z = sz / (weight * weight);
    }
  }

  // The unclipped centre of mass. Every foreground pixel, with its excess
  // over the background whatever its sign, and the variance propagated from
  // the Poisson noise on each count plus the 1/12 of a pixel that a count's
  // position within its pixel adds. This is the estimator whose uncertainty
  // was checked against spots planted at known positions.
  {
    constexpr double kQuantisation = 1.0 / 12.0;
    double weight = 0.0, mf = 0.0, ms = 0.0, mz = 0.0;
    for (const Foreground &f : foreground) {
      const double w = f.count - background.mean;
      weight += w;
      mf += w * (static_cast<double>(box->bbox[0] + f.x) + 0.5);
      ms += w * (static_cast<double>(box->bbox[2] + f.y) + 0.5);
      mz += w * (static_cast<double>(box->bbox[4] + f.z) + 0.5);
    }
    // A centre exists only for a reflection that was DETECTED. The centre is
    // sum(w x) / W, and a W that is barely positive by noise throws it
    // anywhere: requiring only W > 0 put 117 of 17203 residuals more than
    // fifty pixels from their prediction, the worst at -31025 images, with a
    // median I/sigma of 0.07 among them. The variance was honest about it --
    // 1e21 square pixels -- but a min, a max, a plot or an unweighted mean is
    // wrecked by one such row.
    //
    // So W must stand clear of its own noise, whose variance is the sum of the
    // counts: the same quantity the instability comes from, rather than an
    // intensity cut chosen for the purpose.
    // The valid foreground's counts: foreground_sum, the same pixels added in
    // the same order.
    const double counts = foreground_sum;
    const bool detected =
        weight > 0.0 && counts > 0.0 &&
        weight >= options.least_centroid_significance * std::sqrt(counts);
    if (detected) {
      out.unbiased_fast = mf / weight;
      out.unbiased_slow = ms / weight;
      out.unbiased_z = mz / weight;
      double vf = 0.0, vs = 0.0, vz = 0.0;
      for (const Foreground &f : foreground) {
        const double count = f.count;
        const double df =
            static_cast<double>(box->bbox[0] + f.x) + 0.5 - out.unbiased_fast;
        const double ds =
            static_cast<double>(box->bbox[2] + f.y) + 0.5 - out.unbiased_slow;
        const double dz =
            static_cast<double>(box->bbox[4] + f.z) + 0.5 - out.unbiased_z;
        vf += count * (df * df + kQuantisation);
        vs += count * (ds * ds + kQuantisation);
        vz += count * (dz * dz + kQuantisation);
      }
      out.unbiased_variance_fast = vf / (weight * weight);
      out.unbiased_variance_slow = vs / (weight * weight);
      out.unbiased_variance_z = vz / (weight * weight);
      // And inside its own box. With every weight positive a centre of mass
      // cannot leave the region it was taken over; with signed weights it
      // can, and one that has is describing the noise and not the spot.
      const bool inside = out.unbiased_fast >= box->bbox[0] &&
                          out.unbiased_fast <= box->bbox[1] &&
                          out.unbiased_slow >= box->bbox[2] &&
                          out.unbiased_slow <= box->bbox[3] &&
                          out.unbiased_z >= box->bbox[4] &&
                          out.unbiased_z <= box->bbox[5];
      out.unbiased_valid = inside;
    }
  }

  out.intensity = foreground_sum - out.background_sum;
  // Leslie (11): G [ I + I_bg + (m/n) I_bg ], the first two the Poisson
  // variance of the foreground's counts -- their EXPECTED counts, the
  // background and the signal, not those counted. The counted sum makes each
  // reflection's sigma move with its own noise: at a hundredth of a count a
  // pixel, an empty foreground has I = -I_bg and next to no variance, one
  // count I > 0 and a variance of one. Bare background then gave a mean
  // I/sigma of -0.5, and an inverse-variance weighted mean of 210 of them
  // -12.9 sigma -- a merged I/sigma gone negative at a multiplicity of 210.
  // The signal's part taken as max(I, 0), the variance is positive for a
  // negative intensity as before; the weighted mean of 210 is -1.9 sigma, the
  // rest being the max(I, 0), which only a model's intensity can remove.
  out.variance =
      options.gain * (std::max(out.intensity, 0.0) + out.background_sum) +
      out.background_sum_variance;
  out.variance_background =
      options.gain * out.background_sum + out.background_sum_variance;

  // The fitted background, left in the shoebox so a saved one carries what was
  // subtracted from it.
  if (options.fill_background)
    box->background.assign(box->size(), static_cast<float>(background.mean));
  out.valid = true;
  return out;
}

} // namespace mxi

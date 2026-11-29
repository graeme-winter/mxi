// The rotation profile from the indexed spots, censored by spot finding's
// threshold (spot_extent.hh; Graeme, 29 November).

#include "../src/spot_extent.hh"
#include "check.hh"

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <random>
#include <vector>

namespace {

// Spots from a known model, as spot finding would record them: each image's
// brightest pixel Poisson about b + A share, the extent the images around the
// prediction whose peak reaches b + 3 sqrt(b).
std::vector<mxi::SpotRotation> planted_spots(const mxi::RotationProfileModel &m,
                                             double osc, std::size_t count) {
  std::mt19937 rng(23);
  std::uniform_real_distribution<double> u(0.0, 1.0);
  const double b = 0.6, t = b + 3.0 * std::sqrt(b);
  std::vector<mxi::SpotRotation> out;
  while (out.size() < count) {
    mxi::SpotRotation s;
    s.zeta = 0.2 + 0.8 * u(rng);
    s.tan_theta = 0.05 + 0.25 * u(rng);
    const double offset = u(rng) * osc; // the prediction within image 0
    const double a = std::exp(std::log(20.0) + u(rng) * std::log(100.0));
    std::vector<double> peaks;
    for (int z = -80; z <= 80; ++z) {
      const double lo = z * osc - offset;
      std::poisson_distribution<int> counts(
          b + a * m.share(lo, lo + osc, s.zeta, s.tan_theta));
      peaks.push_back(counts(rng));
    }
    const int centre = 80;
    if (peaks[centre] < t)
      continue;
    int z0 = centre, z1 = centre + 1;
    while (z0 > 1 && peaks[z0 - 1] >= t)
      --z0;
    while (z1 < 160 && peaks[z1] >= t)
      ++z1;
    s.z0 = z0;
    s.z1 = z1;
    s.edge_background = b;
    for (int z = z0 - 1; z <= z1; ++z) {
      const double lo = (z - centre) * osc - offset;
      s.lo.push_back(lo);
      s.hi.push_back(lo + osc);
    }
    for (int z = z0; z < z1; ++z) {
      s.peak.push_back(peaks[z]);
      s.background.push_back(b);
      s.excess += peaks[z] - b;
    }
    out.push_back(s);
  }
  return out;
}

double extent_error(const std::vector<mxi::SpotRotation> &spots,
                    const mxi::RotationProfileModel &m, double osc) {
  double sum = 0.0;
  for (const mxi::SpotRotation &s : spots) {
    const mxi::PredictedExtent p = mxi::predict_extent(s, m, osc);
    sum += std::abs(p.z0 - s.z0) + std::abs(p.z1 - s.z1);
  }
  return sum / static_cast<double>(spots.size());
}

} // namespace

TEST(the_rotation_profile_is_recovered_from_censored_spots) {
  const double osc = 0.1;
  mxi::RotationProfileModel truth;
  truth.w0 = 0.08;
  truth.eta = 0.06;
  truth.k = 0.3;
  truth.f = 0.15;
  truth.r = 3.0;
  const std::vector<mxi::SpotRotation> spots = planted_spots(truth, osc, 3000);
  mxi::RotationProfileModel start;
  start.eta = 0.1;
  const mxi::ExtentFit fit = mxi::fit_extent_model(spots, start, {});
  check::close(fit.model.w0, truth.w0, 0.2 * truth.w0, "w0");
  check::close(fit.model.eta, truth.eta, 0.3 * truth.eta, "eta");
  check::close(fit.model.f, truth.f, 0.07, "the tail's share");
  // The single Gaussian of today, eta alone, fitted to the same spots.
  mxi::FreeParameters only_eta;
  only_eta.w0 = only_eta.k = only_eta.tail = false;
  const mxi::ExtentFit single = mxi::fit_extent_model(spots, start, only_eta);
  const double e_fit = extent_error(spots, fit.model, osc);
  const double e_single = extent_error(spots, single.model, osc);
  const double e_truth = extent_error(spots, truth, osc);
  check::is_true(
      e_fit < 0.8 * e_single,
      "the full model predicts the extents better than one Gaussian");
  check::is_true(e_fit < 1.2 * e_truth, "about as well as the truth");
}

TEST(an_early_tail_is_found_early) {
  // Insulin's spots begin before a symmetric model's prediction often and
  // end after it hardly ever: a tail on the early side.
  const double osc = 0.1;
  mxi::RotationProfileModel truth;
  truth.w0 = 0.06;
  truth.eta = 0.04;
  truth.f = 0.25;
  truth.r = 2.5;
  truth.shift = -1.5;
  const std::vector<mxi::SpotRotation> spots = planted_spots(truth, osc, 3000);
  mxi::RotationProfileModel start;
  start.eta = 0.1;
  mxi::FreeParameters no_k;
  no_k.k = false;
  const mxi::ExtentFit fit = mxi::fit_extent_model(spots, start, no_k);
  check::is_true(fit.model.shift < -0.8 && fit.model.shift > -2.5,
                 "the tail found on the early side");
  check::close(fit.model.f, truth.f, 0.08, "its share");
  // Outside the predicted extent at either end, against the truth's own
  // rate: counts near the threshold put some spots past any expected-value
  // prediction by chance.
  const auto outside = [&](const mxi::RotationProfileModel &m) {
    double n = 0.0;
    for (const mxi::SpotRotation &s : spots) {
      const mxi::PredictedExtent p = mxi::predict_extent(s, m, osc);
      n += (s.z0 < p.z0 ? 1.0 : 0.0) + (s.z1 > p.z1 ? 1.0 : 0.0);
    }
    return n / static_cast<double>(spots.size());
  };
  mxi::RotationProfileModel symmetric = truth;
  symmetric.shift = 0.0;
  check::is_true(outside(fit.model) < outside(truth) + 0.02,
                 "outside its extents about as often as the truth");
  check::is_true(outside(fit.model) < outside(symmetric),
                 "and less often than the same tail centred");
}

#include "spot_extent.hh"

#include "parallel.hh"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace mxi {

namespace {

double gaussian_cdf(double x) { return 0.5 * std::erfc(-x / std::sqrt(2.0)); }

// Golden section of f over [low, high], to a millionth of the bracket.
template <typename F> double golden(F f, double low, double high) {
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

// log P(N <= k), N Poisson of mean mu.
double log_poisson_cdf(std::int32_t k, double mu) {
  if (k < 0)
    return -700.0;
  if (!(mu > 0.0))
    return 0.0;
  // Terms e^-mu mu^j / j!, summed from the largest down in log space.
  double log_term = -mu, best = log_term;
  std::vector<double> logs = {log_term};
  for (std::int32_t j = 1; j <= k; ++j) {
    log_term += std::log(mu) - std::log(static_cast<double>(j));
    logs.push_back(log_term);
    best = std::max(best, log_term);
  }
  double sum = 0.0;
  for (const double l : logs)
    sum += std::exp(l - best);
  return std::fmin(0.0, best + std::log(sum));
}

// The largest whole count below b + 3 sqrt(b): spot finding keeps a pixel at
// or above it.
std::int32_t below_threshold(double b) {
  const double t = b + 3.0 * std::sqrt(std::fmax(b, 0.0));
  return static_cast<std::int32_t>(std::ceil(t)) - 1;
}

} // namespace

double RotationProfileModel::core(double zeta, double tan_theta) const {
  const double z = std::fabs(zeta);
  const double c2 = eta * eta + k * k * tan_theta * tan_theta;
  return std::sqrt(c2 / (z * z) + w0 * w0);
}

double RotationProfileModel::share(double lo, double hi, double zeta,
                                   double tan_theta) const {
  const double s = core(zeta, tan_theta);
  const double g = gaussian_cdf(hi / s) - gaussian_cdf(lo / s);
  if (!(f > 0.0))
    return g;
  const double wide = r * s, centre = shift * s;
  const double t =
      gaussian_cdf((hi - centre) / wide) - gaussian_cdf((lo - centre) / wide);
  return (1.0 - f) * g + f * t;
}

double spot_amplitude(const SpotRotation &s, const RotationProfileModel &m) {
  double inside = 0.0;
  for (std::size_t i = 1; i + 1 < s.lo.size(); ++i)
    inside += m.share(s.lo[i], s.hi[i], s.zeta, s.tan_theta);
  return std::fmax(s.excess, 1e-6) / std::fmax(inside, 1e-12);
}

double spot_nll(const SpotRotation &s, const RotationProfileModel &m) {
  const double a = spot_amplitude(s, m);
  double nll = 0.0;
  const std::size_t n = s.lo.size();
  for (std::size_t i = 0; i < n; ++i) {
    const double share = m.share(s.lo[i], s.hi[i], s.zeta, s.tan_theta);
    const bool edge = i == 0 || i + 1 == n;
    const double peak = edge ? -1.0 : s.peak[i - 1];
    if (peak >= 0.0) {
      const double b = s.background[i - 1];
      const double mu = std::fmax(b + a * share, 1e-9);
      nll += mu - peak * std::log(mu);
    } else {
      // Nothing reached the threshold here: the images either side of the
      // extent, and any hole within it.
      const double b = s.edge_background;
      nll -= log_poisson_cdf(below_threshold(b), b + a * share);
    }
  }
  return nll;
}

PredictedExtent predict_extent(const SpotRotation &s,
                               const RotationProfileModel &m,
                               double oscillation_deg, std::int32_t reach) {
  const double a = spot_amplitude(s, m);
  const double b = s.edge_background;
  const double t = b + 3.0 * std::sqrt(std::fmax(b, 0.0));
  // Image z's rotation range less the prediction: the first stored image is
  // z0 - 1.
  const auto above = [&](std::int32_t z) {
    const double lo = s.lo[0] + (z - (s.z0 - 1)) * oscillation_deg;
    return b + a * m.share(lo, lo + oscillation_deg, s.zeta, s.tan_theta) >= t;
  };
  // From the image holding the prediction, outward while the model's peak
  // stays above threshold.
  const std::int32_t centre =
      s.z0 - 1 +
      static_cast<std::int32_t>(std::floor(-s.lo[0] / oscillation_deg));
  PredictedExtent out{centre, centre};
  if (!above(centre))
    return out;
  std::int32_t z = centre;
  while (z > s.z0 - reach && above(z - 1))
    --z;
  out.z0 = z;
  z = centre;
  while (z < s.z1 + reach && above(z + 1))
    ++z;
  out.z1 = z + 1;
  return out;
}

ExtentFit fit_extent_model(const std::vector<SpotRotation> &spots,
                           RotationProfileModel start, FreeParameters free) {
  ExtentFit out;
  out.model = start;
  const auto total = [&](const RotationProfileModel &m) {
    std::vector<double> partial(kParallelBlocks);
    for_each_block(kParallelBlocks, [&](std::size_t block) {
      double sum = 0.0;
      const std::size_t a = block_begin(spots.size(), kParallelBlocks, block);
      const std::size_t e =
          block_begin(spots.size(), kParallelBlocks, block + 1);
      for (std::size_t k = a; k < e; ++k)
        sum += spot_nll(spots[k], m);
      partial[block] = sum;
    });
    double sum = 0.0;
    for (const double p : partial)
      sum += p;
    return sum;
  };
  const auto along = [&](double RotationProfileModel::*field, double low,
                         double high) {
    RotationProfileModel trial = out.model;
    out.model.*field = golden(
        [&](double v) {
          trial.*field = v;
          return total(trial);
        },
        low, high);
  };
  double previous = total(out.model);
  for (out.rounds = 1; out.rounds <= 30; ++out.rounds) {
    if (free.eta)
      along(&RotationProfileModel::eta, 0.001, 1.0);
    if (free.w0)
      along(&RotationProfileModel::w0, 0.0, 1.0);
    if (free.k)
      along(&RotationProfileModel::k, 0.0, 5.0);
    if (free.tail) {
      along(&RotationProfileModel::f, 0.0, 0.6);
      along(&RotationProfileModel::r, 1.2, 10.0);
      if (free.shift)
        along(&RotationProfileModel::shift, -4.0, 4.0);
    }
    const double now = total(out.model);
    out.nll = now;
    if (std::fabs(previous - now) <= 1e-7 * std::fabs(now))
      break;
    previous = now;
  }
  return out;
}

} // namespace mxi

// mxi_profile: estimate the Gaussian profile model from indexed strong spots.
//
//   mxi_profile refined.expt refined.refl
//
// The reflection table must carry its shoeboxes, which is what dials.find_spots
// writes and what this package now preserves. A table whose shoeboxes have been
// stripped cannot be used: the estimate is made from the pixels.

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <set>
#include <string>
#include <vector>

#include "../src/expt.hh"
#include "../src/refl.hh"
#include "../src/spot_extent.hh"
#include "args.hh"
#include "log_mirror.hh"
#include "output.hh"
#include "profile_model.hh"
#include "rflx.hh"
#include "shoebox.hh"
#include "timing.hh"

namespace mxi {

namespace {

void usage(const char *program) {
  mxi::print(
      "usage: %s [options] EXPT REFL\n"
      "  -j, --threads N   threads for everything this does in parallel; 0, "
      "every\n"
      "                    core this job may use (0)\n"
      "\n"
      "Estimate the Gaussian profile model from the strong spots' shoeboxes.\n"
      "\n"
      "  --all             use every reflection, not only the strong ones\n"
      "  --n-sigma N       width of the integration region, in sigmas (3)\n"
      "  --min-zeta Z      drop reflections whose zeta is below Z (0.05)\n"
      "  --bins N          also sigma_M fitted in N bins of resolution and of\n"
      "                    1/|zeta|, and Nave's block-size model over the "
      "former\n"
      "  --measured        widths measured from an INTEGRATED table's "
      "shoeboxes\n"
      "                    (mxi integrate --n-sigma 6 --save-shoeboxes): "
      "every\n"
      "                    image of each box, each box's cut allowed for; the\n"
      "                    two-part width, its factor by 1/|zeta|, and the "
      "tails\n"
      "  --min-i-over-sigma X  with --measured, reflections above X (10)\n"
      "  --extents         the rotation profile modelled from the indexed "
      "spots,\n"
      "                    their extents censored at b + 3 sqrt(b) (found "
      "with\n"
      "                    mxi find --subtract-background); each spot's "
      "extent\n"
      "                    predicted, against today's single Gaussian\n"
      "  --max-spots N     with --extents, a sample of N spots (20000; 0 all)\n"
      "  --compare --compare-sigma-b B --compare-sigma-m M\n"
      "                    also report the captured fraction for another "
      "pair,\n"
      "                    to see which of them the data prefers\n"
      "  --timing          where the time goes\n",
      program);
}

} // namespace

// sigma_M fitted in bins of resolution and of 1/|zeta| (Graeme, 29 November:
// why are the boxes narrow at low resolution?). Nave (1998), Acta Cryst. D54,
// 848: a crystal of mosaic blocks of size s broadens each reciprocal-lattice
// point by about 1/s, a fixed size in reciprocal space, which subtends the
// angle d/s -- so the rocking width grows with d, at low resolution, where an
// angular spread of the blocks gives a width the same at every d. A single
// sigma_M, fitted mostly to the many high-resolution spots, then
// under-predicts the low-resolution ones. Fitted here: sigma_M(d)^2 =
// omega^2 + (d / s)^2 over the resolution bins. And Kabsch's model puts a
// spot's width in phi at sigma_M / |zeta| with sigma_M one number: the zeta
// bins test that. Both likelihoods: the basic one counts every image with
// foreground once, and grows with a spot's brightness; the counts-weighted
// ("extended") one does not.
void print_binned_sigma_m(const std::vector<RangeSample> &samples,
                          const std::vector<double> &d,
                          const std::vector<double> &t, double oscillation,
                          std::size_t bins) {
  if (bins < 2 || samples.size() < bins * 50) {
    mxi::print("\n--bins: too few samples (%zu) for %zu bins\n", samples.size(),
               bins);
    return;
  }
  const double deg = 180.0 / 3.14159265358979323846;
  const auto table = [&](const std::vector<double> &key, const char *title,
                         const char *unit, bool descending,
                         std::vector<double> *mid, std::vector<double> *sigma) {
    std::vector<std::size_t> order(samples.size());
    for (std::size_t k = 0; k < order.size(); ++k)
      order[k] = k;
    std::stable_sort(order.begin(), order.end(),
                     [&](std::size_t a, std::size_t b) {
                       return descending ? key[a] > key[b] : key[a] < key[b];
                     });
    mxi::print("\nsigma_M by %s (degrees; basic, and counts-weighted)\n",
               title);
    mxi::print("  %18s %9s %9s %9s\n", unit, "images", "basic", "weighted");
    for (std::size_t b = 0; b < bins; ++b) {
      const std::size_t lo = order.size() * b / bins,
                        hi = order.size() * (b + 1) / bins;
      std::vector<RangeSample> part;
      std::vector<double> keys;
      for (std::size_t k = lo; k < hi; ++k) {
        part.push_back(samples[order[k]]);
        keys.push_back(key[order[k]]);
      }
      std::sort(keys.begin(), keys.end());
      const double basic = reflecting_range(part, oscillation, 0.0, false);
      const double weighted = reflecting_range(part, oscillation, 0.0, true);
      mxi::print("  %8.2f - %7.2f %9zu %9.4f %9.4f\n",
                 descending ? keys.back() : keys.front(),
                 descending ? keys.front() : keys.back(), part.size(), basic,
                 weighted);
      if (mid)
        mid->push_back(keys[keys.size() / 2]);
      if (sigma)
        sigma->push_back(weighted);
    }
  };
  std::vector<double> mid_d, sigma_d;
  table(d, "resolution, low to high", "d (A)", true, &mid_d, &sigma_d);
  // The control (29 November): the widths come from spot finding's
  // foreground, cut at its threshold, so a weak spot looks narrower than it
  // is -- and weak spots are mostly at high resolution. So: resolution by
  // the spot's strength (its counts over all its images), each cell fitted
  // alone. A rise towards low resolution within each column of equal
  // strength is the crystal's; one only across columns, the threshold's.
  {
    std::vector<double> spot_counts(samples.size(), 0.0);
    // Samples of one spot are contiguous and share d and 1/|zeta|.
    std::size_t first = 0;
    for (std::size_t k = 1; k <= samples.size(); ++k) {
      if (k == samples.size() || d[k] != d[first] || t[k] != t[first]) {
        double total = 0.0;
        for (std::size_t j = first; j < k; ++j)
          total += samples[j].counts;
        for (std::size_t j = first; j < k; ++j)
          spot_counts[j] = total;
        first = k;
      }
    }
    const std::size_t rows = 6, cols = 4;
    std::vector<double> ds = d, cs = spot_counts;
    std::sort(ds.begin(), ds.end());
    std::sort(cs.begin(), cs.end());
    const auto quantile = [](const std::vector<double> &v, double q) {
      return v[std::min(v.size() - 1, static_cast<std::size_t>(q * v.size()))];
    };
    mxi::print("\nsigma_M (counts-weighted, degrees) by resolution and by the "
               "spot's strength -- equal strength down each column\n");
    mxi::print("  %18s", "d (A)  \\  counts");
    for (std::size_t c = 0; c < cols; ++c)
      mxi::print("  %9.3g-%-9.3g", quantile(cs, double(c) / cols),
                 quantile(cs, double(c + 1) / cols));
    mxi::print("\n");
    for (std::size_t r = 0; r < rows; ++r) {
      // Low resolution first: the largest d.
      const double dhi = quantile(ds, 1.0 - double(r) / rows);
      const double dlo = quantile(ds, 1.0 - double(r + 1) / rows);
      mxi::print("  %8.2f - %7.2f", dhi, dlo);
      for (std::size_t c = 0; c < cols; ++c) {
        const double clo = quantile(cs, double(c) / cols);
        const double chi = quantile(cs, double(c + 1) / cols);
        std::vector<RangeSample> part;
        for (std::size_t k = 0; k < samples.size(); ++k)
          if (d[k] <= dhi && d[k] >= dlo && spot_counts[k] >= clo &&
              (spot_counts[k] < chi || c == cols - 1))
            part.push_back(samples[k]);
        if (part.size() < 100)
          mxi::print("  %19s", "-");
        else
          mxi::print("  %8.4f (%7zu)",
                     reflecting_range(part, oscillation, 0.0, true),
                     part.size());
      }
      mxi::print("\n");
    }
  }

  table(t, "crossing time, 1/|zeta|, fast to slow", "1/|zeta|", false, nullptr,
        nullptr);
  // The joint fit (29 November): the width in rotation angle as the
  // crystal's, sigma_c(d) / |zeta| free in each resolution bin, and w0 fixed
  // in rotation angle; then the factor on the crystal's widths by 1/|zeta|,
  // with w0 zero (sigma_M alone, Kabsch's model) and as fitted -- near one in
  // every bin where the model holds.
  {
    std::vector<std::size_t> order(samples.size());
    for (std::size_t k = 0; k < order.size(); ++k)
      order[k] = k;
    std::stable_sort(order.begin(), order.end(),
                     [&](std::size_t a, std::size_t b) { return d[a] > d[b]; });
    std::vector<std::size_t> bin(samples.size());
    for (std::size_t r = 0; r < order.size(); ++r)
      bin[order[r]] = r * bins / order.size();
    const JointWidthFit fit =
        fit_joint_width(samples, bin, bins, oscillation, true);
    mxi::print("\nThe width in rotation angle as two parts, counts-weighted: "
               "(sigma_c(d) / |zeta|)^2 + w0^2\n");
    mxi::print("  w0 %.4f degrees, fixed in rotation angle; the likelihood "
               "better by %.4g (%d rounds)\n",
               fit.w0 * deg, fit.nll_without - fit.nll_with, fit.rounds);
    mxi::print("  %18s %12s %12s\n", "d (A)", "sigma_M alone", "sigma_c");
    for (std::size_t b = 0; b < bins; ++b)
      mxi::print("  %18.2f %12.4f %12.4f\n", mid_d[b], sigma_d[b],
                 fit.sigma_c[b] * deg);
    std::vector<double> plain(samples.size()), joint(samples.size());
    for (std::size_t k = 0; k < samples.size(); ++k) {
      plain[k] = sigma_d[bin[k]] / deg;
      joint[k] = fit.sigma_c[bin[k]];
    }
    std::vector<std::size_t> by_t(samples.size());
    for (std::size_t k = 0; k < by_t.size(); ++k)
      by_t[k] = k;
    std::stable_sort(by_t.begin(), by_t.end(),
                     [&](std::size_t a, std::size_t b) { return t[a] < t[b]; });
    mxi::print(
        "\n  the factor on the crystal's widths by 1/|zeta| -- one where "
        "the model holds\n");
    mxi::print("  %18s %12s %12s\n", "1/|zeta|", "w0 zero", "w0 fitted");
    for (std::size_t b = 0; b < bins; ++b) {
      const std::size_t lo = by_t.size() * b / bins,
                        hi = by_t.size() * (b + 1) / bins;
      std::vector<RangeSample> part;
      std::vector<double> wp, wj;
      for (std::size_t r = lo; r < hi; ++r) {
        part.push_back(samples[by_t[r]]);
        wp.push_back(plain[by_t[r]]);
        wj.push_back(joint[by_t[r]]);
      }
      mxi::print("  %8.2f - %7.2f %12.3f %12.3f\n", t[by_t[lo]],
                 t[by_t[hi - 1]],
                 fit_width_factor(part, wp, 0.0, oscillation, true),
                 fit_width_factor(part, wj, fit.w0, oscillation, true));
    }
    // Nave's model over the crystal's part alone.
    for (std::size_t b = 0; b < bins; ++b)
      sigma_d[b] = fit.sigma_c[b] * deg;
  }
  // sigma^2 = omega^2 + (d / s)^2: least squares in sigma^2 (radians)
  // against d^2 over the bins, each bin counting once.
  double sx = 0, sy = 0, sxx = 0, sxy = 0;
  const double n = static_cast<double>(mid_d.size());
  for (std::size_t b = 0; b < mid_d.size(); ++b) {
    const double x = mid_d[b] * mid_d[b];
    const double y = (sigma_d[b] / deg) * (sigma_d[b] / deg);
    sx += x;
    sy += y;
    sxx += x * x;
    sxy += x * y;
  }
  const double slope = (n * sxy - sx * sy) / (n * sxx - sx * sx);
  const double intercept = (sy - slope * sx) / n;
  mxi::print("\nNave's model over the crystal's part, sigma_c(d)^2 = "
             "omega^2 + (d / s)^2:\n");
  if (slope > 0.0 && intercept > 0.0) {
    const double s = 1.0 / std::sqrt(slope);
    mxi::print("  omega %.4f degrees (the blocks' angular spread), s %.0f A "
               "(%.2f micrometres, the blocks' size)\n",
               std::sqrt(intercept) * deg, s, s / 1.0e4);
    for (std::size_t b = 0; b < mid_d.size(); ++b)
      mxi::print("    d %7.2f A: measured %.4f, model %.4f\n", mid_d[b],
                 sigma_d[b],
                 std::sqrt(intercept + slope * mid_d[b] * mid_d[b]) * deg);
  } else {
    mxi::print("  no finite block size: sigma_M does not grow with d here "
               "(slope %.3g, intercept %.3g)\n",
               slope, intercept);
  }
}

// mxi profile --measured (Graeme, 29 November): widths from an integration's
// own shoeboxes, every image of each box, counts less background with their
// sign, the likelihood conditioned on the box (box_profile, profile_model.hh)
// -- neither spot finding's threshold nor integration's box cutting them short.
int run_measured(const ExperimentList &experiments, const Table &reflections,
                 const std::vector<Shoebox> &boxes, double min_i_over_sigma,
                 double min_zeta, std::size_t bins) {
  const Experiment &e = experiments[0];
  for (const char *need :
       {"s1", "xyzcal.mm", "intensity.sum.value", "intensity.sum.variance"}) {
    if (!reflections.has(need)) {
      mxi::eprint("mxi profile --measured: the table has no %s column: an "
                  "integrated table, with shoeboxes (mxi integrate "
                  "--save-shoeboxes), is what it measures\n",
                  need);
      return 1;
    }
  }
  const Column &s = reflections.at("s1");
  const Column &cal = reflections.at("xyzcal.mm");
  const Column &isum = reflections.at("intensity.sum.value");
  const Column &vsum = reflections.at("intensity.sum.variance");
  const bool has_p = reflections.has("partiality");
  std::vector<BoxProfile> profiles;
  std::vector<double> spacing;
  std::size_t weak = 0, partial = 0, axis = 0, invalid = 0;
  for (std::size_t i = 0; i < reflections.nrows && i < boxes.size(); ++i) {
    const double v = vsum.real(i, 0);
    if (!(v > 0.0) || isum.real(i, 0) / std::sqrt(v) < min_i_over_sigma) {
      ++weak;
      continue;
    }
    if (has_p && reflections.at("partiality").real(i, 0) < 0.99) {
      ++partial;
      continue;
    }
    const Vec3 beam{s.real(i, 0), s.real(i, 1), s.real(i, 2)};
    const double zeta = compute_zeta(e, beam);
    if (std::fabs(zeta) < min_zeta) {
      ++axis;
      continue;
    }
    BoxProfile p;
    if (boxes[i].nz() < 1 || boxes[i].mask.empty() ||
        !box_profile(e, boxes[i], cal.real(i, 2), zeta, &p)) {
      ++invalid;
      continue;
    }
    profiles.push_back(p);
    spacing.push_back(1.0 / (beam - e.beam.s0()).norm());
  }
  mxi::print("\nWidths measured from the integrated shoeboxes: %zu reflections "
             "(left out: %zu with I/sigma below %g, %zu partial, %zu near the "
             "axis, %zu with a foreground pixel invalid or no box)\n",
             profiles.size(), weak, min_i_over_sigma, partial, axis, invalid);
  if (profiles.size() < bins * 30) {
    mxi::eprint("mxi profile --measured: too few reflections to fit\n");
    return 1;
  }
  const double deg = 180.0 / 3.14159265358979323846;
  std::vector<std::size_t> order(profiles.size());
  for (std::size_t k = 0; k < order.size(); ++k)
    order[k] = k;
  std::stable_sort(
      order.begin(), order.end(),
      [&](std::size_t a, std::size_t b) { return spacing[a] > spacing[b]; });
  std::vector<std::size_t> bin(profiles.size());
  std::vector<double> mid(bins);
  for (std::size_t r = 0; r < order.size(); ++r)
    bin[order[r]] = r * bins / order.size();
  for (std::size_t b = 0; b < bins; ++b)
    mid[b] = spacing
        [order[(order.size() * b / bins + order.size() * (b + 1) / bins) / 2]];
  const JointWidthFit fit = fit_measured_width(profiles, bin, bins);
  std::vector<double> width(profiles.size()), crystal(profiles.size());
  for (std::size_t k = 0; k < profiles.size(); ++k) {
    crystal[k] = fit.sigma_c[bin[k]];
    const double z = std::fabs(profiles[k].zeta);
    width[k] = std::sqrt(crystal[k] * crystal[k] / (z * z) + fit.w0 * fit.w0);
  }
  mxi::print("The width in rotation angle, (sigma_c(d) / |zeta|)^2 + w0^2, "
             "each box's cut allowed for:\n");
  mxi::print("  w0 %.4f degrees, fixed in rotation angle; the likelihood "
             "better by %.4g (%d rounds)\n",
             fit.w0 * deg, fit.nll_without - fit.nll_with, fit.rounds);
  const auto tails_of = [&](const std::vector<std::size_t> &which) {
    std::vector<BoxProfile> ps;
    std::vector<double> ws;
    for (std::size_t k : which) {
      ps.push_back(profiles[k]);
      ws.push_back(width[k]);
    }
    return tail_fractions(ps, ws);
  };
  mxi::print("  %8s %9s %8s   %-17s %-17s %8s\n", "d (A)", "sigma_c", "spots",
             "beyond 3: seen  G", "beyond 4: seen  G", "cut");
  for (std::size_t b = 0; b < bins; ++b) {
    std::vector<std::size_t> which;
    for (std::size_t k = 0; k < profiles.size(); ++k)
      if (bin[k] == b)
        which.push_back(k);
    const TailFractions t = tails_of(which);
    mxi::print("  %8.2f %9.4f %8zu   %7.4f %8.4f  %7.4f %8.4f  %7.1f%%\n",
               mid[b], fit.sigma_c[b] * deg, which.size(), t.observed3,
               t.model3, t.observed4, t.model4, 100.0 * t.truncated);
  }
  // By 1/|zeta|: the factor, w0 zero and fitted, and the tails.
  std::vector<std::size_t> by_t(profiles.size());
  for (std::size_t k = 0; k < by_t.size(); ++k)
    by_t[k] = k;
  std::stable_sort(by_t.begin(), by_t.end(), [&](std::size_t a, std::size_t b) {
    return std::fabs(profiles[a].zeta) > std::fabs(profiles[b].zeta);
  });
  // The crystal's widths with w0 held at zero, for the factor's comparison:
  // each bin's joint width times the factor that fits it best without w0.
  JointWidthFit plain;
  plain.sigma_c.assign(bins, 0.0);
  for (std::size_t b = 0; b < bins; ++b) {
    std::vector<BoxProfile> part;
    std::vector<double> own;
    for (std::size_t k = 0; k < profiles.size(); ++k)
      if (bin[k] == b) {
        part.push_back(profiles[k]);
        own.push_back(fit.sigma_c[b]);
      }
    plain.sigma_c[b] = fit.sigma_c[b] * fit_measured_factor(part, own, 0.0);
  }
  mxi::print("\n  by crossing time, 1/|zeta|, fast to slow: the factor on the "
             "crystal's widths (one where the model holds), and the tails\n");
  mxi::print("  %18s %9s %9s   %-17s\n", "1/|zeta|", "w0 zero", "w0 fitted",
             "beyond 3: seen  G");
  for (std::size_t b = 0; b < bins; ++b) {
    const std::size_t lo = by_t.size() * b / bins,
                      hi = by_t.size() * (b + 1) / bins;
    std::vector<BoxProfile> part;
    std::vector<double> wp, wj;
    std::vector<std::size_t> which;
    for (std::size_t r = lo; r < hi; ++r) {
      part.push_back(profiles[by_t[r]]);
      wp.push_back(plain.sigma_c[bin[by_t[r]]]);
      wj.push_back(crystal[by_t[r]]);
      which.push_back(by_t[r]);
    }
    const TailFractions t = tails_of(which);
    mxi::print("  %8.2f - %7.2f %9.3f %9.3f   %7.4f %8.4f\n",
               1.0 / std::fabs(profiles[by_t[lo]].zeta),
               1.0 / std::fabs(profiles[by_t[hi - 1]].zeta),
               fit_measured_factor(part, wp, 0.0),
               fit_measured_factor(part, wj, fit.w0), t.observed3, t.model3);
  }
  // Nave over the crystal's part.
  double sx = 0, sy = 0, sxx = 0, sxy = 0;
  for (std::size_t b = 0; b < bins; ++b) {
    const double x = mid[b] * mid[b], y = fit.sigma_c[b] * fit.sigma_c[b];
    sx += x;
    sy += y;
    sxx += x * x;
    sxy += x * y;
  }
  const double n = static_cast<double>(bins);
  const double slope = (n * sxy - sx * sy) / (n * sxx - sx * sx);
  const double intercept = (sy - slope * sx) / n;
  if (slope > 0.0 && intercept > 0.0)
    mxi::print("\nNave's model over the crystal's part: omega %.4f degrees, "
               "s %.0f A (%.2f micrometres)\n",
               std::sqrt(intercept) * deg, 1.0 / std::sqrt(slope),
               1.0e-4 / std::sqrt(slope));
  else
    mxi::print("\nNave's model over the crystal's part: no finite block size "
               "(slope %.3g, intercept %.3g)\n",
               slope, intercept);
  mxi::print("\n  seen, G: the counts on images beyond 3 (4) widths of the "
             "prediction, as a share of all, measured and as the Gaussian cut "
             "to the same boxes has it; cut: the share of boxes holding under "
             "0.99 of the Gaussian. Widths want boxes wide enough not to cut "
             "much -- mxi integrate --n-sigma 6 --save-shoeboxes.\n");
  return 0;
}

// mxi profile --extents (Graeme, 29 November): the rotation profile modelled
// from the indexed spots alone, their extents censored by spot finding's
// threshold (spot_extent.hh); and its test, each spot's full extent
// predicted, against today's single Gaussian.
int run_extents(const ExperimentList &experiments, const Table &reflections,
                const std::vector<Shoebox> &boxes, double min_zeta,
                std::size_t max_spots) {
  const Experiment &e = experiments[0];
  for (const char *need : {"s1", "xyzcal.mm", "miller_index"}) {
    if (!reflections.has(need)) {
      mxi::eprint("mxi profile --extents: the table has no %s column: an "
                  "indexed or refined table of strong spots is what it "
                  "models\n",
                  need);
      return 1;
    }
  }
  const Column &s1c = reflections.at("s1");
  const Column &cal = reflections.at("xyzcal.mm");
  const Column &hkl = reflections.at("miller_index");
  const double osc = e.scan.osc_width;
  const double first = e.scan.z_first(), last = e.scan.z_last();
  const Vec3 s0 = e.beam.s0();
  std::vector<SpotRotation> spots;
  std::size_t unindexed = 0, axis = 0, ends = 0, empty = 0, with_background = 0;
  for (std::size_t i = 0; i < reflections.nrows && i < boxes.size(); ++i) {
    if (hkl.ints.empty() ? false
                         : (hkl.ints[3 * i] == 0 && hkl.ints[3 * i + 1] == 0 &&
                            hkl.ints[3 * i + 2] == 0)) {
      ++unindexed;
      continue;
    }
    const Shoebox &box = boxes[i];
    if (box.nz() < 1 || box.mask.empty()) {
      ++empty;
      continue;
    }
    const Vec3 s1{s1c.real(i, 0), s1c.real(i, 1), s1c.real(i, 2)};
    const double zeta = compute_zeta(e, s1);
    if (std::fabs(zeta) < min_zeta) {
      ++axis;
      continue;
    }
    // The scan, not the threshold, ends a spot at either end of it.
    if (box.bbox[4] <= first || box.bbox[5] >= last) {
      ++ends;
      continue;
    }
    SpotRotation s;
    s.zeta = zeta;
    const double cos2t = s1.normalized().dot(s0.normalized());
    s.tan_theta =
        std::tan(0.5 * std::acos(std::fmax(-1.0, std::fmin(1.0, cos2t))));
    s.d = 1.0 / (s1 - s0).norm();
    s.z0 = box.bbox[4];
    s.z1 = box.bbox[5];
    const double phi_c = Scan::degrees(cal.real(i, 2));
    for (std::int32_t z = s.z0 - 1; z <= s.z1; ++z) {
      const double lo =
          e.scan.osc_start + (static_cast<double>(z) - e.scan.z_offset) * osc;
      s.lo.push_back(lo - phi_c);
      s.hi.push_back(lo + osc - phi_c);
    }
    double b_sum = 0.0;
    std::size_t b_n = 0;
    bool any_background = false;
    for (std::int32_t z = 0; z < box.nz(); ++z) {
      double peak = -1.0, peak_b = 0.0;
      for (std::int32_t y = 0; y < box.ny(); ++y)
        for (std::int32_t x = 0; x < box.nx(); ++x) {
          const std::size_t at = box.at(x, y, z);
          const std::uint8_t want =
              shoebox_mask::kValid | shoebox_mask::kForeground;
          if ((box.mask[at] & want) != want)
            continue;
          const double v = box.data[at];
          const double b = box.background.empty() ? 0.0 : box.background[at];
          b_sum += b;
          ++b_n;
          any_background = any_background || b > 0.0;
          if (v > peak) {
            peak = v;
            peak_b = b;
          }
        }
      s.peak.push_back(peak);
      s.background.push_back(peak_b);
      if (peak >= 0.0)
        s.excess += peak - peak_b;
    }
    if (!b_n || !(s.excess > 0.0)) {
      ++empty;
      continue;
    }
    with_background += any_background ? 1 : 0;
    s.edge_background = b_sum / static_cast<double>(b_n);
    spots.push_back(s);
  }
  if (spots.empty() || with_background < spots.size() / 2) {
    mxi::eprint("mxi profile --extents: the spots carry no background -- find "
                "them with mxi find --subtract-background, which keeps each "
                "signal pixel's b, the threshold being b + 3 sqrt(b)\n");
    return 1;
  }
  // A sample, evenly through the table, when there are many.
  if (max_spots > 0 && spots.size() > max_spots) {
    std::vector<SpotRotation> sample;
    for (std::size_t k = 0; k < max_spots; ++k)
      sample.push_back(spots[k * spots.size() / max_spots]);
    spots.swap(sample);
  }
  mxi::print("\nThe rotation profile from the indexed spots, their extents "
             "censored at b + 3 sqrt(b): %zu spots (left out: %zu unindexed, "
             "%zu near the axis, %zu at an end of the scan, %zu without "
             "signal)\n",
             spots.size(), unindexed, axis, ends, empty);
  RotationProfileModel start;
  start.eta = 0.1;
  FreeParameters only_eta;
  only_eta.w0 = only_eta.k = only_eta.tail = false;
  FreeParameters core = {};
  core.tail = false;
  FreeParameters symmetric = {};
  symmetric.shift = false;
  const ExtentFit single = fit_extent_model(spots, start, only_eta);
  const ExtentFit two = fit_extent_model(spots, single.model, core);
  const ExtentFit tail = fit_extent_model(spots, two.model, symmetric);
  const ExtentFit full = fit_extent_model(spots, tail.model, {});
  const auto describe = [](const char *name, const ExtentFit &f, double base) {
    mxi::print("  %-26s w0 %.4f  eta %.4f  k %.4f  tail %.3f x %.2f at %+.2f  "
               "-log L less the single's %.4g\n",
               name, f.model.w0, f.model.eta, f.model.k, f.model.f, f.model.r,
               f.model.shift, f.nll - base);
  };
  mxi::print(
      "Fitted (degrees; core sqrt((sigma_c / |zeta|)^2 + w0^2), sigma_c^2 "
      "= eta^2 + (k tan theta)^2; tail a share r times as wide):\n");
  describe("one Gaussian, today's", single, single.nll);
  describe("two-part core", two, single.nll);
  describe("and a symmetric tail", tail, single.nll);
  describe("and the tail off centre", full, single.nll);

  // The test: each spot's extent predicted against its own.
  struct Score {
    double early = 0, late = 0, abs = 0;
    std::size_t n = 0;
  };
  const ExtentFit *models[4] = {&single, &two, &tail, &full};
  const auto score = [&](const std::vector<std::size_t> &which,
                         const RotationProfileModel &m) {
    Score out;
    for (std::size_t k : which) {
      const PredictedExtent p = predict_extent(spots[k], m, osc);
      out.early += spots[k].z0 < p.z0 ? 1.0 : 0.0;
      out.late += spots[k].z1 > p.z1 ? 1.0 : 0.0;
      out.abs += std::abs(p.z0 - spots[k].z0) + std::abs(p.z1 - spots[k].z1);
      ++out.n;
    }
    if (out.n) {
      out.early *= 100.0 / out.n;
      out.late *= 100.0 / out.n;
      out.abs /= out.n;
    }
    return out;
  };
  const auto table = [&](const char *title, const std::vector<double> &key,
                         bool descending, const char *fmt) {
    std::vector<std::size_t> order(spots.size());
    for (std::size_t k = 0; k < order.size(); ++k)
      order[k] = k;
    std::stable_sort(order.begin(), order.end(),
                     [&](std::size_t a, std::size_t b) {
                       return descending ? key[a] > key[b] : key[a] < key[b];
                     });
    mxi::print("\n  %s\n", title);
    mxi::print("  %21s %7s   %-19s %-19s %-19s %-19s\n", "", "spots",
               "one Gaussian", "two-part core", "symmetric tail",
               "tail off centre");
    const std::size_t bins = 4;
    for (std::size_t b = 0; b < bins; ++b) {
      const std::size_t lo = order.size() * b / bins,
                        hi = order.size() * (b + 1) / bins;
      std::vector<std::size_t> which(order.begin() + lo, order.begin() + hi);
      char label[64];
      std::snprintf(label, sizeof label, fmt, key[order[lo]],
                    key[order[hi - 1]]);
      mxi::print("  %21s %7zu", label, which.size());
      for (const ExtentFit *m : models) {
        const Score s = score(which, m->model);
        mxi::print("  %5.1f %5.1f %5.2f  ", s.early, s.late, s.abs);
      }
      mxi::print("\n");
    }
  };
  std::vector<double> t(spots.size()), dd(spots.size()), strength(spots.size());
  std::vector<std::size_t> all(spots.size());
  for (std::size_t k = 0; k < spots.size(); ++k) {
    t[k] = 1.0 / std::fabs(spots[k].zeta);
    dd[k] = spots[k].d;
    strength[k] = spots[k].excess;
    all[k] = k;
  }
  mxi::print("\nEach spot's extent predicted -- the images where the model's "
             "brightest pixel reaches b + 3 sqrt(b) -- against the observed: "
             "%%early, %%late the spots beginning before the prediction and "
             "ending after it; |dz| the mean images by which the two ends "
             "miss, together.\n");
  mxi::print("  %21s %7s", "all", "");
  for (const ExtentFit *m : models) {
    const Score s = score(all, m->model);
    mxi::print("  %5.1f %5.1f %5.2f  ", s.early, s.late, s.abs);
  }
  mxi::print("\n  %21s %7s   %-19s %-19s %-19s %-19s\n", "", "",
             "%early %late |dz|", "%early %late |dz|", "%early %late |dz|",
             "%early %late |dz|");
  table("by crossing time, fast to slow", t, false, "1/|z| %5.2f - %5.2f");
  table("by resolution, low to high", dd, true, "d %6.2f - %5.2f A");
  table("by strength, weak to strong (the peaks' excess)", strength, false,
        "%8.3g - %8.3g");
  return 0;
}

int run_profile(int argc, char **argv) {
  const std::set<std::string> known = {
      "--timing",           "--all",     "--n-sigma",
      "--min-zeta",         "--compare", "--compare-sigma-b",
      "--compare-sigma-m",  "--bins",    "--measured",
      "--min-i-over-sigma", "--extents", "--max-spots"};
  const std::set<std::string> takes_value = {
      "--n-sigma",         "--min-zeta", "--compare-sigma-b",
      "--compare-sigma-m", "--bins",     "--min-i-over-sigma",
      "--max-spots"};
  Arguments args = parse_arguments(argc, argv, known, takes_value);
  // One .rflx stands for the experiment list and the reflections
  // (docs/rflx.md).
  args.positional = rflx::as_pair(args.positional);
  Timing timing(args.has("--timing"));
  double mark = Timing::now();
  if (args.help) {
    usage(argv[0]);
    return 0;
  }
  if (!args.ok) {
    mxi::eprint("mxi profile: %s\n", args.error.c_str());
    return 2;
  }
  if (args.positional.size() != 2) {
    mxi::eprint("mxi profile: expected an .expt and a .refl\n");
    usage(argv[0]);
    return 2;
  }

  try {
    const ExperimentList experiments = read_experiments(args.positional[0]);
    const Table reflections = read_reflections(args.positional[1]);
    timing.add("reading", Timing::now() - mark);
    mark = Timing::now();
    if (experiments.size() == 0) {
      mxi::eprint("mxi profile: no experiments\n");
      return 1;
    }

    const std::vector<Shoebox> boxes = decode_shoeboxes(reflections);
    if (boxes.empty()) {
      mxi::eprint("mxi profile: %s has no shoeboxes, and the profile model is "
                  "estimated from the pixels. Use a table that still has "
                  "them; dials.find_spots writes them and this package keeps "
                  "them.\n",
                  args.positional[1].c_str());
      return 1;
    }
    if (args.has("--extents"))
      return run_extents(
          experiments, reflections, boxes, args.number("--min-zeta", 0.05),
          static_cast<std::size_t>(args.number("--max-spots", 20000)));
    if (args.has("--measured"))
      return run_measured(experiments, reflections, boxes,
                          args.number("--min-i-over-sigma", 10.0),
                          args.number("--min-zeta", 0.05),
                          static_cast<std::size_t>(args.number("--bins", 8)));
    if (!reflections.has("s1")) {
      mxi::eprint("mxi profile: %s has no s1 column, so there is nothing to "
                  "measure the spread of each spot about\n",
                  args.positional[1].c_str());
      return 1;
    }

    // Strong reflections only by default, which is what the estimate is
    // defined over. Saying how many were dropped matters: a mean over a
    // different set of spots is a different number.
    // DIALS selects the reflections used in refinement, then cuts on zeta.
    // That is not a detail: on 1800 images of insulin it moves sigma_b from
    // -4.2 per cent of the DIALS value to -2.9, and sigma_M from a factor of
    // three to twenty per cent.
    const bool everything = args.has("--all");
    const double min_zeta = args.number("--min-zeta", 0.05);
    const Column &s = reflections.at("s1");
    const bool has_flags = reflections.has("flags");
    std::vector<Shoebox> selected;
    std::vector<Vec3> s1;
    std::vector<std::size_t> chosen;
    for (std::size_t i = 0; i < reflections.nrows && i < boxes.size(); ++i) {
      const Vec3 beam{s.real(i, 0), s.real(i, 1), s.real(i, 2)};
      if (!everything && has_flags &&
          (reflections.at("flags").integer(i) & flag::kUsedInRefinement) == 0) {
        continue;
      }
      if (std::fabs(compute_zeta(experiments[0], beam)) < min_zeta)
        continue;
      selected.push_back(boxes[i]);
      s1.push_back(beam);
      chosen.push_back(i);
    }

    mxi::print("%zu reflections, %zu with shoeboxes, %zu %s\n",
               reflections.nrows, boxes.size(), selected.size(),
               everything ? "used" : "used in refinement and above min-zeta");

    std::size_t used = 0;
    ProfileModel model;
    model.n_sigma = args.number("--n-sigma", 3.0);
    model.sigma_d = beam_divergence(experiments[0], selected, s1, &used);
    model.n_used = used;

    mxi::print("sigma_D (beam divergence) %.9f degrees, from %zu spots\n",
               model.sigma_d, model.n_used);
    // sigma_M, from one sample per image each spot was seen on.
    std::vector<RangeSample> samples;
    // Each sample's spot's resolution and 1/|zeta|, for --bins.
    std::vector<double> sample_d, sample_t;
    if (reflections.has("xyzcal.mm")) {
      const Column &cal = reflections.at("xyzcal.mm");
      for (std::size_t i : chosen) {
        // A row with no prediction carries uninitialised xyzcal -- denormals,
        // not zeros -- and feeding those to the likelihood put the estimate
        // out by a factor of four.
        if (!has_prediction(reflections, i))
          continue;
        // Kabsch step (vii): reject a spot whose observed centroid is far from
        // where the model puts it. Without this the estimate is 0.506 rather
        // than 0.293 degrees, because a handful of spots whose shoebox sits
        // hundreds of images from their predicted angle dominate a likelihood
        // that falls off quadratically.
        //
        // Kabsch says "deviates too much" without a number. Measured here, the
        // answer is flat at 0.293 for any cut between one and ten images and
        // moves only outside that, so within the plateau this is not a knob.

        const Vec3 beam{s.real(i, 0), s.real(i, 1), s.real(i, 2)};
        const double zeta = compute_zeta(experiments[0], beam);
        const double d = 1.0 / (beam - experiments[0].beam.s0()).norm();
        for (const RangeSample &sample :
             range_samples(experiments[0], boxes[i], cal.real(i, 2), zeta)) {
          samples.push_back(sample);
          sample_d.push_back(d);
          sample_t.push_back(1.0 / std::fabs(zeta));
        }
      }
      model.sigma_m = reflecting_range(
          samples, Scan::radians(experiments[0].scan.osc_width), 0.0);
      mxi::print("sigma_M (reflecting range) %.9f degrees, from %zu images\n",
                 model.sigma_m, samples.size());
      if (args.has("--bins"))
        print_binned_sigma_m(
            samples, sample_d, sample_t,
            Scan::radians(experiments[0].scan.osc_width),
            static_cast<std::size_t>(args.number("--bins", 8)));
    } else {
      mxi::print("sigma_M needs xyzcal.mm, which this table does not have\n");
    }
    mxi::print("n_sigma %.1f\n", model.n_sigma);

    // The test that does not depend on agreeing with anyone: a Gaussian taken
    // to three sigma holds essentially all of its density. If one sigma
    // already holds it, the sigmas are too large.
    if (!samples.empty() && reflections.has("xyzcal.mm")) {
      const Column &cal = reflections.at("xyzcal.mm");
      std::vector<double> phi;
      for (std::size_t i : chosen)
        phi.push_back(cal.real(i, 2));

      const auto report = [&](const char *label, double sd, double sm) {
        const Capture c =
            capture_fractions(experiments[0], selected, s1, phi, sd, sm);
        mxi::print("  %-10s detector  %7.4f %7.4f %7.4f %7.4f\n", label,
                   c.detector[0], c.detector[1], c.detector[2], c.detector[3]);
        mxi::print("  %-10s rotation  %7.4f %7.4f %7.4f %7.4f\n", label,
                   c.rotation[0], c.rotation[1], c.rotation[2], c.rotation[3]);
        mxi::print("  %-10s both      %7.4f %7.4f %7.4f %7.4f\n", label,
                   c.fraction[0], c.fraction[1], c.fraction[2], c.fraction[3]);
      };
      mxi::print("\nfraction of counts within n sigma, over %zu spots\n",
                 selected.size());
      mxi::print("  a one-dimensional Gaussian holds 0.6827, 0.9545, 0.9973, "
                 "0.99994\n");
      mxi::print("  %-10s %-9s %7s %7s %7s %7s\n", "", "", "1", "2", "3", "4");
      report("ours", model.sigma_d, model.sigma_m);
      if (args.has("--compare")) {
        const double other_b = args.number("--compare-sigma-b", 0.0);
        const double other_m = args.number("--compare-sigma-m", 0.0);
        if (other_b > 0.0 && other_m > 0.0)
          report("given", other_b, other_m);
      }
      mxi::print("  A shoebox is small, so at three or four sigma the BOX may "
                 "run out\n"
                 "  before the model does. A fraction near one there can mean "
                 "the box\n"
                 "  ended, not that the model held.\n");
    }
    // Said here rather than only in the documentation, because a number that
    // disagrees with DIALS and does not say so is worse than no number -- but
    // in terms true of any data. It quoted one data set's numbers, insulin's,
    // whatever it was given.
    mxi::print("\nNOTE: these are not computed as dials.integrate computes "
               "its own, and\n"
               "will not agree with it exactly; docs/integration.md says how "
               "and why.\n");
    timing.add("computing, printing and writing", Timing::now() - mark);
    timing.report(mxi::Stream::out);
    return 0;
  } catch (const std::exception &e) {
    mxi::eprint("mxi profile: %s\n", e.what());
    return 1;
  }
}

} // namespace mxi

// The program's entry, run by mxi (profile) -- apps/mxi.cc.
int mxi_profile_main(int argc, char **argv) {
  // Mirrored to mxi_profile.log in the working directory, as DIALS writes
  // dials.<program>.log; not for a run that only asks for help.
  if (!mxi::only_asks_for_help(argc, argv))
    mxi::mirror_to_log("mxi_profile.log");
  return mxi::run_profile(argc, argv);
}

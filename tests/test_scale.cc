#include <cmath>
#include <cstdint>
#include <map>
#include <random>
#include <set>
#include <tuple>

#include "../src/parallel.hh"
#include "../src/scale.hh"
#include "check.hh"

namespace mxi {

TEST(the_merged_intensity_is_the_weighted_least_squares_one) {
  // Two observations of one reflection: g = (1, 2), I = (10, 22), variances
  // (1, 4). <I> = (1*1*10 + 0.25*2*22) / (1*1 + 0.25*4) = 21 / 2 = 10.5.
  ScaleData data;
  data.intensity = {10.0, 22.0};
  data.variance = {1.0, 4.0};
  data.group = {0, 0};
  data.unique = {Miller{1, 2, 3}};
  data.outlier = {false, false};
  data.observation.resize(2);
  const std::vector<double> m = merged_intensities(data, {1.0, 2.0});
  check::close(m[0], 10.5, 1e-15, "10.5");
  data.outlier[1] = true;
  check::close(merged_intensities(data, {1.0, 2.0})[0], 10.0, 1e-15,
               "and an outlier takes no part");
}

namespace {

//: Observations made from a known model: 1500 reflections seen 6 to 10 times
//: each, across the scan and resolution, with absorption at random directions,
//: and noise of one per cent.
ScaleData planted(const ScaleModel &truth, std::uint32_t seed) {
  std::mt19937 rng(seed);
  std::uniform_real_distribution<double> uni(0.0, 1.0);
  std::exponential_distribution<double> strength(1.0 / 1000.0);
  std::normal_distribution<double> noise(0.0, 1.0);
  ScaleData data;
  std::vector<double> y;
  for (std::size_t h = 0; h < 1500; ++h) {
    data.unique.push_back(Miller{static_cast<std::int32_t>(h), 0, 0});
    const double inv_d2 =
        1.0 / 64.0 + uni(rng) * (1.0 / 2.25 - 1.0 / 64.0); // 8 to 1.5 A
    const double truth_i = 50.0 + strength(rng);
    const std::int32_t seen = 6 + static_cast<std::int32_t>(uni(rng) * 5.0);
    for (std::int32_t k = 0; k < seen; ++k) {
      ScaleObservation o;
      o.rotation = uni(rng);
      o.time = o.rotation;
      o.inv_2d2 = 0.5 * inv_d2;
      const Vec3 a{noise(rng), noise(rng), noise(rng)},
          b{noise(rng), noise(rng), noise(rng)};
      std::vector<double> ya, yb;
      real_spherical_harmonics(truth.shape().lmax, a.normalized(), &ya);
      real_spherical_harmonics(truth.shape().lmax, b.normalized(), &yb);
      for (std::size_t j = 0; j < ya.size(); ++j)
        o.absorption.push_back(0.5 * (ya[j] + yb[j]));
      const double g = truth.inverse_scale(o);
      const double sigma = 0.01 * g * truth_i;
      data.intensity.push_back(g * truth_i + sigma * noise(rng));
      data.variance.push_back(sigma * sigma);
      data.observation.push_back(std::move(o));
      data.group.push_back(h);
      data.outlier.push_back(false);
    }
  }
  return data;
}

} // namespace

TEST(a_planted_scale_decay_and_absorption_are_recovered) {
  ScaleModel truth({6, 5, 2});
  const double c[6] = {0.9, 1.05, 1.15, 1.0, 0.85, 1.05};
  const double b[5] = {1.0, 0.5, 0.0, -0.5,
                       -1.0}; // mean zero: its offset is unseen
  for (std::size_t i = 0; i < 6; ++i)
    truth.parameters[i] = c[i];
  for (std::size_t i = 0; i < 5; ++i)
    truth.parameters[truth.first_decay() + i] = b[i];
  for (std::size_t k = 0; k < 8; ++k)
    truth.parameters[truth.first_absorption() + k] =
        0.02 * std::cos(1.3 * k + 0.4);
  truth.normalise();
  const ScaleData data = planted(truth, 7);

  ScaleModel fit({6, 5, 2});
  const ScaleFitResult r = fit_scale_model(fit, data);
  check::is_true(r.converged, "converged in " + std::to_string(r.iterations));
  check::is_true(r.target_end < r.target_start, "and lowered the target");
  // The scale's shape, which is all that is seen: both normalised to mean one.
  double worst_c = 0.0, worst_b = 0.0, worst_p = 0.0;
  for (std::size_t i = 0; i < 6; ++i)
    worst_c =
        std::fmax(worst_c, std::abs(fit.parameters[i] - truth.parameters[i]));
  // B up to a common offset, which the merged intensities absorb.
  double off = 0.0;
  for (std::size_t i = 0; i < 5; ++i)
    off += (fit.parameters[fit.first_decay() + i] -
            truth.parameters[truth.first_decay() + i]) /
           5.0;
  for (std::size_t i = 0; i < 5; ++i)
    worst_b = std::fmax(worst_b,
                        std::abs(fit.parameters[fit.first_decay() + i] - off -
                                 truth.parameters[truth.first_decay() + i]));
  for (std::size_t k = 0; k < 8; ++k)
    worst_p = std::fmax(
        worst_p, std::abs(fit.parameters[fit.first_absorption() + k] -
                          truth.parameters[truth.first_absorption() + k]));
  check::is_true(worst_c < 0.003, "the scale, to " + std::to_string(worst_c));
  check::is_true(worst_b < 0.05,
                 "the relative B, to " + std::to_string(worst_b) + " A^2");
  check::is_true(worst_p < 0.003,
                 "the absorption surface, to " + std::to_string(worst_p));
}

// The tie of the scale to its sweep's level (item 71) decides only what the
// data leave open: a planted scale varying by 30% across the sweep, which the
// equivalents hold, is recovered through it at mxi_scale's default weight as
// it is without -- the data overrule the tie.
TEST(a_planted_varying_scale_is_recovered_through_the_tie_to_its_level) {
  ScaleModel truth({6, 5, 0});
  const double c[6] = {0.85, 1.05, 1.15, 1.0, 0.85, 1.1};
  for (std::size_t i = 0; i < 6; ++i)
    truth.parameters[i] = c[i];
  truth.normalise();
  const ScaleData data = planted(truth, 7);
  ScaleFitOptions options;
  options.scale_restraint = 1.0;
  ScaleModel fit({6, 5, 0});
  const ScaleFitResult r = fit_scale_model(fit, data, options);
  check::is_true(r.converged, "converged in " + std::to_string(r.iterations));
  double worst = 0.0;
  for (std::size_t i = 0; i < 6; ++i)
    worst = std::fmax(worst, std::abs(fit.parameters[i] - truth.parameters[i]));
  check::is_true(worst < 0.003, "the scale, to " + std::to_string(worst));
}

TEST(fitting_selects_whole_groups_until_both_thresholds_are_met) {
  ScaleModel truth({6, 0, 0});
  const ScaleData data = planted(truth, 3);
  const std::vector<std::size_t> s = select_for_fitting(data, 200, 3000);
  std::vector<std::size_t> count(data.unique.size(), 0),
      total(data.unique.size(), 0);
  for (std::size_t i : s)
    ++count[data.group[i]];
  for (std::size_t i = 0; i < data.size(); ++i)
    ++total[data.group[i]];
  std::size_t groups = 0;
  bool whole = true;
  for (std::size_t h = 0; h < count.size(); ++h) {
    if (count[h] == 0)
      continue;
    ++groups;
    whole = whole && count[h] == total[h];
  }
  check::is_true(whole, "every group taken is taken whole");
  check::is_true(groups >= 200 && s.size() >= 3000, "both thresholds met");
  check::is_true(s.size() < data.size(),
                 "and not everything, when that is enough");
}

namespace {

//: Groups of one reflection seen `seen` times with unit scales, true
//: intensities from 100 to 10000, reported variances I (as counting would
//: give), and true noise a^2 (I + (b I)^2).
ScaleData plain(std::size_t groups, std::int32_t seen, double a, double b,
                std::uint32_t seed) {
  std::mt19937 rng(seed);
  std::uniform_real_distribution<double> uni(0.0, 1.0);
  std::normal_distribution<double> noise(0.0, 1.0);
  ScaleData data;
  for (std::size_t h = 0; h < groups; ++h) {
    data.unique.push_back(Miller{static_cast<std::int32_t>(h), 1, 0});
    const double truth = 100.0 * std::pow(100.0, uni(rng));
    for (std::int32_t k = 0; k < seen; ++k) {
      const double sigma = a * std::sqrt(truth + b * b * truth * truth);
      const double i = truth + sigma * noise(rng);
      data.intensity.push_back(i);
      data.variance.push_back(std::fmax(truth, 1.0));
      data.variance_before.push_back(std::fmax(truth, 1.0));
      data.observation.emplace_back();
      data.group.push_back(h);
      data.outlier.push_back(false);
    }
  }
  return data;
}

} // namespace

TEST(the_outliers_planted_are_the_outliers_found) {
  ScaleData data = plain(400, 6, 1.0, 0.0, 11);
  const std::vector<std::size_t> planted_at = {5, 101, 777, 1500, 2203};
  for (std::size_t i : planted_at)
    data.intensity[i] *= 3.0;
  const std::vector<double> g(data.size(), 1.0);
  const std::size_t n = reject_outliers(data, g);
  check::equal(static_cast<std::int64_t>(n), 5, "five flagged");
  for (std::size_t i : planted_at)
    check::is_true(data.outlier[i], "each planted one: " + std::to_string(i));
}

TEST(a_planted_error_model_is_recovered) {
  // Reported variances I; true noise 1.3^2 (I + (0.03 I)^2).
  ScaleData data = plain(3000, 8, 1.3, 0.03, 5);
  const ErrorModel em =
      refine_error_model(data, std::vector<double>(data.size(), 1.0));
  check::is_true(em.used > 20000,
                 "most observations judged it: " + std::to_string(em.used));
  check::is_true(std::abs(em.a - 1.3) < 0.04, "a = " + std::to_string(em.a));
  check::is_true(std::abs(em.b - 0.03) < 0.004, "b = " + std::to_string(em.b));
  apply_error_model(data, em);
  apply_error_model(data, em);
  check::close(data.variance[0],
               em.a * em.a *
                   (data.variance_before[0] +
                    em.b * em.b * data.intensity[0] * data.intensity[0]),
               1e-9 * data.variance[0], "applying it twice does not compound");
}

TEST(the_error_model_is_unbiased_in_pairs) {
  // Every reflection seen twice, where eqn 12's prefactor -- dials.scale's --
  // would leave the deviations' spread at a half and return a = 0.65 for 1.3.
  // The exact variance of a deviation from a mean it is part of does not.
  ScaleData data = plain(15000, 2, 1.3, 0.03, 8);
  const ErrorModel em =
      refine_error_model(data, std::vector<double>(data.size(), 1.0));
  check::is_true(std::abs(em.a - 1.3) < 0.05, "a = " + std::to_string(em.a));
  check::is_true(std::abs(em.b - 0.03) < 0.006, "b = " + std::to_string(em.b));
}

TEST(a_large_fractional_error_is_b_not_a) {
  // Graeme's 6S0R: strong reflections out by a tenth of their intensity, the
  // weak ones as integration said. The slope of every observation's normal
  // probability plot had taken that as a = 4.81, b = 0.023 -- the weak ones'
  // sigmas five times over. By regression across intensity bins: b.
  // Intensities from 10 to 10000, as real data run: where counting statistics
  // still lead, at the weak end, a is decided; b at the strong.
  std::mt19937 rng(6);
  std::uniform_real_distribution<double> uni(0.0, 1.0);
  std::normal_distribution<double> noise(0.0, 1.0);
  ScaleData data;
  for (std::size_t h = 0; h < 4000; ++h) {
    data.unique.push_back(Miller{static_cast<std::int32_t>(h), 1, 0});
    const double truth = 10.0 * std::pow(1000.0, uni(rng));
    for (std::int32_t k = 0; k < 8; ++k) {
      const double sigma = std::sqrt(truth + 0.15 * 0.15 * truth * truth);
      data.intensity.push_back(truth + sigma * noise(rng));
      data.variance.push_back(truth);
      data.variance_before.push_back(truth);
      data.observation.emplace_back();
      data.group.push_back(h);
      data.outlier.push_back(false);
    }
  }
  const ErrorModel em =
      refine_error_model(data, std::vector<double>(data.size(), 1.0));
  check::is_true(std::abs(em.a - 1.0) < 0.1, "a = " + std::to_string(em.a));
  check::is_true(std::abs(em.b - 0.15) < 0.015, "b = " + std::to_string(em.b));
}

namespace {

// Planted for the split error model: a background's variance B and a signal's
// truth, as integration writes them, the noise a_bg^2 B + a^2 truth + (a b
// truth)^2; through model_variances, as mxi_scale goes.
ScaleData planted_split(double a_bg, double a, double b, std::uint32_t seed) {
  std::mt19937 rng(seed);
  std::uniform_real_distribution<double> uni(0.0, 1.0);
  std::normal_distribution<double> noise(0.0, 1.0);
  ScaleData data;
  const double B = 40.0;
  for (std::size_t h = 0; h < 6000; ++h) {
    data.unique.push_back(Miller{static_cast<std::int32_t>(h), 1, 0});
    const double truth = std::pow(10000.0, uni(rng));
    for (std::int32_t k = 0; k < 7; ++k) {
      const double var =
          a_bg * a_bg * B + a * a * (truth + b * b * truth * truth);
      data.intensity.push_back(truth + std::sqrt(var) * noise(rng));
      data.variance.push_back(B + truth);
      data.variance_before.push_back(B + truth);
      data.variance_background.push_back(B);
      data.factor.push_back(1.0);
      data.observation.emplace_back();
      data.group.push_back(h);
      data.outlier.push_back(false);
    }
  }
  data.has_background = true;
  model_variances(data, std::vector<double>(data.size(), 1.0));
  return data;
}

} // namespace

TEST(the_error_model_split_keeps_the_background_and_inflates_the_signal) {
  // 6S0R's case: strong reflections far out, weak ones near right. One a for
  // both had made the weak ones' sigmas three and a half times too large.
  const ScaleData data = planted_split(1.0, 3.0, 0.02, 41);
  const ErrorModel em =
      refine_error_model(data, std::vector<double>(data.size(), 1.0));
  check::is_true(em.split, "split");
  check::is_true(std::abs(em.a_bg - 1.0) < 0.15,
                 "the background's a = " + std::to_string(em.a_bg));
  check::is_true(std::abs(em.a - 3.0) < 0.2,
                 "the signal's a = " + std::to_string(em.a));
  check::is_true(std::abs(em.b - 0.02) < 0.01, "b = " + std::to_string(em.b));
}

TEST(the_error_model_split_is_one_a_where_one_a_is_true) {
  // Every variance inflated alike: the split finds one a, today's model.
  const ScaleData data = planted_split(1.3, 1.3, 0.03, 43);
  const ErrorModel em =
      refine_error_model(data, std::vector<double>(data.size(), 1.0));
  check::is_true(std::abs(em.a_bg - 1.3) < 0.12 && std::abs(em.a - 1.3) < 0.1,
                 "a_bg = " + std::to_string(em.a_bg) +
                     ", a = " + std::to_string(em.a));
}

TEST(the_error_model_keeps_the_strong_reflections_term_whatever_a_is) {
  // Graeme's P 41 21 2, scaled with --d-min-auto: cut to 1.76 A the fit gave
  // a^2 near nothing and a^2 b^2 as before, and b, derived as their ratio's
  // root, was capped at 0.5 -- the strong reflections' variance, a^2 b^2 I^2,
  // made a thousandth of what was fitted; the next fit started at a target of
  // 3.6 million and the scales went negative. Planted so: the signal's term
  // all but nothing, the strong reflections 20 per cent out, a b 0.2 -- where
  // a^2, ill determined beside a^2 b^2, comes out some 0.04 and b must be
  // near 1. (At 9 per cent b came out 0.47, under the cap by chance.)
  const ScaleData data = planted_split(1.0, 0.02, 10.0, 47);
  const ErrorModel em =
      refine_error_model(data, std::vector<double>(data.size(), 1.0));
  check::is_true(em.split, "split");
  check::is_true(std::abs(em.a * em.b - 0.2) < 0.03,
                 "a b, the strong reflections' fraction = " +
                     std::to_string(em.a * em.b));
}

TEST(an_inconsistent_pair_is_rejected_whole_and_a_consistent_one_kept) {
  // Which of two is wrong cannot be said; if they disagree beyond zmax,
  // neither can be trusted. Kept whole, (0 0 4) of Graeme's P 41 21 2 -- near
  // the rotation axis, its four observations once corrected 3458 +- 9, -3 +-
  // 0.3 and two near 28500 -- was a pair left at 3458 and -3, a fit's
  // starting target 358 thousand where 210 was usual, the scales negative.
  ScaleData data;
  const auto add = [&](std::size_t h, double i, double sigma) {
    data.intensity.push_back(i);
    data.variance.push_back(sigma * sigma);
    data.group.push_back(h);
    data.outlier.push_back(false);
  };
  for (std::int32_t h = 0; h < 3; ++h)
    data.unique.push_back(Miller{h, 0, 4});
  add(0, 100.0, 1.0); // 70 sigma apart
  add(0, 200.0, 1.0);
  add(1, 100.0, 10.0); // within their errors
  add(1, 105.0, 10.0);
  add(2, 3458.0, 9.0); // (0 0 4)
  add(2, -3.0, 0.3);
  add(2, 28500.0, 25.0);
  add(2, 28700.0, 25.0);
  const std::vector<double> g(data.intensity.size(), 1.0);
  reject_outliers(data, g);
  check::is_true(data.outlier[0] && data.outlier[1], "the pair apart, both");
  check::is_true(!data.outlier[2] && !data.outlier[3],
                 "the pair agreeing, kept");
  std::size_t left = 0;
  for (std::size_t i = 4; i < 8; ++i)
    left += data.outlier[i] ? 0 : 1;
  check::is_true(left != 2 || std::abs(data.intensity[4] - data.intensity[5]) <
                                  1.0, // never 3458 and -3 left together
                 "no inconsistent pair of (0 0 4) left");
  check::is_true(!(!data.outlier[4] && !data.outlier[5]),
                 "3458 and -3 not both kept");
}

TEST(the_intensity_combination_chosen_is_better_than_either_alone) {
  // Profile fitting less noisy for weak spots and five per cent wrong, at
  // random, for strong ones; summation counting-noisy throughout. The best
  // crossover is neither extreme.
  std::mt19937 rng(9);
  std::uniform_real_distribution<double> uni(0.0, 1.0);
  std::normal_distribution<double> noise(0.0, 1.0);
  ScaleData data;
  for (std::size_t h = 0; h < 3000; ++h) {
    data.unique.push_back(Miller{static_cast<std::int32_t>(h), 2, 0});
    const double truth = 10.0 * std::pow(3000.0, uni(rng));
    for (std::int32_t k = 0; k < 6; ++k) {
      const double ss = std::sqrt(truth + 200.0), sp = 0.5 * ss;
      const double sum = truth + ss * noise(rng);
      const double prf =
          truth * (truth > 3000.0 ? 1.0 + 0.05 * noise(rng) : 1.0) +
          sp * noise(rng);
      data.sum.push_back(sum);
      data.sum_variance.push_back(ss * ss);
      data.prf.push_back(prf);
      data.prf_variance.push_back(sp * sp);
      data.has_sum.push_back(true);
      data.intensity.push_back(prf);
      data.variance.push_back(sp * sp);
      data.variance_before.push_back(sp * sp);
      data.observation.emplace_back();
      data.group.push_back(h);
      data.outlier.push_back(false);
    }
  }
  const std::vector<double> g(data.size(), 1.0);
  combine_intensities(data, 0.0);
  const double r_prf = rmeas(data, g);
  combine_intensities(data, HUGE_VAL);
  const double r_sum = rmeas(data, g);
  const double chosen = choose_intensity_combination(data, g);
  const double r_best = rmeas(data, g);
  check::is_true(chosen > 0.0 && std::isfinite(chosen),
                 "a crossover, not either alone: " + std::to_string(chosen));
  check::is_true(r_best < r_prf && r_best < r_sum,
                 "Rmeas " + std::to_string(r_best) + " against profile " +
                     std::to_string(r_prf) + " and summation " +
                     std::to_string(r_sum));
}

TEST(writing_the_scaling_keeps_every_flag_already_there) {
  // int_column() makes a column of zeroes; used for the flags, it wiped every
  // flag integration had set from a scaled table.
  Table t;
  t.nrows = 3;
  Column &f = t.int_column("flags", "std::size_t", 1);
  f.ints = {flag::kIntegratedSum | flag::kIntegratedPrf, flag::kIntegratedPrf,
            flag::kIntegratedSum};
  ScaleData data;
  data.row = {0, 1};
  data.intensity = {10.0, 20.0};
  data.variance = {1.0, 4.0};
  data.outlier = {false, true};
  write_scaling(t, data, {2.0, 0.5}, {0.01, 0.04});
  const Column &out = t.at("flags");
  check::is_true(out.ints[0] == (flag::kIntegratedSum | flag::kIntegratedPrf |
                                 flag::kScaled),
                 "integration's flags kept, and scaled added");
  check::is_true(out.ints[1] ==
                     (flag::kIntegratedPrf | flag::kOutlierInScaling),
                 "an outlier in scaling, its flags kept");
  check::is_true(out.ints[2] ==
                     (flag::kIntegratedSum | flag::kExcludedForScaling),
                 "a row not scaled is excluded, its flags kept");
  check::close(t.at("inverse_scale_factor").real(0, 0), 2.0, 0.0,
               "the scale written");
  check::close(t.at("inverse_scale_factor").real(2, 0), 1.0, 0.0,
               "one where not scaled");
}

TEST(the_scale_uncertainties_are_what_repeating_the_experiment_gives) {
  // The geometry fixed and the noise drawn afresh forty times: the spread of
  // the fitted g at five places across the scan, against the variance the
  // covariance predicts for it. Forty repeats know a variance to about 22 per
  // cent, so the ratio averaged over the five must lie within [0.7, 1.4].
  ScaleModel truth({6, 5, 0});
  const double c[6] = {0.9, 1.05, 1.15, 1.0, 0.85, 1.05};
  for (std::size_t i = 0; i < 6; ++i)
    truth.parameters[i] = c[i];
  for (std::size_t i = 0; i < 5; ++i)
    truth.parameters[truth.first_decay() + i] =
        0.5 - 0.25 * static_cast<double>(i);
  truth.normalise();
  std::mt19937 geometry(4);
  std::uniform_real_distribution<double> uni(0.0, 1.0);
  std::exponential_distribution<double> strength(1.0 / 1000.0);
  std::vector<ScaleObservation> where;
  std::vector<std::size_t> group;
  std::vector<double> truth_i;
  for (std::size_t h = 0; h < 800; ++h) {
    const double inv_d2 =
        1.0 / 64.0 + uni(geometry) * (1.0 / 2.25 - 1.0 / 64.0);
    truth_i.push_back(50.0 + strength(geometry));
    const std::int32_t seen =
        6 + static_cast<std::int32_t>(uni(geometry) * 5.0);
    for (std::int32_t k = 0; k < seen; ++k) {
      ScaleObservation o;
      o.rotation = uni(geometry);
      o.time = o.rotation;
      o.inv_2d2 = 0.5 * inv_d2;
      where.push_back(o);
      group.push_back(h);
    }
  }
  ScaleData probes;
  for (double r : {0.05, 0.3, 0.5, 0.7, 0.95}) {
    ScaleObservation o;
    o.rotation = r;
    o.time = r;
    o.inv_2d2 = 1.0 / 8.0; // 2 A
    probes.observation.push_back(o);
  }
  const std::size_t np = probes.observation.size();
  probes.intensity.assign(np, 0.0); // size() counts these
  std::vector<double> sum(np, 0.0), sum2(np, 0.0), predicted(np, 0.0);
  const std::int32_t repeats = 40;
  for (std::int32_t rep = 0; rep < repeats; ++rep) {
    std::mt19937 rng(100 + static_cast<std::uint32_t>(rep));
    std::normal_distribution<double> noise(0.0, 1.0);
    ScaleData data;
    for (std::size_t h = 0; h < 800; ++h)
      data.unique.push_back(Miller{static_cast<std::int32_t>(h), 3, 0});
    for (std::size_t i = 0; i < where.size(); ++i) {
      const double g = truth.inverse_scale(where[i]);
      const double sigma = 0.02 * g * truth_i[group[i]];
      data.intensity.push_back(g * truth_i[group[i]] + sigma * noise(rng));
      data.variance.push_back(sigma * sigma);
      data.observation.push_back(where[i]);
      data.group.push_back(group[i]);
      data.outlier.push_back(false);
    }
    ScaleModel fit({6, 5, 0});
    fit_scale_model(fit, data);
    const ParameterCovariance cov = parameter_covariance(fit, data, {}, {});
    check::is_true(cov.ok, "the covariance could be formed");
    const std::vector<double> v = inverse_scale_variances(fit, probes, cov);
    for (std::size_t p = 0; p < np; ++p) {
      const double g = fit.inverse_scale(probes.observation[p]);
      sum[p] += g;
      sum2[p] += g * g;
      predicted[p] += v[p] / repeats;
    }
  }
  double ratio = 0.0;
  std::string each;
  for (std::size_t p = 0; p < np; ++p) {
    const double mean = sum[p] / repeats;
    const double empirical =
        (sum2[p] / repeats - mean * mean) * repeats / (repeats - 1.0);
    ratio += empirical / predicted[p] / static_cast<double>(np);
    each += " " + std::to_string(empirical / predicted[p]).substr(0, 5);
  }
  check::is_true(ratio > 0.7 && ratio < 1.4,
                 "repeated over predicted variance " + std::to_string(ratio) +
                     ", each" + each);
}

TEST(merging_statistics_with_friedel_mates_apart_are_what_the_hand_says) {
  // One acentric reflection, I+ = {10, 12} and I- = {20, 22}, and one centric,
  // {5, 7}, which stays one group with mates apart. Unit scales and variances.
  ScaleData data;
  data.unique = {Miller{1, 2, 3}, Miller{0, 0, 2}};
  data.centric = {false, true};
  data.intensity = {10, 12, 20, 22, 5, 7};
  data.variance.assign(6, 1.0);
  data.group = {0, 0, 0, 0, 1, 1};
  data.plus = {true, true, false, false, true, false};
  data.outlier.assign(6, false);
  data.observation.resize(6);
  const MergingShell m =
      merge_groups(data, std::vector<double>(6, 1.0), {0, 1});
  check::equal(static_cast<std::int64_t>(m.observations), 6,
               "six observations");
  check::equal(static_cast<std::int64_t>(m.unique), 2, "of two reflections");
  // Merged: means 16 and 6. Deviations 6+4+4+6 = 20 and 1+1 = 2, over 64 + 12.
  check::close(m.rmerge, 22.0 / 76.0, 1e-14, "Rmerge(I) = 22/76");
  // Apart: 1+1 and 1+1 for the pair, the centric's 2 unchanged.
  check::close(m.rmerge_anom, 6.0 / 76.0, 1e-14, "Rmerge(I+/-) = 6/76");
  check::close(m.rmeas_anom,
               (std::sqrt(2.0) * 4.0 + std::sqrt(2.0) * 2.0) / 76.0, 1e-14,
               "Rmeas(I+/-), sqrt(n/(n-1)) = sqrt 2 for each pair");
  check::close(m.anom_multiplicity, 2.0, 1e-14,
               "six observations over three groups apart");
  check::equal(static_cast<std::int64_t>(m.anomalous_pairs), 1,
               "one acentric pair");
  // dI = 11 - 21, sigma(dI) = sqrt(1/2 + 1/2) = 1.
  check::close(m.di_over_sig_di, 10.0, 1e-14, "dI / sigma(dI) = 10");
  const double df = std::sqrt(11.0) - std::sqrt(21.0);
  check::close(m.df_over_f, std::sqrt(2.0 * df * df / 32.0), 1e-14,
               "dF/F = sqrt(2 (F+ - F-)^2 / (F+^2 + F-^2))");
  check::close(m.mean_i, (16.0 + 6.0) / 2.0, 1e-14,
               "the mean merged intensity");
  check::close(m.i_over_sigma, (16.0 / 0.5 + 6.0 / std::sqrt(0.5)) / 2.0, 1e-12,
               "and I/sigma, sigma(<I>) = 1/sqrt(n) at unit variance");
}

TEST(scaling_gives_the_same_answer_on_any_number_of_threads) {
  // A fit, outlier rejection, the error model and the covariance, on one thread
  // and on four: every number the same, bit for bit. The work is cut into a
  // fixed number of blocks and combined in block order, whatever the count.
  ScaleModel truth({6, 5, 2});
  const double c[6] = {0.9, 1.05, 1.15, 1.0, 0.85, 1.05};
  for (std::size_t i = 0; i < 6; ++i)
    truth.parameters[i] = c[i];
  truth.normalise();
  const auto run = [&](std::size_t threads) {
    set_parallel_threads(threads);
    ScaleData data = planted(truth, 17);
    data.variance_before = data.variance;
    ScaleModel fit({6, 5, 2});
    fit_scale_model(fit, data);
    std::vector<double> g = inverse_scales(fit, data);
    const std::size_t flagged = reject_outliers(data, g);
    const ErrorModel em = refine_error_model(data, g);
    const ParameterCovariance cov = parameter_covariance(fit, data, {}, {});
    set_parallel_threads(0);
    return std::make_tuple(fit.parameters, flagged, em.a, em.b, cov.matrix, g);
  };
  const auto one = run(1), four = run(4);
  check::is_true(std::get<0>(one) == std::get<0>(four), "the parameters");
  check::is_true(std::get<1>(one) == std::get<1>(four), "the outliers");
  check::is_true(std::get<2>(one) == std::get<2>(four) &&
                     std::get<3>(one) == std::get<3>(four),
                 "the error model");
  check::is_true(std::get<4>(one) == std::get<4>(four), "the covariance");
  check::is_true(std::get<5>(one) == std::get<5>(four), "every inverse scale");
}

TEST(with_anomalous_a_real_friedel_difference_is_neither_noise_nor_outliers) {
  // Each reflection's I(+) and I(-) differ by +-10 per cent -- a strong
  // anomalous signal -- with noise planted at a = 1.3, b = 0.03, four of each
  // mate. Merged, the difference is the error model's and outlier rejection's
  // to explain: the error model takes it as a fractional error, b near the
  // difference (it was a, near 3.2, before the fit by regression), and outlier
  // rejection throws away the observations with the largest anomalous
  // differences. Kept apart, the planted model comes back.
  std::mt19937 rng(31);
  std::uniform_real_distribution<double> uni(0.0, 1.0);
  std::normal_distribution<double> noise(0.0, 1.0);
  const double a = 1.3, b = 0.03, delta = 0.10;
  ScaleData merged, apart;
  for (std::size_t h = 0; h < 3000; ++h) {
    merged.unique.push_back(Miller{static_cast<std::int32_t>(h), 1, 0});
    apart.unique.push_back(Miller{static_cast<std::int32_t>(h), 1, 0});
    apart.unique.push_back(Miller{static_cast<std::int32_t>(h), 1, 0});
    merged.centric.push_back(false);
    apart.centric.push_back(false);
    apart.centric.push_back(false);
    const double truth = 100.0 * std::pow(100.0, uni(rng));
    for (std::int32_t k = 0; k < 8; ++k) {
      const bool plus = k < 4;
      const double mean = truth * (plus ? 1.0 + delta : 1.0 - delta);
      const double sigma = a * std::sqrt(mean + b * b * mean * mean);
      const double i = mean + sigma * noise(rng);
      for (ScaleData *d : {&merged, &apart}) {
        d->intensity.push_back(i);
        d->variance.push_back(std::fmax(mean, 1.0));
        d->variance_before.push_back(std::fmax(mean, 1.0));
        d->observation.emplace_back();
        d->outlier.push_back(false);
        d->plus.push_back(plus);
      }
      merged.group.push_back(h);
      apart.group.push_back(2 * h + (plus ? 0 : 1));
    }
  }
  const std::vector<double> g(merged.size(), 1.0);
  const ErrorModel em_merged = refine_error_model(merged, g);
  const ErrorModel em_apart = refine_error_model(apart, g);
  ScaleData merged_rejected = merged, apart_rejected = apart;
  const std::size_t out_merged = reject_outliers(merged_rejected, g);
  const std::size_t out_apart = reject_outliers(apart_rejected, g);
  // Merged, the fit by regression takes the difference as what it acts like,
  // a fractional error, b near the difference -- where the slope of every
  // observation's normal probability plot had made it a, near 3.2, every
  // sigma inflated (docs/scaling.md, "The error model's fit, by regression").
  check::is_true(
      em_merged.a < 1.6 && em_merged.b > 0.06 && em_merged.b < 0.15,
      "merged, the difference is b, not a: a = " + std::to_string(em_merged.a) +
          ", b = " + std::to_string(em_merged.b));
  check::is_true(
      out_merged > 10 * out_apart,
      "and is thrown away as outliers: " + std::to_string(out_merged) +
          " against " + std::to_string(out_apart));
  check::is_true(std::abs(em_apart.a - a) < 0.1,
                 "kept apart, a = " + std::to_string(em_apart.a));
  check::is_true(std::abs(em_apart.b - b) < 0.006,
                 "and b = " + std::to_string(em_apart.b));
  check::is_true(out_apart < 500, "and the outliers are the noise's: " +
                                      std::to_string(out_apart));
}

TEST(with_anomalous_acentric_mates_are_apart_and_centric_ones_together) {
  // In P 2 the reflections with k = 0 are centric. Both mates of three of each
  // kind, each seen twice: with anomalous, an acentric reflection's mates are
  // separate groups, a centric one's are not, and the Friedel pairs the
  // statistics use are exactly the groups without anomalous.
  const SpaceGroup group = SpaceGroup::from_name("P 1 2 1");
  const std::vector<Miller> wanted = {
      {1, 2, 3}, {2, 1, 1},  {3, 4, -2}, // acentric
      {1, 0, 2}, {2, 0, -3}, {4, 0, 1}}; // centric
  std::vector<Miller> rows;
  for (const Miller &m : wanted)
    for (std::int32_t repeat = 0; repeat < 2; ++repeat) {
      rows.push_back(m);
      rows.push_back(Miller{-m[0], -m[1], -m[2]});
    }
  Table t;
  t.nrows = rows.size();
  Column &hkl = t.int_column("miller_index", "cctbx::miller::index<>", 3);
  Column &flags = t.int_column("flags", "std::size_t", 1);
  Column &d = t.real_column("d", "double", 1);
  Column &cal = t.real_column("xyzcal.px", "vec3<double>", 3);
  Column &pv = t.real_column("intensity.prf.value", "double", 1);
  Column &pvar = t.real_column("intensity.prf.variance", "double", 1);
  Column &sv = t.real_column("intensity.sum.value", "double", 1);
  Column &svar = t.real_column("intensity.sum.variance", "double", 1);
  for (std::size_t r = 0; r < rows.size(); ++r) {
    for (std::int32_t c = 0; c < 3; ++c)
      hkl.ints[r * 3 + c] = rows[r][static_cast<std::size_t>(c)];
    flags.ints[r] = flag::kIntegratedPrf | flag::kIntegratedSum;
    d.reals[r] = 2.0;
    cal.reals[r * 3 + 2] = 5.0 + static_cast<double>(r);
    pv.reals[r] = sv.reals[r] = 100.0 + static_cast<double>(r);
    pvar.reals[r] = svar.reals[r] = 100.0;
  }
  ExperimentList experiments;
  experiments.experiments.emplace_back();
  experiments.experiments[0].scan.first_image = 1;
  experiments.experiments[0].scan.last_image = 100;
  experiments.experiments[0].scan.osc_width = 0.1;
  const ScaleModelShape shape{3, 0, 0};
  ScaleDataOptions plain_options, anomalous_options;
  anomalous_options.anomalous = true;
  const ScaleData together =
      build_scale_data(experiments, t, group, shape, plain_options);
  const ScaleData apart =
      build_scale_data(experiments, t, group, shape, anomalous_options);
  check::equal(static_cast<std::int64_t>(together.unique.size()), 6,
               "six groups without");
  check::equal(static_cast<std::int64_t>(apart.unique.size()), 9,
               "nine with: each acentric reflection's mates apart, the centric "
               "ones not");
  check::is_true(apart.pair == together.group,
                 "the Friedel pairs are the groups without anomalous, "
                 "observation by observation");
  check::is_true(apart.stats_unique() == together.unique,
                 "and the statistics see the same symmetry-unique reflections");
  std::map<std::size_t, std::set<bool>> mates;
  for (std::size_t i = 0; i < apart.size(); ++i)
    mates[apart.group[i]].insert(apart.plus[i]);
  std::int32_t split = 0, whole = 0;
  for (const auto &[g, sides] : mates) {
    if (apart.centric[g]) {
      ++whole;
    } else {
      ++split;
      check::is_true(sides.size() == 1, "an acentric group holds one mate");
    }
  }
  check::equal(static_cast<std::int64_t>(split), 6,
               "three acentric reflections, two mates each");
  check::equal(static_cast<std::int64_t>(whole), 3, "three centric ones whole");
}

} // namespace mxi

namespace mxi {

TEST(several_sweeps_observations_each_take_their_own_sweeps_scan) {
  // Two sweeps of one crystal, the second's scan beginning at image 101: each
  // observation is its id's sweep's, its place in the rotation from that
  // sweep's own scan -- the second's frames 100 to 200 its fraction 0 to 1,
  // not 1 to 2 of the first's. And an id naming no experiment is refused, the
  // table and the list not belonging together.
  const SpaceGroup group = SpaceGroup::from_name("P 1");
  const std::vector<std::pair<std::int32_t, double>> rows = {
      {0, 25.0}, {0, 75.0}, {1, 125.0}, {1, 175.0}};
  Table t;
  t.nrows = rows.size();
  Column &hkl = t.int_column("miller_index", "cctbx::miller::index<>", 3);
  Column &flags = t.int_column("flags", "std::size_t", 1);
  Column &id = t.int_column("id", "int", 1);
  Column &d = t.real_column("d", "double", 1);
  Column &cal = t.real_column("xyzcal.px", "vec3<double>", 3);
  Column &pv = t.real_column("intensity.prf.value", "double", 1);
  Column &pvar = t.real_column("intensity.prf.variance", "double", 1);
  Column &sv = t.real_column("intensity.sum.value", "double", 1);
  Column &svar = t.real_column("intensity.sum.variance", "double", 1);
  for (std::size_t r = 0; r < rows.size(); ++r) {
    hkl.ints[r * 3] = 1 + static_cast<std::int32_t>(r);
    hkl.ints[r * 3 + 1] = 2;
    hkl.ints[r * 3 + 2] = 3;
    flags.ints[r] = flag::kIntegratedPrf | flag::kIntegratedSum;
    id.ints[r] = rows[r].first;
    d.reals[r] = 2.0;
    cal.reals[r * 3 + 2] = rows[r].second;
    pv.reals[r] = sv.reals[r] = 100.0;
    pvar.reals[r] = svar.reals[r] = 100.0;
  }
  ExperimentList experiments;
  for (std::int32_t s = 0; s < 2; ++s) {
    experiments.experiments.emplace_back();
    Scan &scan = experiments.experiments.back().scan;
    scan.first_image = 1 + 100 * s;
    scan.last_image = 100 + 100 * s;
    scan.z_offset = static_cast<double>(scan.first_image - 1);
    scan.osc_width = 0.1;
  }
  const ScaleData data =
      build_scale_data(experiments, t, group, ScaleModelShape{3, 0, 0});
  check::equal(static_cast<std::int64_t>(data.size()), 4,
               "every sweep's observations");
  for (std::size_t k = 0; k < data.size(); ++k) {
    const std::size_t r = data.row[k];
    check::equal(static_cast<std::int64_t>(data.observation[k].sweep),
                 static_cast<std::int64_t>(rows[r].first),
                 "each its id's sweep");
  }
  check::close(data.observation[0].rotation, 0.25, 1e-12,
               "the first's frame 25: a quarter");
  check::close(
      data.observation[2].rotation, 0.25, 1e-12,
      "the second's frame 125: a quarter of its own, not of the first's");
  check::close(data.observation[3].rotation, 0.75, 1e-12,
               "the second's frame 175");
  // Images left out (mxi_scale --exclude), numbered as the file's: the
  // second sweep's frame 125 is its image 126, whatever image it begins at --
  // 26 of the first; two ranges together, each its own experiment's.
  ScaleDataOptions leave;
  leave.exclude = {{1, 120, 130}, {0, 70, 80}};
  const ScaleData kept =
      build_scale_data(experiments, t, group, ScaleModelShape{3, 0, 0}, leave);
  check::equal(static_cast<std::int64_t>(kept.size()), 2, "two left out");
  for (std::size_t k = 0; k < kept.size(); ++k)
    check::is_true(kept.row[k] == 0 || kept.row[k] == 3,
                   "image 26 of the first and 176 of the second kept");
  leave.exclude = {{0, 120, 130}};
  check::equal(static_cast<std::int64_t>(
                   build_scale_data(experiments, t, group,
                                    ScaleModelShape{3, 0, 0}, leave)
                       .size()),
               4, "another experiment's images are not this one's");
  // An overload in the foreground -- Overloaded, the sum lost -- is left out,
  // as dials.scale leaves it out; one in the background alone, still summed,
  // is kept; a gap in the foreground, fitted and not summed, is kept, as
  // before (github.com/graeme-winter/mxi/issues/1).
  flags.ints[0] = flag::kIntegratedPrf | flag::kOverloaded |
                  flag::kForegroundIncludesBadPixels;
  flags.ints[1] =
      flag::kIntegratedPrf | flag::kIntegratedSum | flag::kOverloaded;
  flags.ints[2] = flag::kIntegratedPrf | flag::kForegroundIncludesBadPixels;
  const ScaleData overloads =
      build_scale_data(experiments, t, group, ScaleModelShape{3, 0, 0});
  check::equal(static_cast<std::int64_t>(overloads.size()), 3,
               "the foreground's overload left out, the rest kept");
  check::equal(static_cast<std::int64_t>(overloads.overloaded_left_out), 1,
               "and counted");
  for (std::size_t k = 0; k < overloads.size(); ++k)
    check::is_true(overloads.row[k] != 0, "row 0 is the one left out");
  for (std::size_t r = 0; r < 3; ++r)
    flags.ints[r] = flag::kIntegratedPrf | flag::kIntegratedSum;
  id.ints[3] = 2;
  bool refused = false;
  try {
    build_scale_data(experiments, t, group, ScaleModelShape{3, 0, 0});
  } catch (const std::runtime_error &) {
    refused = true;
  }
  check::is_true(refused, "an id naming no experiment is refused");
}

} // namespace mxi

namespace mxi {

TEST(variances_from_the_model_leave_the_merged_mean_unbiased) {
  // Weak reflections, true intensity 0.5 counts on a background of 2, counted
  // with Poisson noise, thirty observations of each of two thousand. Each
  // observation's own variance -- its counted signal, max(I, 0), plus the
  // background, as integration's from expected counts -- moves with its own
  // noise, and the inverse-variance weighted mean leans low. From the model,
  // the background plus the model's intensity the same for every observation
  // of a reflection: unbiased (docs/integration.md, "The fitted variance").
  std::mt19937 rng(11);
  const double truth = 0.5, background = 2.0;
  const std::size_t groups = 2000, each = 30, n = groups * each;
  ScaleData data;
  data.observation.resize(n);
  for (std::size_t h = 0; h < groups; ++h) {
    data.unique.push_back(Miller{static_cast<std::int32_t>(h) + 1, 0, 0});
    for (std::size_t k = 0; k < each; ++k) {
      std::poisson_distribution<std::int32_t> counts(background + truth);
      const double I = counts(rng) - background;
      data.intensity.push_back(I);
      const double own = std::fmax(I, 0.0) + background;
      data.variance.push_back(own);
      data.variance_before.push_back(own);
      data.group.push_back(h);
      data.outlier.push_back(false);
      data.factor.push_back(1.0);
      data.variance_background.push_back(background);
    }
  }
  data.has_background = true;
  const std::vector<double> g(n, 1.0);
  // The merged mean's bias, in its own sigma: averaged over the reflections.
  const auto bias = [&]() {
    const std::vector<double> m = merged_intensities(data, g);
    double sum = 0.0;
    for (std::size_t h = 0; h < groups; ++h) {
      double w = 0.0;
      for (std::size_t k = 0; k < each; ++k)
        w += 1.0 / data.variance[h * each + k];
      sum += (m[h] - truth) * std::sqrt(w);
    }
    return sum / static_cast<double>(groups);
  };
  const double before = bias();
  check::is_true(before < -0.2, "each its own: the mean leans low, " +
                                    std::to_string(before) + " sigma");
  check::is_true(model_variances(data, g), "the model's variances taken");
  model_variances(data, g); // again, on the model's own means
  const double after = bias();
  check::is_true(std::fabs(after) < 0.1, "from the model: unbiased, " +
                                             std::to_string(after) + " sigma");
}

} // namespace mxi

// The profile model, against spots whose angular spread is known in advance.
//
// Matching dials.integrate's number is not by itself evidence of a correct
// estimator -- there are enough knobs in the recipe that a wrong one can be
// tuned onto a right answer. So these tests plant a spread and check it comes
// back, which is a statement about the estimator rather than about agreement.

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <random>
#include <vector>

#include "../src/parallel.hh"
#include "../src/profile_grid.hh"
#include "../src/profile_model.hh"
#include "../src/shoebox.hh"
#include "check.hh"

namespace mxi {

namespace {

// A flat panel square to the beam, so the geometry is checkable by hand.
Experiment simple_experiment(double distance) {
  Experiment e;
  e.beam.direction = {0.0, 0.0, 1.0};
  e.beam.wavelength = 1.0;
  Panel p;
  p.fast = {1.0, 0.0, 0.0};
  p.slow = {0.0, 1.0, 0.0};
  p.pixel_size[0] = p.pixel_size[1] = 0.1;
  p.image_size[0] = p.image_size[1] = 1000;
  p.origin = {-50.0, -50.0, distance};
  e.detector.panels.push_back(p);
  e.goniometer.axis = {1.0, 0.0, 0.0};
  e.scan.first_image = 1;
  e.scan.last_image = 10;
  e.scan.osc_start = 0.0;
  e.scan.osc_width = 0.1;
  return e;
}

// A shoebox holding a single pixel of signal, at the box centre.
Shoebox one_pixel(std::int32_t x, std::int32_t y, float count) {
  Shoebox box;
  box.panel = 0;
  box.bbox[0] = x;
  box.bbox[1] = x + 1;
  box.bbox[2] = y;
  box.bbox[3] = y + 1;
  box.bbox[4] = 0;
  box.bbox[5] = 1;
  box.data = {count};
  box.mask = {shoebox_mask::kValid | shoebox_mask::kForeground};
  box.background = {0.0f};
  return box;
}

Vec3 ray_through(const Experiment &e, double px_fast, double px_slow) {
  const Panel &p = e.detector[0];
  const Vec3 lab =
      p.lab_coord_mm(px_fast * p.pixel_size[0], px_slow * p.pixel_size[1]);
  return lab / lab.norm();
}

} // namespace

TEST(a_spot_on_its_own_beam_has_no_angular_spread) {
  // One pixel, and the beam through its centre: the only angle in the sum is
  // zero. If this is not zero the pixel centre convention is wrong, and every
  // other number here would be wrong with it by a constant.
  const Experiment e = simple_experiment(200.0);
  const Shoebox box = one_pixel(500, 500, 100.0f);
  const Vec3 s1 = ray_through(e, 500.5, 500.5);
  double variance = -1.0;
  check::is_true(spot_angular_variance(e, box, s1, &variance),
                 "has a variance");
  check::close(variance, 0.0, 1e-24, "and it is zero");
}

TEST(the_spread_of_two_pixels_is_the_angle_between_them) {
  // Two pixels of equal weight either side of the beam. The weighted mean of
  // the squared angles is the square of the half-separation, and the sample
  // variance divides by (w - 1), so the answer is known exactly.
  const Experiment e = simple_experiment(200.0);
  Shoebox box;
  box.panel = 0;
  box.bbox[0] = 500;
  box.bbox[1] = 502;
  box.bbox[2] = 500;
  box.bbox[3] = 501;
  box.bbox[4] = 0;
  box.bbox[5] = 1;
  box.data = {50.0f, 50.0f};
  box.mask = {static_cast<std::uint8_t>(shoebox_mask::kValid |
                                        shoebox_mask::kForeground),
              static_cast<std::uint8_t>(shoebox_mask::kValid |
                                        shoebox_mask::kForeground)};
  box.background = {0.0f, 0.0f};

  const Vec3 s1 = ray_through(e, 501.0, 500.5); // midway between the two
  // The two angles are computed rather than assumed equal: a pixel half a
  // pixel to the left and one half a pixel to the right do not subtend the
  // same angle, because the angle is not linear in position. Assuming they did
  // put this test 2.5e-7 out, which is small enough to look like rounding and
  // is not.
  const Vec3 reference = s1 / s1.norm();
  const double left =
      std::acos(std::fmin(1.0, ray_through(e, 500.5, 500.5).dot(reference)));
  const double right =
      std::acos(std::fmin(1.0, ray_through(e, 501.5, 500.5).dot(reference)));

  double variance = 0.0;
  check::is_true(spot_angular_variance(e, box, s1, &variance),
                 "has a variance");
  // 50 counts on each, over (100 - 1).
  check::close(variance, (50.0 * left * left + 50.0 * right * right) / 99.0,
               1e-20, "known exactly");
}

TEST(the_variance_is_weighted_by_the_counts) {
  // Moving weight onto the pixel nearer the beam must lower the spread. A sum
  // that ignored the counts would give the same answer for both.
  const Experiment e = simple_experiment(200.0);
  const auto spread = [&](float near_count, float far_count) {
    Shoebox box;
    box.panel = 0;
    box.bbox[0] = 500;
    box.bbox[1] = 503;
    box.bbox[2] = 500;
    box.bbox[3] = 501;
    box.bbox[4] = 0;
    box.bbox[5] = 1;
    box.data = {near_count, 0.0f, far_count};
    const std::uint8_t on = shoebox_mask::kValid | shoebox_mask::kForeground;
    box.mask = {on, on, on};
    box.background = {0.0f, 0.0f, 0.0f};
    double variance = 0.0;
    spot_angular_variance(e, box, ray_through(e, 500.5, 500.5), &variance);
    return variance;
  };
  check::is_true(spread(90.0f, 10.0f) < spread(50.0f, 50.0f),
                 "weight near the beam narrows it");
  check::is_true(spread(10.0f, 90.0f) > spread(50.0f, 50.0f),
                 "and weight away from it widens it");
}

TEST(a_recorded_background_is_subtracted_as_kabsch_says) {
  // Kabsch section 3.1 step (v) says to subtract the background before
  // measuring the spread. DIALS does not, and carries a note in its own source
  // saying so -- but its spot finder records a background of zero, as mxi_find
  // does by default, and on such a table subtracting it changes nothing. Under
  // mxi_find --subtract-background the shoebox records the threshold's local
  // background, and then the spread is the spot's, not the spot's and its
  // pedestal's: subtracted, a recorded pedestal measures as the clean spot; not
  // recorded, it still widens the spot, as on a DIALS table.
  const Experiment e = simple_experiment(200.0);
  Shoebox box;
  box.panel = 0;
  box.bbox[0] = 499;
  box.bbox[1] = 502;
  box.bbox[2] = 500;
  box.bbox[3] = 501;
  box.bbox[4] = 0;
  box.bbox[5] = 1;
  const std::uint8_t on = shoebox_mask::kValid | shoebox_mask::kForeground;
  box.mask = {on, on, on};
  const Vec3 s1 = ray_through(e, 500.5, 500.5);

  box.data = {0.0f, 100.0f, 0.0f};
  box.background = {0.0f, 0.0f, 0.0f};
  double clean = 0.0;
  spot_angular_variance(e, box, s1, &clean);

  box.data = {20.0f, 120.0f, 20.0f};
  box.background = {20.0f, 20.0f, 20.0f};
  double recorded = 0.0;
  spot_angular_variance(e, box, s1, &recorded);
  check::close(recorded, clean, 1e-12 * clean,
               "a recorded pedestal, subtracted, is the clean spot");

  box.background = {0.0f, 0.0f, 0.0f};
  double unrecorded = 0.0;
  spot_angular_variance(e, box, s1, &unrecorded);
  check::is_true(
      unrecorded > clean,
      "a pedestal not recorded, as on a DIALS table, still widens the spot");
}

TEST(a_spot_with_one_count_has_no_variance_and_is_skipped) {
  // The sample variance of a single observation is undefined, not zero.
  // Returning zero would drag the mean down by however many such spots there
  // are, silently.
  const Experiment e = simple_experiment(200.0);
  const Vec3 beam = ray_through(e, 500.5, 500.5);
  double variance = 999.0;
  check::is_true(
      !spot_angular_variance(e, one_pixel(500, 500, 1.0f), beam, &variance),
      "one count is refused");
  check::is_true(
      !spot_angular_variance(e, one_pixel(500, 500, 0.0f), beam, &variance),
      "and so is none");

  // And such spots do not enter the mean at all.
  std::vector<Shoebox> boxes = {one_pixel(500, 500, 1.0f)};
  std::vector<Vec3> s1 = {ray_through(e, 500.5, 500.5)};
  std::size_t used = 99;
  const double sigma = beam_divergence(e, boxes, s1, &used);
  check::equal(static_cast<std::int64_t>(used), 0, "none used");
  check::close(sigma, 0.0, 0.0, "and no answer invented");
}

TEST(sigma_d_is_the_root_mean_of_the_variances_in_degrees) {
  const Experiment e = simple_experiment(200.0);
  std::vector<Shoebox> boxes;
  std::vector<Vec3> s1;
  // Three identical spots, so the root mean is just the one value.
  for (std::int32_t i = 0; i < 3; ++i) {
    Shoebox box;
    box.panel = 0;
    box.bbox[0] = 500;
    box.bbox[1] = 502;
    box.bbox[2] = 500;
    box.bbox[3] = 501;
    box.bbox[4] = 0;
    box.bbox[5] = 1;
    box.data = {50.0f, 50.0f};
    const std::uint8_t on = shoebox_mask::kValid | shoebox_mask::kForeground;
    box.mask = {on, on};
    box.background = {0.0f, 0.0f};
    boxes.push_back(box);
    s1.push_back(ray_through(e, 501.0, 500.5));
  }
  double one = 0.0;
  spot_angular_variance(e, boxes[0], s1[0], &one);
  std::size_t used = 0;
  const double sigma = beam_divergence(e, boxes, s1, &used);
  check::equal(static_cast<std::int64_t>(used), 3, "all three used");
  check::close(sigma, Scan::degrees(std::sqrt(one)), 1e-15,
               "root mean, in degrees");
}

// --------------------------------------------------------------------------
// the reflecting range
// --------------------------------------------------------------------------

TEST(the_recorded_fraction_is_a_density_in_delta) {
  // It has to integrate to one over delta, or the product of these is not a
  // likelihood and maximising it means nothing.
  const double oscillation = Scan::radians(0.1);
  const double sigma = Scan::radians(0.08);
  double total = 0.0;
  const double step = Scan::radians(0.002);
  for (double delta = -Scan::radians(3.0); delta < Scan::radians(3.0);
       delta += step) {
    total += recorded_fraction(delta, 0.7, sigma, oscillation) * step;
  }
  check::close(total, 1.0, 1e-6, "integrates to one");
}

TEST(the_reflecting_range_is_the_same_on_any_number_of_threads) {
  // The likelihood summed in fixed blocks across the threads (14 November:
  // 0.69 s on one thread of an M4 Max): the same to the bit on one thread
  // and on four, and the one thread's plain sum, which it replaced, within
  // its last bits.
  const double oscillation = Scan::radians(0.1);
  const double planted = Scan::radians(0.12);
  std::uint64_t state = 99;
  const auto uniform = [&state]() {
    state = state * std::uint64_t{6364136223846793005u} +
            std::uint64_t{1442695040888963407u};
    return static_cast<double>((state >> 11) &
                               ((std::uint64_t{1u} << 53) - 1)) /
           static_cast<double>(std::uint64_t{1u} << 53);
  };
  std::vector<RangeSample> samples;
  for (std::int32_t i = 0; i < 50000; ++i) {
    const double u1 = std::fmax(uniform(), 1e-12);
    const double normal = std::sqrt(-2.0 * std::log(u1)) *
                          std::cos(2.0 * 3.14159265358979323846 * uniform());
    const double zeta = 0.3 + 0.7 * uniform();
    samples.push_back(
        {(uniform() - 0.5) * oscillation + normal * planted / zeta, zeta,
         1.0 + 100.0 * uniform()});
  }
  set_parallel_threads(1);
  const double one = reflecting_range(samples, oscillation, 0.05, true);
  set_parallel_threads(4);
  const double four = reflecting_range(samples, oscillation, 0.05, true);
  set_parallel_threads(0);
  check::is_true(one == four, "the same to the bit on one thread and four");
  // The search as it was, its sum a plain one over the samples in order.
  const auto nll = [&](double sigma) {
    double total = 0.0;
    for (const RangeSample &r : samples)
      if (std::fabs(r.zeta) >= 0.05)
        total -=
            r.counts * std::log(std::fmax(recorded_fraction(r.delta, r.zeta,
                                                            sigma, oscillation),
                                          1e-300));
    return total;
  };
  double low = Scan::radians(0.001), high = Scan::radians(2.0);
  const double phi = 0.5 * (std::sqrt(5.0) - 1.0);
  double b = high - phi * (high - low), c = low + phi * (high - low);
  double fb = nll(b), fc = nll(c);
  for (std::int32_t i = 0; i < 200 && (high - low) > 1e-12; ++i) {
    if (fb < fc) {
      high = c, c = b, fc = fb, b = high - phi * (high - low), fb = nll(b);
    } else {
      low = b, b = c, fb = fc, c = low + phi * (high - low), fc = nll(c);
    }
  }
  const double before = Scan::degrees(0.5 * (low + high));
  // Not to the bit: near the minimum the likelihood is so flat that the
  // search's comparisons are decided by rounding, so summed in another order
  // it settles elsewhere in that flat bottom -- 7e-8 apart here, where 50000
  // samples determine the range to some 1e-3, and it is printed to four
  // figures.
  check::close(one, before, 1e-6 * before, "the plain sum's answer, nearly");
}

TEST(a_planted_reflecting_range_comes_back) {
  // The estimator checked against a known answer rather than against DIALS.
  // Samples are drawn from the model itself by inverting its cumulative
  // distribution, so the only question is whether the fit recovers what was
  // put in.
  const double oscillation = Scan::radians(0.1);
  for (double planted_degrees : {0.05, 0.1, 0.3}) {
    const double planted = Scan::radians(planted_degrees);
    const double zeta = 0.8;
    std::vector<RangeSample> samples;
    // The density is a box of width `oscillation` convolved with a Gaussian of
    // width sigma/zeta, so a draw is the sum of a uniform and a normal.
    std::uint64_t state = 12345;
    const auto uniform = [&state]() {
      state = state * std::uint64_t{6364136223846793005u} +
              std::uint64_t{1442695040888963407u};
      return static_cast<double>((state >> 11) &
                                 ((std::uint64_t{1u} << 53) - 1)) /
             static_cast<double>(std::uint64_t{1u} << 53);
    };
    for (std::int32_t i = 0; i < 20000; ++i) {
      const double u1 = std::fmax(uniform(), 1e-12);
      const double u2 = uniform();
      const double normal = std::sqrt(-2.0 * std::log(u1)) *
                            std::cos(2.0 * 3.14159265358979323846 * u2);
      const double box = (uniform() - 0.5) * oscillation;
      samples.push_back({box + normal * planted / zeta, zeta});
    }
    const double found = reflecting_range(samples, oscillation, 0.05);
    check::close(found, planted_degrees, 0.05 * planted_degrees,
                 "the planted range comes back within five per cent");
  }
}

TEST(samples_near_the_rotation_axis_are_dropped) {
  // Their reflecting range is sigma_M / |zeta|, which diverges as zeta goes to
  // zero: they carry no information about sigma_M and would dominate the
  // likelihood if kept.
  const double oscillation = Scan::radians(0.1);
  std::vector<RangeSample> samples;
  for (std::int32_t i = 0; i < 500; ++i) {
    samples.push_back({Scan::radians(0.02 * ((i % 7) - 3)), 0.8});
  }
  const double clean = reflecting_range(samples, oscillation, 0.05);
  // Add a hundred samples sitting on the axis, with wild offsets.
  for (std::int32_t i = 0; i < 100; ++i) {
    samples.push_back({Scan::radians(5.0 * ((i % 3) - 1)), 0.001});
  }
  const double polluted = reflecting_range(samples, oscillation, 0.05);
  check::close(polluted, clean, 1e-9, "the cut must remove them entirely");

  // Without the cut they pull the answer DOWN, not up, which is the opposite
  // of what was assumed when this test was written: a sample whose modelled
  // range is sigma/0.001 makes every sigma look equally bad, the likelihood
  // flattens, and the fit settles lower. Measured at 0.0109 against 0.0168.
  // Either way it is wrong, and either way the point is that the cut decides
  // the answer rather than trimming it.
  const double without_cut = reflecting_range(samples, oscillation, 0.0);
  check::is_true(without_cut < 0.8 * clean, "and without it they take over");
}

TEST(one_sample_per_image_not_one_per_reflection) {
  // With one per reflection the gap is bounded by half an oscillation width by
  // construction, and the likelihood is maximised by driving sigma to zero.
  // This checks the gathering really does produce one per image with counts.
  Experiment e = simple_experiment(200.0);
  e.scan.osc_width = 0.1;
  Shoebox box;
  box.panel = 0;
  box.bbox[0] = 500;
  box.bbox[1] = 501;
  box.bbox[2] = 500;
  box.bbox[3] = 501;
  box.bbox[4] = 10;
  box.bbox[5] = 14; // four images
  const std::uint8_t on = shoebox_mask::kValid | shoebox_mask::kForeground;
  // The criterion is the MASK, not the counts: an image counts if the spot
  // finder marked any pixel on it as valid foreground, whatever its value.
  // The last image here is marked but empty, and DIALS counts it.
  box.data = {5.0f, 20.0f, 20.0f, 0.0f};
  box.mask = {on, on, on, on};
  box.background = {0.0f, 0.0f, 0.0f, 0.0f};

  const double phi = Scan::radians(1.2);
  const std::vector<RangeSample> samples = range_samples(e, box, phi, 0.7);
  check::equal(static_cast<std::int64_t>(samples.size()), 4,
               "one per marked image, counts or no counts");

  // An image the spot finder did not mark at all is not a sample.
  box.mask = {on, on, on, 0};
  check::equal(
      static_cast<std::int64_t>(range_samples(e, box, phi, 0.7).size()), 3,
      "an unmarked image is not one");
  // The images are consecutive, so the gaps step by exactly one oscillation.
  check::close(samples[0].delta - samples[1].delta, Scan::radians(0.1), 1e-12,
               "consecutive images are one oscillation apart");
  check::close(samples[1].delta - samples[2].delta, Scan::radians(0.1), 1e-12,
               "and so are the next two");
}

// --------------------------------------------------------------------------
// the captured fraction
// --------------------------------------------------------------------------

TEST(the_kabsch_frame_is_orthonormal_and_e1_is_perpendicular_to_both_beams) {
  // e1 = s1 x s0 is the axis about which the point would cross the Ewald
  // sphere by the shortest route, so it is perpendicular to both beams. Using
  // the difference s1 - s0 instead, which is what this did, gives a vector
  // that is not, and put sigma_M out by fifty per cent.
  const Experiment e = simple_experiment(200.0);
  const Vec3 s1 = ray_through(e, 620.0, 540.0) * (1.0 / e.beam.wavelength);
  const KabschFrame f = kabsch_frame(e, s1);
  check::is_true(f.valid, "a frame exists");
  check::close(f.e1.norm(), 1.0, 1e-12, "e1 is a unit vector");
  check::close(f.e2.norm(), 1.0, 1e-12, "e2 is a unit vector");
  check::close(f.e3.norm(), 1.0, 1e-12, "e3 is a unit vector");
  check::close(f.e1.dot(s1), 0.0, 1e-12, "e1 is perpendicular to s1");
  check::close(f.e1.dot(e.beam.s0()), 0.0, 1e-12, "and to s0");
  check::close(f.e1.dot(f.e2), 0.0, 1e-12, "e1 and e2 are orthogonal");
}

TEST(a_pixel_on_the_beam_sits_at_the_origin_of_the_frame) {
  const Experiment e = simple_experiment(200.0);
  const Vec3 s1 = ray_through(e, 620.5, 540.5) * (1.0 / e.beam.wavelength);
  const KabschFrame f = kabsch_frame(e, s1);
  const Epsilon eps = epsilon_of(e, f, e.detector[0], 620.5, 540.5,
                                 Scan::radians(1.0), Scan::radians(1.0));
  check::close(eps.e1, 0.0, 1e-12, "eps1 is zero at the reflection");
  check::close(eps.e2, 0.0, 1e-12, "eps2 too");
  check::close(eps.e3, 0.0, 1e-12, "and eps3 when the image is at the angle");
}

TEST(eps3_is_the_rotation_offset_scaled_by_zeta) {
  // Not the offset itself. The scaling is what makes a reflection near the
  // rotation axis, which sweeps through the sphere slowly, comparable with one
  // far from it.
  const Experiment e = simple_experiment(200.0);
  const Vec3 s1 = ray_through(e, 620.0, 540.0) * (1.0 / e.beam.wavelength);
  const KabschFrame f = kabsch_frame(e, s1);
  const double phi = Scan::radians(1.0);
  const double offset = Scan::radians(0.03);
  const Epsilon eps =
      epsilon_of(e, f, e.detector[0], 620.0, 540.0, phi + offset, phi);
  check::close(eps.e3, Scan::degrees(f.zeta * offset), 1e-12,
               "zeta times the offset");
  check::is_true(std::abs(f.zeta) < 1.0, "and zeta is less than one here");
}

TEST(the_captured_fraction_counts_what_is_inside) {
  // Two images, one inside a sigma and one outside, so the answer is known
  // without any distributional argument: a half at one sigma and all of it at
  // two.
  Experiment e = simple_experiment(200.0);
  e.scan.osc_width = 0.05;
  const Vec3 s1 = ray_through(e, 620.5, 540.5) * (1.0 / e.beam.wavelength);
  const KabschFrame f = kabsch_frame(e, s1);

  Shoebox box;
  box.panel = 0;
  box.bbox[0] = 620;
  box.bbox[1] = 621;
  box.bbox[2] = 540;
  box.bbox[3] = 541;
  box.bbox[4] = 20;
  box.bbox[5] = 22;
  const std::uint8_t on = shoebox_mask::kValid | shoebox_mask::kForeground;
  box.data = {10.0f, 10.0f};
  box.mask = {on, on};
  box.background = {0.0f, 0.0f};

  // Put the Bragg angle at the centre of the first image, so the second is one
  // oscillation away.
  const double width = Scan::radians(e.scan.osc_width);
  const double phi = Scan::radians(e.scan.osc_start) + 20.5 * width;
  const double step = Scan::degrees(std::abs(f.zeta) * width);

  // A sigma_M just over the step puts both inside; just under puts one in.
  const double generous =
      1e6; // sigma_D large enough that the detector never cuts
  const Capture wide =
      capture_fractions(e, {box}, {s1}, {phi}, generous, step * 1.01);
  check::close(wide.rotation[0], 1.0, 1e-12, "both images inside one sigma");

  const Capture narrow =
      capture_fractions(e, {box}, {s1}, {phi}, generous, step * 0.99);
  check::close(narrow.rotation[0], 0.5, 1e-12, "only the nearer one");
  check::close(narrow.rotation[1], 1.0, 1e-12, "and both by two sigma");
}

TEST(the_detector_and_rotation_directions_are_reported_apart) {
  // Which sigma is wrong cannot be read off the combined number: a spot too
  // concentrated on the detector and too spread in rotation would look
  // correct. This checks a cut in one direction does not move the other.
  Experiment e = simple_experiment(200.0);
  e.scan.osc_width = 0.05;
  const Vec3 s1 = ray_through(e, 620.5, 540.5) * (1.0 / e.beam.wavelength);
  Shoebox box;
  box.panel = 0;
  box.bbox[0] = 619;
  box.bbox[1] = 622;
  box.bbox[2] = 540;
  box.bbox[3] = 541;
  box.bbox[4] = 20;
  box.bbox[5] = 21;
  const std::uint8_t on = shoebox_mask::kValid | shoebox_mask::kForeground;
  box.data = {10.0f, 10.0f, 10.0f};
  box.mask = {on, on, on};
  box.background = {0.0f, 0.0f, 0.0f};
  const double phi =
      Scan::radians(e.scan.osc_start) + 20.5 * Scan::radians(0.05);

  // Rotation wide open, detector tight: the rotation fraction must stay one.
  const Capture c = capture_fractions(e, {box}, {s1}, {phi}, 1e-6, 1e6);
  check::close(c.rotation[0], 1.0, 1e-12,
               "the rotation direction is untouched");
  check::is_true(c.detector[0] < 1.0, "while the detector direction cuts");
  check::close(c.fraction[0], c.detector[0], 1e-12,
               "and the combined figure follows the one that cuts");
}

// --------------------------------------------------------------------------
// the Kabsch-space grid
// --------------------------------------------------------------------------

TEST(a_spot_on_its_own_beam_lands_in_the_middle_of_the_grid) {
  Experiment e = simple_experiment(200.0);
  e.scan.osc_width = 0.05;
  const Vec3 s1 = ray_through(e, 620.5, 540.5) * (1.0 / e.beam.wavelength);

  Shoebox box;
  box.panel = 0;
  box.bbox[0] = 620;
  box.bbox[1] = 621;
  box.bbox[2] = 540;
  box.bbox[3] = 541;
  box.bbox[4] = 20;
  box.bbox[5] = 21;
  box.data = {100.0f};
  box.mask = {shoebox_mask::kValid | shoebox_mask::kForeground};
  box.background = {0.0f};

  // The Bragg angle at the centre of that image, so eps3 is zero there too.
  const double phi =
      Scan::radians(e.scan.osc_start) + 20.5 * Scan::radians(e.scan.osc_width);
  ProfileGrid grid = make_grid(4, 0.03, 0.12, 3.0);
  add_to_grid(e, box, s1, phi, &grid, 5);

  const std::int32_t middle = grid.n;
  double inside = 0.0;
  for (double v : grid.value)
    inside += v;
  check::is_true(inside > 0.0, "something landed");
  // The middle cell must hold the most.
  double best = 0.0;
  std::size_t best_at = 0;
  for (std::size_t i = 0; i < grid.value.size(); ++i) {
    if (grid.value[i] > best) {
      best = grid.value[i];
      best_at = i;
    }
  }
  check::equal(static_cast<std::int64_t>(best_at),
               static_cast<std::int64_t>(grid.at(middle, middle, middle)),
               "and the middle cell holds the most of it");
}

TEST(the_transform_conserves_counts) {
  // Whatever the subdivision, the counts put in must come out: the
  // subdivisions share a pixel's signal between them, they do not multiply it.
  // A transform that quietly gained or lost intensity would make every profile
  // wrong in a way that looked like a shape.
  Experiment e = simple_experiment(200.0);
  e.scan.osc_width = 0.05;
  const Vec3 s1 = ray_through(e, 620.5, 540.5) * (1.0 / e.beam.wavelength);
  Shoebox box;
  box.panel = 0;
  box.bbox[0] = 619;
  box.bbox[1] = 622;
  box.bbox[2] = 539;
  box.bbox[3] = 542;
  box.bbox[4] = 20;
  box.bbox[5] = 22;
  const std::uint8_t on = shoebox_mask::kValid | shoebox_mask::kForeground;
  const std::size_t n = box.size();
  for (std::size_t i = 0; i < n; ++i) {
    box.data.push_back(static_cast<float>(10 + (i % 5)));
    box.mask.push_back(on);
    box.background.push_back(0.0f);
  }
  double total = 0.0;
  for (float v : box.data)
    total += v;
  const double phi =
      Scan::radians(e.scan.osc_start) + 21.0 * Scan::radians(e.scan.osc_width);

  for (std::int32_t subdivisions : {1, 3, 5}) {
    ProfileGrid grid = make_grid(6, 0.03, 0.12, 4.0);
    add_to_grid(e, box, s1, phi, &grid, subdivisions);
    check::close(grid.counts_added, total, 1e-9 * total,
                 "the counts offered are the counts in the box");
    double landed = 0.0;
    for (double v : grid.value)
      landed += v;
    check::close(landed + grid.counts_outside, total, 1e-6 * total,
                 "and what landed plus what fell outside is all of it");
  }
}

TEST(a_grid_normalises_to_one) {
  Experiment e = simple_experiment(200.0);
  e.scan.osc_width = 0.05;
  const Vec3 s1 = ray_through(e, 620.5, 540.5) * (1.0 / e.beam.wavelength);
  Shoebox box;
  box.panel = 0;
  box.bbox[0] = 620;
  box.bbox[1] = 622;
  box.bbox[2] = 540;
  box.bbox[3] = 542;
  box.bbox[4] = 20;
  box.bbox[5] = 21;
  const std::uint8_t on = shoebox_mask::kValid | shoebox_mask::kForeground;
  box.data = {7.0f, 3.0f, 2.0f, 9.0f};
  box.mask = {on, on, on, on};
  box.background = {0.0f, 0.0f, 0.0f, 0.0f};
  const double phi =
      Scan::radians(e.scan.osc_start) + 20.5 * Scan::radians(e.scan.osc_width);

  ProfileGrid grid = make_grid(4, 0.03, 0.12, 3.0);
  add_to_grid(e, box, s1, phi, &grid, 5);
  grid.normalise();
  double total = 0.0;
  for (double v : grid.value)
    total += v;
  check::close(total, 1.0, 1e-12, "so grids of different sizes compare");
}

} // namespace mxi

namespace {

// Spots whose width in rotation angle is sqrt((sigma_c / |zeta|)^2 + w0^2),
// one sample per image holding a count, as range_samples makes them.
std::vector<mxi::RangeSample> planted_widths(const std::vector<double> &sigma_c,
                                             double w0, double oscillation,
                                             std::vector<std::size_t> *bin) {
  std::mt19937 rng(11);
  std::uniform_real_distribution<double> u(0.0, 1.0);
  std::vector<mxi::RangeSample> samples;
  for (int spot = 0; spot < 4000; ++spot) {
    const std::size_t b = static_cast<std::size_t>(spot) % sigma_c.size();
    const double zeta = 0.15 + 0.85 * u(rng);
    const double width = std::sqrt(std::pow(sigma_c[b] / zeta, 2.0) + w0 * w0);
    const double phi0 = u(rng) * oscillation;
    for (int k = -80; k <= 80; ++k) {
      const double delta = phi0 - (k + 0.5) * oscillation;
      const double fraction =
          0.5 *
          (std::erf((delta + 0.5 * oscillation) / (std::sqrt(2.0) * width)) -
           std::erf((delta - 0.5 * oscillation) / (std::sqrt(2.0) * width)));
      const double counts = 5000.0 * fraction;
      if (counts >= 1.0) {
        samples.push_back({delta, zeta, counts});
        bin->push_back(b);
      }
    }
  }
  return samples;
}

} // namespace

TEST(a_width_fixed_in_rotation_angle_is_told_apart_from_the_crystals) {
  // Graeme, 29 November: sigma_M fitted alone falls with 1/|zeta| on every
  // crystal -- part of the width does not scale as Kabsch's model says.
  const double osc = mxi::Scan::radians(0.1);
  const std::vector<double> sigma_c = {mxi::Scan::radians(0.10),
                                       mxi::Scan::radians(0.05)};
  const double w0 = mxi::Scan::radians(0.05);
  std::vector<std::size_t> bin;
  const std::vector<mxi::RangeSample> samples =
      planted_widths(sigma_c, w0, osc, &bin);
  const mxi::JointWidthFit fit =
      mxi::fit_joint_width(samples, bin, 2, osc, true);
  check::close(fit.w0, w0, 0.15 * w0, "w0, fixed in rotation angle");
  check::close(fit.sigma_c[0], sigma_c[0], 0.1 * sigma_c[0],
               "the wider crystal bin");
  check::close(fit.sigma_c[1], sigma_c[1], 0.1 * sigma_c[1], "the narrower");
  check::is_true(fit.nll_with < fit.nll_without, "w0 improves the likelihood");
  // The factor on the crystal's widths in fast crossings and near the axis:
  // near one at both with w0. Without it, the fast crossings need a wider
  // crystal -- sqrt(1 + (zeta w0 / sigma_c)^2), up to sqrt(2) here -- and
  // near the axis, where the crystal's term dominates, hardly any: sigma_M
  // fitted alone falls with 1/|zeta|, as seen on every crystal.
  const auto subset = [&](double lo, double hi, bool fitted) {
    std::vector<mxi::RangeSample> part;
    std::vector<double> widths;
    for (std::size_t k = 0; k < samples.size(); ++k) {
      const double z = std::fabs(samples[k].zeta);
      if (z >= lo && z < hi) {
        part.push_back(samples[k]);
        widths.push_back(fitted ? fit.sigma_c[bin[k]] : sigma_c[bin[k]]);
      }
    }
    return mxi::fit_width_factor(part, widths, fitted ? fit.w0 : 0.0, osc,
                                 true);
  };
  check::close(subset(0.8, 1.01, true), 1.0, 0.1, "fast crossings, with w0");
  check::close(subset(0.15, 0.3, true), 1.0, 0.1, "near the axis, with w0");
  const double fast = subset(0.8, 1.01, false), near = subset(0.15, 0.3, false);
  check::is_true(fast > 1.2 && near < 1.1 && fast > near + 0.15,
                 "without w0 the factor falls with 1/|zeta|");
}

TEST(the_two_part_rotation_width_puts_eps3_in_units_of_sigma_m) {
  // --rotation-width two-part: each reflection's eps3 scaled by sigma_ref /
  // sigma_eff, so one grid, mask and box rule serve every width; zeta itself
  // left as the geometry's.
  mxi::Experiment e = mxi::simple_experiment(200.0);
  const mxi::Vec3 s1 =
      mxi::ray_through(e, 620.0, 540.0) * (1.0 / e.beam.wavelength);
  const mxi::KabschFrame plain = mxi::kabsch_frame(e, s1);
  check::close(plain.e3_zeta, plain.zeta, 0.0, "no model: eps3 as Kabsch's");
  e.rotation_width.d = {2.0, 6.0};
  e.rotation_width.sigma_c = {0.02, 0.08};
  e.rotation_width.w0 = 0.07;
  e.rotation_width.sigma_ref = 0.1;
  check::close(e.rotation_width.crystal(4.0), 0.05, 1e-12, "interpolated in d");
  check::close(e.rotation_width.crystal(1.0), 0.02, 0.0,
               "held at the high end");
  check::close(e.rotation_width.crystal(9.0), 0.08, 0.0, "and at the low");
  const mxi::KabschFrame f = mxi::kabsch_frame(e, s1);
  const double d = 1.0 / (s1 - e.beam.s0()).norm();
  const double c = e.rotation_width.crystal(d);
  const double eff = std::sqrt(c * c + f.zeta * f.zeta * 0.07 * 0.07);
  check::close(f.zeta, plain.zeta, 0.0, "zeta itself unchanged");
  check::close(f.e3_zeta, f.zeta * 0.1 / eff, 1e-12,
               "eps3 scaled by sigma_ref / sigma_eff");
}

TEST(the_rotation_width_for_integration_is_fitted_from_planted_spots) {
  const double osc = mxi::Scan::radians(0.1);
  const std::vector<double> sigma_c = {mxi::Scan::radians(0.10),
                                       mxi::Scan::radians(0.05)};
  std::vector<std::size_t> planted_bin;
  const std::vector<mxi::RangeSample> planted =
      planted_widths(sigma_c, mxi::Scan::radians(0.05), osc, &planted_bin);
  // The wider crystal at low resolution, as on every crystal measured. Its
  // spots lie on more images, so it has more samples, and resolution's
  // quantile bins -- by samples -- would put some of them in the other bin;
  // as many of each, the wider group's first spots, so the split falls
  // between the two.
  std::size_t narrow = 0;
  for (const std::size_t b : planted_bin)
    narrow += b == 1 ? 1 : 0;
  std::vector<mxi::RangeSample> samples;
  std::vector<double> sample_d;
  std::size_t wide = 0;
  for (std::size_t k = 0; k < planted.size(); ++k) {
    if (planted_bin[k] == 0 && wide++ >= narrow)
      continue;
    samples.push_back(planted[k]);
    sample_d.push_back(planted_bin[k] == 0 ? 6.0 : 2.5);
  }
  mxi::RotationWidth width;
  check::is_true(
      mxi::fit_rotation_width(samples, sample_d, 0.1, 0.08, &width, 2),
      "fitted");
  check::is_true(width.active(), "and in use");
  check::close(width.w0, 0.05, 0.0075, "w0, degrees");
  check::close(width.d[0], 2.5, 0.0, "the high-resolution point first");
  check::close(width.sigma_c[0], 0.05, 0.005, "its crystal width");
  check::close(width.sigma_c[1], 0.10, 0.01, "the low-resolution one's");
  check::close(width.sigma_ref, 0.08, 0.0, "sigma_M kept as the unit");
}

namespace {

// Box profiles from known widths: images of `osc` radians about a prediction
// offset within one image, the box `half` widths either side, the counts a
// Gaussian's shares -- or, with `heavy`, 15 per cent of them three times as
// wide -- with background noise added.
std::vector<mxi::BoxProfile>
planted_profiles(const std::vector<double> &sigma_c, double w0, double half,
                 bool heavy, std::vector<std::size_t> *bin) {
  std::mt19937 rng(17);
  std::uniform_real_distribution<double> u(0.0, 1.0);
  std::normal_distribution<double> noise(0.0, 3.0);
  const double osc = mxi::Scan::radians(0.1);
  const auto cdf = [](double x) {
    return 0.5 * std::erfc(-x / std::sqrt(2.0));
  };
  std::vector<mxi::BoxProfile> out;
  for (int r = 0; r < 3000; ++r) {
    const std::size_t b = static_cast<std::size_t>(r) % sigma_c.size();
    mxi::BoxProfile p;
    p.zeta = 0.2 + 0.8 * u(rng);
    const double w = std::sqrt(std::pow(sigma_c[b] / p.zeta, 2.0) + w0 * w0);
    const double offset = (u(rng) - 0.5) * osc;
    // The box's half-depth (n + 1/2) images, no more than `half` widths: a
    // box that cuts, when `half` is small.
    const int n =
        std::max(1, static_cast<int>(std::floor(half * w / osc - 0.5)));
    for (int k = -n; k <= n; ++k) {
      const double lo = (k - 0.5) * osc + offset, hi = lo + osc;
      double share = cdf(hi / w) - cdf(lo / w);
      if (heavy)
        share =
            0.85 * share + 0.15 * (cdf(hi / (3.0 * w)) - cdf(lo / (3.0 * w)));
      const double counts = 20000.0 * share + noise(rng);
      p.lo.push_back(lo);
      p.hi.push_back(hi);
      p.counts.push_back(counts);
      p.total += counts;
    }
    out.push_back(p);
    bin->push_back(b);
  }
  return out;
}

} // namespace

TEST(widths_measured_in_boxes_that_cut_them_are_not_cut_short) {
  // Graeme, 29 November: integration's boxes cut a tenth of the strongest
  // spots' tails, so widths from them want the cut allowed for.
  const std::vector<double> sigma_c = {mxi::Scan::radians(0.10),
                                       mxi::Scan::radians(0.04)};
  const double w0 = mxi::Scan::radians(0.07);
  std::vector<std::size_t> bin;
  const std::vector<mxi::BoxProfile> profiles =
      planted_profiles(sigma_c, w0, 2.0, false, &bin);
  const mxi::JointWidthFit fit = mxi::fit_measured_width(profiles, bin, 2);
  check::close(fit.w0, w0, 0.1 * w0, "w0, from boxes that cut");
  check::close(fit.sigma_c[0], sigma_c[0], 0.1 * sigma_c[0],
               "the wider crystal");
  check::close(fit.sigma_c[1], sigma_c[1], 0.15 * sigma_c[1], "the narrower");
  std::vector<double> widths;
  for (std::size_t k = 0; k < profiles.size(); ++k)
    widths.push_back(
        std::sqrt(std::pow(fit.sigma_c[bin[k]] / profiles[k].zeta, 2.0) +
                  fit.w0 * fit.w0));
  // Boxes of no more than two widths either side: each holds at most 95 per
  // cent of its profile.
  check::is_true(mxi::tail_fractions(profiles, widths).truncated > 0.9,
                 "nearly every box cuts its profile");
}

TEST(heavy_tails_show_beyond_three_widths_and_a_gaussian_does_not) {
  const std::vector<double> sigma_c = {mxi::Scan::radians(0.06)};
  for (const bool heavy : {false, true}) {
    std::vector<std::size_t> bin;
    const std::vector<mxi::BoxProfile> profiles =
        planted_profiles(sigma_c, 0.0, 8.0, heavy, &bin);
    const mxi::JointWidthFit fit = mxi::fit_measured_width(profiles, bin, 1);
    std::vector<double> widths;
    for (std::size_t k = 0; k < profiles.size(); ++k)
      widths.push_back(std::sqrt(
          std::pow(fit.sigma_c[0] / profiles[k].zeta, 2.0) + fit.w0 * fit.w0));
    const mxi::TailFractions tails = mxi::tail_fractions(profiles, widths);
    if (heavy)
      check::is_true(
          tails.observed3 > 3.0 * tails.model3 + 0.01,
          "heavy tails: far more beyond three widths than a Gaussian");
    else
      check::close(tails.observed3, tails.model3, 0.002,
                   "a Gaussian: as much beyond three widths as it should");
  }
}

TEST(a_spots_pixels_become_points_in_its_kabsch_frame) {
  // mxi grid --points, for mxi-kabsch (Graeme, 29 November): every pixel
  // marked foreground or background, its counts less background shared among
  // its subdivisions, its image's eps3 range zeta times the image's width.
  mxi::Experiment e = mxi::simple_experiment(200.0);
  e.scan.osc_width = 0.05;
  const mxi::Vec3 s1 =
      mxi::ray_through(e, 620.5, 540.5) * (1.0 / e.beam.wavelength);
  mxi::Shoebox box;
  box.panel = 0;
  const std::int32_t bbox[6] = {620, 622, 540, 541, 20, 22};
  std::copy(bbox, bbox + 6, box.bbox);
  using mxi::shoebox_mask::kBackground;
  using mxi::shoebox_mask::kForeground;
  using mxi::shoebox_mask::kValid;
  // Image 20: a foreground pixel and a background one; image 21: a pixel
  // that is not valid and one marked neither, both left out.
  box.data = {100.0f, 3.0f, 50.0f, 7.0f};
  box.background = {1.0f, 1.0f, 0.0f, 0.0f};
  box.mask = {kValid | kForeground, kValid | kBackground, kForeground, kValid};
  const double phi = mxi::Scan::radians(e.scan.osc_start) +
                     20.5 * mxi::Scan::radians(e.scan.osc_width);
  const std::vector<mxi::KabschPoint> one =
      mxi::kabsch_points(e, box, s1, phi, 1);
  check::is_true(one.size() == 2, "the two valid, classed pixels");
  check::close(one[0].counts, 99.0, 1e-5, "counts less background");
  check::close(one[1].counts, 2.0, 1e-5, "and the background pixel's, signed");
  const mxi::KabschFrame frame = mxi::kabsch_frame(e, s1);
  check::close(one[0].e3_width, std::fabs(frame.zeta) * 0.05, 1e-5,
               "eps3's range: zeta times the image's width");
  check::close(one[0].e3, 0.0, 1e-5, "the image centred on the prediction");
  check::close(one[0].e1, 0.0, 2e-3, "the spot's own pixel near zero");
  const std::vector<mxi::KabschPoint> five =
      mxi::kabsch_points(e, box, s1, phi, 5);
  double total = 0.0;
  for (const mxi::KabschPoint &p : five)
    total += p.counts;
  check::is_true(five.size() == 50, "five by five subdivisions a pixel");
  check::close(total, 101.0, 1e-3, "the counts conserved");
}

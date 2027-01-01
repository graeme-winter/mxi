// The detector's modules where they are, not where the grid has them: the map
// against itself, and then every place that turns a pixel into a direction
// against the one that turns it back.

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <limits>
#include <memory>
#include <string>
#include <vector>

#include "../src/derivatives.hh"
#include "../src/expt.hh"
#include "../src/geometry.hh"
#include "../src/json.hh"
#include "../src/metrology.hh"
#include "../src/portable_random.hh"
#include "../src/predict.hh"
#include "../src/profile_model.hh"
#include "../src/rflx.hh"
#include "../src/target.hh"
#include "check.hh"

namespace mxi {

namespace {

// An EIGER2 16M's 4 by 8, each module somewhere of its own.
ModuleMap a_map(double pixels = 0.7, double mrad = 1.0) {
  ModuleMap m;
  m.count[0] = 4;
  m.count[1] = 8;
  m.size[0] = 1028;
  m.size[1] = 512;
  m.gap[0] = 12;
  m.gap[1] = 38;
  for (std::int32_t i = 0; i < 32; ++i) {
    const double t = static_cast<double>(i);
    m.shift.push_back({pixels * std::sin(1.7 * t + 0.4),
                       pixels * std::cos(2.3 * t),
                       1e-3 * mrad * std::sin(0.9 * t + 1.0)});
  }
  return m;
}

// Insulin on it at 200 mm, the sensor's parallax and a tilt of the panel in.
Experiment insulin(bool with_modules) {
  Experiment e;
  e.beam.wavelength = 0.9763;
  Panel p;
  p.name = "panel0";
  const Mat3 tilt = rotation({0.6, 0.8, 0.0}, 0.01);
  p.fast = tilt * Vec3{1.0, 0.0, 0.0};
  p.slow = tilt * Vec3{0.0, -1.0, 0.0};
  p.pixel_size[0] = p.pixel_size[1] = 0.075;
  p.image_size[0] = 4148;
  p.image_size[1] = 4362;
  p.origin = {-0.075 * 2030.0, 0.075 * 2210.0, -200.0};
  p.parallax = true;
  p.mu = 3.92;
  p.thickness = 0.45;
  if (with_modules)
    p.modules = std::make_shared<const ModuleMap>(a_map());
  e.detector.panels.push_back(p);
  e.goniometer.axis = {1.0, 0.0, 0.0};
  e.scan.first_image = 1;
  e.scan.last_image = 200;
  e.scan.osc_width = 0.1;
  const Mat3 r = rotation({0.3, -0.5, 0.81}, 0.7);
  e.crystal = Crystal::from_real_space(r * Vec3{78.0, 0.0, 0.0},
                                       r * Vec3{0.0, 78.0, 0.0},
                                       r * Vec3{0.0, 0.0, 78.0});
  return e;
}

ExperimentList list_of(const Experiment &e) {
  ExperimentList list;
  list.experiments.push_back(e);
  return list;
}

std::string file_of(const std::string &name, const std::string &text) {
  const std::string path = check::scratch_path(name);
  std::ofstream(path) << text;
  return path;
}

// Two modules side by side, as mxi-modules writes them.
std::string a_file(const std::string &second =
                       R"({"across": 2, "down": 1, "shift_px": [-0.25, 0.5],
                       "turn_mrad": 0.3, "placed": false})") {
  return R"({"schema": "mxi-metrology/1", "image_size": [2068, 512],
  "count": [2, 1], "size": [1028, 512], "gap": [12, 38], "source": "a test",
  "modules": [{"across": 1, "down": 1, "shift_px": [0.125, -0.5],
               "turn_mrad": -0.7, "placed": true}, )" +
         second + "]}";
}

} // namespace

TEST(a_place_on_a_module_is_moved_with_it_and_back) {
  const ModuleMap m = a_map();
  double worst = 0.0, moved = 0.0;
  for (double y = 0.5; y < 4362.0; y += 61.0) {
    for (double x = 0.5; x < 4148.0; x += 53.0) {
      const auto there = m.recorded(x, y);
      // Gaps have no pixels; the middle of one is either module's.
      if (m.module_of(there.first, there.second) != m.module_of(x, y))
        continue;
      const auto back = m.ideal(there.first, there.second);
      worst = std::fmax(worst, std::hypot(back.first - x, back.second - y));
      moved = std::fmax(moved, std::hypot(there.first - x, there.second - y));
    }
  }
  check::is_true(moved > 0.8, "the map must move something");
  check::close(worst, 0.0, 1e-10, "there and back");
}

TEST(a_module_moves_by_its_own_shift_and_turn) {
  ModuleMap m = a_map(0.0, 0.0);
  m.shift[5] = {0.5, -0.25, 1e-3}; // second across, second down
  const double cx = 1040.0 + 514.0, cy = 550.0 + 256.0;
  const auto middle = m.recorded(cx, cy);
  check::close(middle.first - cx, 0.5, 1e-12, "fast");
  check::close(middle.second - cy, -0.25, 1e-12, "slow");
  // A turn from fast towards slow: a place further along fast goes up slow.
  const auto along = m.recorded(cx + 400.0, cy);
  check::close(along.second - cy, -0.25 + 0.4, 1e-12, "turned towards slow");
  const auto up = m.recorded(cx, cy + 200.0);
  check::close(up.first - cx, 0.5 - 0.2, 1e-12, "and slow back along fast");
  const auto other = m.recorded(cx + 1040.0, cy);
  check::close(other.first - cx - 1040.0, 0.0, 0.0, "its neighbour stays");
}

TEST(a_place_that_is_nowhere_has_a_module) {
  const ModuleMap m = a_map();
  const double nan = std::numeric_limits<double>::quiet_NaN();
  check::equal(static_cast<std::int64_t>(m.module_of(-1e30, -5.0)), 0, "below");
  check::equal(static_cast<std::int64_t>(m.module_of(1e30, 1e30)), 31, "above");
  check::equal(static_cast<std::int64_t>(m.module_of(nan, nan)), 0, "nan");
  // Half a gap each.
  check::equal(static_cast<std::int64_t>(m.module_of(1033.0, 10.0)), 0, "left");
  check::equal(static_cast<std::int64_t>(m.module_of(1035.0, 10.0)), 1,
               "right");
}

TEST(the_panel_puts_the_modules_after_the_parallax) {
  const Experiment with = insulin(true), without = insulin(false);
  const Panel &p = with.detector[0], &q = without.detector[0];
  for (const auto &[x, y] : std::vector<std::pair<double, double>>{
           {30.0, 40.0}, {150.0, 310.0}, {155.0, 165.0}, {290.0, 20.0}}) {
    const auto flat = q.mm_to_px(x, y);
    const auto moved = p.modules->recorded(flat.first, flat.second);
    const auto got = p.mm_to_px(x, y);
    check::close(got.first, moved.first, 1e-12, "fast");
    check::close(got.second, moved.second, 1e-12, "slow");
    // The parallax is evaluated at either end, as it always was: back to the
    // same thousandth of a millimetre with the modules as without.
    const auto back = p.px_to_mm(got.first, got.second);
    const auto was = q.px_to_mm(flat.first, flat.second);
    check::close(back.first, was.first, 1e-10, "back, fast");
    check::close(back.second, was.second, 1e-10, "back, slow");
  }
}

TEST(the_pixel_jacobian_has_the_modules_turn) {
  const Panel p = insulin(true).detector[0];
  const double h = 1e-4;
  for (const auto &[x, y] : std::vector<std::pair<double, double>>{
           {30.0, 60.0}, {150.0, 310.0}, {190.0, 165.0}, {290.0, 20.0}}) {
    double j[4];
    p.mm_to_px_jacobian(x, y, j);
    const auto fl = p.mm_to_px(x - h, y), fh = p.mm_to_px(x + h, y);
    const auto sl = p.mm_to_px(x, y - h), sh = p.mm_to_px(x, y + h);
    check::close(j[0], (fh.first - fl.first) / (2 * h), 1e-6, "dpx/dx");
    check::close(j[1], (sh.first - sl.first) / (2 * h), 1e-6, "dpx/dy");
    check::close(j[2], (fh.second - fl.second) / (2 * h), 1e-6, "dpy/dx");
    check::close(j[3], (sh.second - sl.second) / (2 * h), 1e-6, "dpy/dy");
  }
}

TEST(what_is_predicted_on_moved_modules_maps_back_to_its_index) {
  const Experiment with = insulin(true), without = insulin(false);
  PredictOptions options;
  options.d_min = 1.8;
  const auto moved = predict(with, options), flat = predict(without, options);
  check::is_true(moved.size() > 5000, "enough reflections");
  double worst = 0.0, ignored = 0.0, shift = 0.0;
  std::size_t in_gaps = 0;
  for (const Prediction &p : moved) {
    const Vec3 expected = with.crystal->A * Vec3{static_cast<double>(p.h),
                                                 static_cast<double>(p.k),
                                                 static_cast<double>(p.l)};
    const ModuleMap &m = *with.detector[0].modules;
    const auto ideal = m.ideal(p.px_fast, p.px_slow);
    // In a gap, where nothing is recorded, the two ways may take it to be
    // either module's: on pixels they agree.
    const auto c = m.centre_of<double>(m.module_of(p.px_fast, p.px_slow));
    if (std::abs(p.px_fast - c.first) > 514.0 ||
        std::abs(p.px_slow - c.second) > 256.0) {
      ++in_gaps;
      continue;
    }
    worst = std::fmax(
        worst, (reciprocal_lattice_point(with, 0, p.px_fast, p.px_slow, p.z) -
                expected)
                   .norm());
    ignored = std::fmax(ignored, (reciprocal_lattice_point(
                                      without, 0, p.px_fast, p.px_slow, p.z) -
                                  expected)
                                     .norm());
    shift = std::fmax(
        shift, std::hypot(ideal.first - p.px_fast, ideal.second - p.px_slow));
  }
  // The parallax at either end is some 1e-3 mm out, 5e-6 of the distance: what
  // the round trip has without modules as well.
  double plain = 0.0;
  for (const Prediction &p : flat) {
    const Vec3 expected = without.crystal->A * Vec3{static_cast<double>(p.h),
                                                    static_cast<double>(p.k),
                                                    static_cast<double>(p.l)};
    plain = std::fmax(plain, (reciprocal_lattice_point(without, 0, p.px_fast,
                                                       p.px_slow, p.z) -
                              expected)
                                 .norm());
  }
  check::is_true(shift > 0.8, "the modules are moved");
  check::is_true(in_gaps < moved.size() / 5, "most are on modules");
  check::is_true(worst < 1.05 * plain, "no worse than with no modules");
  check::is_true(ignored > 5.0 * plain, "and far worse with them ignored");
}

TEST(the_target_at_either_precision_has_the_modules) {
  const Experiment e = insulin(true);
  PredictOptions options;
  options.d_min = 2.5;
  double wide = 0.0, narrowed = 0.0;
  std::size_t n = 0;
  for (const Prediction &p : predict(e, options)) {
    const Mat3 A = e.setting_at(p.z);
    const auto d = evaluate_target(narrow<double>(e, 0, A), p.h, p.k, p.l,
                                   p.px_fast, p.px_slow, p.z);
    const auto f = evaluate_target(
        narrow<float>(e, 0, A), p.h, p.k, p.l, static_cast<float>(p.px_fast),
        static_cast<float>(p.px_slow), static_cast<float>(p.z));
    if (!d.valid || !f.valid || std::abs(d.dz) > 1.0)
      continue;
    wide = std::fmax(wide, std::hypot(d.dx, d.dy));
    narrowed =
        std::fmax(narrowed, std::hypot(static_cast<double>(f.dx) - d.dx,
                                       static_cast<double>(f.dy) - d.dy));
    ++n;
  }
  check::is_true(n > 1000, "enough reflections");
  check::is_true(wide < 1e-6, "the target is where prediction puts it");
  check::is_true(narrowed < 0.02, "and in single precision near it");
}

TEST(the_table_of_pixels_is_each_maps_own) {
  // The table is kept by the panel it was made for: two panels alike but for
  // their modules are two panels.
  Experiment with = insulin(true), without = insulin(false);
  const std::size_t at = 700 * 4148 + 1500;
  const auto flat = pixel_mm_table(without.detector[0])[at];
  const auto moved = pixel_mm_table(with.detector[0])[at];
  const auto again = pixel_mm_table(without.detector[0])[at];
  const auto asked = with.detector[0].px_to_mm(1500.5, 700.5);
  check::close(moved.first, asked.first, 0.0, "the table is px_to_mm");
  check::is_true(std::abs(moved.first - flat.first) > 1e-3, "moved");
  check::close(again.first, flat.first, 0.0, "and back");
  with.detector.panels[0].modules =
      std::make_shared<const ModuleMap>(a_map(0.2, 0.5));
  check::is_true(pixel_mm_table(with.detector[0])[at].first != moved.first,
                 "another map, another table");
}

TEST(modules_go_through_an_experiment_list_and_a_rflx) {
  const Experiment e = insulin(true);
  const json::Value document = experiments_to_json(list_of(e));
  const auto same = [&](const ExperimentList &list) {
    check::is_true(list[0].detector[0].modules != nullptr, "there");
    const ModuleMap &m = *list[0].detector[0].modules;
    for (std::size_t i = 0; i < 32; ++i) {
      check::close(m.shift[i].fast, e.detector[0].modules->shift[i].fast, 1e-15,
                   "fast");
      check::close(m.shift[i].turn, e.detector[0].modules->shift[i].turn, 1e-15,
                   "turn");
    }
  };
  same(experiments_from_json(json::parse(json::dump(document, 2))));
  const std::string path = check::scratch_path("modules.rflx");
  rflx::Outputs out;
  out.rflx = path;
  rflx::write_outputs(out, &document, nullptr, "mxi_tests");
  same(read_experiments(path));
  std::remove(path.c_str());
  // And none where there are none: what is written is what it was.
  check::is_true(json::dump(experiments_to_json(list_of(insulin(false))), 0)
                         .find("mxi_modules") == std::string::npos,
                 "nothing said of modules with none");
}

TEST(a_metrology_file_is_read_and_given_to_a_detector) {
  const std::string path = file_of("metrology.json", a_file());
  const Metrology m = read_metrology(path);
  std::remove(path.c_str());
  check::equal(static_cast<std::int64_t>(m.placed), 1, "placed");
  check::close(m.map.shift[0].turn, -0.7e-3, 1e-15, "radians");
  check::close(m.map.shift[1].slow, 0.5, 0.0, "slow");
  ExperimentList wrong = list_of(insulin(false));
  bool refused = false;
  try {
    set_metrology(&wrong, m);
  } catch (const std::exception &) {
    refused = true;
  }
  check::is_true(refused, "another size of detector is refused");
  wrong.experiments[0].detector.panels[0].image_size[0] = 2068;
  wrong.experiments[0].detector.panels[0].image_size[1] = 512;
  set_metrology(&wrong, m);
  check::is_true(*wrong[0].detector[0].modules == m.map, "given");
  json::Value document = experiments_to_json(wrong);
  set_metrology(&document, m);
  check::is_true(*experiments_from_json(document)[0].detector[0].modules ==
                     m.map,
                 "and by the document");
}

TEST(a_metrology_file_that_is_not_one_is_refused) {
  const std::vector<std::string> bad = {
      "{}",
      a_file(R"({"across": 1, "down": 1, "shift_px": [0, 0], "turn_mrad": 0})"),
      a_file(R"({"across": 3, "down": 1, "shift_px": [0, 0], "turn_mrad": 0})"),
      a_file(R"({"across": 2, "down": 1, "shift_px": [0], "turn_mrad": 0})"),
      a_file(R"({"across": 2, "down": 1, "shift_px": [0, 0]})"),
      a_file(
          R"({"across": 2, "down": 1, "shift_px": [75, 0], "turn_mrad": 0})")};
  for (const std::string &text : bad) {
    const std::string path = file_of("bad.json", text);
    bool refused = false;
    try {
      read_metrology(path);
    } catch (const std::exception &) {
      refused = true;
    }
    std::remove(path.c_str());
    check::is_true(refused, "refused: " + text);
  }
}

} // namespace mxi

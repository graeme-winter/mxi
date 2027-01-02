// The Metal shader's fit, run here: src/fit_metal.metal is fit_device.hh
// transcribed by hand, and only a Mac compiles it. With metal_shim/ in place of
// Metal's library it compiles as C++ too, and with one thread a threadgroup
// its barriers wait for nobody, so the kernel runs through on the CPU and must
// give what the steps it was copied from give. What is left untested is what
// is Metal's own: its compiler, its threads and the buffers' binding.
//
// And the device's panel against Panel's, with the detector's modules
// (--metrology) and without.

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <memory>
#include <random>
#include <span>
#include <utility>
#include <vector>

#include "../src/fit_batch.hh"
#include "../src/fit_device.hh"
#include "../src/geometry.hh"
#include "../src/metrology.hh"
#include "../src/portable_random.hh"
#include "../src/reference.hh"
#include "../src/shoebox.hh"
#include "check.hh"

#define K_THREADS 1
#if defined(__GNUC__)
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wattributes"
#pragma GCC diagnostic ignored "-Wunused-function"
#pragma GCC diagnostic ignored "-Wmissing-field-initializers"
#endif
#if defined(__clang__)
#pragma clang diagnostic ignored "-Wunknown-attributes"
#elif defined(__GNUC__)
// A threadgroup's variable has no initialiser in Metal; its first thread, the
// only one here, sets it.
#pragma GCC diagnostic ignored "-Wmaybe-uninitialized"
#endif
#include <metal_stdlib> // metal_shim's: its headers, outside the namespace below
namespace shader {
#include "../src/fit_metal.metal"
}
#undef constant
#undef device
#undef thread
#undef threadgroup
#undef kernel
#if defined(__GNUC__)
#pragma GCC diagnostic pop
#endif

namespace mxi {

namespace {

// Insulin's EIGER2 16M at 200 mm, tilted a little, its modules out of place.
Experiment an_experiment(bool with_modules) {
  Experiment e;
  e.beam.wavelength = 0.9763;
  Panel p;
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
  if (with_modules) {
    ModuleMap m;
    m.count[0] = 4;
    m.count[1] = 8;
    m.size[0] = 1028;
    m.size[1] = 512;
    m.gap[0] = 12;
    m.gap[1] = 38;
    for (std::int32_t i = 0; i < 32; ++i) {
      const double t = static_cast<double>(i);
      m.shift.push_back({0.7 * std::sin(1.7 * t + 0.4), 0.7 * std::cos(2.3 * t),
                         1e-3 * std::sin(0.9 * t + 1.0)});
    }
    p.modules = std::make_shared<const ModuleMap>(m);
  }
  // Another panel before it, its modules its own: the batch's table has the
  // one's after the other's.
  Panel q = p;
  q.origin = q.origin + Vec3{0.0, 0.0, -5.0};
  if (with_modules) {
    ModuleMap other = *p.modules;
    for (ModuleMap::Shift &m : other.shift)
      m = {-m.slow, m.fast, -m.turn};
    q.modules = std::make_shared<const ModuleMap>(other);
  }
  e.detector.panels.push_back(q);
  e.detector.panels.push_back(p);
  e.goniometer.axis = {1.0, 0.0, 0.0};
  e.scan.first_image = 1;
  e.scan.last_image = 200;
  e.scan.osc_width = 0.1;
  return e;
}

// Spots drawn over the detector, some across a gap, as a batch.
struct Drawn {
  FitBatch batch;
  std::vector<Shoebox> boxes;
  std::vector<double> reference;
};

Drawn draw(const Experiment &e, std::int32_t slices) {
  Drawn d;
  GridSpec spec;
  spec.sigma_d = 0.023;
  spec.sigma_m = 0.05;
  const std::int32_t side = spec.side();
  const double middle = 0.5 * static_cast<double>(side - 1);
  double sum = 0.0;
  for (std::int32_t k = 0; k < side; ++k)
    for (std::int32_t j = 0; j < side; ++j)
      for (std::int32_t i = 0; i < side; ++i) {
        const double a = static_cast<double>(i) - middle,
                     b = static_cast<double>(j) - middle,
                     c = static_cast<double>(k) - middle;
        d.reference.push_back(std::exp(-0.28 * (a * a + b * b + c * c)));
        sum += d.reference.back();
      }
  for (double &v : d.reference)
    v /= sum;

  const std::int32_t at[][2] = {{300, 200},   {1031, 300},  {1700, 530},
                                {2071, 2180}, {3000, 2300}, {3111, 1100},
                                {4100, 4300}, {2500, 3900}, {1029, 531}};
  std::mt19937 random(11);
  for (const auto &c : at) {
    Shoebox box;
    box.panel = 1;
    const std::int32_t half = 7;
    box.bbox[0] = c[0] - half;
    box.bbox[1] = c[0] + half + 1;
    box.bbox[2] = c[1] - half;
    box.bbox[3] = c[1] + half;
    box.bbox[4] = 40;
    box.bbox[5] = 40 + slices;
    box.data.resize(box.size());
    box.background.resize(box.size());
    box.mask.resize(box.size());
    for (std::int32_t z = 0; z < box.nz(); ++z)
      for (std::int32_t y = 0; y < box.ny(); ++y)
        for (std::int32_t x = 0; x < box.nx(); ++x) {
          const std::int32_t px = box.bbox[0] + x, py = box.bbox[2] + y;
          const double a = static_cast<double>(x) - 7.3,
                       b = static_cast<double>(y) - 6.8,
                       g = static_cast<double>(z) -
                           0.5 * static_cast<double>(box.nz());
          const std::size_t i = box.at(x, y, z);
          const bool gap = px % 1040 >= 1028 || py % 550 >= 512;
          const bool inside = a * a + b * b < 30.0;
          box.data[i] = static_cast<float>(
              400.0 * std::exp(-0.3 * (a * a + b * b) - 0.1 * g * g) + 2.0 +
              0.01 * static_cast<double>(random_below(random, 100)));
          box.background[i] = 2.5f;
          box.mask[i] = static_cast<std::uint8_t>(
              (gap ? 0 : shoebox_mask::kValid) |
              (inside ? shoebox_mask::kForeground : shoebox_mask::kBackground));
        }
    d.boxes.push_back(std::move(box));
  }
  d.batch = make_fit_batch(e, spec, 1.0);
  std::vector<BatchEntry> entries;
  const double image = 40.0 + 0.5 * static_cast<double>(slices);
  for (std::size_t k = 0; k < d.boxes.size(); ++k) {
    // Where the calculated spot is: near the middle of its box.
    const auto mm = e.detector[1].px_to_mm(static_cast<double>(at[k][0]) + 0.3,
                                           static_cast<double>(at[k][1]));
    const Vec3 lab = e.detector[1].lab_coord_mm(mm.first, mm.second);
    entries.push_back({&d.boxes[k], lab * (e.beam.s0().norm() / lab.norm()),
                       Scan::radians(0.1 * image), 2.5,
                       std::span<const double>(d.reference)});
  }
  add_to_batch(&d.batch, entries);
  return d;
}

// The shader's kernel over a batch, a box after another.
std::vector<shader::FitF> by_shader(const FitBatch &batch) {
  // The same fields in the same order, which fit_batch.cc's sizes check; here
  // they are read as the device reads them.
  static_assert(sizeof(shader::PanelF) == sizeof(fitdev::PanelF));
  static_assert(sizeof(shader::ModuleF) == sizeof(fitdev::ModuleF));
  static_assert(sizeof(shader::Setup) == sizeof(fitdev::Setup));
  static_assert(sizeof(shader::BoxF) == sizeof(fitdev::BoxF));
  static_assert(sizeof(shader::FitF) == sizeof(fitdev::FitF));
  const auto bytes = [](auto *to, const auto *from, std::size_t n) {
    const auto *first = reinterpret_cast<const unsigned char *>(from);
    std::copy(first, first + n * sizeof(*from),
              reinterpret_cast<unsigned char *>(to));
  };
  shader::Setup setup;
  bytes(&setup, &batch.setup, 1);
  std::vector<shader::PanelF> panels(batch.panels.size());
  bytes(panels.data(), batch.panels.data(), panels.size());
  std::vector<shader::ModuleF> modules(batch.modules.size());
  bytes(modules.data(), batch.modules.data(), modules.size());
  std::vector<shader::BoxF> boxes(batch.boxes.size());
  bytes(boxes.data(), batch.boxes.data(), boxes.size());
  std::vector<float> corners(batch.corner_floats), profile(batch.voxels);
  std::vector<shader::FitF> out(boxes.size());
  const int n = static_cast<int>(boxes.size());
  for (std::uint32_t b = 0; b < boxes.size(); ++b)
    shader::fit_kernel(setup, panels.data(), boxes.data(), n, batch.data_at,
                       batch.mask_at, batch.reference_at, corners.data(),
                       profile.data(), out.data(), modules.data(), b, 0);
  return out;
}

} // namespace

TEST(the_devices_panel_is_the_panel) {
  for (const bool with_modules : {false, true}) {
    const Experiment e = an_experiment(with_modules);
    const FitBatch b = make_fit_batch(e, GridSpec{}, 1.0);
    check::equal(static_cast<std::int64_t>(b.modules.size()),
                 with_modules ? 64 : 0, "the table of modules");
    double worst = 0.0;
    for (std::int32_t k = 0; k < 2; ++k) {
      const Panel &p = e.detector[static_cast<std::size_t>(k)];
      // Whole pixels, as the kernels ask: the modules' edges and the middles
      // of the gaps, where one module ends and the next begins, among them.
      for (std::int32_t y = 0; y <= 4362; y += 7) {
        for (const std::int32_t x :
             {0, 5, 1027, 1028, 1033, 1034, 1035, 1040, 2074, 3200, 4148}) {
          const auto mm =
              p.px_to_mm(static_cast<double>(x), static_cast<double>(y));
          const Vec3 lab = p.lab_coord_mm(mm.first, mm.second);
          const fitdev::F3 f = fitdev::lab_px(
              b.panels[static_cast<std::size_t>(k)], b.modules.data(),
              static_cast<float>(x), static_cast<float>(y));
          worst = std::fmax(
              worst, (Vec3{static_cast<double>(f.x), static_cast<double>(f.y),
                           static_cast<double>(f.z)} -
                      lab)
                         .norm());
        }
      }
    }
    // Single precision at 200 mm: some 1e-5 mm, a few ten thousandths of a
    // pixel.
    check::close(worst, 0.0, 1e-4, "laboratory millimetres");
  }
}

TEST(the_metal_shader_fits_as_the_steps_it_is_copied_from) {
  for (const bool with_modules : {false, true}) {
    // 20 slices, every one's reference blended at once; 90, one at a time.
    for (const std::int32_t slices : {20, 90}) {
      const Drawn d = draw(an_experiment(with_modules), slices);
      const auto here = fit_batch_emulated(d.batch);
      const auto there = by_shader(d.batch);
      std::int32_t fitted = 0;
      for (std::size_t k = 0; k < here.size(); ++k) {
        const auto same = [&](float a, float b, const char *what) {
          const double x = static_cast<double>(a), y = static_cast<double>(b);
          check::close(x, y, 2e-5 * std::abs(y) + 1e-6, what);
        };
        fitted += here[k].valid;
        check::equal(there[k].valid, here[k].valid, "valid");
        check::equal(there[k].iterations, here[k].iterations, "rounds");
        same(there[k].intensity, here[k].intensity, "intensity");
        same(there[k].variance, here[k].variance, "variance");
        same(there[k].correlation, here[k].correlation, "correlation");
        same(there[k].measured, here[k].measured, "measured");
        same(there[k].variance_background, here[k].variance_background,
             "variance with no signal");
      }
      // All but the three in a gap, which neither fits.
      check::equal(fitted, static_cast<std::int32_t>(here.size()) - 3, "fits");
    }
  }
}

TEST(a_fit_on_the_device_has_the_modules) {
  // The same pixels, and the same rays of the calculated spots, taken on a
  // detector with its modules moved and on one without.
  Drawn with = draw(an_experiment(true), 20);
  const Drawn without = draw(an_experiment(false), 20);
  for (std::size_t k = 0; k < with.batch.boxes.size(); ++k)
    with.batch.boxes[k].s1 = without.batch.boxes[k].s1;
  const auto a = fit_batch_emulated(with.batch),
             b = fit_batch_emulated(without.batch);
  double most = 0.0;
  for (std::size_t k = 0; k < a.size(); ++k)
    most = std::fmax(most, std::abs(static_cast<double>(a[k].correlation) -
                                    static_cast<double>(b[k].correlation)));
  check::is_true(most > 0.01,
                 "moved by half a pixel, a profile fits otherwise");
}

} // namespace mxi

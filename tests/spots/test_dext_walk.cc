// The GPU's threshold a row at a time (dext_walk.hh), its kernel's phases
// run thread by thread on the CPU: dext()'s signal pixels in every field, the
// background's float bits included, over frames that cross the blocks' strips
// and columns every way.

#include <cmath>
#include <cstdint>
#include <cstring>
#include <random>
#include <string>
#include <vector>

#include "../check.hh"
#include "dext.hh"
#include "dext_walk.hh"

namespace {

// A frame of Poisson background with spots, some on the edges and corners;
// masked and tile-join pixels scattered, a module gap's row and column, and a
// patch of zeroes -- test_dext_fused's frame. `scale` multiplies the counts,
// for windows whose sum of squares wraps.
template <typename T>
std::vector<T> make(std::size_t h, std::size_t w, std::uint32_t seed,
                    double mean, double scale = 1.0) {
  std::mt19937 rng(seed);
  std::poisson_distribution<std::int32_t> background(mean);
  std::uniform_real_distribution<double> u(0.0, 1.0);
  std::vector<T> f(h * w);
  for (auto &p : f)
    p = static_cast<T>(scale * background(rng));
  const std::int32_t spots = static_cast<std::int32_t>(h * w / 400) + 3;
  for (std::int32_t s = 0; s < spots; ++s) {
    const double ci = s == 0   ? 0.0
                      : s == 1 ? static_cast<double>(h - 1)
                               : u(rng) * static_cast<double>(h);
    const double cj = s == 0   ? 0.0
                      : s == 1 ? static_cast<double>(w - 1)
                               : u(rng) * static_cast<double>(w);
    const double peak = scale * (20.0 + 500.0 * u(rng));
    for (std::int32_t di = -4; di <= 4; ++di)
      for (std::int32_t dj = -4; dj <= 4; ++dj) {
        const std::int64_t i = static_cast<std::int64_t>(ci) + di,
                           j = static_cast<std::int64_t>(cj) + dj;
        if (i < 0 || j < 0 || i >= static_cast<std::int64_t>(h) ||
            j >= static_cast<std::int64_t>(w))
          continue;
        const double v = peak * std::exp(-(di * di + dj * dj) / 3.0);
        T &p = f[static_cast<std::size_t>(i) * w + static_cast<std::size_t>(j)];
        const double sum = static_cast<double>(p) + v;
        const double top = static_cast<double>(static_cast<T>(~T(0) - 2));
        p = static_cast<T>(sum < top ? sum : top);
      }
  }
  const T masked = static_cast<T>(~T(0) - 1), join = static_cast<T>(~T(0));
  for (auto &p : f) {
    const double x = u(rng);
    if (x < 0.005)
      p = masked;
    else if (x < 0.007)
      p = join;
  }
  if (h > 20)
    for (std::size_t j = 0; j < w; ++j)
      f[(h / 2) * w + j] = masked;
  if (w > 20)
    for (std::size_t i = 0; i < h; ++i)
      f[i * w + w / 3] = masked;
  for (std::size_t i = 0; i < std::min<std::size_t>(h, 6); ++i)
    for (std::size_t j = 0; j < std::min<std::size_t>(w, 9); ++j)
      f[i * w + j] = 0;
  return f;
}

void same_signal(const std::vector<SignalPixel> &a,
                 const std::vector<SignalPixel> &b, const std::string &what) {
  check::equal(static_cast<std::int64_t>(b.size()),
               static_cast<std::int64_t>(a.size()),
               what + ": signal pixels, walked against dext");
  for (std::size_t k = 0; k < a.size(); ++k)
    if (std::memcmp(&a[k], &b[k], sizeof(SignalPixel)) != 0) {
      char text[512];
      std::snprintf(text, sizeof text,
                    "%s: pixel %zu: index %u/%u value %u/%u background "
                    "%.9g/%.9g population %u/%u",
                    what.c_str(), k, a[k].index, b[k].index, a[k].value,
                    b[k].value, static_cast<double>(a[k].background),
                    static_cast<double>(b[k].background), a[k].population,
                    b[k].population);
      check::fail(text);
    }
}

template <typename T>
void compare(std::size_t h, std::size_t w, std::uint32_t seed, double mean,
             double scale) {
  const std::vector<T> f = make<T>(h, w, seed, mean, scale);
  std::vector<SignalPixel> a, b;
  check::equal(dext<T>(f.data(), a, h, w), 0, "dext");
  check::equal(mxi::dext_walk::walk_emulated<T>(f.data(), b, h, w), 0,
               "walk_emulated");
  same_signal(a, b,
              std::to_string(h) + " x " + std::to_string(w) + ", " +
                  std::to_string(8 * sizeof(T)) + "-bit, seed " +
                  std::to_string(seed) + ", mean " + std::to_string(mean));
}

template <typename T> void sizes() {
  // Within one block, a block's edges exactly, and across several each way:
  // kOut is 108 columns, kRows 128 rows.
  const std::size_t sizes[][2] = {{1, 1},    {5, 7},     {11, 3},   {40, 1},
                                  {1, 40},   {21, 22},   {128, 108}, {129, 109},
                                  {127, 107}, {150, 230}, {300, 217}, {257, 511}};
  std::uint32_t seed = 1;
  for (const auto &s : sizes)
    for (double mean : {0.3, 2.0, 12.0})
      compare<T>(s[0], s[1], seed++, mean, 1.0);
}

} // namespace

TEST(spots_dext_walk_16) { sizes<std::uint16_t>(); }
TEST(spots_dext_walk_32) { sizes<std::uint32_t>(); }

TEST(spots_dext_walk_wrapping) {
  for (std::uint32_t seed = 1; seed <= 3; ++seed) {
    compare<std::uint16_t>(140, 230, seed, 12.0, 800.0);
    compare<std::uint32_t>(140, 230, seed, 12.0, 100000.0);
  }
}

TEST(spots_dext_walk_detector) {
  compare<std::uint16_t>(1031, 1029, 99, 1.5, 1.0);
}

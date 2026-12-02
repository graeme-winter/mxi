#include <cmath>
#include <cstdint>
#include <string>
#include <vector>

#include "../src/fill_row.hh"
#include "check.hh"

namespace mxi {

namespace {

template <typename Pixel> void check_row(const char *width) {
  const Pixel top = std::numeric_limits<Pixel>::max();
  // A count, the largest real count (max - 2), the bad pixel (max - 1), the
  // tile join (max), and a zero.
  const std::vector<Pixel> row = {7, static_cast<Pixel>(top - 2),
                                  static_cast<Pixel>(top - 1), top, 0};
  std::vector<float> to(row.size(), -1.0f);
  std::vector<std::uint8_t> mask(row.size(), shoebox_mask::kValid |
                                                 shoebox_mask::kForeground);
  const std::size_t markers =
      fill_row(row.data(), row.size(), to.data(), mask.data()).bad;
  const std::string w = width;
  check::equal(static_cast<std::int64_t>(markers), 2,
               w + ": the bad pixel and the tile join");
  check::is_true(to[0] == 7.0f && to[1] == static_cast<float>(top - 2) &&
                     to[4] == 0.0f,
                 w + ": counts are counts, the largest real one included");
  check::is_true(to[2] == 0.0f && to[3] == 0.0f,
                 w + ": a marker's voxel is 0, not a count");
  for (std::size_t x = 0; x < row.size(); ++x) {
    const bool valid = (mask[x] & shoebox_mask::kValid) != 0;
    const bool foreground = (mask[x] & shoebox_mask::kForeground) != 0;
    check::is_true(valid == (x != 2 && x != 3),
                   w + ": only the markers lose validity");
    check::is_true(foreground, w + ": the region kept");
  }
  const std::vector<Pixel> clean = {1, 2, 3};
  std::vector<float> to2(3);
  std::vector<std::uint8_t> mask2(3, shoebox_mask::kValid);
  check::equal(static_cast<std::int64_t>(
                   fill_row(clean.data(), 3, to2.data(), mask2.data()).bad),
               0, w + ": a row with no marker");
  check::is_true(mask2 == std::vector<std::uint8_t>(3, shoebox_mask::kValid),
                 w + ": untouched");
}

} // namespace

TEST(both_markers_are_invalid_in_a_filled_row_and_counts_are_counts) {
  // A bad pixel is max() - 1 and a tile join max(), in 16 bits and 32. The
  // integrator once took only max() for a marker, and filled a bad pixel as a
  // count of 65534.
  check_row<std::uint16_t>("16 bits");
  check_row<std::uint32_t>("32 bits");
}

namespace {

constexpr std::uint8_t kFg = shoebox_mask::kValid | shoebox_mask::kForeground;

template <typename Pixel> void check_trusted(const char *width) {
  const std::string w = width;
  const Pixel top = std::numeric_limits<Pixel>::max();
  // A trusted top of 1000: 999 and 1000 are counts (dxtbx's comparison is
  // inclusive), 1001 is an overload; the two markers are still markers.
  const TrustedCounts<Pixel> t = trusted_counts<Pixel>(0.0, 1000.0);
  check::equal(static_cast<std::int64_t>(t.high), 1000, w + ": the top");
  check::equal(static_cast<std::int64_t>(t.low), 0, w + ": the bottom");
  const std::vector<Pixel> row = {
      999, 1000, 1001, static_cast<Pixel>(top - 2), static_cast<Pixel>(top - 1),
      top, 3};
  std::vector<float> to(row.size(), -1.0f);
  std::vector<std::uint8_t> mask(row.size(), kFg);
  const FillCounts n =
      fill_row(row.data(), row.size(), to.data(), mask.data(), t);
  check::equal(static_cast<std::int64_t>(n.bad), 2, w + ": two markers");
  check::equal(static_cast<std::int64_t>(n.overloaded), 2,
               w + ": 1001 and max - 2 above the top");
  check::is_true(to[0] == 999.0f && to[1] == 1000.0f && to[6] == 3.0f,
                 w + ": counts at and below the top are counts");
  for (std::size_t x : {2, 3, 4, 5})
    check::is_true(to[x] == 0.0f, w + ": no count where none was measured");
  for (std::size_t x = 0; x < row.size(); ++x) {
    const bool valid = (mask[x] & shoebox_mask::kValid) != 0;
    const bool over = (mask[x] & shoebox_mask::kOverloaded) != 0;
    check::is_true(valid == (x == 0 || x == 1 || x == 6),
                   w + ": validity at " + std::to_string(x));
    check::is_true(over == (x == 2 || x == 3), w + ": overloaded at " +
                                                   std::to_string(x) +
                                                   ", markers not");
    check::is_true((mask[x] & shoebox_mask::kForeground) != 0,
                   w + ": the region kept");
  }
  // A bottom of 2: below it, no measurement, and not an overload.
  const TrustedCounts<Pixel> b = trusted_counts<Pixel>(1.5, 1000.0);
  check::equal(static_cast<std::int64_t>(b.low), 2, w + ": ceil of 1.5");
  const std::vector<Pixel> low = {1, 2, 1001};
  std::vector<float> to3(3);
  std::vector<std::uint8_t> mask3(3, kFg);
  const FillCounts m = fill_row(low.data(), 3, to3.data(), mask3.data(), b);
  check::equal(static_cast<std::int64_t>(m.bad), 1, w + ": 1 below 2");
  check::equal(static_cast<std::int64_t>(m.overloaded), 1, w + ": 1001");
  check::is_true(mask3[0] == shoebox_mask::kForeground && mask3[1] == kFg,
                 w + ": below the range invalid, not overloaded");
  // The spot finder's form: a whole frame, out-of-range counts made the bad
  // pixel's marker, markers and counts in range untouched.
  std::vector<Pixel> frame = row;
  const FillCounts f = mark_outside_trusted(frame.data(), frame.size(), t);
  check::equal(static_cast<std::int64_t>(f.overloaded), 2,
               w + ": the frame's two overloads");
  check::is_true(frame[0] == 999 && frame[1] == 1000 && frame[6] == 3 &&
                     frame[2] == static_cast<Pixel>(top - 1) &&
                     frame[3] == static_cast<Pixel>(top - 1) &&
                     frame[4] == static_cast<Pixel>(top - 1) && frame[5] == top,
                 w + ": overloads made the bad pixel, the rest as they were");
}

} // namespace

TEST(counts_above_the_trusted_range_are_overloads_and_not_counts) {
  // github.com/graeme-winter/mxi/issues/1: the trusted range was read and
  // stored, and every count above it filled as a count.
  check_trusted<std::uint16_t>("16 bits");
  check_trusted<std::uint32_t>("32 bits");
}

TEST(a_trusted_top_at_the_markers_or_above_distrusts_no_count) {
  // The import's limits: 2^bits - 3, the largest count below the markers, and
  // 2147483647 where nothing could be read. Neither may change a frame.
  check::equal(static_cast<std::int64_t>(
                   trusted_counts<std::uint16_t>(0.0, 65533.0).high),
               65533, "16 bits at 2^16 - 3");
  check::equal(static_cast<std::int64_t>(
                   trusted_counts<std::uint16_t>(0.0, 2147483647.0).high),
               65533, "16 bits under the fallback");
  check::equal(static_cast<std::int64_t>(
                   trusted_counts<std::uint32_t>(0.0, 4294967293.0).high),
               4294967293LL, "32 bits at 2^32 - 3");
  check::equal(static_cast<std::int64_t>(
                   trusted_counts<std::uint16_t>(-1.0, 65533.0).low),
               0, "an old dxtbx bottom of -1 distrusts nothing");
  check::equal(static_cast<std::int64_t>(
                   trusted_counts<std::uint16_t>(0.0, std::nan("")).high),
               65533, "no top at all");
  // The same row filled with the default and with 2^16 - 3: the same floats
  // and the same mask, byte for byte; and a frame left alone.
  const std::vector<std::uint16_t> row = {0, 7, 65533, 65534, 65535, 40000};
  std::vector<float> a(row.size()), b(row.size());
  std::vector<std::uint8_t> ma(row.size(), kFg), mb(row.size(), kFg);
  fill_row(row.data(), row.size(), a.data(), ma.data());
  fill_row(row.data(), row.size(), b.data(), mb.data(),
           trusted_counts<std::uint16_t>(0.0, 65533.0));
  check::is_true(a == b && ma == mb, "the import's top changes nothing");
  std::vector<std::uint16_t> frame = row;
  const FillCounts f = mark_outside_trusted(
      frame.data(), frame.size(), trusted_counts<std::uint16_t>(0.0, 65533.0));
  check::is_true(frame == row && f.bad == 0 && f.overloaded == 0,
                 "nor a frame for the spot finder");
}

} // namespace mxi

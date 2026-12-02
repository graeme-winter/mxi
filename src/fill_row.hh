#pragma once

// One row of a shoebox filled from a frame: the counts as floats, and the
// pixels that are not measurements recognised. A detector marks two kinds of
// pixel with the largest values of its width -- max() - 1 a bad pixel, max() a
// tile join, the gap between modules: 0xfffe and 0xffff in 16 bits,
// 0xfffffffe and 0xffffffff in 32 -- and neither is a count. The spot finder
// has always masked both; the integrator took only max() for a marker, so a bad
// pixel was filled as a count of 65534, and in a reflection's foreground added
// that to its intensity.
//
// A count outside the panel's trusted range is not a measurement either: above
// it the detector has saturated, or could not correct for the rate, and the
// value is a floor on the photons that arrived, not their number. dxtbx keeps
// a pixel where trusted_min <= value <= trusted_max, both ends inclusive
// (Panel::apply_trusted_range_mask), and DIALS's integrators the same
// (parallel_integrator.h, extract_shoebox), flagging a reflection Overloaded
// where a value is above trusted_max (OverloadChecker: data > saturation). It
// was read and stored here and used by nothing until 1 December 2026: a
// saturated pixel went into the sum, the fit, the reference profiles and the
// background at its clipped value (github.com/graeme-winter/mxi/issues/1).

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>

#include "shoebox.hh"

namespace mxi {

//: The first value of a pixel's width that is a marker, not a count.
template <typename Pixel> constexpr Pixel lowest_marker() {
  return static_cast<Pixel>(std::numeric_limits<Pixel>::max() - 1);
}

//: The counts a pixel may hold and be a measurement, in its own type: low to
//: high, both included. By default every count below the markers.
template <typename Pixel> struct TrustedCounts {
  Pixel low = 0;
  Pixel high = static_cast<Pixel>(lowest_marker<Pixel>() - 1);
};

//: A panel's trusted range as the counts of a pixel's width: dxtbx's
//: inclusive comparison of an integer count with the two doubles, so high is
//: floor(trusted_max) and low ceil(trusted_min), each kept between zero and
//: the largest count below the markers. A top at or above that -- 2147483647,
//: the import's fallback, in 16-bit data, or no limit at all (NaN) --
//: distrusts no count, and a frame is filled exactly as before.
template <typename Pixel>
TrustedCounts<Pixel> trusted_counts(double trusted_min, double trusted_max) {
  TrustedCounts<Pixel> t;
  const double top = static_cast<double>(t.high);
  if (trusted_max < top) // NaN compares false: no limit
    t.high = trusted_max < 0.0 ? Pixel{0}
                               : static_cast<Pixel>(std::floor(trusted_max));
  if (trusted_min > 0.0) {
    const double low = std::ceil(trusted_min);
    t.low =
        low > static_cast<double>(t.high) ? t.high : static_cast<Pixel>(low);
  }
  return t;
}

//: What a row held that was not a count: markers and counts below the trusted
//: range (bad), and counts above it (overloaded).
struct FillCounts {
  std::size_t bad = 0, overloaded = 0;
  FillCounts &operator+=(const FillCounts &o) {
    bad += o.bad;
    overloaded += o.overloaded;
    return *this;
  }
};

//: Converts nx pixels to floats in `to`. A pixel that is not a measurement --
//: a marker, or a count outside `trusted` -- has its voxel left at 0, excluded
//: from both sums, not counted as zero, which would drag the background down
//: wherever a gap crosses a shoebox, and its VALIDITY cleared, the region kept,
//: since a voxel in a gap is still foreground with no measurement in it and the
//: profile fit must know part of the reflection is missing. A count above the
//: range is also marked shoebox_mask::kOverloaded, so that the reflection can
//: say why it is missing a measurement.
//:
//: One pass with no branch, which the compiler makes SIMD -- the test of
//: whether a value lies in [low, high] made one unsigned comparison, (v - low)
//: wrapping below low -- and a second only for a row with something outside the
//: range in it, which tells markers, overloads and low counts apart.
template <typename Pixel>
FillCounts fill_row(const Pixel *from, std::size_t nx, float *to,
                    std::uint8_t *mask, const TrustedCounts<Pixel> &trusted) {
  const Pixel low = trusted.low;
  const Pixel span = static_cast<Pixel>(trusted.high - trusted.low);
  bool any = false;
  for (std::size_t x = 0; x < nx; ++x) {
    to[x] = static_cast<float>(from[x]);
    any |= static_cast<Pixel>(from[x] - low) > span;
  }
  FillCounts counts;
  if (!any)
    return counts;
  const Pixel marker = lowest_marker<Pixel>();
  constexpr auto invalid = static_cast<std::uint8_t>(~shoebox_mask::kValid);
  for (std::size_t x = 0; x < nx; ++x) {
    const Pixel v = from[x];
    if (v >= marker || v < low) {
      to[x] = 0.0f;
      mask[x] &= invalid;
      ++counts.bad;
    } else if (v > trusted.high) {
      to[x] = 0.0f;
      mask[x] = static_cast<std::uint8_t>((mask[x] & invalid) |
                                          shoebox_mask::kOverloaded);
      ++counts.overloaded;
    }
  }
  return counts;
}

//: For the spot finder, which masks by the markers alone: every count of a
//: frame outside `trusted` made the bad-pixel marker, as dials.find_spots
//: masks it (ImageSet::get_dynamic_mask, the trusted range's mask). Returns
//: how many were above the range. A frame with none is left as it was. The
//: same unsigned comparison as fill_row's first pass, and a write only where
//: it fails.
template <typename Pixel>
FillCounts mark_outside_trusted(Pixel *pixels, std::size_t n,
                                const TrustedCounts<Pixel> &trusted) {
  FillCounts counts;
  const Pixel low = trusted.low;
  const Pixel span = static_cast<Pixel>(trusted.high - trusted.low);
  const Pixel marker = lowest_marker<Pixel>();
  for (std::size_t i = 0; i < n; ++i) {
    const Pixel v = pixels[i];
    if (static_cast<Pixel>(v - low) <= span || v >= marker)
      continue;
    if (v > trusted.high)
      ++counts.overloaded;
    else
      ++counts.bad;
    pixels[i] = marker;
  }
  return counts;
}

//: As above, trusting every count below the markers.
template <typename Pixel>
FillCounts fill_row(const Pixel *from, std::size_t nx, float *to,
                    std::uint8_t *mask) {
  return fill_row(from, nx, to, mask, TrustedCounts<Pixel>{});
}

} // namespace mxi
